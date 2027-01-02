//! Request-scoped deterministic accounting, independent of wall time.

use crate::{
    Ball, BudgetPolicy, Real, UPoly,
    algebraic::{AlgebraicRoot, RootEnclosure},
    decider::CachedRoots,
};
use std::{
    cell::{Cell, RefCell},
    cmp::Ordering,
    collections::{BTreeMap, HashMap},
    rc::Rc,
    sync::{
        Arc,
        atomic::{AtomicBool, AtomicU64, Ordering as AtomicOrdering},
    },
};

static NEXT_REQUEST: AtomicU64 = AtomicU64::new(1);

#[derive(Clone)]
struct State {
    request: u64,
    aborted: Arc<AtomicBool>,
    limit: u64,
    used: u64,
    // Charges that `refund_on_refusal` took back out of `used`.
    refunded: u64,
    // Arithmetic counted at the decider's rate and never charged: what was
    // added by hand (`count_uncharged`) and what the number types counted
    // while an earlier holder of this thread had the state set aside. What
    // they have counted since it was installed is in `ARITHMETIC`. It wraps,
    // because a reservation takes its price off before the operation it pays
    // for adds it (`reserved_arithmetic`); `work` reports it floored at zero.
    uncharged: u64,
    exhausted: bool,
    // `used` at the start of the innermost capped attempt
    // (`capped_attempt`), while one is open and no plain attempt
    // (`refund_on_refusal`) is open inside it. `cap_attempt` counts its cap
    // from here.
    attempt: Option<u64>,
    // `used` at which the cap decision this thread has put off is asked
    // (`cap_attempt_when_reached`), while one is pending.
    soft: Option<u64>,
    reduced_angle_series: bool,
    reuse_enclosures: bool,
    // A worker running a loop item ahead of the writer (`ahead.rs`). Its
    // counter is its own and is never reported.
    worker: bool,
    ticks: u32,
    // Steps of loops in binary64, which charge nothing (`crate::tick`), and
    // how many of them the request may go.
    steps: u64,
    most_steps: u64,
    // The request's own `aborted` while a shared value is filled, whose
    // charges do not hear a cancel (`uncharged_memo`). A tick does.
    unheard: Option<Arc<AtomicBool>>,
}

/// The steps that go with one unit of an allowance, and the allowance below which no request
/// has fewer: what an application gives a build. So many steps take half a minute to a minute, and
/// they end a loop that would never end by itself. The most that anything in the tests needs is a
/// third of them.
const STEPS: u64 = 240;
const USUAL: u64 = 100_000_000;
/// The part of its steps that a request gives to a way that has another one after it.
const FIRST_WAY: u64 = 4;

fn most_steps(limit: u64) -> u64 {
    limit.max(USUAL).saturating_mul(STEPS)
}

/// What becomes of a request after another step.
pub(crate) enum Step {
    Go,
    /// It has gone all that it may.
    Spent,
    /// Its application has cancelled it, or a task of it failed.
    Aborted,
    /// It is a helper's item that the writer does not want any more.
    Abandoned,
}

/// Counts `steps` more on this thread. They are in no charge and in no report, so that a
/// binary64 value that is kept costs the same whoever asks for it first.
pub(crate) fn step(steps: u64) -> Step {
    ACTIVE.with(|slot| {
        let Ok(mut active) = slot.try_borrow_mut() else {
            return Step::Go;
        };
        let Some(state) = active.as_mut() else {
            return Step::Go;
        };
        let flag = state.unheard.as_ref().unwrap_or(&state.aborted);
        if flag.load(AtomicOrdering::Acquire) {
            return Step::Aborted;
        }
        state.steps = state.steps.saturating_add(steps);
        if state.steps > state.most_steps {
            state.exhausted = true;
            return Step::Spent;
        }
        if state.worker && crate::ahead::worker_tick() {
            state.exhausted = true;
            return Step::Abandoned;
        }
        Step::Go
    })
}

/// Lowers the steps that the request may go to a part of those it has left, until it is dropped.
pub(crate) fn part_of_steps() -> impl Drop {
    struct Lowered(Option<(u64, u64)>);
    impl Drop for Lowered {
        fn drop(&mut self) {
            if let Some((request, most)) = self.0.take() {
                let _ = ACTIVE.try_with(|slot| {
                    if let Ok(mut active) = slot.try_borrow_mut()
                        && let Some(state) = active.as_mut()
                        && state.request == request
                    {
                        state.most_steps = most;
                    }
                });
            }
        }
    }
    Lowered(ACTIVE.with(|slot| {
        slot.borrow_mut().as_mut().map(|state| {
            let most = state.most_steps;
            state.most_steps = state.steps + most.saturating_sub(state.steps) / FIRST_WAY;
            (state.request, most)
        })
    }))
}

/// Spends the allowance, so that the next charge refuses.
pub(crate) fn spend() {
    ACTIVE.with(|slot| {
        if let Some(state) = slot.borrow_mut().as_mut() {
            state.exhausted = true;
        }
    });
}

/// The steps that the request on this thread has gone in loops that charge nothing.
#[doc(hidden)]
pub fn current_operation_steps() -> u64 {
    ACTIVE.with(|slot| slot.borrow().as_ref().map_or(0, |state| state.steps))
}

#[derive(Clone)]
pub(crate) struct RootProofKey {
    root: Arc<AlgebraicRoot>,
    precision: u32,
}
impl RootProofKey {
    pub(crate) fn new(root: &Arc<AlgebraicRoot>, precision: u32) -> Self {
        Self {
            root: root.clone(),
            precision,
        }
    }
}
impl Ord for RootProofKey {
    fn cmp(&self, other: &Self) -> Ordering {
        self.precision
            .cmp(&other.precision)
            .then_with(|| {
                self.root
                    .polynomial
                    .coefficients()
                    .cmp(other.root.polynomial.coefficients())
            })
            .then_with(|| self.root.lo.cmp(&other.root.lo))
            .then_with(|| self.root.hi.cmp(&other.root.hi))
    }
}
impl PartialOrd for RootProofKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for RootProofKey {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for RootProofKey {}

// Persistent maps: a loop handed to workers takes a copy for each of them
// without copying the entries.
type RootProofs = im::OrdMap<RootProofKey, Arc<RootEnclosure>>;
type RootListProofs = im::OrdMap<(u32, u64, bool), im::HashMap<Arc<UPoly>, Arc<CachedRoots>>>;
type EnclosureKey = (*const crate::real::Node, u32, u32, u64, bool);
type EnclosureProofs = HashMap<EnclosureKey, (Arc<crate::real::Node>, EnclosureProof)>;

#[derive(Clone)]
pub(crate) struct EnclosureProof {
    pub ball: Rc<Ball>,
    pub work: u64,
    pub bits: u32,
}

thread_local! {
    static ACTIVE: RefCell<Option<State>> = const { RefCell::new(None) };
    static RESERVATIONS: RefCell<Option<Vec<u64>>> = const { RefCell::new(None) };
    static ROOT_PROOFS: RefCell<RootProofs> = RefCell::new(RootProofs::new());
    static ROOT_LIST_PROOFS: RefCell<RootListProofs> = RefCell::new(RootListProofs::new());
    static ENCLOSURE_PROOFS: RefCell<EnclosureProofs> = RefCell::new(HashMap::new());
    static PI_PROOFS: RefCell<BTreeMap<u32, Ball>> = const { RefCell::new(BTreeMap::new()) };
    static ARITHMETIC: Cell<Arithmetic> = const { Cell::new(Arithmetic { closed: 0, units: 0 }) };
}

// The count the number types keep on this thread (`count_arithmetic`).
#[derive(Clone, Copy)]
struct Arithmetic {
    // Above zero while operations are not counted: inside a decision, inside
    // an operation counted whole, or inside the fill of a shared memo.
    closed: u32,
    // Counted since this thread's state was installed. It wraps, as
    // `State::uncharged` does.
    units: u64,
}

/// Accounting for one complete operation, including all its deciders.
#[derive(Clone, Copy, Debug)]
pub struct OperationWork {
    /// Accepted arithmetic reservations and cancellation checkpoints.
    /// An aborted task conservatively consumes the request's remaining cap.
    pub used: u64,
    /// Whether a reservation exceeded the allowance or a task aborted.
    pub exhausted: bool,
    /// Arithmetic of refused optional attempts ([`refund_on_refusal`]). The
    /// allowance got these units back, so they are not in `used`, but the
    /// machine did the work. Every refused attempt inside the operation is
    /// counted once, including one made by an [`OperationTask`] item, whether
    /// that item is then admitted or discarded. A discarded item's other
    /// charges were never admitted and are in neither counter.
    pub refunded: u64,
    /// Ball and rational arithmetic that ran outside a decision, priced at the
    /// decider's rate and not charged: what `used` would have risen by had it
    /// been charged. It is outside `used` and outside the allowance and never
    /// exhausts a request. `used + refunded + uncharged` is the request's
    /// arithmetic counted once.
    ///
    /// Shared memo fills wrapped in [`uncounted_memo`] or [`uncharged_memo`]
    /// are outside this count. The number types otherwise count each sum,
    /// difference, product, square, reciprocal and square root of a [`Ball`],
    /// and each sum, difference, product, quotient and decimal conversion of a
    /// [`crate::Rational`]. See `count_arithmetic` for the pricing rules.
    ///
    /// The count is that of one thread. Arithmetic a helper thread did reaches
    /// it only with a record the request adopts ([`crate::Charges::adopt`]),
    /// as that record's charges reach `used`. An [`OperationTask`] item
    /// reports its count as it reports `refunded`.
    pub uncharged: u64,
}

impl State {
    fn work(&self) -> OperationWork {
        let aborted = self.aborted.load(AtomicOrdering::Acquire);
        OperationWork {
            used: if aborted { self.limit } else { self.used },
            exhausted: self.exhausted || aborted,
            refunded: self.refunded,
            uncharged: floor(self.counted()),
        }
    }

    // The wrapping count of the installed state: what it holds and what the
    // number types have counted since it was installed.
    fn counted(&self) -> u64 {
        self.uncharged
            .wrapping_add(ARITHMETIC.with(|count| count.get().units))
    }
}

// A wrapped count below zero reads as zero: reservations whose operations
// never ran took off more than was counted.
fn floor(counted: u64) -> u64 {
    if counted > u64::MAX / 2 { 0 } else { counted }
}

// Makes `state` this thread's request state. The number types' count starts
// again from zero for it.
fn install(state: State) {
    ARITHMETIC.with(|count| {
        count.set(Arithmetic {
            units: 0,
            ..count.get()
        });
    });
    ACTIVE.with(|slot| *slot.borrow_mut() = Some(state));
}

// Sets this thread's request state aside, with what the number types counted
// for it folded in.
fn uninstall() -> Option<State> {
    let mut state = ACTIVE.with(|slot| slot.take())?;
    state.uncharged = state.counted();
    ARITHMETIC.with(|count| {
        count.set(Arithmetic {
            units: 0,
            ..count.get()
        });
    });
    Some(state)
}

pub(crate) fn proof_owner() -> Option<std::sync::Weak<AtomicBool>> {
    // A captured task shares the request's abort signal, even on the
    // caller's thread. Its recorded reservations may never be admitted.
    if !crate::shared_caches() || RESERVATIONS.with(|slot| slot.borrow().is_some()) {
        return None;
    }
    ACTIVE.with(|slot| {
        slot.borrow()
            .as_ref()
            .map(|state| Arc::downgrade(&state.aborted))
    })
}

/// Whether the caller already owns a request-scoped work allowance.
/// Consumers must not replace it with a fresh allowance for a nested build.
pub fn operation_budget_active() -> bool {
    ACTIVE.with(|slot| slot.borrow().is_some())
}

/// Reuse numeric enclosure proofs for the rest of this operation.
/// Each operation starts with reuse disabled, including reserved allowances.
pub fn reuse_operation_enclosures() {
    ACTIVE.with(|slot| {
        if let Some(state) = slot.borrow_mut().as_mut() {
            state.reuse_enclosures = true;
        }
    });
}

/// Whether enclosing the same value at the same precision is charged the same
/// every time on this thread, now. It is not while the operation reuses
/// enclosure proofs ([`reuse_operation_enclosures`]), where a repeat is
/// charged as a reuse, nor while decisions are recorded ahead or adopted,
/// where a record stands in for the arithmetic.
pub fn enclosure_price_is_fixed() -> bool {
    !enclosure_reuse_active() && !crate::ahead::engaged()
}

pub(crate) fn enclosure_reuse_active() -> bool {
    ACTIVE.with(|slot| {
        slot.borrow()
            .as_ref()
            .is_some_and(|state| state.reuse_enclosures)
    })
}

/// Prefer repeated half-angle reductions for the rest of this operation.
/// Enclosing balls retain their working precision and outward guarantee.
/// This preference is inactive outside an operation budget.
pub fn prefer_reduced_angle_series() {
    ACTIVE.with(|slot| {
        if let Some(state) = slot.borrow_mut().as_mut() {
            state.reduced_angle_series = true;
        }
    });
}

pub(crate) fn angle_reductions() -> u32 {
    ACTIVE.with(|slot| {
        if slot
            .borrow()
            .as_ref()
            .is_some_and(|state| state.reduced_angle_series)
        {
            4
        } else {
            1
        }
    })
}

/// Observes request accounting without charging it.
/// Outside a request budget every counter is zero/false.
pub fn current_operation_work() -> OperationWork {
    ACTIVE.with(|slot| {
        slot.borrow().as_ref().map_or_else(
            || OperationWork {
                used: 0,
                exhausted: false,
                refunded: 0,
                uncharged: 0,
            },
            State::work,
        )
    })
}

/// Runs a synchronous operation with a deterministic work allowance.
///
/// All deciders on this thread share the allowance. Other threads use
/// [`OperationTask`]'s ordered admission or `RunAhead`/`Helpers`' replay to charge
/// the coordinator. Nested scopes are rejected. Panic unwinding
/// restores the thread, so a later request cannot inherit another request's work.
/// Callers must discard the returned value when `OperationWork::exhausted` is
/// true: lower layers may have handled a refusal and continued collecting data.
pub fn with_operation_budget<T>(limit: u64, run: impl FnOnce() -> T) -> (T, OperationWork) {
    budget_scope(limit, false, run)
}

/// Runs an optional attempt whose refusal must not spend the caller's allowance.
///
/// A success keeps every charge, exactly as if the attempt had run inline, so
/// a request that the attempt completes costs what it always did. A refusal
/// returns the attempt's charges and clears an exhaustion the attempt latched:
/// the construction that follows starts with the allowance the attempt found.
/// Request-local proof caches stay warm. An exhaustion that predates the
/// attempt, and an aborted task, stay exhausted. Outside a request allowance
/// this only runs the attempt.
///
/// Use it for a cheaper construction tried ahead of the one the request is
/// funded for. The arithmetic of a refused attempt is real machine time. Its
/// returned charges move to [`OperationWork::refunded`], which only grows, so
/// the cost of refused attempts stays on the record.
pub fn refund_on_refusal<T, E>(run: impl FnOnce() -> Result<T, E>) -> Result<T, E> {
    attempt(false, run).0
}

/// Runs an exact attempt that has a fitted fallback, under a work cap.
///
/// It is [`refund_on_refusal`] with a limit of its own. The attempt calls
/// [`cap_attempt`] once it knows its cap, and from then on it may charge that
/// many units, counted from its start, and no more. A charge past the cap
/// stops the attempt as a spent allowance stops a request, but only the
/// attempt: its charges go back to the allowance and to
/// [`OperationWork::refunded`], the request is not exhausted, and the caller
/// gets the refusal `numbers.attempt-cap` to hand to the fitted construction.
/// That holds also where the attempt returned a value after the cap stopped
/// it, because lower layers may handle a refusal and go on collecting.
///
/// An attempt that finishes under its cap keeps every charge and its value,
/// as if it had run inline. A cap at or above what the request has left
/// changes nothing: the request's own allowance is then the limit, as in
/// [`refund_on_refusal`].
///
/// The cap is a number of work units, so the attempt stops at the same charge
/// on every machine and at every thread count. This is the deterministic
/// limit of a solver: Z3's `rlimit` and Gurobi's `WorkLimit`, and the
/// per-level iteration limit of QSopt_ex (Applegate, Cook, Dash and Espinoza,
/// "Exact solutions to linear programming problems", Operations Research
/// Letters 35, 2007), which stops an exact level early because the next
/// level can always take over.
pub fn capped_attempt<T>(
    run: impl FnOnce() -> Result<T, crate::Refusal>,
) -> Result<T, crate::Refusal> {
    match attempt(true, run) {
        (_, Some(cap)) => Err(crate::Refusal::new(
            ATTEMPT_CAP,
            format!("the exact attempt stopped at its work cap of {cap} units"),
        )),
        (result, None) => result,
    }
}

/// The refusal of an exact attempt its work cap stopped ([`capped_attempt`]).
pub const ATTEMPT_CAP: &str = "numbers.attempt-cap";

/// Sets the work cap of the innermost [`capped_attempt`]: `units` charged
/// since the attempt began. A cap only lowers the limit in force, so it never
/// lets an attempt charge past the request's allowance or past an outer
/// attempt's cap. Outside a capped attempt, and inside a plain
/// [`refund_on_refusal`] within one, it does nothing.
pub fn cap_attempt(units: u64) {
    ACTIVE.with(|slot| {
        if let Some(state) = slot.borrow_mut().as_mut()
            && let Some(start) = state.attempt
        {
            state.limit = state.limit.min(start.saturating_add(units));
        }
    });
}

thread_local! {
    // The cap decisions the capped attempts open on this thread have put off
    // (`cap_attempt_when_reached`), innermost last.
    static PENDING: RefCell<Vec<Pending>> = const { RefCell::new(Vec::new()) };
}

// One cap decision that waits for its attempt to reach the first cap.
struct Pending {
    // `used` at the start of the attempt.
    start: u64,
    decide: Box<dyn FnOnce() -> u64>,
}

/// Lets the innermost [`capped_attempt`] charge `first` units, and puts off
/// the choice of its cap until it has: `decide` is asked once, on this
/// thread, at the first charge that would pass `first`, and the attempt goes
/// on under the cap it returns, counted from the attempt's start as
/// [`cap_attempt`] counts it. An attempt that ends before `first` never asks.
///
/// An attempt that cannot reach the smaller of its possible caps finishes the
/// same under either, so what the choice reads is read only when the choice
/// matters, and after the attempt has charged `first` units. The charge that
/// asks is the same on every machine and at every thread count: a recorded
/// computation is adopted only where all of it fits under `first`, and is run
/// charge by charge otherwise.
///
/// `decide` must not charge. Outside a capped attempt, and inside a plain
/// [`refund_on_refusal`] within one, this does nothing.
pub fn cap_attempt_when_reached(first: u64, decide: impl FnOnce() -> u64 + 'static) {
    let start = ACTIVE.with(|slot| {
        let mut active = slot.borrow_mut();
        let state = active.as_mut()?;
        let start = state.attempt?;
        // A second call replaces the decision the first put off.
        let replaces = state.soft.is_some();
        state.soft = Some(start.saturating_add(first));
        Some((start, replaces))
    });
    if let Some((start, replaces)) = start {
        PENDING.with(|pending| {
            let mut pending = pending.borrow_mut();
            if replaces {
                pending.pop();
            }
            pending.push(Pending {
                start,
                decide: Box::new(decide),
            });
        });
    }
}

// Asks the cap decision this thread has put off, if one is pending, and sets
// the cap it gives. The decision is taken out first, so nothing it does can
// ask it again, and no borrow of the request state is held while it runs.
fn ask_pending_cap() {
    let pending = ACTIVE.with(|slot| {
        slot.borrow_mut()
            .as_mut()
            .and_then(|state| state.soft.take())
            .and_then(|_| PENDING.with(|pending| pending.borrow_mut().pop()))
    });
    if let Some(Pending { start, decide }) = pending {
        let cap = decide();
        ACTIVE.with(|slot| {
            if let Some(state) = slot.borrow_mut().as_mut() {
                state.limit = state.limit.min(start.saturating_add(cap));
            }
        });
    }
}

/// Whether [`cap_attempt`] would set a cap now: a [`capped_attempt`] is open
/// on this thread with no plain attempt inside it. A caller asks before it
/// reads what its cap depends on.
pub fn capped_attempt_open() -> bool {
    ACTIVE.with(|slot| {
        slot.borrow()
            .as_ref()
            .is_some_and(|state| state.attempt.is_some())
    })
}

/// What the request's allowance has left: its limit, or the cap of a capped
/// attempt open on this thread, less what it has used. Nothing is left once
/// it is exhausted. Outside a request allowance there is no limit, and this
/// is `None`.
pub fn operation_work_left() -> Option<u64> {
    ACTIVE.with(|slot| {
        slot.borrow().as_ref().map(|state| {
            if state.exhausted {
                0
            } else {
                state.limit.saturating_sub(state.used)
            }
        })
    })
}

/// Runs one of several items that share what the request has left, under a
/// share of it: the item may charge `units`, counted from its start, and no
/// more. A share at or above what the request has left is all of it.
///
/// An item that ends within its share keeps every charge and its result, as
/// if it had run inline, whether it succeeded or refused. An item that runs
/// out of its share, or of the whole allowance, gives every charge back, as
/// a refused [`refund_on_refusal`] attempt does: the charges move to
/// [`OperationWork::refunded`] and the request is not exhausted. The item's
/// result then comes back with the units it gave back, and the caller must
/// discard it, also where it is not an error, because lower layers may have
/// handled the refusal and gone on collecting.
///
/// So one item cannot spend what a later item needs, and an item that ran
/// out can be tried again with what the others left. Request-local proof
/// caches stay warm, as after a refused attempt. An exhaustion that predates
/// the item, and an aborted task, stay exhausted. A cap that a capped attempt
/// around the item put off is asked first, as [`capped_attempt`] asks it,
/// and [`cap_attempt`] inside the item, outside a capped attempt of its own,
/// does nothing. Outside a request allowance this only runs the item.
pub fn shared_attempt<T, E>(
    units: u64,
    run: impl FnOnce() -> Result<T, E>,
) -> (Result<T, E>, Option<u64>) {
    // What the item found, to put back when it leaves by any way.
    struct Found {
        request: u64,
        used: u64,
        exhausted: bool,
        limit: u64,
        attempt: Option<u64>,
    }
    // An item that unwinds leaves the request the limit it found.
    struct Unwound(Option<(u64, u64, Option<u64>)>);
    impl Drop for Unwound {
        fn drop(&mut self) {
            if let Some((request, limit, attempt)) = self.0.take() {
                let _ = ACTIVE.try_with(|slot| {
                    if let Ok(mut active) = slot.try_borrow_mut()
                        && let Some(state) = active.as_mut()
                        && state.request == request
                    {
                        state.limit = limit;
                        state.attempt = attempt;
                    }
                });
            }
        }
    }
    ask_pending_cap();
    let before = ACTIVE.with(|slot| {
        slot.borrow_mut().as_mut().map(|state| {
            let found = Found {
                request: state.request,
                used: state.used,
                exhausted: state.exhausted,
                limit: state.limit,
                attempt: state.attempt,
            };
            state.limit = state.limit.min(state.used.saturating_add(units));
            state.attempt = None;
            found
        })
    });
    let mut unwound = Unwound(
        before
            .as_ref()
            .map(|found| (found.request, found.limit, found.attempt)),
    );
    let recorded = RESERVATIONS.with(|slot| slot.borrow().as_ref().map(Vec::len));
    // A tape of one decision cannot describe charges that are later returned.
    crate::ahead::unrecordable();
    let result = run();
    unwound.0 = None;
    let mut given_back = None;
    if let Some(found) = before {
        ACTIVE.with(|slot| {
            if let Some(state) = slot.borrow_mut().as_mut()
                && state.request == found.request
            {
                state.limit = found.limit;
                state.attempt = found.attempt;
                if state.aborted.load(AtomicOrdering::Acquire) {
                    return;
                }
                if state.exhausted && !found.exhausted {
                    let units = state.used.saturating_sub(found.used);
                    state.refunded = state.refunded.saturating_add(units);
                    state.used = found.used;
                    state.exhausted = false;
                    given_back = Some(units);
                }
            }
        });
        if given_back.is_some() {
            RESERVATIONS.with(|slot| {
                if let (Some(reservations), Some(length)) = (slot.borrow_mut().as_mut(), recorded) {
                    reservations.truncate(length);
                }
            });
        }
    }
    (result, given_back)
}

/// Runs work the request can do without. It may charge all that is left, and
/// everything it charges stays charged.
///
/// Returns the run's result and whether it ran out. A run that ran out does
/// not exhaust the request, whose answer does not depend on it. Its result is
/// then what an exhausted request's is, and the caller must treat it so,
/// because lower layers may have handled the refusal and gone on. An
/// exhaustion that predates the run, and an aborted task, stay exhausted.
/// Outside a request allowance this only runs the work.
///
/// [`refund_on_refusal`] and [`shared_attempt`] give a stopped attempt's
/// charges back. This does not: a request never does more work than its limit.
pub fn optional_work<T>(run: impl FnOnce() -> T) -> (T, bool) {
    optional_work_leaving(0, run)
}

/// [`optional_work`] that leaves `reserve` units for what the request does
/// after it, or all that is left where that is less. What the run may charge is
/// then known beforehand, and whether anything is left does not depend on where
/// it stopped.
pub fn optional_work_leaving<T>(reserve: u64, run: impl FnOnce() -> T) -> (T, bool) {
    // The request's own limit, put back however the run ends.
    struct Lowered(Option<(u64, u64)>);
    impl Drop for Lowered {
        fn drop(&mut self) {
            if let Some((request, limit)) = self.0.take() {
                let _ = ACTIVE.try_with(|slot| {
                    if let Ok(mut active) = slot.try_borrow_mut()
                        && let Some(state) = active.as_mut()
                        && state.request == request
                    {
                        state.limit = limit;
                    }
                });
            }
        }
    }
    ask_pending_cap();
    let before = ACTIVE.with(|slot| {
        slot.borrow_mut().as_mut().map(|state| {
            let limit = state.limit;
            state.limit = limit.saturating_sub(reserve).max(state.used.min(limit));
            (state.request, state.exhausted, limit)
        })
    });
    let lowered = Lowered(before.map(|(request, _, limit)| (request, limit)));
    // A tape of one decision cannot describe an exhaustion that is cleared.
    crate::ahead::unrecordable();
    let result = run();
    drop(lowered);
    let ran_out = before.is_some_and(|(request, exhausted, _)| {
        ACTIVE.with(|slot| {
            slot.borrow_mut().as_mut().is_some_and(|state| {
                let ran_out = state.request == request
                    && state.exhausted
                    && !exhausted
                    && !state.aborted.load(AtomicOrdering::Acquire);
                if ran_out {
                    state.exhausted = false;
                }
                ran_out
            })
        })
    });
    (result, ran_out)
}

// One optional attempt. Returns its result and, when a cap of its own stopped
// it, that cap in units. A cap is taken only from a `capped` attempt.
fn attempt<T, E>(capped: bool, run: impl FnOnce() -> Result<T, E>) -> (Result<T, E>, Option<u64>) {
    // What the attempt found, to put back when it leaves by any way.
    struct Found {
        request: u64,
        used: u64,
        exhausted: bool,
        limit: u64,
        attempt: Option<u64>,
        soft: Option<u64>,
        pending: usize,
    }
    // What a capped attempt puts back of the caps: the limit it found, the
    // decision an outer attempt had put off, and none of its own left behind.
    // A plain attempt sets no cap. A limit that changes inside one is the cap
    // of the capped attempt around it, decided there, and it stays.
    #[derive(Clone, Copy)]
    struct Caps {
        limit: u64,
        soft: Option<u64>,
        pending: usize,
    }
    impl Caps {
        fn put_back(self, state: &mut State) {
            state.limit = self.limit;
            state.soft = self.soft;
            let _ = PENDING.try_with(|pending| {
                if let Ok(mut pending) = pending.try_borrow_mut() {
                    pending.truncate(self.pending);
                }
            });
        }
    }
    // An attempt that unwinds leaves the request its own limit.
    struct Unwound(Option<(u64, Option<Caps>, Option<u64>)>);
    impl Drop for Unwound {
        fn drop(&mut self) {
            if let Some((request, caps, attempt)) = self.0.take() {
                let _ = ACTIVE.try_with(|slot| {
                    if let Ok(mut active) = slot.try_borrow_mut()
                        && let Some(state) = active.as_mut()
                        && state.request == request
                    {
                        if let Some(caps) = caps {
                            caps.put_back(state);
                        }
                        state.attempt = attempt;
                    }
                });
            }
        }
    }
    // A capped attempt begun inside one whose cap is put off runs under that
    // cap, so it is asked for first.
    if capped {
        ask_pending_cap();
    }
    let before = ACTIVE.with(|slot| {
        slot.borrow_mut().as_mut().map(|state| {
            let found = Found {
                request: state.request,
                used: state.used,
                exhausted: state.exhausted,
                limit: state.limit,
                attempt: state.attempt,
                soft: state.soft,
                pending: PENDING.with(|pending| pending.borrow().len()),
            };
            state.attempt = capped.then_some(state.used);
            found
        })
    });
    let caps = |found: &Found| {
        capped.then_some(Caps {
            limit: found.limit,
            soft: found.soft,
            pending: found.pending,
        })
    };
    let mut unwound = Unwound(
        before
            .as_ref()
            .map(|found| (found.request, caps(found), found.attempt)),
    );
    let recorded = RESERVATIONS.with(|slot| slot.borrow().as_ref().map(Vec::len));
    // A tape of one decision cannot describe charges that are later returned.
    crate::ahead::unrecordable();
    let result = run();
    unwound.0 = None;
    let mut stopped = None;
    let mut returned = false;
    if let Some(found) = before {
        ACTIVE.with(|slot| {
            if let Some(state) = slot.borrow_mut().as_mut()
                && state.request == found.request
            {
                let lowered = state.limit;
                if let Some(caps) = caps(&found) {
                    caps.put_back(state);
                }
                state.attempt = found.attempt;
                if state.aborted.load(AtomicOrdering::Acquire) {
                    return;
                }
                // The attempt's own cap, and not the allowance it found,
                // refused a charge.
                let capped = lowered < found.limit && state.exhausted && !found.exhausted;
                if capped {
                    stopped = Some(lowered.saturating_sub(found.used));
                }
                if result.is_err() || capped {
                    state.refunded = state
                        .refunded
                        .saturating_add(state.used.saturating_sub(found.used));
                    state.used = found.used;
                    state.exhausted = found.exhausted;
                    returned = true;
                }
            }
        });
        if returned {
            RESERVATIONS.with(|slot| {
                if let (Some(reservations), Some(length)) = (slot.borrow_mut().as_mut(), recorded) {
                    reservations.truncate(length);
                }
            });
        }
    }
    (result, stopped)
}

// `worker` says whose scope this is: a thread running ahead of a writer stays
// one inside an allowance it runs, so it still leaves the shared caches alone.
fn budget_scope<T>(limit: u64, worker: bool, run: impl FnOnce() -> T) -> (T, OperationWork) {
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            ACTIVE.with(|slot| *slot.borrow_mut() = None);
            ROOT_PROOFS.with(|proofs| proofs.borrow_mut().clear());
            ROOT_LIST_PROOFS.with(|proofs| proofs.borrow_mut().clear());
            ENCLOSURE_PROOFS.with(|proofs| proofs.borrow_mut().clear());
            PI_PROOFS.with(|proofs| proofs.borrow_mut().clear());
        }
    }
    assert!(
        ACTIVE.with(|slot| slot.borrow().is_none()),
        "operation budgets cannot nest"
    );
    install(State {
        request: NEXT_REQUEST.fetch_add(1, AtomicOrdering::Relaxed),
        aborted: Arc::new(AtomicBool::new(false)),
        limit,
        used: 0,
        refunded: 0,
        uncharged: 0,
        exhausted: false,
        attempt: None,
        soft: None,
        reduced_angle_series: false,
        reuse_enclosures: false,
        worker,
        ticks: 0,
        steps: 0,
        most_steps: most_steps(limit),
        unheard: None,
    });
    ROOT_PROOFS.with(|proofs| proofs.borrow_mut().clear());
    ROOT_LIST_PROOFS.with(|proofs| proofs.borrow_mut().clear());
    ENCLOSURE_PROOFS.with(|proofs| proofs.borrow_mut().clear());
    PI_PROOFS.with(|proofs| proofs.borrow_mut().clear());
    let _reset = Reset;
    let result = run();
    (result, current_operation_work())
}

/// Single-use snapshot for numeric jobs with cold per-item proof caches.
/// Capture one wave, split it between inputs, then commit all computed work
/// before capturing another wave or retry. Workers never duplicate its cap.
pub struct OperationTask {
    state: Option<State>,
}

/// A speculative value whose reservations have not yet been admitted.
/// Admitted or discarded, it reports its refused attempts and its uncharged
/// arithmetic to its request.
pub struct RecordedWork<T> {
    value: T,
    reservations: Vec<u64>,
    request: Option<u64>,
    work: Option<OperationWork>,
    // Never read: it reports when the record is dropped.
    _unreserved: Unreserved,
}

// What one recorded item did outside the allowance: its refused attempts
// (`refund_on_refusal`) and its uncharged arithmetic (`count_uncharged`).
// Neither left a reservation to replay, and the arithmetic was done whether the
// item is then admitted, refused at admission or discarded. So both counts go
// to the request when the record leaves, by any of those ways, and so exactly
// once. A record that leaves outside its request has no counter to report to.
struct Unreserved {
    request: Option<u64>,
    refunded: u64,
    // The item's wrapping count (`uncharged`), not its floored report.
    uncharged: u64,
    steps: u64,
}

impl Drop for Unreserved {
    fn drop(&mut self) {
        if self.refunded == 0 && self.uncharged == 0 && self.steps == 0 {
            return;
        }
        // A record can be dropped while its thread unwinds or ends.
        let _ = ACTIVE.try_with(|slot| {
            if let Ok(mut active) = slot.try_borrow_mut()
                && let Some(state) = active.as_mut()
                && Some(state.request) == self.request
            {
                state.refunded = state.refunded.saturating_add(self.refunded);
                state.uncharged = state.uncharged.wrapping_add(self.uncharged);
                state.steps = state.steps.saturating_add(self.steps);
            }
        });
    }
}

impl OperationTask {
    /// Captures the remaining request cap and arithmetic preferences.
    /// The coordinator must finish and account for this wave before another
    /// capture. Input shares, not the number of workers, determine allocation.
    pub fn capture() -> Self {
        // A share is a part of what the cap leaves, so a cap that was put
        // off is decided before the allowance is divided.
        ask_pending_cap();
        Self {
            state: ACTIVE.with(|slot| {
                slot.borrow().as_ref().map(|state| {
                    let work = state.work();
                    State {
                        limit: state.limit.saturating_sub(work.used),
                        used: 0,
                        refunded: 0,
                        uncharged: 0,
                        exhausted: work.exhausted,
                        // An item's counter starts again, so it has no part
                        // in an attempt its request has open.
                        attempt: None,
                        soft: None,
                        steps: 0,
                        most_steps: state.most_steps.saturating_sub(state.steps),
                        ..state.clone()
                    }
                })
            }),
        }
    }

    /// Divides the captured cap between fixed input items. The first remainder
    /// items receive one extra unit. Shares sum to exactly the captured cap.
    pub fn split(self, count: std::num::NonZeroUsize) -> Vec<Self> {
        let count = count.get();
        (0..count)
            .map(|index| Self {
                state: self.state.as_ref().map(|state| State {
                    limit: state.limit / count as u64
                        + u64::from((index as u64) < state.limit % count as u64),
                    ..state.clone()
                }),
            })
            .collect()
    }

    /// Computes one independent item. Each item starts with empty proof caches,
    /// even when it executes on the caller or a reused pool thread.
    /// A panic exhausts the originating request, even if the caller catches it.
    pub fn run<T>(self, run: impl FnOnce() -> T) -> RecordedWork<T> {
        let Some(state) = self.state else {
            return RecordedWork {
                value: run(),
                reservations: Vec::new(),
                request: None,
                work: None,
                _unreserved: Unreserved {
                    request: None,
                    refunded: 0,
                    uncharged: 0,
                    steps: 0,
                },
            };
        };
        struct AbortOnPanic(Arc<AtomicBool>);
        impl Drop for AbortOnPanic {
            fn drop(&mut self) {
                if std::thread::panicking() {
                    self.0.store(true, AtomicOrdering::Release);
                }
            }
        }
        // No record can be committed after unwind. Spend the originating
        // request's remaining cap, including when this task runs on a worker.
        let _abort = AbortOnPanic(Arc::clone(&state.aborted));
        let request = state.request;
        let state = State {
            worker: state.worker || worker(),
            ticks: 0,
            ..state
        };
        struct Restore(Option<Vec<u64>>);
        impl Drop for Restore {
            fn drop(&mut self) {
                RESERVATIONS.with(|slot| *slot.borrow_mut() = self.0.take());
            }
        }
        let ((value, reservations, uncharged, steps), work) =
            OperationAllowance { limit: state.limit }.run(|| {
                install(state);
                let _restore = Restore(RESERVATIONS.with(|slot| slot.replace(Some(Vec::new()))));
                let value = run();
                let reservations = RESERVATIONS.with(|slot| slot.take().unwrap());
                (value, reservations, uncharged(), current_operation_steps())
            });
        RecordedWork {
            value,
            reservations,
            request: Some(request),
            work: Some(work),
            _unreserved: Unreserved {
                request: Some(request),
                refunded: work.refunded,
                uncharged,
                steps,
            },
        }
    }
}

impl<T> RecordedWork<T> {
    fn check_request(&self) -> Result<(), crate::Refusal> {
        if ACTIVE.with(|slot| slot.borrow().as_ref().map(|state| state.request)) != self.request {
            return Err(crate::Refusal::new(
                "numbers.operation-context",
                "numeric batch result belongs to a different request",
            ));
        }
        Ok(())
    }

    /// Charges the actual accepted reservations of one input share.
    /// `None` means the item exhausted its share and its value is discarded.
    /// Commit every share before retrying incomplete items in input order with
    /// the remaining request cap. Failed attempts are paid, never refunded.
    pub fn commit_share(self) -> Result<Option<T>, crate::Refusal> {
        self.check_request()?;
        let mut accepted = self.work.map_or(0, |work| work.used);
        for units in self.reservations {
            if units > accepted {
                break;
            }
            accepted -= units;
            if charge(units) {
                return Err(crate::Refusal::new(
                    "numbers.operation-budget",
                    "numeric batch item exceeds the request allowance",
                ));
            }
        }
        if exhausted() {
            return Err(crate::Refusal::new(
                "numbers.operation-budget",
                "numeric batch item exceeds the request allowance",
            ));
        }
        Ok(if self.work.is_some_and(|work| work.exhausted) {
            None
        } else {
            Some(self.value)
        })
    }

    /// Admits this item on the original request thread, in input order.
    /// Reservations replay individually, preserving the exact exhausted prefix.
    /// Later speculative items must be discarded after the first refusal.
    /// A discarded item's charges are not admitted; its refused attempts are
    /// still reported in [`OperationWork::refunded`] and its uncharged
    /// arithmetic in [`OperationWork::uncharged`].
    pub fn commit(self) -> Result<T, crate::Refusal> {
        self.check_request()?;
        for units in self.reservations {
            if charge(units) {
                return Err(crate::Refusal::new(
                    "numbers.operation-budget",
                    "numeric batch item exceeds the request allowance",
                ));
            }
        }
        if exhausted() {
            return Err(crate::Refusal::new(
                "numbers.operation-budget",
                "numeric batch item exceeds the request allowance",
            ));
        }
        Ok(self.value)
    }
}

/// A single-use allowance reserved for work that may run after its caller returns.
/// Not cloneable: splitting or repeating a request cannot duplicate its work.
#[derive(Debug)]
pub struct OperationAllowance {
    limit: u64,
}

impl OperationAllowance {
    /// Reserves all units from the active request, or owns `limit` units when
    /// there is no enclosing request. Reservations are charged immediately and
    /// never refunded, including when the job is cancelled.
    pub fn reserve(limit: u64) -> Result<Self, crate::Refusal> {
        if charge(limit) {
            return Err(crate::Refusal::new(
                "numbers.operation-budget",
                "deferred work allocation exceeds the caller allowance",
            ));
        }
        Ok(Self { limit })
    }

    /// An allowance that no request pays for, for what is worked out once for whoever asks
    /// first. Charging that one would make the same question cost more the first time. Fill
    /// the memo through [`uncharged_memo`], which also keeps the arithmetic off the books.
    pub fn aside(limit: u64) -> Self {
        Self { limit }
    }

    /// Moves units to a separate single-use job without creating work.
    pub fn split_off(&mut self, limit: u64) -> Option<Self> {
        self.limit = self.limit.checked_sub(limit)?;
        Some(Self { limit })
    }

    /// The reserved cap, not the eventual amount of arithmetic performed.
    pub fn limit(&self) -> u64 {
        self.limit
    }

    /// Consumes the reservation. An enclosing request has already paid for
    /// these units; the returned counters report actual work separately.
    /// Request-local proof caches are not carried across scheduling boundaries.
    pub fn run<T>(self, run: impl FnOnce() -> T) -> (T, OperationWork) {
        struct Restore {
            state: Option<State>,
            reservations: Option<Vec<u64>>,
            roots: RootProofs,
            lists: RootListProofs,
            enclosures: EnclosureProofs,
            pi: BTreeMap<u32, Ball>,
        }
        impl Drop for Restore {
            fn drop(&mut self) {
                ACTIVE.with(|slot| *slot.borrow_mut() = None);
                if let Some(state) = self.state.take() {
                    install(state);
                }
                RESERVATIONS.with(|slot| *slot.borrow_mut() = self.reservations.take());
                ROOT_PROOFS.with(|slot| *slot.borrow_mut() = std::mem::take(&mut self.roots));
                ROOT_LIST_PROOFS.with(|slot| *slot.borrow_mut() = std::mem::take(&mut self.lists));
                ENCLOSURE_PROOFS
                    .with(|slot| *slot.borrow_mut() = std::mem::take(&mut self.enclosures));
                PI_PROOFS.with(|slot| *slot.borrow_mut() = std::mem::take(&mut self.pi));
            }
        }
        // A record cannot describe a counter that starts again from zero or
        // proof caches set aside part-way, so a thread running ahead of a
        // writer records nothing across this scope. Declared first: it ends
        // after the outer counter is back.
        let worker = worker();
        let _unrecorded = crate::ahead::suspend(worker);
        let _restore = Restore {
            state: uninstall(),
            reservations: RESERVATIONS.with(|slot| slot.take()),
            roots: ROOT_PROOFS.with(|slot| std::mem::take(&mut *slot.borrow_mut())),
            lists: ROOT_LIST_PROOFS.with(|slot| std::mem::take(&mut *slot.borrow_mut())),
            enclosures: ENCLOSURE_PROOFS.with(|slot| std::mem::take(&mut *slot.borrow_mut())),
            pi: PI_PROOFS.with(|slot| std::mem::take(&mut *slot.borrow_mut())),
        };
        budget_scope(self.limit, worker, run)
    }
}

// A cached node retains its own cold arithmetic cost. Its children are visited
// separately so a decision still counts each node of its DAG exactly once.
pub(crate) fn enclosure_proof(
    value: &Real,
    precision: u32,
    policy: BudgetPolicy,
    known_defined: bool,
) -> Option<EnclosureProof> {
    if !enclosure_reuse_active() {
        return None;
    }
    crate::ahead::unrecordable();
    let found = ENCLOSURE_PROOFS.with(|proofs| {
        proofs
            .borrow()
            .get(&enclosure_key(value, precision, policy, known_defined))
            .map(|(_, proof)| proof.clone())
    });
    #[cfg(feature = "work-span")]
    if let Some(proof) = &found {
        crate::work_span::read("proof cache: enclosure", Rc::as_ptr(&proof.ball) as u64);
    }
    found
}

pub(crate) fn record_enclosure_proof(
    value: &Real,
    precision: u32,
    policy: BudgetPolicy,
    known_defined: bool,
    proof: EnclosureProof,
) {
    if !enclosure_reuse_active() {
        return;
    }
    crate::ahead::unrecordable();
    #[cfg(feature = "work-span")]
    crate::work_span::write("proof cache: enclosure", Rc::as_ptr(&proof.ball) as u64);
    ENCLOSURE_PROOFS.with(|proofs| {
        let mut proofs = proofs.borrow_mut();
        if proofs.len() >= 8192 {
            proofs.clear();
        }
        // Pin the node so its address cannot name another definition.
        proofs.insert(
            enclosure_key(value, precision, policy, known_defined),
            (value.node.clone(), proof),
        );
    });
}

fn enclosure_key(
    value: &Real,
    precision: u32,
    policy: BudgetPolicy,
    known_defined: bool,
) -> EnclosureKey {
    (
        Arc::as_ptr(&value.node),
        precision,
        policy.max_precision_bits,
        policy.max_work,
        known_defined,
    )
}

// Unlike expression enclosures, this constant has no definition or policy key:
// its completed ball depends only on precision. Reuse it in every request,
// with the same bounded cache and request/deferred-allowance lifetime as before.
pub(crate) fn pi_proof(precision: u32) -> Option<Ball> {
    if !operation_budget_active() {
        return None;
    }
    crate::ahead::unrecordable();
    let found = PI_PROOFS.with(|proofs| proofs.borrow().get(&precision).cloned());
    #[cfg(feature = "work-span")]
    if found.is_some() {
        crate::work_span::read("proof cache: pi", u64::from(precision));
    }
    found
}

pub(crate) fn record_pi_proof(precision: u32, ball: &Ball) {
    if operation_budget_active() {
        PI_PROOFS.with(|proofs| {
            let mut proofs = proofs.borrow_mut();
            if proofs.len() >= 32 {
                proofs.pop_first();
            }
            proofs.insert(precision, ball.clone());
        });
        #[cfg(feature = "work-span")]
        crate::work_span::write("proof cache: pi", u64::from(precision));
    }
}

fn resolve_pending_cap(units: u64) {
    // A charge that would pass the first cap of an attempt whose cap was put
    // off asks for the cap, once, and is then made under it.
    let asks = ACTIVE.with(|slot| {
        slot.borrow().as_ref().is_some_and(|state| {
            !state.exhausted
                && state
                    .soft
                    .is_some_and(|soft| units > soft.saturating_sub(state.used))
        })
    });
    if asks {
        ask_pending_cap();
    }
}

pub(crate) fn work_fits(units: u64) -> bool {
    resolve_pending_cap(units);
    ACTIVE.with(|slot| {
        slot.borrow().as_ref().is_none_or(|state| {
            !state.exhausted
                && !state.aborted.load(AtomicOrdering::Acquire)
                && units <= state.limit.saturating_sub(state.used)
        })
    })
}

pub(crate) fn charge(units: u64) -> bool {
    RESERVATIONS.with(|slot| {
        if let Some(reservations) = &mut *slot.borrow_mut() {
            reservations.push(units);
        }
    });
    resolve_pending_cap(units);
    let over = crate::stop::over();
    #[cfg(feature = "work-span")]
    let mut advanced = false;
    let exhausted = ACTIVE.with(|slot| {
        let mut active = slot.borrow_mut();
        let Some(state) = active.as_mut() else {
            return over;
        };
        if over {
            state.exhausted = true;
        } else if state.aborted.load(AtomicOrdering::Acquire) {
            state.used = state.limit;
            state.exhausted = true;
        } else if units > state.limit.saturating_sub(state.used) {
            state.exhausted = true;
        } else if !state.exhausted {
            state.used += units;
            #[cfg(feature = "work-span")]
            {
                advanced = true;
            }
        }
        if state.worker {
            // An item the writer no longer wants stops at its next charges.
            state.ticks = state.ticks.wrapping_add(1);
            if state.ticks % 64 == 0 && crate::ahead::worker_tick() {
                state.exhausted = true;
            }
        }
        state.exhausted
    });
    #[cfg(feature = "work-span")]
    if advanced {
        // The observer reads worker state from ACTIVE, so release its borrow first.
        crate::work_span::advance(units);
    }
    exhausted
}

/// Adds `units` to [`OperationWork::uncharged`]: a count taken on another
/// thread, or for another item, that this request now owns. Unlike a charge
/// it takes nothing from the allowance, latches nothing and cannot refuse;
/// outside a request it does nothing. `units` is a wrapping count, as
/// [`uncharged`] returns.
pub(crate) fn count_uncharged(units: u64) {
    ACTIVE.with(|slot| {
        if let Some(state) = slot.borrow_mut().as_mut() {
            state.uncharged = state.uncharged.wrapping_add(units);
        }
    });
}

/// Adds a caller's own tally to [`OperationWork::uncharged`]: work that reads
/// values and runs no arithmetic the number types count, such as the
/// predictor's quick look. One unit is one value read, the unit a deadline
/// check costs. Like every count there it is charged to nothing. Outside a
/// request it does nothing.
pub fn count_uncharged_work(units: u64) {
    count_uncharged(units);
}

/// This thread's count as it stands, wrapping: the difference of two readings
/// (`wrapping_sub`) is what was counted between them, also where a
/// reservation took its price off before its operation ran.
pub(crate) fn uncharged() -> u64 {
    ACTIVE.with(|slot| slot.borrow().as_ref().map_or(0, State::counted))
}

// ---------------------------------------------------------------------------
// The count the number types keep
// ---------------------------------------------------------------------------
//
// Checkpoint 2 decisions, section 4.5, predictor step 1, asks for a complete
// work meter, and its done-when line reads wall time against work. The
// owner's ruling of 21 November 2026 is to count every ball and rational
// operation and to charge none of it. So the number types count themselves:
//
// - `Ball`: a sum or a difference counts 4L and a product, a square, a
//   reciprocal or a square root 8L^2, with L = ceil(p / 64) of the working
//   precision. A quotient is its reciprocal and its product.
// - `Rational`: a sum or a difference counts the two operands' limbs added, a
//   product or a quotient their limbs multiplied, and a decimal conversion the
//   value's limbs squared.
//
// Those are the decider's own prices for the same operations (`Work::ball`
// and `Work::exact` in `decider.rs`, under "Logical arithmetic costs"). They
// are the limb operations of schoolbook addition and multiplication (Knuth,
// The Art of Computer Programming, volume 2, section 4.3.1, algorithms A and
// M); a decimal conversion converts and divides, each quadratic in the value's
// limbs (the same section, algorithm D, and section 4.4). Every operation
// counts one unit more, because every charge of the decider also pays one
// unit for its deadline check (`Work::charge`).
//
// What is not counted, and why:
//
// - Arithmetic inside a decision, which is while a `Work` is alive. The
//   decision charges its arithmetic to `used` as it goes, and that charge is
//   its price. A decision's charges do not depend on which proofs are cached
//   or on which thread proved them (`ahead.rs`); the arithmetic it runs does.
// - Arithmetic inside an operation that is counted whole: a ball operation
//   and a decimal conversion are priced as one operation each.
// - The fill of a memo that lives on a shared value and is not charged
//   (`uncounted_memo`). Whichever thread or request reads the value first
//   fills it, once for the process, so a count of it would differ with the
//   thread count and with what ran before. The decider prices a read of such
//   a memo at nothing ("Construction-time caches spend no decision budget").
// - Comparisons, negations, shifts by a power of two and conversions between
//   the types. The decider has no price for them.
// - `Integer` arithmetic done directly. The decider prices rationals and
//   balls only.
//
// `Decider::reserve_exact_arithmetic` charges `used` for a rational operation
// its caller runs next, outside the decision. That operation counts itself,
// so the reservation takes the same amount off (`reserved_arithmetic`), and
// what was charged is not counted a second time.
//
// A `Decider::charge_work` is a caller's own tally of its loop and pays for no
// operation of the number types here. Arithmetic its caller runs is counted.

/// Counts one operation of the number types that costs `price` at the
/// decider's rate, unless the count is closed on this thread.
#[inline]
pub(crate) fn count_arithmetic(price: u64) {
    crate::stop::worked(price);
    ARITHMETIC.with(|count| {
        let mut now = count.get();
        if now.closed == 0 {
            now.units = now.units.wrapping_add(price.saturating_add(1));
            count.set(now);
        }
    });
}

/// Counts `times` operations that cost `price` each, as that many calls of
/// [`count_arithmetic`] do.
pub(crate) fn count_arithmetic_times(price: u64, times: u64) {
    crate::stop::worked(price.saturating_mul(times));
    ARITHMETIC.with(|count| {
        let mut now = count.get();
        if now.closed == 0 {
            now.units = now
                .units
                .wrapping_add(price.saturating_add(1).wrapping_mul(times));
            count.set(now);
        }
    });
}

/// Takes `units` off the count: the price a reservation charged for an
/// operation that will count itself when it runs.
pub(crate) fn reserved_arithmetic(units: u64) {
    ARITHMETIC.with(|count| {
        let mut now = count.get();
        if now.closed == 0 {
            now.units = now.units.wrapping_sub(units);
            count.set(now);
        }
    });
}

/// Keeps the count closed on this thread while it lives.
pub(crate) struct Uncounted(());

impl Uncounted {
    #[inline]
    pub(crate) fn enter() -> Self {
        ARITHMETIC.with(|count| {
            let mut now = count.get();
            now.closed += 1;
            count.set(now);
        });
        Self(())
    }

    /// Counts one operation that costs `price` and closes the count for the
    /// arithmetic it is made of.
    #[inline]
    pub(crate) fn whole(price: u64) -> Self {
        count_arithmetic(price);
        Self::enter()
    }
}

impl Drop for Uncounted {
    #[inline]
    fn drop(&mut self) {
        ARITHMETIC.with(|count| {
            let mut now = count.get();
            now.closed -= 1;
            count.set(now);
        });
    }
}

/// Runs the fill of a memo that lives on a value shared between threads or
/// requests and whose fill is not charged. Its arithmetic is not counted in
/// [`OperationWork::uncharged`].
///
/// Such a memo is filled once, by whichever thread or request reads the value
/// first. A count of the fill would make a request's count depend on its
/// thread count and on what ran before it in the process, and the count is to
/// be the same at any thread count. Use it at every such memo whose fill runs
/// ball or rational arithmetic; a memo whose fill is charged is guarded with
/// [`crate::shared_caches`] instead, and its arithmetic is counted where it
/// is charged.
pub fn uncounted_memo<T>(fill: impl FnOnce() -> T) -> T {
    let _closed = Uncounted::enter();
    fill()
}

/// Runs the fill of a memo that lives on a value shared between threads or
/// requests, where the fill asks a [`crate::Decider`]. The request is charged
/// nothing for it, and its arithmetic is not counted in
/// [`OperationWork::uncharged`]. The request's work-span observer also skips
/// the fill, including its proof-cache events.
///
/// Whichever request reads the value first fills it, once for the process. A
/// charge for the fill would make that request's work differ from the next
/// one's for the same question. So the fill runs with the allowance out of
/// its way and from cold proof caches, and when it ends the request has what
/// it had: `used` and `exhausted` as the fill found them, nothing moved to
/// `refunded`, and its proof caches as they were, so a later decision is
/// charged as if the fill had not run. A deadline the fill's decider has
/// still stops the fill.
///
/// What a memo holds this way is paid for where it is read: a reader charges
/// its own tally for the arithmetic it does with the value. Do not fill one
/// while decisions are recorded ahead, where a record stands in for the
/// arithmetic ([`enclosure_price_is_fixed`] is then false).
///
/// A cancel does not stop the fill: the value is every reader's, and many of
/// them cannot take a refusal in its place. The cancelled request has the
/// cancel still, and refuses at its next charge. Inside a guard a loop of the
/// fill ends at its next tick, and the value is as if nobody had asked for it.
pub fn uncharged_memo<T>(fill: impl FnOnce() -> T) -> T {
    // The request's own flag, put back when the fill leaves by any way.
    struct Held(Option<(u64, Arc<AtomicBool>, Option<Arc<AtomicBool>>)>);
    impl Drop for Held {
        fn drop(&mut self) {
            if let Some((request, aborted, unheard)) = self.0.take() {
                let _ = ACTIVE.try_with(|slot| {
                    if let Ok(mut active) = slot.try_borrow_mut()
                        && let Some(state) = active.as_mut()
                        && state.request == request
                    {
                        state.aborted = aborted;
                        state.unheard = unheard;
                    }
                });
            }
        }
    }
    let _held = Held(ACTIVE.with(|slot| {
        slot.borrow_mut().as_mut().map(|state| {
            let unheard = Arc::new(AtomicBool::new(false));
            let aborted = std::mem::replace(&mut state.aborted, unheard);
            let outer = state.unheard.clone();
            state.unheard.get_or_insert_with(|| aborted.clone());
            (state.request, aborted, outer)
        })
    }));
    beside_the_allowance(fill)
}

/// Runs work the request is charged nothing for, as [`uncharged_memo`] does,
/// where the work is the request's own: a cancel and a deadline stop it. For
/// work that costs more than a request may spend and is bounded by what it was
/// given, such as opening a very large file.
pub fn beside_the_allowance<T>(fill: impl FnOnce() -> T) -> T {
    // What the fill found of the request's counter.
    struct Counter {
        request: u64,
        used: u64,
        exhausted: bool,
        limit: u64,
        attempt: Option<u64>,
        soft: Option<u64>,
        steps: u64,
        most_steps: u64,
    }
    // What the fill found, put back when it leaves by any way.
    struct Found {
        state: Option<Counter>,
        reservations: Option<usize>,
        roots: RootProofs,
        lists: RootListProofs,
        enclosures: EnclosureProofs,
        pi: BTreeMap<u32, Ball>,
    }
    impl Drop for Found {
        fn drop(&mut self) {
            if let Some(found) = self.state.take() {
                let _ = ACTIVE.try_with(|slot| {
                    if let Ok(mut active) = slot.try_borrow_mut()
                        && let Some(state) = active.as_mut()
                        && state.request == found.request
                    {
                        state.used = found.used;
                        state.exhausted = found.exhausted;
                        state.limit = found.limit;
                        state.attempt = found.attempt;
                        state.soft = found.soft;
                        state.steps = found.steps;
                        state.most_steps = found.most_steps;
                    }
                });
            }
            if let Some(length) = self.reservations {
                let _ = RESERVATIONS.try_with(|slot| {
                    if let Ok(mut slot) = slot.try_borrow_mut()
                        && let Some(reservations) = slot.as_mut()
                    {
                        reservations.truncate(length);
                    }
                });
            }
            let _ = ROOT_PROOFS.try_with(|proofs| {
                if let Ok(mut proofs) = proofs.try_borrow_mut() {
                    *proofs = std::mem::take(&mut self.roots);
                }
            });
            let _ = ROOT_LIST_PROOFS.try_with(|proofs| {
                if let Ok(mut proofs) = proofs.try_borrow_mut() {
                    *proofs = std::mem::take(&mut self.lists);
                }
            });
            let _ = ENCLOSURE_PROOFS.try_with(|proofs| {
                if let Ok(mut proofs) = proofs.try_borrow_mut() {
                    *proofs = std::mem::take(&mut self.enclosures);
                }
            });
            let _ = PI_PROOFS.try_with(|proofs| {
                if let Ok(mut proofs) = proofs.try_borrow_mut() {
                    *proofs = std::mem::take(&mut self.pi);
                }
            });
        }
    }
    #[cfg(feature = "work-span")]
    let _unobserved = crate::work_span::MemoFill::enter();
    let _closed = Uncounted::enter();
    // A tape of one decision cannot describe charges that are taken back.
    crate::ahead::unrecordable();
    let _found = Found {
        state: ACTIVE.with(|slot| {
            slot.borrow_mut().as_mut().map(|state| {
                let found = Counter {
                    request: state.request,
                    used: state.used,
                    exhausted: state.exhausted,
                    limit: state.limit,
                    attempt: state.attempt,
                    soft: state.soft,
                    steps: state.steps,
                    most_steps: state.most_steps,
                };
                state.exhausted = false;
                state.most_steps = u64::MAX;
                state.limit = u64::MAX;
                state.attempt = None;
                state.soft = None;
                found
            })
        }),
        reservations: RESERVATIONS.with(|slot| slot.borrow().as_ref().map(Vec::len)),
        roots: ROOT_PROOFS.with(|proofs| std::mem::take(&mut *proofs.borrow_mut())),
        lists: ROOT_LIST_PROOFS.with(|proofs| std::mem::take(&mut *proofs.borrow_mut())),
        enclosures: ENCLOSURE_PROOFS.with(|proofs| std::mem::take(&mut *proofs.borrow_mut())),
        pi: PI_PROOFS.with(|proofs| std::mem::take(&mut *proofs.borrow_mut())),
    };
    fill()
}

/// Whether `units` more fit the allowance. Unlike a charge, asking latches
/// nothing. Where an attempt's cap was put off (`cap_attempt_when_reached`)
/// only what fits under its first cap is affordable: the one caller adopts a
/// recorded computation or runs it charge by charge, and the cap is asked
/// for by a charge, at the same one whether a record exists or not.
pub(crate) fn affordable(units: u64) -> bool {
    ACTIVE.with(|slot| {
        slot.borrow().as_ref().is_none_or(|state| {
            let work = state.work();
            let limit = state.soft.map_or(state.limit, |soft| soft.min(state.limit));
            !work.exhausted && units <= limit.saturating_sub(work.used)
        })
    })
}

/// Whether this thread is a worker running a loop item ahead of the writer.
pub(crate) fn worker() -> bool {
    ACTIVE.with(|slot| slot.borrow().as_ref().is_some_and(|state| state.worker))
}

/// What ends the ticks of a request, for its workers.
#[derive(Clone)]
pub(crate) struct Ends {
    most_steps: u64,
    aborted: Option<Arc<AtomicBool>>,
}

pub(crate) fn ends() -> Ends {
    ACTIVE.with(|slot| {
        let slot = slot.borrow();
        let state = slot.as_ref();
        Ends {
            most_steps: state.map_or(u64::MAX, |own| own.most_steps.saturating_sub(own.steps)),
            aborted: state.map(|own| own.unheard.as_ref().unwrap_or(&own.aborted).clone()),
        }
    })
}

/// The steps that the request may still go.
#[cfg(test)]
pub(crate) fn steps_left() -> u64 {
    ends().most_steps
}

/// The request's standing preferences, for its workers to copy.
pub(crate) fn preferences() -> (bool, bool) {
    ACTIVE.with(|slot| {
        slot.borrow().as_ref().map_or((false, false), |state| {
            (state.reduced_angle_series, state.reuse_enclosures)
        })
    })
}

fn clear_proofs() {
    ROOT_PROOFS.with(|proofs| proofs.borrow_mut().clear());
    ROOT_LIST_PROOFS.with(|proofs| proofs.borrow_mut().clear());
    ENCLOSURE_PROOFS.with(|proofs| proofs.borrow_mut().clear());
    PI_PROOFS.with(|proofs| proofs.borrow_mut().clear());
}

/// The writer's root proofs when it hands work to other threads. A worker
/// starts from them, so it does not prove again what the writer already holds.
#[derive(Clone, Default)]
pub(crate) struct Proofs {
    pub roots: RootProofs,
    lists: RootListProofs,
}

/// This thread's root proofs, for its workers to start from.
pub(crate) fn proofs() -> Proofs {
    Proofs {
        roots: ROOT_PROOFS.with(|proofs| proofs.borrow().clone()),
        lists: ROOT_LIST_PROOFS.with(|proofs| proofs.borrow().clone()),
    }
}

impl Proofs {
    /// The writer's certificate for this root at this precision, if it had one.
    pub(crate) fn root(
        &self,
        root: &Arc<AlgebraicRoot>,
        precision: u32,
    ) -> Option<Arc<RootEnclosure>> {
        self.roots.get(&RootProofKey::new(root, precision)).cloned()
    }
}

/// Gives a worker thread its own counter for one item, and proof caches of
/// its own that start as the writer's root proofs.
pub(crate) fn enter_worker(
    reduced_angle_series: bool,
    reuse_enclosures: bool,
    ends: Ends,
    proofs: &Proofs,
) {
    install(State {
        request: NEXT_REQUEST.fetch_add(1, AtomicOrdering::Relaxed),
        aborted: Arc::new(AtomicBool::new(false)),
        limit: u64::MAX,
        used: 0,
        refunded: 0,
        uncharged: 0,
        exhausted: false,
        attempt: None,
        soft: None,
        reduced_angle_series,
        reuse_enclosures,
        worker: true,
        ticks: 0,
        steps: 0,
        most_steps: ends.most_steps,
        unheard: ends.aborted,
    });
    clear_proofs();
    ROOT_PROOFS.with(|slot| *slot.borrow_mut() = proofs.roots.clone());
    ROOT_LIST_PROOFS.with(|slot| *slot.borrow_mut() = proofs.lists.clone());
}

pub(crate) fn leave_worker() {
    ACTIVE.with(|slot| *slot.borrow_mut() = None);
    clear_proofs();
}

pub(crate) fn exhausted() -> bool {
    current_operation_work().exhausted
}

pub(crate) fn used() -> u64 {
    current_operation_work().used
}

/// Only a certificate already charged in this request may bypass another
/// operation-wide reservation. Definition keys, not addresses or cache warmth,
/// identify the same certified root and the same published precision.
pub(crate) fn root_proof(root: &Arc<AlgebraicRoot>, precision: u32) -> Option<Arc<RootEnclosure>> {
    if ACTIVE.with(|slot| slot.borrow().is_none()) {
        return None;
    }
    let found = ROOT_PROOFS.with(|proofs| {
        proofs
            .borrow()
            .get(&RootProofKey {
                root: root.clone(),
                precision,
            })
            .cloned()
    });
    #[cfg(feature = "work-span")]
    if let Some(certificate) = &found {
        crate::work_span::read("proof cache: root", Arc::as_ptr(certificate) as u64);
    }
    found
}

pub(crate) fn record_root_proof(
    root: &Arc<AlgebraicRoot>,
    precision: u32,
    certificate: &Arc<RootEnclosure>,
) {
    if certificate.cost != 0 && ACTIVE.with(|slot| slot.borrow().is_some()) {
        ROOT_PROOFS.with(|proofs| {
            proofs.borrow_mut().insert(
                RootProofKey {
                    root: root.clone(),
                    precision,
                },
                certificate.clone(),
            );
        });
        #[cfg(feature = "work-span")]
        crate::work_span::write("proof cache: root", Arc::as_ptr(certificate) as u64);
    }
}

// Policy-bounded exact shortcuts can change isolation certificates and cold
// fees. Reuse only the same polynomial, policy and bracket-publication strategy.
pub(crate) fn root_list_proof(
    polynomial: &UPoly,
    policy: BudgetPolicy,
    coarse_brackets: bool,
) -> Option<Arc<CachedRoots>> {
    if ACTIVE.with(|slot| slot.borrow().is_none()) {
        return None;
    }
    crate::ahead::unrecordable();
    let found = ROOT_LIST_PROOFS.with(|proofs| {
        proofs
            .borrow()
            .get(&(policy.max_precision_bits, policy.max_work, coarse_brackets))
            .and_then(|polynomials| polynomials.get(polynomial))
            .cloned()
    });
    #[cfg(feature = "work-span")]
    if let Some(certificate) = &found {
        crate::work_span::read("proof cache: root list", Arc::as_ptr(certificate) as u64);
    }
    found
}

pub(crate) fn record_root_list_proof(
    polynomial: &Arc<UPoly>,
    policy: BudgetPolicy,
    coarse_brackets: bool,
    certificate: &Arc<CachedRoots>,
) {
    if ACTIVE.with(|slot| slot.borrow().is_some()) {
        ROOT_LIST_PROOFS.with(|proofs| {
            proofs
                .borrow_mut()
                .entry((policy.max_precision_bits, policy.max_work, coarse_brackets))
                .or_default()
                .insert(polynomial.clone(), certificate.clone());
        });
        #[cfg(feature = "work-span")]
        crate::work_span::write("proof cache: root list", Arc::as_ptr(certificate) as u64);
    }
}

#[cfg(test)]
mod allowance_tests {
    use super::*;

    fn record_nested_allowance() -> RecordedWork<()> {
        OperationTask::capture().run(|| {
            let allowance = OperationAllowance::reserve(5).unwrap();
            let (_, child) = allowance.run(|| crate::Decider::default().charge_work(3).unwrap());
            assert_eq!(child.used, 4);
            crate::Decider::default().charge_work(1).unwrap();
        })
    }

    #[test]
    fn prepaid_child_is_charged_once_when_committing_a_share() {
        let (_, work) = with_operation_budget(10, || {
            assert_eq!(record_nested_allowance().commit_share().unwrap(), Some(()));
            assert_eq!(current_operation_work().used, 7);
        });
        assert_eq!(work.used, 7);
        assert!(!work.exhausted);
    }

    #[test]
    fn prepaid_child_is_charged_once_when_committing_a_task() {
        let (_, work) = with_operation_budget(10, || {
            record_nested_allowance().commit().unwrap();
            assert_eq!(current_operation_work().used, 7);
        });
        assert_eq!(work.used, 7);
        assert!(!work.exhausted);
    }

    #[test]
    fn run_ahead_task_abort_stays_in_the_worker_budget() {
        let (_, writer) = with_operation_budget(10, || {
            let snapshot = proofs();
            std::thread::spawn(move || {
                enter_worker(false, false, ends(), &snapshot);
                assert!(
                    std::panic::catch_unwind(|| {
                        OperationTask::capture().run(|| {
                            crate::Decider::default().charge_work(3).unwrap();
                            panic!("abort a speculative worker task");
                        })
                    })
                    .is_err()
                );
                assert!(current_operation_work().exhausted);
                leave_worker();
            })
            .join()
            .unwrap();
            assert_eq!(current_operation_work().used, 0);
            assert!(!current_operation_work().exhausted);
            crate::Decider::default().charge_work(1).unwrap();
        });
        assert_eq!(writer.used, 2);
        assert!(!writer.exhausted);
    }

    #[test]
    fn a_recorded_result_cannot_escape_its_request() {
        let (recorded, _) = with_operation_budget(10, || OperationTask::capture().run(|| 7));
        assert_eq!(
            recorded.commit().unwrap_err().code,
            "numbers.operation-context"
        );
        let unbudgeted = OperationTask::capture().run(|| 8);
        let (_, work) = with_operation_budget(10, || {
            assert_eq!(
                unbudgeted.commit().unwrap_err().code,
                "numbers.operation-context"
            );
        });
        assert_eq!(work.used, 0);
    }

    #[test]
    fn shares_charge_actual_work_and_keep_the_total_cap() {
        let (_, work) = with_operation_budget(10, || {
            let tasks = OperationTask::capture().split(std::num::NonZeroUsize::new(4).unwrap());
            assert_eq!(
                tasks
                    .iter()
                    .map(|task| task.state.as_ref().unwrap().limit)
                    .sum::<u64>(),
                10
            );
            let results = std::thread::scope(|scope| {
                let handles = tasks
                    .into_iter()
                    .map(|task| {
                        scope.spawn(move || {
                            task.run(|| {
                                assert!(!charge(2));
                                42
                            })
                        })
                    })
                    .collect::<Vec<_>>();
                handles
                    .into_iter()
                    .map(|h| h.join().unwrap())
                    .collect::<Vec<_>>()
            });
            assert_eq!(current_operation_work().used, 0);
            for result in results {
                assert_eq!(result.commit_share().unwrap(), Some(42));
            }
        });
        assert_eq!(work.used, 8);
        assert!(!work.exhausted);
    }

    #[test]
    fn an_exhausted_share_is_paid_before_an_ordered_retry() {
        let (_, work) = with_operation_budget(10, || {
            let tasks = OperationTask::capture().split(std::num::NonZeroUsize::new(2).unwrap());
            for task in tasks {
                let recorded = task.run(|| {
                    assert!(!charge(3));
                    assert!(charge(3));
                    42
                });
                assert_eq!(recorded.commit_share().unwrap(), None);
            }
            assert_eq!(current_operation_work().used, 6);
            assert!(!current_operation_work().exhausted);
            assert_eq!(
                OperationTask::capture()
                    .run(|| {
                        assert!(!charge(3));
                        7
                    })
                    .commit()
                    .unwrap(),
                7
            );
            assert_eq!(current_operation_work().used, 9);
            let recorded = OperationTask::capture().run(|| {
                assert!(charge(3));
                8
            });
            assert_eq!(
                recorded.commit().unwrap_err().code,
                "numbers.operation-budget"
            );
        });
        assert_eq!(work.used, 9);
        assert!(work.exhausted);
    }

    fn caught_task_panics_exhaust_the_request(on_worker: bool) {
        let physical = Arc::new(AtomicU64::new(0));
        let (_, work) = with_operation_budget(10, || {
            for _ in 0..3 {
                let task = OperationTask::capture();
                let physical = Arc::clone(&physical);
                let run = move || {
                    task.run(|| {
                        if crate::Decider::default().charge_work(3).is_ok() {
                            physical.fetch_add(4, AtomicOrdering::Relaxed);
                        }
                        panic!("abort a numeric task");
                    })
                };
                let caught = if on_worker {
                    std::thread::spawn(run).join().is_err()
                } else {
                    std::panic::catch_unwind(run).is_err()
                };
                assert!(caught);
            }
            assert_eq!(physical.load(AtomicOrdering::Relaxed), 4);
            assert_eq!(current_operation_work().used, 10);
            assert!(current_operation_work().exhausted);
            assert!(crate::Decider::default().charge_work(1).is_err());
        });
        assert_eq!(work.used, 10);
        assert!(work.exhausted);
        let (_, fresh) = with_operation_budget(10, || {
            crate::Decider::default().charge_work(3).unwrap();
        });
        assert_eq!(fresh.used, 4);
        assert!(!fresh.exhausted);
    }

    #[test]
    fn caught_task_panic_on_the_caller_exhausts_the_request() {
        caught_task_panics_exhaust_the_request(false);
    }

    #[test]
    fn caught_task_panic_on_a_worker_exhausts_the_request() {
        caught_task_panics_exhaust_the_request(true);
    }

    #[test]
    fn split_reservations_conserve_work_and_restore_the_parent() {
        let (_, parent) = with_operation_budget(10, || {
            let mut allowance = OperationAllowance::reserve(7).unwrap();
            assert!(allowance.split_off(8).is_none());
            let second = allowance.split_off(4).unwrap();
            assert_eq!(allowance.limit(), 3);
            let (refused, first) = allowance.run(|| charge(4));
            assert!(refused);
            assert!(first.exhausted);
            assert_eq!(first.used, 0);
            assert_eq!(current_operation_work().used, 7);
            assert!(!current_operation_work().exhausted);
            let (_, actual) = second.run(|| assert!(!charge(4)));
            assert_eq!(actual.used, 4);
            assert!(!charge(3));
            assert!(OperationAllowance::reserve(1).is_err());
        });
        assert_eq!(parent.used, 10);
        assert!(parent.exhausted);
    }

    #[test]
    fn panic_in_reserved_work_restores_the_paid_parent() {
        let (_, parent) = with_operation_budget(10, || {
            let allowance = OperationAllowance::reserve(7).unwrap();
            let panic = std::panic::catch_unwind(|| {
                allowance.run(|| {
                    assert!(!charge(2));
                    panic!("unwind deferred work");
                })
            });
            assert!(panic.is_err());
            assert_eq!(current_operation_work().used, 7);
            assert!(!charge(3));
        });
        assert_eq!(parent.used, 10);
        assert!(!parent.exhausted);
        assert!(!operation_budget_active());
    }

    #[test]
    fn a_refused_attempt_returns_its_charges_and_a_success_keeps_them() {
        let (_, work) = with_operation_budget(10, || {
            assert!(!charge(2));
            // Exhausting the allowance inside a refused attempt leaves it whole.
            let refused: Result<(), ()> = refund_on_refusal(|| {
                assert!(!charge(5));
                assert!(charge(9));
                Err(())
            });
            assert!(refused.is_err());
            assert_eq!(current_operation_work().used, 2);
            assert!(!current_operation_work().exhausted);
            // The refused charge of 9 never fitted, so only the 5 was work.
            assert_eq!(current_operation_work().refunded, 5);
            let kept: Result<(), ()> = refund_on_refusal(|| {
                assert!(!charge(3));
                Ok(())
            });
            assert!(kept.is_ok());
            assert_eq!(current_operation_work().used, 5);
            assert_eq!(current_operation_work().refunded, 5);
            assert!(!charge(5));
        });
        assert_eq!(work.used, 10);
        assert_eq!(work.refunded, 5);
        assert!(!work.exhausted);
        assert_eq!(current_operation_work().refunded, 0);
    }

    #[test]
    fn nested_refused_attempts_are_each_counted_once() {
        let (_, work) = with_operation_budget(20, || {
            let outer: Result<(), ()> = refund_on_refusal(|| {
                assert!(!charge(2));
                let inner: Result<(), ()> = refund_on_refusal(|| {
                    assert!(!charge(3));
                    Err(())
                });
                assert!(inner.is_err());
                assert_eq!(current_operation_work().used, 2);
                assert_eq!(current_operation_work().refunded, 3);
                assert!(!charge(4));
                Err(())
            });
            assert!(outer.is_err());
        });
        assert_eq!(work.used, 0);
        assert_eq!(work.refunded, 9);
    }

    #[test]
    fn a_cap_stops_the_attempt_and_not_the_request() {
        let (_, work) = with_operation_budget(100, || {
            assert!(!charge(10));
            let stopped = capped_attempt(|| {
                // Charged before the cap is known: it counts towards the cap.
                assert!(!charge(4));
                cap_attempt(20);
                assert!(!charge(16));
                assert_eq!(current_operation_work().used, 30);
                // One unit past the cap. A layer that handles the refusal and
                // returns a value does not turn the attempt into a success.
                assert!(charge(1));
                assert!(current_operation_work().exhausted);
                Ok(7)
            });
            assert_eq!(stopped.unwrap_err().code, ATTEMPT_CAP);
            let now = current_operation_work();
            assert_eq!((now.used, now.refunded, now.exhausted), (10, 20, false));
            // The request has its own allowance again.
            assert!(!charge(90));
            assert!(charge(1));
        });
        assert_eq!((work.used, work.refunded), (100, 20));
        assert!(work.exhausted);
    }

    #[test]
    fn an_attempt_under_its_cap_keeps_its_charges_and_its_value() {
        let (_, work) = with_operation_budget(100, || {
            let kept = capped_attempt(|| {
                cap_attempt(20);
                assert!(!charge(20));
                Ok(7)
            });
            assert_eq!(kept.unwrap(), 7);
            // A refusal of the attempt's own is refunded and keeps its name.
            let refused: Result<(), _> = capped_attempt(|| {
                cap_attempt(20);
                assert!(!charge(5));
                Err(crate::Refusal::new("test.refused", "no construction"))
            });
            assert_eq!(refused.unwrap_err().code, "test.refused");
        });
        assert_eq!((work.used, work.refunded, work.exhausted), (20, 5, false));
    }

    #[test]
    fn a_cap_above_what_is_left_leaves_the_allowance_as_the_limit() {
        let (_, work) = with_operation_budget(10, || {
            assert!(!charge(4));
            let spent: Result<(), _> = capped_attempt(|| {
                cap_attempt(50);
                assert!(!charge(6));
                assert!(charge(1));
                Err(crate::Refusal::new("numbers.operation-budget", "spent"))
            });
            // The allowance refused the charge, as in a plain attempt.
            assert_eq!(spent.unwrap_err().code, "numbers.operation-budget");
            let now = current_operation_work();
            assert_eq!((now.used, now.refunded, now.exhausted), (4, 6, false));
        });
        assert!(!work.exhausted);
    }

    #[test]
    fn a_cap_put_off_is_asked_at_the_first_charge_past_the_first_cap() {
        use std::{cell::Cell, rc::Rc};
        let asked = Rc::new(Cell::new(0u32));
        let decision = |cap: u64| {
            let asked = asked.clone();
            move || {
                asked.set(asked.get() + 1);
                cap
            }
        };
        let (_, work) = with_operation_budget(1_000, || {
            // Up to the first cap: never asked, and every charge is kept.
            let kept = capped_attempt(|| {
                cap_attempt_when_reached(20, decision(50));
                assert!(!charge(20));
                Ok(1)
            });
            assert_eq!((kept.unwrap(), asked.get()), (1, 0));
            // Past it with a larger cap: asked once, and on to that cap.
            let stopped = capped_attempt(|| {
                // Charged before the cap is known: it counts towards it.
                assert!(!charge(5));
                cap_attempt_when_reached(20, decision(50));
                assert!(!charge(15));
                assert_eq!(asked.get(), 0);
                assert!(!charge(1));
                assert_eq!(asked.get(), 1);
                assert!(!charge(29));
                assert!(charge(1));
                Ok(2)
            });
            assert_eq!(stopped.unwrap_err().code, ATTEMPT_CAP);
            assert_eq!(asked.get(), 1);
            // The first cap is the cap: the charge that asked is refused.
            let stopped = capped_attempt(|| {
                cap_attempt_when_reached(20, decision(20));
                assert!(!charge(20));
                assert!(charge(1));
                Ok(3)
            });
            assert_eq!(stopped.unwrap_err().code, ATTEMPT_CAP);
            assert_eq!(asked.get(), 2);
            let now = current_operation_work();
            assert_eq!((now.used, now.refunded, now.exhausted), (20, 70, false));
        });
        assert_eq!((work.used, work.refunded), (20, 70));
    }

    #[test]
    fn a_cap_asked_inside_a_plain_attempt_stays_with_the_capped_one() {
        with_operation_budget(1_000, || {
            let stopped = capped_attempt(|| {
                cap_attempt_when_reached(20, || 30);
                assert!(!charge(15));
                // The charge that asks falls inside a plain attempt, which is
                // then refused and returns its charges. The cap is not its.
                let inner: Result<(), crate::Refusal> = refund_on_refusal(|| {
                    assert!(!charge(10));
                    Err(crate::Refusal::new("test.refused", "a test refusal"))
                });
                assert_eq!(inner.unwrap_err().code, "test.refused");
                assert_eq!(current_operation_work().used, 15);
                assert!(!charge(15));
                assert!(charge(1));
                Ok(())
            });
            assert_eq!(stopped.unwrap_err().code, ATTEMPT_CAP);
            assert_eq!(current_operation_work().refunded, 40);
        });
    }

    #[test]
    fn a_cap_that_was_never_asked_ends_with_its_attempt() {
        with_operation_budget(1_000, || {
            let kept = capped_attempt(|| {
                cap_attempt_when_reached(20, || panic!("the attempt never got there"));
                assert!(!charge(5));
                // Only what fits under the first cap is affordable, and
                // asking that asks for no cap.
                assert!(affordable(15));
                assert!(!affordable(16));
                Ok(())
            });
            assert!(kept.is_ok());
            // Nothing of it is left for the request or a later attempt.
            assert!(affordable(995));
            let later = capped_attempt(|| {
                assert!(!charge(100));
                Ok(())
            });
            assert!(later.is_ok());
            assert_eq!(current_operation_work().used, 105);
        });
    }

    #[test]
    fn a_cap_put_off_is_asked_before_an_allowance_is_divided_or_another_cap_is_set() {
        use std::{cell::Cell, rc::Rc};
        with_operation_budget(1_000, || {
            let asked = Rc::new(Cell::new(false));
            let seen = asked.clone();
            let stopped = capped_attempt(|| {
                cap_attempt_when_reached(20, move || {
                    seen.set(true);
                    30
                });
                assert!(!charge(5));
                // An item is given what the cap leaves, so the cap is asked.
                let task = OperationTask::capture();
                assert!(asked.get());
                assert_eq!(task.state.as_ref().unwrap().limit, 25);
                assert!(!charge(25));
                assert!(charge(1));
                Ok(())
            });
            assert_eq!(stopped.unwrap_err().code, ATTEMPT_CAP);

            let asked = Rc::new(Cell::new(false));
            let seen = asked.clone();
            let outer = capped_attempt(|| {
                cap_attempt_when_reached(20, move || {
                    seen.set(true);
                    30
                });
                // A capped attempt inside runs under the outer cap. It set
                // no cap of its own, so the refused charge is the outer's.
                let inner = capped_attempt(|| {
                    assert!(asked.get());
                    assert!(!charge(30));
                    assert!(charge(1));
                    Ok(())
                });
                assert!(inner.is_ok());
                Ok(())
            });
            assert_eq!(outer.unwrap_err().code, ATTEMPT_CAP);
        });
    }

    #[test]
    fn an_attempt_that_unwinds_takes_the_cap_it_put_off_with_it() {
        with_operation_budget(1_000, || {
            let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let _ = capped_attempt(|| -> Result<(), crate::Refusal> {
                    cap_attempt_when_reached(5, || 5);
                    panic!("unwind the attempt");
                });
            }));
            assert!(unwound.is_err());
            // The request charges past that cap, and nothing is asked.
            assert!(!charge(100));
            assert!(affordable(900));
        });
    }

    #[test]
    fn a_cap_binds_only_the_capped_attempt_it_is_set_in() {
        let (_, work) = with_operation_budget(100, || {
            // Outside an attempt a cap does nothing.
            cap_attempt(1);
            assert!(!charge(5));
            let outer = capped_attempt(|| {
                cap_attempt(30);
                assert!(!charge(10));
                // A plain attempt inside takes no cap of its own.
                let plain: Result<(), ()> = refund_on_refusal(|| {
                    cap_attempt(1);
                    assert!(!charge(5));
                    Err(())
                });
                assert!(plain.is_err());
                // An inner capped attempt cannot raise the outer cap.
                let inner = capped_attempt(|| {
                    cap_attempt(1_000);
                    assert!(!charge(20));
                    assert!(charge(1));
                    Ok(())
                });
                // The outer cap stopped it, so the inner one reports nothing
                // of its own and the exhaustion stays for the outer attempt.
                assert!(inner.is_ok());
                Ok(())
            });
            assert_eq!(outer.unwrap_err().code, ATTEMPT_CAP);
        });
        assert_eq!((work.used, work.refunded, work.exhausted), (5, 35, false));
    }

    #[test]
    fn an_item_inside_a_capped_attempt_shares_what_the_cap_leaves() {
        let (_, work) = with_operation_budget(100, || {
            let stopped = capped_attempt(|| {
                cap_attempt(10);
                assert!(!charge(4));
                // The item is given what the cap leaves, not what the request has.
                let recorded = OperationTask::capture().run(|| {
                    assert!(!charge(6));
                    charge(1)
                });
                assert!(recorded.commit_share().unwrap().is_none());
                Ok(())
            });
            assert!(
                stopped.is_ok(),
                "an exhausted share is the item's, not the attempt's"
            );
            assert_eq!(current_operation_work().used, 10);
        });
        assert!(!work.exhausted);
    }

    #[test]
    fn an_attempt_that_unwinds_leaves_the_request_its_limit() {
        let (_, work) = with_operation_budget(100, || {
            let unwound = std::panic::catch_unwind(|| {
                let _ = capped_attempt(|| -> Result<(), crate::Refusal> {
                    cap_attempt(5);
                    panic!("unwind the attempt");
                });
            });
            assert!(unwound.is_err());
            assert!(!charge(100));
        });
        assert!(!work.exhausted);
    }

    #[test]
    fn a_refused_attempt_cannot_revive_an_exhausted_request() {
        let (_, work) = with_operation_budget(3, || {
            assert!(charge(4));
            let refused: Result<(), ()> = refund_on_refusal(|| Err(()));
            assert!(refused.is_err());
        });
        assert!(work.exhausted);
        assert_eq!(work.refunded, 0);
    }

    #[test]
    fn an_item_keeps_what_it_charged_within_its_share_and_gives_back_when_it_runs_out() {
        assert_eq!(operation_work_left(), None);
        let (_, work) = with_operation_budget(10, || {
            // Within its share an item keeps its charges, also when it refuses.
            let kept: (Result<(), ()>, _) = shared_attempt(3, || {
                assert!(!charge(3));
                Err(())
            });
            assert_eq!(kept, (Err(()), None));
            assert_eq!(operation_work_left(), Some(7));
            // A charge past the share stops the item, and only the item.
            let stopped: (Result<(), ()>, _) = shared_attempt(3, || {
                assert!(!charge(2));
                assert!(charge(2));
                Ok(())
            });
            assert_eq!(stopped.1, Some(2));
            assert_eq!(operation_work_left(), Some(7));
            // A share above what is left is the whole allowance, and an item
            // that runs out of it gives back too.
            let spent: (Result<(), ()>, _) = shared_attempt(100, || {
                assert!(!charge(5));
                assert!(charge(3));
                Ok(())
            });
            assert_eq!(spent.1, Some(5));
            assert_eq!(operation_work_left(), Some(7));
            // Outside an item a charge past the allowance still exhausts it.
            assert!(charge(8));
        });
        assert_eq!((work.used, work.refunded, work.exhausted), (3, 7, true));
    }

    #[test]
    fn optional_work_that_runs_out_does_not_exhaust_the_request() {
        assert_eq!(optional_work(|| 1), (1, false));
        let (_, work) = with_operation_budget(10, || {
            assert_eq!(optional_work(|| charge(2)), (false, false));
            // A run that runs out keeps its charges, and what it could not
            // spend is still there.
            let (refused, ran_out) = optional_work(|| {
                assert!(!charge(5));
                charge(4)
            });
            assert!(refused && ran_out);
            assert_eq!(operation_work_left(), Some(3));
            assert!(!charge(3));
            assert!(charge(1));
            assert!(!optional_work(|| ()).1, "it was exhausted before");
        });
        assert_eq!((work.used, work.refunded, work.exhausted), (10, 0, true));
    }

    #[test]
    fn optional_work_leaves_what_it_was_told_to() {
        let (_, work) = with_operation_budget(10, || {
            assert_eq!(optional_work_leaving(4, || charge(6)), (false, false));
            assert_eq!(operation_work_left(), Some(4));
            // Nothing is left for a second run, and the request goes on.
            assert_eq!(optional_work_leaving(4, || charge(1)), (true, true));
            assert_eq!(operation_work_left(), Some(4));
            // A reserve larger than what is left lets the run charge nothing.
            assert_eq!(optional_work_leaving(9, || charge(1)), (true, true));
            // An attempt inside a run does not reach the reserve either.
            assert_eq!(
                optional_work_leaving(3, || {
                    let refused: Result<(), ()> = refund_on_refusal(|| {
                        assert!(!charge(1));
                        Err(())
                    });
                    assert!(refused.is_err());
                    charge(2)
                }),
                (true, true)
            );
            // A run that unwinds puts the request's own limit back.
            let fell = std::panic::catch_unwind(|| optional_work_leaving(4, || panic!("fell")));
            assert!(fell.is_err());
            assert!(!charge(4));
        });
        assert_eq!((work.used, work.exhausted), (10, false));
    }

    #[test]
    fn a_refused_attempt_leaves_no_reservation_to_replay() {
        let (_, parent) = with_operation_budget(10, || {
            let recorded = OperationTask::capture().run(|| {
                assert!(!charge(1));
                let refused: Result<(), ()> = refund_on_refusal(|| {
                    assert!(!charge(6));
                    Err(())
                });
                assert!(refused.is_err());
                assert!(!charge(2));
            });
            recorded.commit().unwrap();
        });
        assert_eq!(parent.used, 3);
        assert_eq!(parent.refunded, 6);
        assert!(!parent.exhausted);
    }

    #[test]
    fn a_share_carries_its_refused_attempts_to_the_request() {
        let (_, parent) = with_operation_budget(10, || {
            let tasks = OperationTask::capture().split(std::num::NonZeroUsize::new(2).unwrap());
            for task in tasks {
                let recorded = task.run(|| {
                    let refused: Result<(), ()> = refund_on_refusal(|| {
                        assert!(!charge(4));
                        Err(())
                    });
                    assert!(refused.is_err());
                    assert!(!charge(1));
                });
                assert_eq!(recorded.commit_share().unwrap(), Some(()));
            }
        });
        assert_eq!(parent.used, 2);
        assert_eq!(parent.refunded, 8);
        assert!(!parent.exhausted);
    }

    // Two items are computed against a request of 10, five units each. Each
    // charges 1 and makes one refused attempt, of 2 and of 4. Before they are
    // admitted the request spends its 10, so the first admission refuses and
    // the second item is discarded, as `RecordedWork::commit` requires.
    fn discard_after_a_refused_admission(on_threads: bool) -> OperationWork {
        let (_, parent) = with_operation_budget(10, || {
            let item = |attempt: u64| {
                move || {
                    assert!(!charge(1));
                    let refused: Result<(), ()> = refund_on_refusal(|| {
                        assert!(!charge(attempt));
                        Err(())
                    });
                    assert!(refused.is_err());
                }
            };
            let tasks = OperationTask::capture().split(std::num::NonZeroUsize::new(2).unwrap());
            let mut recorded = tasks
                .into_iter()
                .zip([2, 4])
                .map(|(task, attempt)| {
                    if on_threads {
                        std::thread::scope(|scope| {
                            scope.spawn(move || task.run(item(attempt))).join().unwrap()
                        })
                    } else {
                        task.run(item(attempt))
                    }
                })
                .collect::<Vec<_>>()
                .into_iter();
            // Computing the items reported nothing to the request yet.
            assert_eq!(current_operation_work().refunded, 0);
            assert!(!charge(10));
            let first = recorded.next().unwrap();
            assert_eq!(first.commit().unwrap_err().code, "numbers.operation-budget");
            assert_eq!(current_operation_work().refunded, 2);
            drop(recorded);
        });
        parent
    }

    #[test]
    fn a_discarded_item_still_reports_its_refused_attempts() {
        for on_threads in [false, true] {
            let parent = discard_after_a_refused_admission(on_threads);
            // The refused attempts of both items: 2 from the one refused at
            // admission and 4 from the one that was discarded.
            assert_eq!(parent.refunded, 6);
            // Control: neither item's own charge of 1 was admitted, and the
            // request is exhausted exactly as it was before refunds were kept.
            assert_eq!(parent.used, 10);
            assert!(parent.exhausted);
        }
    }

    #[test]
    fn uncharged_arithmetic_is_counted_and_takes_nothing_from_the_allowance() {
        // No request, no counter.
        count_uncharged(7);
        assert_eq!(current_operation_work().uncharged, 0);
        let (_, work) = with_operation_budget(10, || {
            // Far more than the allowance holds, and nothing is exhausted.
            count_uncharged(1_000);
            assert!(!charge(4));
            count_uncharged(5);
            assert_eq!(current_operation_work().uncharged, 1_005);
            // A refused attempt gives its charges back. What it counted was
            // never charged, so it stays counted.
            let refused: Result<(), ()> = refund_on_refusal(|| {
                assert!(!charge(3));
                count_uncharged(20);
                Err(())
            });
            assert!(refused.is_err());
            // Counting goes on after the allowance is spent.
            assert!(charge(7));
            count_uncharged(100);
        });
        assert_eq!(work.used, 4);
        assert_eq!(work.refunded, 3);
        assert_eq!(work.uncharged, 1_125);
        assert!(work.exhausted);
        assert_eq!(current_operation_work().uncharged, 0);
    }

    #[test]
    fn a_reserved_allowance_reports_its_own_uncharged_arithmetic() {
        let (_, parent) = with_operation_budget(10, || {
            count_uncharged(2);
            let (_, child) = OperationAllowance::reserve(5).unwrap().run(|| {
                count_uncharged(30);
                assert_eq!(current_operation_work().uncharged, 30);
            });
            assert_eq!(child.uncharged, 30);
            assert_eq!(current_operation_work().uncharged, 2);
        });
        assert_eq!(parent.used, 5);
        assert_eq!(parent.uncharged, 2);
    }

    // Three items of one request count 2, 4 and 8. The first is admitted, the
    // second is refused at admission and the third is discarded.
    #[test]
    fn a_recorded_item_reports_its_uncharged_arithmetic_once() {
        for on_threads in [false, true] {
            let (_, parent) = with_operation_budget(10, || {
                let item = |units: u64| {
                    move || {
                        assert!(!charge(1));
                        count_uncharged(units);
                    }
                };
                let tasks = OperationTask::capture().split(std::num::NonZeroUsize::new(3).unwrap());
                let mut recorded = tasks
                    .into_iter()
                    .zip([2, 4, 8])
                    .map(|(task, units)| {
                        if on_threads {
                            std::thread::scope(|scope| {
                                scope.spawn(move || task.run(item(units))).join().unwrap()
                            })
                        } else {
                            task.run(item(units))
                        }
                    })
                    .collect::<Vec<_>>()
                    .into_iter();
                // Computing the items reported nothing to the request yet.
                assert_eq!(current_operation_work().uncharged, 0);
                recorded.next().unwrap().commit().unwrap();
                assert_eq!(current_operation_work().uncharged, 2);
                assert!(!charge(9));
                let second = recorded.next().unwrap();
                assert_eq!(
                    second.commit().unwrap_err().code,
                    "numbers.operation-budget"
                );
                assert_eq!(current_operation_work().uncharged, 6);
                drop(recorded);
            });
            assert_eq!(parent.uncharged, 14, "on threads: {on_threads}");
            assert_eq!(parent.used, 10);
            assert!(parent.exhausted);
        }
    }

    #[test]
    fn a_share_carries_its_uncharged_arithmetic_to_the_request() {
        let (_, parent) = with_operation_budget(10, || {
            let tasks = OperationTask::capture().split(std::num::NonZeroUsize::new(2).unwrap());
            for task in tasks {
                let recorded = task.run(|| {
                    count_uncharged(6);
                    assert!(!charge(1));
                });
                assert_eq!(recorded.commit_share().unwrap(), Some(()));
            }
        });
        assert_eq!(parent.used, 2);
        assert_eq!(parent.uncharged, 12);
    }

    #[test]
    fn a_record_outside_its_request_reports_nothing() {
        let attempt = || {
            let refused: Result<(), ()> = refund_on_refusal(|| {
                assert!(!charge(4));
                Err(())
            });
            assert!(refused.is_err());
        };
        let (recorded, first) = with_operation_budget(10, || OperationTask::capture().run(attempt));
        assert_eq!(first.refunded, 0);
        let (_, other) = with_operation_budget(10, || drop(recorded));
        assert_eq!(other.refunded, 0);
        let (recorded, first) =
            with_operation_budget(10, || OperationTask::capture().run(|| count_uncharged(4)));
        assert_eq!(first.uncharged, 0);
        let (_, other) = with_operation_budget(10, || drop(recorded));
        assert_eq!(other.uncharged, 0);
    }
}
