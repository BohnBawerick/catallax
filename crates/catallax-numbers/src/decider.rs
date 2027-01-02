//! Budgeted interval filtering, refinement, and exact algebraic zero proofs.

use crate::{
    Algebraic, Ball, BoxRoots, Coincidence, MPoly, NotExact, Outcome, PolySystem, Rational, Real,
    RealRoot, Refusal, RootBox, Sign, StrictOrder, StrictSign, UPoly, ZeroProof,
};
use crate::{
    algebraic::{self, AlgebraicRepr, AlgebraicRoot, RootEnclosure},
    real::Expr,
    system,
};
use std::{
    collections::{HashMap, VecDeque},
    rc::Rc,
    sync::Arc,
    time::Instant,
};

/// Whether a test clock counts this thread's deadline checks. Adopting a
/// recorded decision skips its checks, so such a thread decides everything cold.
pub(crate) fn test_clock_installed() -> bool {
    #[cfg(any(test, feature = "test-deadline"))]
    return test_deadline::installed();
    #[cfg(not(any(test, feature = "test-deadline")))]
    false
}

// Only test builds replace the clock. Normal builds read Instant directly.
pub(crate) fn deadline_passed(limit: Instant) -> bool {
    #[cfg(any(test, feature = "test-deadline"))]
    if let Some(now) = test_deadline::now(limit) {
        return now >= limit;
    }
    Instant::now() >= limit
}

#[cfg(any(test, feature = "test-deadline"))]
pub(crate) mod test_deadline {
    use std::{
        cell::Cell,
        time::{Duration, Instant},
    };

    /// The numerical loop whose checkpoints advance the deterministic clock.
    #[derive(Clone, Copy, PartialEq, Eq)]
    pub enum Point {
        /// Decider enclosure/deadline checkpoints.
        Enclosure,
        /// Inner numerical work checkpoints.
        Work,
        /// Definedness checks.
        Definedness,
    }

    #[derive(Clone, Copy)]
    struct Clock {
        point: Point,
        remaining: usize,
    }

    thread_local! {
        static CLOCK: Cell<Option<Clock>> = Cell::new(process_clock());
    }

    fn process_clock() -> Option<Clock> {
        #[cfg(feature = "test-deadline")]
        if let Ok(value) = std::env::var("CATALLAX_TEST_DEADLINE_CHECKS") {
            let checks = value.parse::<usize>().expect("test deadline check count");
            assert!(checks > 1);
            return Some(Clock {
                point: Point::Work,
                remaining: checks,
            });
        }
        None
    }

    // Freeze time until a chosen inner loop has made progress, then cross the
    // deadline. Thread-local state and RAII keep parallel tests and panics isolated.
    /// A thread-local deterministic deadline guard for development tests.
    pub struct Deadline {
        thread: std::marker::PhantomData<std::rc::Rc<()>>,
    }
    impl Deadline {
        /// Freeze time until this many checkpoints, then expire the deadline.
        pub fn after(point: Point, checks: usize) -> Self {
            assert!(checks > 1);
            CLOCK.with(|slot| {
                assert!(slot.get().is_none());
                slot.set(Some(Clock {
                    point,
                    remaining: checks,
                }));
            });
            Self {
                thread: std::marker::PhantomData,
            }
        }

        /// Deadline value to install on the caller's Decider.
        pub fn instant(&self) -> Instant {
            Instant::now()
        }

        /// Pass the deadline at an explicit test checkpoint.
        pub fn expire(&self) {
            CLOCK.with(|slot| {
                let mut clock = slot.get().unwrap();
                clock.remaining = 0;
                slot.set(Some(clock));
            });
        }

        /// Verify the selected inner loop reached expiry.
        pub fn assert_expired(&self) {
            CLOCK.with(|slot| assert_eq!(slot.get().unwrap().remaining, 0));
        }
    }
    impl Drop for Deadline {
        fn drop(&mut self) {
            CLOCK.with(|slot| slot.set(None));
        }
    }

    pub(super) fn now(limit: Instant) -> Option<Instant> {
        CLOCK.with(|slot| {
            slot.get().map(|clock| {
                if clock.remaining == 0 {
                    limit
                } else {
                    limit - Duration::from_nanos(1)
                }
            })
        })
    }

    pub(super) fn installed() -> bool {
        CLOCK.with(|slot| slot.get().is_some())
    }

    pub(super) fn checkpoint(point: Point) {
        CLOCK.with(|slot| {
            if let Some(mut clock) = slot.get()
                && clock.point == point
                && clock.remaining > 0
            {
                clock.remaining -= 1;
                slot.set(Some(clock));
            }
        });
    }
}

/// Per-decision deterministic work and working-precision limits.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct BudgetPolicy {
    /// Maximum working precision during refinement.
    pub max_precision_bits: u32,
    /// Maximum deterministic work units.
    pub max_work: u64,
}
impl Default for BudgetPolicy {
    fn default() -> Self {
        Self {
            max_precision_bits: 16384,
            max_work: 1_000_000_000,
        }
    }
}
/// Cumulative decision counts, work, and highest working precision.
#[derive(Clone, PartialEq, Eq, Debug, Default)]
pub struct DecisionStats {
    /// Total decisions.
    pub decisions: u64,
    /// Proven by the cached interval filter.
    pub filter: u64,
    /// Proven after refinement.
    pub refined: u64,
    /// Proven nonzero by exact arithmetic.
    pub exact: u64,
    /// Zeros proven by rational or algebraic arithmetic.
    pub coincident_exact: u64,
    /// Zeros proven by separation.
    pub coincident_separation: u64,
    /// Decisions settled by construction facts.
    pub coincident_fact: u64,
    /// Bounded but unresolved decisions.
    pub not_exact: u64,
    /// Refusals.
    pub refused: u64,
    /// Highest working precision used.
    pub max_bits: u32,
    /// Total deterministic work.
    pub work: u64,
}
impl DecisionStats {
    /// Adds the counts of decisions made from zeroed statistics.
    pub(crate) fn absorb(&mut self, made: &Self) {
        self.decisions += made.decisions;
        self.filter += made.filter;
        self.refined += made.refined;
        self.exact += made.exact;
        self.coincident_exact += made.coincident_exact;
        self.coincident_separation += made.coincident_separation;
        self.coincident_fact += made.coincident_fact;
        self.not_exact += made.not_exact;
        self.refused += made.refused;
        self.max_bits = self.max_bits.max(made.max_bits);
        self.work = self.work.saturating_add(made.work);
    }
}
const ROOT_CACHE_ENTRIES: usize = 128;

#[derive(Debug)]
pub(crate) struct CachedRoots {
    polynomial: Arc<UPoly>,
    coarse_brackets: bool,
    roots: Vec<RealRoot>,
    work: u64,
}

/// Identifies the request that paid for a cached geometric proof.
/// A cache holding this key does not keep the request alive.
#[derive(Debug)]
pub struct ProofOwner {
    request: std::sync::Weak<std::sync::atomic::AtomicBool>,
}

impl ProofOwner {
    /// The request whose writer may reuse a proof. Standalone calls and
    /// speculative tasks have no owner: their work is not paid by a writer.
    pub fn current() -> Option<Self> {
        crate::operation::proof_owner().map(|request| Self { request })
    }

    /// Whether this request still exists.
    pub fn is_live(&self) -> bool {
        self.request.strong_count() != 0
    }
}

impl PartialEq for ProofOwner {
    fn eq(&self, other: &Self) -> bool {
        self.request.ptr_eq(&other.request)
    }
}

impl Eq for ProofOwner {}

/// Certified decisions with fresh per-call budgets and cumulative statistics.
#[derive(Debug)]
pub struct Decider {
    policy: BudgetPolicy,
    deadline: Option<Instant>,
    stats: DecisionStats,
    exact_work_remaining: Option<u64>,
    root_cache: HashMap<Arc<UPoly>, Arc<CachedRoots>>,
    root_cache_order: VecDeque<Arc<UPoly>>,
}

/// Access to the exact arithmetic and reservations used by spline fitting.
pub struct ExactWork<'a>(&'a mut Decider);

impl ExactWork<'_> {
    /// Reserves fixed-cost work.
    pub fn reserve_exact_steps(&mut self, count: u64) -> Result<(), Refusal> {
        self.0.reserve_exact_steps(count)
    }

    /// Copies a rational.
    pub fn exact_clone(&mut self, a: &Rational) -> Result<Rational, Refusal> {
        self.0.exact_clone(a)
    }

    /// Compares two rationals.
    pub fn exact_cmp(&mut self, a: &Rational, b: &Rational) -> Result<std::cmp::Ordering, Refusal> {
        self.0.exact_cmp(a, b)
    }

    /// Tests two rationals for equality.
    pub fn exact_eq(&mut self, a: &Rational, b: &Rational) -> Result<bool, Refusal> {
        self.0.exact_eq(a, b)
    }

    /// Sums two rationals.
    pub fn exact_add(&mut self, a: &Rational, b: &Rational) -> Result<Rational, Refusal> {
        self.0.exact_add(a, b)
    }

    /// Subtracts two rationals.
    pub fn exact_sub(&mut self, a: &Rational, b: &Rational) -> Result<Rational, Refusal> {
        self.0.exact_sub(a, b)
    }

    /// Multiplies two rationals.
    pub fn exact_mul(&mut self, a: &Rational, b: &Rational) -> Result<Rational, Refusal> {
        self.0.exact_mul(a, b)
    }

    /// Divides two rationals.
    pub fn exact_div(&mut self, a: &Rational, b: &Rational) -> Result<Rational, Refusal> {
        self.0.exact_div(a, b)
    }

    /// Subtracts the reciprocal of a positive rational from an integer.
    pub fn exact_integer_minus_reciprocal(
        &mut self,
        integer: i32,
        value: &Rational,
    ) -> Result<Rational, Refusal> {
        if value.sign() != Sign::Positive {
            return Err(Refusal::new(
                "numbers.domain",
                "expected a positive rational",
            ));
        }
        let numerator_bits = value.n.bit_length();
        let multiplier_bits = u64::from(u32::BITS - integer.unsigned_abs().leading_zeros());
        let difference_bits = (numerator_bits + multiplier_bits)
            .max(value.d.bit_length())
            .saturating_add(1);
        self.reserve_exact_steps(2 * numerator_bits.div_ceil(64) + difference_bits.div_ceil(64))?;
        Ok(Rational {
            n: crate::Integer(&value.n.0 * integer - &value.d.0),
            d: value.n.clone(),
        })
    }

    /// Finds the first knot above the parameter.
    pub fn exact_knot_upper_bound(
        &mut self,
        knots: &[Rational],
        t: &Rational,
    ) -> Result<usize, Refusal> {
        self.0.exact_knot_upper_bound(knots, t)
    }
}

impl Default for Decider {
    fn default() -> Self {
        Self::new(BudgetPolicy::default())
    }
}
impl crate::ahead::Host for Decider {
    fn stats(&mut self) -> Option<&mut DecisionStats> {
        Some(&mut self.stats)
    }
    fn expired(&self) -> bool {
        self.deadline.is_some_and(deadline_passed)
    }
}
// A decision that keeps no statistics.
struct Unrecorded<'a>(&'a Decider);
impl crate::ahead::Host for Unrecorded<'_> {
    fn stats(&mut self) -> Option<&mut DecisionStats> {
        None
    }
    fn expired(&self) -> bool {
        self.0.deadline.is_some_and(deadline_passed)
    }
}
// Root isolation inside a decision that has already begun its accounting.
struct Isolation<'a>(&'a mut Work);
impl crate::ahead::Host for Isolation<'_> {
    fn stats(&mut self) -> Option<&mut DecisionStats> {
        None
    }
    fn expired(&self) -> bool {
        self.0.deadline.is_some_and(deadline_passed)
    }
}
#[derive(Clone)]
struct Isolated {
    roots: Result<Vec<RealRoot>, &'static str>,
    used: u64,
    bits: u32,
}
impl Decider {
    /// Creates a decider without a wall-clock deadline.
    pub fn new(policy: BudgetPolicy) -> Self {
        Self {
            policy,
            deadline: None,
            stats: DecisionStats::default(),
            exact_work_remaining: None,
            root_cache: HashMap::new(),
            root_cache_order: VecDeque::new(),
        }
    }
    /// A hit performs no proof arithmetic, but cannot revive a cancelled
    /// request or an exact-work scope with no allowance left.
    pub fn check_proof_reuse(&mut self) -> Result<(), Refusal> {
        let spent = self.exact_work_remaining == Some(0)
            || crate::operation::operation_work_left() == Some(0);
        self.charge_traversal(u64::from(spent))
    }

    /// Current policy.
    pub fn policy(&self) -> &BudgetPolicy {
        &self.policy
    }
    /// Current absolute deadline, for propagation to caller-owned parallel jobs.
    pub fn deadline(&self) -> Option<Instant> {
        self.deadline
    }
    /// Sets or removes the operation deadline.
    pub fn set_deadline(&mut self, deadline: Option<Instant>) {
        self.deadline = deadline;
    }

    /// Borrows exact arithmetic with the usual per-reservation policy cap.
    pub fn exact_work(&mut self) -> ExactWork<'_> {
        ExactWork(self)
    }

    /// Runs an exact construction with one policy cap for all its reservations.
    pub fn with_exact_work_limit<T>(
        &mut self,
        run: impl FnOnce(&mut ExactWork<'_>) -> Result<T, Refusal>,
    ) -> Result<T, Refusal> {
        let mut scoped = Self::new(self.policy);
        scoped.deadline = self.deadline;
        scoped.exact_work_remaining = Some(scoped.policy.max_work);
        let result = run(&mut scoped.exact_work());
        self.stats.absorb(&scoped.stats);
        result
    }

    fn exact_work_policy(&self) -> BudgetPolicy {
        let mut policy = self.policy;
        if let Some(remaining) = self.exact_work_remaining {
            policy.max_work = remaining;
        }
        policy
    }

    fn debit_exact_work(&mut self, used: u64) {
        if let Some(remaining) = &mut self.exact_work_remaining {
            *remaining = remaining.saturating_sub(used);
        }
    }

    /// Certified sign, exact coincidence, bounded uncertainty, or named refusal.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn sign(&mut self, x: &Real) -> Outcome<StrictSign> {
        #[cfg(feature = "work-profile")]
        {
            let (span, before) = (crate::profile::Span::enter("sign"), self.stats.clone());
            let result = self.sign_counted(x);
            span.classify(&before, &self.stats, &result);
            result
        }
        #[cfg(not(feature = "work-profile"))]
        self.sign_counted(x)
    }
    /// Certified sign under a work cap no larger than this decider's own.
    ///
    /// The decision keeps this decider's deadline, statistics and caches, so
    /// the caller sees its work and any hard refusal. A caller policy below
    /// `max_work` keeps its smaller limit.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn sign_within(&mut self, x: &Real, max_work: u64) -> Outcome<StrictSign> {
        let policy = self.policy;
        let narrowed = BudgetPolicy {
            max_work: policy.max_work.min(max_work),
            ..policy
        };
        if narrowed.max_work == policy.max_work {
            return self.sign(x);
        }
        // Restore the caller's policy even if the decision unwinds.
        struct Restore<'a> {
            decider: &'a mut Decider,
            policy: BudgetPolicy,
        }
        impl Drop for Restore<'_> {
            fn drop(&mut self) {
                self.decider.policy = self.policy;
            }
        }
        let restore = Restore {
            decider: self,
            policy,
        };
        restore.decider.policy = narrowed;
        restore.decider.sign(x)
    }
    fn sign_counted(&mut self, x: &Real) -> Outcome<StrictSign> {
        // The interval filter and exact rationals settle most signs at once;
        // only a sign that needs refinement is worth a record.
        if crate::ahead::engaged()
            && !(x.node.fast_defined && x.approx().sign().is_some())
            && x.rational_ref().is_none()
        {
            let key = crate::ahead::Key {
                question: crate::ahead::Question::Sign(x.clone()),
                policy: self.policy,
            };
            return crate::ahead::decide(self, key, |dec| dec.sign_cold(x)).0;
        }
        self.sign_cold(x)
    }
    fn sign_cold(&mut self, x: &Real) -> Outcome<StrictSign> {
        self.stats.decisions += 1;
        if self.expired() {
            return self.refused(deadline());
        }
        let mut work = Work::new(self.policy, self.deadline);
        let proof_counts = (self.stats.filter, self.stats.refined, self.stats.exact);
        let result = self.sign_inner(x, &mut work);
        self.account(&work);
        if self.expired() {
            (self.stats.filter, self.stats.refined, self.stats.exact) = proof_counts;
            return self.refused(deadline());
        }
        match &result {
            Outcome::Proven(_) => {}
            Outcome::ProvenCoincident(c) => {
                if c.proof == ZeroProof::SeparationBound {
                    self.stats.coincident_separation += 1;
                } else {
                    self.stats.coincident_exact += 1;
                }
            }
            Outcome::NotExact(_) => self.stats.not_exact += 1,
            Outcome::Refused(_) => self.stats.refused += 1,
        }
        result
    }
    /// Exactly the decision and accounting of `sign(a-b)`.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn compare(&mut self, a: &Real, b: &Real) -> Outcome<StrictOrder> {
        self.sign(&(a - b)).map(|s| match s {
            StrictSign::Negative => StrictOrder::Less,
            StrictSign::Positive => StrictOrder::Greater,
        })
    }
    /// Attempts only a bounded rational-function identity over shared real
    /// definitions, after validating the domain. `None` is inconclusive. This
    /// does not construct annihilators or assume algebraic independence.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn rational_identity(&mut self, x: &Real) -> Result<Option<Rational>, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("rational_identity");
        if crate::ahead::engaged() && crate::identity::eligible(x) {
            let key = crate::ahead::Key {
                question: crate::ahead::Question::RationalIdentity(x.clone()),
                policy: self.policy,
            };
            return crate::ahead::decide(self, key, |dec| dec.rational_identity_cold(x)).0;
        }
        self.rational_identity_cold(x)
    }
    fn rational_identity_cold(&mut self, x: &Real) -> Result<Option<Rational>, Refusal> {
        self.stats.decisions += 1;
        self.check_deadline()?;
        if !crate::identity::eligible(x) {
            // Declining an optional method makes no definedness claim. Leave
            // domain validation to the existing method that can use this kind
            // of definition, rather than evaluating it twice.
            return Ok(None);
        }
        let mut work = Work::new(self.policy, self.deadline);
        let result = (|| {
            if !x.node.fast_defined {
                match evaluate(
                    x,
                    64u32.min(self.policy.max_precision_bits),
                    &mut work,
                    false,
                ) {
                    Ok(_) => {}
                    Err(EvalError::Pending(_)) => return Ok(None),
                    Err(EvalError::Domain(error)) => return Err(error),
                    Err(EvalError::Limit(code)) => {
                        return Err(Refusal::new(code, "identity domain proof stopped"));
                    }
                }
            }
            crate::identity::rational(x, &mut work)
                .map_err(|code| Refusal::new(code, "rational identity proof stopped"))
        })();
        self.account(&work);
        self.check_deadline()?;
        match &result {
            Ok(Some(_)) => self.stats.exact += 1,
            Err(_) => self.stats.refused += 1,
            Ok(None) => {}
        }
        result
    }

    /// Attempts an exact rational coefficient reduction. `None` is inconclusive,
    /// not a proof of irrationality or definedness. Domain and resource failures
    /// retain their numeric reasons; original expression definitions are unchanged.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn rational_value(&mut self, x: &Real) -> Result<Option<Rational>, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("rational_value");
        if crate::ahead::engaged() && x.rational_ref().is_none() {
            let key = crate::ahead::Key {
                question: crate::ahead::Question::RationalValue(x.clone()),
                policy: self.policy,
            };
            return crate::ahead::decide(self, key, |dec| dec.rational_value_cold(x)).0;
        }
        self.rational_value_cold(x)
    }
    fn rational_value_cold(&mut self, x: &Real) -> Result<Option<Rational>, Refusal> {
        self.stats.decisions += 1;
        if self.expired() {
            self.stats.refused += 1;
            return Err(deadline());
        }
        let mut work = Work::new(self.policy, self.deadline);
        let result = (|| {
            if let Some(value) = x.rational_ref() {
                work.exact(value, value, false)
                    .map_err(|code| Refusal::new(code, "rational coefficient reduction stopped"))?;
                return Ok(Some(value.clone()));
            }
            if !x.node.fast_defined {
                match evaluate(
                    x,
                    64u32.min(self.policy.max_precision_bits),
                    &mut work,
                    false,
                ) {
                    Ok(_) => {}
                    Err(EvalError::Pending(_)) => return Ok(None),
                    Err(EvalError::Domain(error)) => return Err(error),
                    Err(EvalError::Limit(code)) => {
                        return Err(Refusal::new(
                            code,
                            "rational coefficient domain proof stopped",
                        ));
                    }
                }
            }
            let reduction = crate::identity::rational(x, &mut work).and_then(|value| match value {
                Some(value) => Ok(Some(value)),
                None => crate::tower::rational(x, &mut work).and_then(|value| match value {
                    Some(value) => Ok(Some(value)),
                    None => crate::generator::rational(x, &mut work),
                }),
            });
            reduction.map_err(|code| Refusal::new(code, "rational coefficient reduction stopped"))
        })();
        self.account(&work);
        if self.expired() {
            self.stats.refused += 1;
            return Err(deadline());
        }
        match result {
            Ok(Some(value)) => {
                self.stats.exact += 1;
                Ok(Some(value))
            }
            Ok(None) => Ok(None),
            Err(error) => {
                self.stats.refused += 1;
                Err(error)
            }
        }
    }
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub(crate) fn angle_degrees(&mut self, angle: &Rational) -> Result<[Real; 2], Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("angle_degrees");
        self.stats.decisions += 1;
        let mut work = Work::new(self.policy, self.deadline);
        let result = crate::angle::construct(angle, &mut work);
        self.account(&work);
        self.check_deadline()?;
        match result {
            Ok(values) => {
                self.stats.exact += 1;
                Ok(values)
            }
            Err(code) => {
                self.stats.refused += 1;
                Err(Refusal::new(
                    code,
                    "rational-degree angle construction stopped",
                ))
            }
        }
    }
    /// Exact normal forms of `values` in one real quadratic tower, each a
    /// small expression `a + b * g` over generators the results share, or
    /// `None` when a value leaves every such tower or the reduction meets its
    /// limits. Each result equals its input. A caller that keeps the results
    /// in place of values built by long chains of products and sums makes
    /// every later enclosure and exact sign of them walk the normal form.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn quadratic_normal_forms(
        &mut self,
        values: &[Real],
    ) -> Result<Option<Vec<Real>>, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("quadratic_normal_forms");
        self.stats.decisions += 1;
        let mut work = Work::new(self.policy, self.deadline);
        let result = crate::tower::normal_forms(values, &mut work);
        self.account(&work);
        self.check_deadline()?;
        match result {
            Ok(forms) => {
                self.stats.exact += 1;
                Ok(forms)
            }
            Err(code) => {
                self.stats.refused += 1;
                Err(Refusal::new(code, "quadratic normal forms stopped"))
            }
        }
    }
    /// A univariate polynomial over one real quadratic tower as its rational
    /// norm and exact sign tree, or `None` when its coefficients leave every
    /// such tower.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub(crate) fn real_poly_tower_split(
        &mut self,
        polynomial: &crate::RealPoly,
    ) -> Result<Option<crate::tower::PolySplit>, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("real_poly_tower_split");
        self.stats.decisions += 1;
        let mut work = Work::new(self.policy, self.deadline);
        let result = crate::tower::poly_split(polynomial, &mut work);
        self.account(&work);
        self.check_deadline()?;
        match result {
            Ok(split) => {
                self.stats.exact += 1;
                Ok(split)
            }
            Err(code) => {
                self.stats.refused += 1;
                Err(Refusal::new(code, "quadratic tower split stopped"))
            }
        }
    }
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub(crate) fn real_poly_eliminant(
        &mut self,
        polynomial: &crate::RealPoly,
    ) -> Result<UPoly, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("real_poly_eliminant");
        self.stats.decisions += 1;
        let mut work = Work::new(self.policy, self.deadline);
        let result = crate::real_poly_roots::eliminant(polynomial, &mut work);
        self.account(&work);
        self.check_deadline()?;
        match result {
            Ok(polynomial) => {
                self.stats.exact += 1;
                Ok(polynomial)
            }
            Err(code) => {
                self.stats.refused += 1;
                Err(Refusal::new(
                    code,
                    "algebraic coefficient elimination stopped",
                ))
            }
        }
    }
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub(crate) fn tower_root_system(
        &mut self,
        polynomials: &[crate::RealPoly],
        precision: u32,
    ) -> Result<Option<crate::tower::RootSystem>, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("tower_root_system");
        self.stats.decisions += 1;
        let mut work = Work::new(self.policy, self.deadline);
        let result = crate::tower::root_system(polynomials, precision, &mut work);
        self.account(&work);
        self.check_deadline()?;
        result.map_err(|code| {
            self.stats.refused += 1;
            Refusal::new(code, "quadratic tower lowering stopped")
        })
    }
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub(crate) fn algebraic_root_system(
        &mut self,
        polynomials: &[crate::RealPoly],
        compact: bool,
    ) -> Result<(Vec<crate::MPoly>, Vec<Real>, bool), Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("algebraic_root_system");
        self.stats.decisions += 1;
        let mut work = Work::new(self.policy, self.deadline);
        let result = crate::real_poly_roots::root_system(polynomials, compact, &mut work);
        self.account(&work);
        self.check_deadline()?;
        result.map_err(|code| {
            self.stats.refused += 1;
            Refusal::new(code, "correlated algebraic coefficient lowering stopped")
        })
    }
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub(crate) fn real_poly_resultant(
        &mut self,
        left: &crate::RealPoly,
        right: &crate::RealPoly,
        var: usize,
    ) -> Result<crate::RealPoly, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("real_poly_resultant");
        self.stats.decisions += 1;
        let mut work = Work::new(self.policy, self.deadline);
        let result = crate::real_poly_roots::resultant(left, right, var, &mut work);
        self.account(&work);
        self.check_deadline()?;
        match result {
            Ok(polynomial) => {
                self.stats.exact += 1;
                Ok(polynomial)
            }
            Err(code) => {
                self.stats.refused += 1;
                Err(Refusal::new(
                    code,
                    "algebraic resultant construction stopped",
                ))
            }
        }
    }
    /// Refines to the requested width, or returns the tightest attained ball.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn enclose(&mut self, x: &Real, max_width: &Rational) -> Result<Ball, Refusal> {
        #[cfg(feature = "work-profile")]
        {
            let span = crate::profile::Span::enter("enclose");
            let result = self.enclose_counted(x, max_width, false);
            span.classify_enclosure(&result);
            result
        }
        #[cfg(not(feature = "work-profile"))]
        self.enclose_counted(x, max_width, false)
    }
    /// As `enclose`, but stops at the first working precision whose ball
    /// excludes zero. A sign filter then pays for the precision that separates
    /// its value, not for the width that would be needed had it not separated.
    /// A returned ball containing zero met the width or a limit, as in `enclose`.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn enclose_sign(&mut self, x: &Real, max_width: &Rational) -> Result<Ball, Refusal> {
        #[cfg(feature = "work-profile")]
        {
            let span = crate::profile::Span::enter("enclose");
            let result = self.enclose_counted(x, max_width, true);
            span.classify_enclosure(&result);
            result
        }
        #[cfg(not(feature = "work-profile"))]
        self.enclose_counted(x, max_width, true)
    }
    fn enclose_counted(
        &mut self,
        x: &Real,
        max_width: &Rational,
        stop_at_sign: bool,
    ) -> Result<Ball, Refusal> {
        assert!(max_width.sign() == Sign::Positive);
        if crate::ahead::engaged()
            && !crate::operation::enclosure_reuse_active()
            && x.rational_ref().is_none()
        {
            let key = crate::ahead::Key {
                question: crate::ahead::Question::Enclose(
                    x.clone(),
                    max_width.clone(),
                    stop_at_sign,
                ),
                policy: self.policy,
            };
            return crate::ahead::decide(self, key, |dec| {
                dec.enclose_cold(x, max_width, stop_at_sign)
            })
            .0;
        }
        self.enclose_cold(x, max_width, stop_at_sign)
    }
    fn enclose_cold(
        &mut self,
        x: &Real,
        max_width: &Rational,
        stop_at_sign: bool,
    ) -> Result<Ball, Refusal> {
        self.stats.decisions += 1;
        if self.expired() {
            self.stats.refused += 1;
            return Err(deadline());
        }
        let mut work = Work::new(self.policy, self.deadline);
        let mut best = x.node.coarse_ref().cloned();
        let mut defined = x.node.fast_defined;
        let mut p = 64u32.min(self.policy.max_precision_bits);
        let mut error = None;
        let mut separated = false;
        loop {
            if p == 0 {
                break;
            }
            match evaluate(x, p, &mut work, false) {
                Ok(b) => {
                    defined = true;
                    best = Some(tighter(best, b));
                    let best = best.as_ref().unwrap();
                    separated = stop_at_sign && best.sign().is_some();
                    if separated || best.rad().mul_pow2(1) <= *max_width {
                        break;
                    }
                }
                Err(EvalError::Domain(r)) => {
                    defined = false;
                    error = Some(r);
                    break;
                }
                Err(EvalError::Pending(r)) => {
                    error = Some(r);
                }
                Err(EvalError::Limit(_)) => break,
            }
            if p == self.policy.max_precision_bits {
                break;
            }
            p = p.saturating_mul(2).min(self.policy.max_precision_bits);
        }
        self.account(&work);
        if self.expired() {
            self.stats.refused += 1;
            return Err(deadline());
        }
        if defined && let Some(best) = best {
            if separated || best.rad().mul_pow2(1) <= *max_width {
                self.stats.refined += 1;
            } else {
                self.stats.not_exact += 1;
            }
            Ok(best)
        } else {
            self.stats.refused += 1;
            Err(error
                .or_else(|| unresolved(x, self.deadline))
                .unwrap_or_else(|| {
                    Refusal::new(
                        "numbers.divisor-not-separated",
                        "no finite defined enclosure within budget",
                    )
                }))
        }
    }
    /// Encloses a known-defined value at one working precision, without making
    /// a decision or changing statistics. A divisor containing zero requires a
    /// higher precision; square roots clip their arguments' nonnegative parts.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn enclose_at(&self, x: &Real, precision: u32) -> Result<Ball, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("enclose_at");
        // With enclosure reuse on, this evaluation reads and fills the
        // request's enclosure cache node by node; a record does not describe
        // that, so such a request encloses cold.
        if crate::ahead::engaged()
            && !crate::operation::enclosure_reuse_active()
            && x.rational_ref().is_none()
        {
            let key = crate::ahead::Key {
                question: crate::ahead::Question::EncloseAt(x.clone(), precision),
                policy: self.policy,
            };
            return crate::ahead::decide(&mut Unrecorded(self), key, |dec| {
                dec.0.enclose_at_cold(x, precision)
            })
            .0;
        }
        self.enclose_at_cold(x, precision)
    }
    /// The enclosure [`Self::enclose_at`] gives. A rational value is rounded
    /// by arithmetic alone: nothing is decided there, so nothing is charged.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn ball_at(&self, x: &Real, precision: u32) -> Result<Ball, Refusal> {
        match x.rational_ref() {
            Some(value) => Ok(Ball::from_rational(value, precision.max(1))),
            None => self.enclose_at(x, precision),
        }
    }
    fn enclose_at_cold(&self, x: &Real, precision: u32) -> Result<Ball, Refusal> {
        self.check_deadline()?;
        let precision = precision.max(1);
        let mut work = Work::unbounded_enclosure(precision, self.deadline);
        let result = evaluate(x, precision, &mut work, true).map_err(|error| match error {
            EvalError::Domain(refusal) | EvalError::Pending(refusal) => refusal,
            EvalError::Limit(code) => Refusal::new(code, "working-precision enclosure stopped"),
        });
        self.check_deadline()?;
        result
    }
    /// Encloses known-defined values at one working precision, sharing their
    /// expression evaluations within this batch. Arithmetic and cancellation
    /// use the same accounting as `enclose_at`; only completed values are reused.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn enclose_all_at(&self, values: &[&Real], precision: u32) -> Result<Vec<Ball>, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("enclose_all_at");
        if crate::ahead::engaged()
            && !crate::operation::enclosure_reuse_active()
            && values.iter().any(|x| x.rational_ref().is_none())
        {
            let key = crate::ahead::Key {
                question: crate::ahead::Question::EncloseAllAt(
                    values.iter().map(|&x| x.clone()).collect(),
                    precision,
                ),
                policy: self.policy,
            };
            return crate::ahead::decide(&mut Unrecorded(self), key, |dec| {
                dec.0.enclose_all_at_cold(values, precision)
            })
            .0;
        }
        self.enclose_all_at_cold(values, precision)
    }
    fn enclose_all_at_cold(&self, values: &[&Real], precision: u32) -> Result<Vec<Ball>, Refusal> {
        let precision = precision.max(1);
        let mut work = Work::unbounded_enclosure(precision, self.deadline);
        let mut nodes = HashMap::new();
        let mut rationals = HashMap::<&Rational, Rc<Ball>>::new();
        let mut results = Vec::with_capacity(values.len());
        for &value in values {
            self.check_deadline()?;
            let key = Arc::as_ptr(&value.node);
            let rational = value
                .node
                .fast_defined
                .then(|| value.rational_ref())
                .flatten();
            let ball = if let Some(known) = nodes.get(&key) {
                Rc::clone(known)
            } else if let Some(known) = rational.and_then(|r| rationals.get(r)) {
                nodes.insert(key, known.clone());
                known.clone()
            } else {
                let found = evaluate_cached(value, precision, &mut work, &mut nodes, true)
                    .map_err(|error| match error {
                        EvalError::Domain(refusal) | EvalError::Pending(refusal) => refusal,
                        EvalError::Limit(code) => {
                            Refusal::new(code, "working-precision enclosure stopped")
                        }
                    })?;
                if let Some(rational) = rational {
                    rationals.insert(rational, found.clone());
                }
                found
            };
            self.check_deadline()?;
            results.push(ball);
        }
        drop(nodes);
        drop(rationals);
        Ok(results.into_iter().map(Rc::unwrap_or_clone).collect())
    }
    /// Encloses a known-defined value under the caller's numeric limits.
    /// Unlike `enclose_at`, this charges proof work and rejects a requested
    /// working precision above the caller's policy. It creates no default policy.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn enclose_budgeted_at(&mut self, x: &Real, precision: u32) -> Result<Ball, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("enclose_budgeted_at");
        if crate::ahead::engaged()
            && !crate::operation::enclosure_reuse_active()
            && x.rational_ref().is_none()
        {
            let key = crate::ahead::Key {
                question: crate::ahead::Question::EncloseBudgetedAt(x.clone(), precision),
                policy: self.policy,
            };
            return crate::ahead::decide(self, key, |dec| {
                dec.enclose_budgeted_at_cold(x, precision)
            })
            .0;
        }
        self.enclose_budgeted_at_cold(x, precision)
    }
    fn enclose_budgeted_at_cold(&mut self, x: &Real, precision: u32) -> Result<Ball, Refusal> {
        self.stats.decisions += 1;
        let precision = precision.max(1);
        let policy = BudgetPolicy {
            max_precision_bits: precision.min(self.policy.max_precision_bits),
            max_work: self.policy.max_work,
        };
        let mut work = Work::new(policy, self.deadline);
        let result = (|| {
            self.check_deadline()?;
            if precision > self.policy.max_precision_bits {
                return Err(Refusal::new(
                    "numbers.precision-limit",
                    "requested working precision exceeds the caller's policy",
                ));
            }
            evaluate(x, precision, &mut work, true).map_err(|error| match error {
                EvalError::Domain(refusal) | EvalError::Pending(refusal) => refusal,
                EvalError::Limit(code) => Refusal::new(code, "working-precision enclosure stopped"),
            })
        })();
        self.account(&work);
        if self.expired() {
            self.stats.refused += 1;
            return Err(deadline());
        }
        match result {
            Ok(ball) => {
                self.stats.refined += 1;
                Ok(ball)
            }
            Err(error) => {
                self.stats.refused += 1;
                Err(error)
            }
        }
    }
    /// All real roots in increasing order, with exact rational roots and multiplicities.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn real_roots(&mut self, p: &UPoly) -> Outcome<Vec<RealRoot>> {
        self.real_roots_with_brackets(p, false)
    }

    /// Complete exact roots, allowing wider isolating brackets after a modular
    /// irrationality certificate. Ordinary queries retain their established
    /// reconstruction brackets and do not reuse these publication records.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn real_roots_with_coarse_brackets(&mut self, p: &UPoly) -> Outcome<Vec<RealRoot>> {
        self.real_roots_with_brackets(p, true)
    }

    /// The same root in a bracket no wider than `width`, inside this request's
    /// allowance and deadline.
    pub(crate) fn narrowed(
        &mut self,
        root: &crate::Algebraic,
        width: &Rational,
    ) -> Result<crate::Algebraic, Refusal> {
        let mut work = Work::new(self.policy, self.deadline);
        let result = root.refined_checked(width, &mut work);
        self.account(&work);
        if self.expired() {
            return Err(deadline());
        }
        result.map_err(|_| {
            Refusal::new(
                "numbers.budget-exhausted",
                "root isolation exhausted its budget",
            )
        })
    }

    #[cfg_attr(feature = "work-profile", track_caller)]
    fn real_roots_with_brackets(
        &mut self,
        p: &UPoly,
        coarse_brackets: bool,
    ) -> Outcome<Vec<RealRoot>> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("real_roots");
        self.stats.decisions += 1;
        if self.expired() {
            return self.refused(deadline());
        }
        if p.is_zero() {
            return self.refused(Refusal::new(
                "numbers.zero-polynomial",
                "every real number is a root",
            ));
        }
        let mut work = Work::new(self.policy, self.deadline);
        // Linear roots need only one rational division; memoize the nonlinear
        // isolation certificates that geometry predicates repeatedly request.
        let memoize = p.degree().is_some_and(|degree| degree > 1);
        let (cached, already_paid) = if memoize {
            if let Some(certificate) =
                crate::operation::root_list_proof(p, self.policy, coarse_brackets)
            {
                (Some(certificate), true)
            } else {
                (
                    self.root_cache
                        .get(p)
                        .filter(|cached| cached.coarse_brackets == coarse_brackets)
                        .cloned(),
                    false,
                )
            }
        } else {
            (None, false)
        };
        let cache_hit = cached.is_some();
        let result = match cached.as_ref() {
            // Certificate reuse must not change per-decision work or budgets.
            Some(cached) => {
                let reservation = if already_paid {
                    work.reuse_proof(cached.work)
                } else {
                    work.charge(cached.work)
                };
                reservation.map(|()| cached.roots.clone())
            }
            None => isolate(p, coarse_brackets, &mut work),
        };
        self.account(&work);
        if self.expired() {
            return self.refused(deadline());
        }
        match result {
            Ok(roots) => {
                if memoize {
                    let certificate = cached.unwrap_or_else(|| {
                        Arc::new(CachedRoots {
                            polynomial: Arc::new(p.clone()),
                            coarse_brackets,
                            roots: roots.clone(),
                            work: work.used,
                        })
                    });
                    if !cache_hit {
                        if !self.root_cache.contains_key(p) {
                            if self.root_cache.len() == ROOT_CACHE_ENTRIES {
                                let oldest = self.root_cache_order.pop_front().unwrap();
                                self.root_cache.remove(oldest.as_ref());
                            }
                            self.root_cache_order
                                .push_back(certificate.polynomial.clone());
                        }
                        self.root_cache
                            .insert(certificate.polynomial.clone(), certificate.clone());
                        if self.expired() {
                            return self.refused(deadline());
                        }
                    }
                    if !already_paid {
                        crate::operation::record_root_list_proof(
                            &certificate.polynomial,
                            self.policy,
                            coarse_brackets,
                            &certificate,
                        );
                    }
                }
                self.stats.exact += 1;
                Outcome::Proven(roots)
            }
            Err(_) => self.refused(Refusal::new(
                "numbers.budget-exhausted",
                "root isolation exhausted its budget",
            )),
        }
    }
    /// Eliminates one variable under the same work and deadline limits as
    /// coordinate projection in a polynomial system.
    pub fn rational_resultant(
        &mut self,
        left: &MPoly,
        right: &MPoly,
        axis: usize,
    ) -> Result<MPoly, Refusal> {
        let mut work = Work::new(self.policy, self.deadline);
        let result = work
            .mpoly(left, right)
            .and_then(|()| left.resultant_checked(right, axis, &|| work.check_deadline()));
        self.account(&work);
        self.check_deadline()?;
        result.map_err(|code| Refusal::new(code, "rational resultant construction stopped"))
    }

    /// Certifies a unique nonsingular root or absence of roots in a closed box.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn certify_root(
        &mut self,
        system: &Arc<PolySystem>,
        candidate: &RootBox,
    ) -> Outcome<BoxRoots> {
        self.certify_root_between(
            system,
            candidate,
            64u32.min(self.policy.max_precision_bits),
            self.policy.max_precision_bits,
            false,
        )
    }
    /// Attempts root certification at one working precision without escalation.
    ///
    /// An inconclusive box still refuses; it is never an empty-box certificate.
    /// All work remains charged to this decider and its enclosing request.
    /// A requested precision above the caller's policy refuses before arithmetic.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn certify_root_at(
        &mut self,
        system: &Arc<PolySystem>,
        candidate: &RootBox,
        precision: u32,
    ) -> Outcome<BoxRoots> {
        let precision = precision.max(1);
        self.certify_root_between(system, candidate, precision, precision, false)
    }

    #[cfg_attr(feature = "work-profile", track_caller)]
    pub(crate) fn certify_root_scaled_at(
        &mut self,
        system: &Arc<PolySystem>,
        candidate: &RootBox,
        precision: u32,
    ) -> Outcome<BoxRoots> {
        let precision = precision.max(1);
        self.certify_root_between(system, candidate, precision, precision, true)
    }

    /// Reconstructs a certified rational-system coordinate as an algebraic value.
    ///
    /// The projection must have exactly one real root in the coordinate's
    /// original closed box. Unsupported or inconclusive selection returns
    /// `None`; no overlap or separation-bound coincidence selects a root.
    /// Projection, isolation and exact selection share this request's allowance.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn reconstruct_coordinate(
        &mut self,
        root: &crate::IsolatedRoot,
        axis: usize,
    ) -> Result<Option<Real>, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("reconstruct_coordinate");
        assert!(axis < root.root_box().dimension());
        self.stats.decisions += 1;
        self.check_deadline()?;
        let answer = (|| {
            let mut work = Work::new(self.policy, self.deadline);
            let projection = system::coordinate_polynomial(root.system(), axis, true, &mut work);
            self.account(&work);
            self.check_deadline()?;
            let Some(projection) = projection
                .map_err(|code| Refusal::new(code, "certified coordinate projection stopped"))?
            else {
                return Ok(None);
            };
            let roots = match self.real_roots(&projection) {
                Outcome::Proven(roots) => roots,
                Outcome::Refused(error) => return Err(error),
                Outcome::NotExact(error) => return Err(Refusal::from(error)),
                Outcome::ProvenCoincident(_) => return Ok(None),
            };
            self.select_coordinate(
                root,
                axis,
                roots
                    .into_iter()
                    .map(|root| Real::from_algebraic(root.value)),
            )
        })();
        match &answer {
            Ok(Some(_)) => self.stats.exact += 1,
            Err(_) => self.stats.refused += 1,
            Ok(None) => {}
        }
        answer
    }

    fn select_coordinate(
        &mut self,
        root: &crate::IsolatedRoot,
        axis: usize,
        candidates: impl IntoIterator<Item = Real>,
    ) -> Result<Option<Real>, Refusal> {
        fn boundary(
            dec: &mut Decider,
            value: &Real,
            bound: &Real,
        ) -> Result<Option<Sign>, Refusal> {
            match dec.sign(&(value - bound)) {
                Outcome::Proven(StrictSign::Negative) => Ok(Some(Sign::Negative)),
                Outcome::Proven(StrictSign::Positive) => Ok(Some(Sign::Positive)),
                Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => {
                    Ok(Some(Sign::Zero))
                }
                Outcome::ProvenCoincident(_) => Ok(None),
                Outcome::Refused(error) => Err(error),
                Outcome::NotExact(error) => Err(Refusal::from(error)),
            }
        }
        let lower = &root.root_box().lo()[axis];
        let upper = &root.root_box().hi()[axis];
        let mut bounds = None;
        let mut selected = None;
        for value in candidates {
            self.check_deadline()?;
            if let Some(value) = value.rational_ref() {
                if value < lower {
                    continue;
                }
                if value > upper {
                    break;
                }
            } else {
                let bounds = bounds
                    .get_or_insert_with(|| [Real::from(lower.clone()), Real::from(upper.clone())]);
                let Some(low) = boundary(self, &value, &bounds[0])? else {
                    return Ok(None);
                };
                if low == Sign::Negative {
                    continue;
                }
                let Some(high) = boundary(self, &value, &bounds[1])? else {
                    return Ok(None);
                };
                if high == Sign::Positive {
                    break;
                }
            }
            if selected.replace(value).is_some() {
                return Ok(None);
            }
        }
        Ok(selected)
    }

    #[cfg_attr(feature = "work-profile", track_caller)]
    pub(crate) fn reconstruct_coordinates_in_field(
        &mut self,
        root: &crate::IsolatedRoot,
        axes: &[usize],
        constants: &[Real],
    ) -> Result<Option<Vec<Real>>, Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("reconstruct_coordinates_field");
        let original_variables = root.system().dimension() - constants.len();
        assert!(axes.iter().all(|axis| *axis < original_variables));
        self.stats.decisions += 1;
        self.check_deadline()?;
        let answer = (|| {
            let mut work = Work::new(self.policy, self.deadline);
            let projection =
                system::coordinate_field_projection(root.system(), original_variables, &mut work);
            self.account(&work);
            self.check_deadline()?;
            let Some(projection) = projection.map_err(|code| {
                Refusal::new(code, "scalar coefficient-field projection stopped")
            })?
            else {
                return Ok(None);
            };
            let mut values: Vec<Option<std::borrow::Cow<'_, Real>>> = (0..original_variables)
                .map(|_| None)
                .chain(
                    constants
                        .iter()
                        .map(|value| Some(std::borrow::Cow::Borrowed(value))),
                )
                .collect();
            let source = projection.polynomial.into_terms();
            let mut terms = Vec::with_capacity(source.len());
            for (monomial, coefficient) in source {
                let value = self.projection_term(
                    coefficient,
                    &monomial.exponents()[original_variables..],
                    &values[original_variables..],
                )?;
                terms.push((vec![monomial.exponents()[projection.axis]], value));
            }
            let polynomial = crate::RealPoly::from_terms(1, terms);
            let separated = self.stats.coincident_separation;
            let Some(degree) = polynomial.total_degree(self)? else {
                return Ok(None);
            };
            if degree == 0 || self.stats.coincident_separation != separated {
                return Ok(None);
            }
            let candidates = polynomial.real_roots(self)?;
            if self.stats.coincident_separation != separated {
                return Ok(None);
            }
            let Some(value) = self.select_coordinate(root, projection.axis, candidates)? else {
                return Ok(None);
            };
            values[projection.axis] = Some(std::borrow::Cow::Owned(value));
            for (axis, definition) in projection.definitions.into_iter().rev() {
                let mut value = Real::from(0_i64);
                for (monomial, coefficient) in definition.into_terms() {
                    value =
                        value + self.projection_term(coefficient, monomial.exponents(), &values)?;
                }
                values[axis] = Some(std::borrow::Cow::Owned(value));
            }
            // The selected scalar is unique in its certified coordinate box.
            // Every other original unknown is an exact function of it and of
            // the already-selected coefficients, not a separately chosen root.
            Ok(Some(
                axes.iter()
                    .map(|axis| {
                        values[*axis]
                            .as_ref()
                            .expect("all original unknowns reconstructed")
                            .as_ref()
                            .clone()
                    })
                    .collect(),
            ))
        })();
        match &answer {
            Ok(Some(_)) => self.stats.exact += 1,
            Err(_) => self.stats.refused += 1,
            Ok(None) => {}
        }
        answer
    }

    fn projection_term(
        &mut self,
        coefficient: Rational,
        powers: &[u32],
        values: &[Option<std::borrow::Cow<'_, Real>>],
    ) -> Result<Real, Refusal> {
        assert_eq!(powers.len(), values.len());
        self.charge_work(1)?;
        let mut value = Real::from(coefficient);
        for (power, input) in powers.iter().zip(values) {
            if *power != 0 {
                let input = input.as_ref().ok_or_else(|| {
                    Refusal::new(
                        "numbers.coordinate-definition-unproven",
                        "functional coordinate reconstruction has an unresolved dependency",
                    )
                })?;
                self.charge_work(u64::from(*power).saturating_add(1))?;
                value = value * input.as_ref().pow_u32(*power);
            }
        }
        Ok(value)
    }

    #[cfg_attr(feature = "work-profile", track_caller)]
    fn certify_root_between(
        &mut self,
        system: &Arc<PolySystem>,
        candidate: &RootBox,
        mut precision: u32,
        ceiling: u32,
        box_scaled: bool,
    ) -> Outcome<BoxRoots> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("certify_root");
        assert_eq!(system.dimension(), candidate.dimension());
        self.stats.decisions += 1;
        if self.expired() {
            return self.refused(deadline());
        }
        if ceiling > self.policy.max_precision_bits {
            return self.refused(Refusal::new(
                "numbers.precision-limit",
                "requested working precision exceeds the caller's policy",
            ));
        }
        let mut work = Work::new(self.policy, self.deadline);
        let mut answer = None;
        while precision != 0 {
            match system::certify(system, candidate, precision, box_scaled, &mut work) {
                Ok(Some(v)) => {
                    answer = Some(v);
                    break;
                }
                Ok(None) => {}
                Err(_) => break,
            }
            if precision == ceiling {
                break;
            }
            precision = precision.saturating_mul(2).min(ceiling);
        }
        self.account(&work);
        if self.expired() {
            return self.refused(deadline());
        }
        match answer {
            Some(v) => {
                self.stats.exact += 1;
                Outcome::Proven(v)
            }
            None => self.refused(Refusal::new(
                "numbers.root-not-certified",
                "neither a unique nonsingular root nor an empty box was certified",
            )),
        }
    }
    /// Counts a fact-based decision made by another piece.
    pub fn note_fact_decision(&mut self) {
        self.stats.decisions += 1;
        self.stats.coincident_fact += 1;
    }
    /// Cumulative statistics.
    pub fn stats(&self) -> &DecisionStats {
        &self.stats
    }
    /// Takes and resets all statistics, retaining policy and deadline.
    pub fn take_stats(&mut self) -> DecisionStats {
        std::mem::take(&mut self.stats)
    }
    /// Charges `units` of exact work done outside a decision, such as a
    /// caller's own predicate loop, to the operation allowance and to
    /// `stats.work`, then checks the deadline. Refuses with
    /// `numbers.operation-budget` once the allowance is spent and with
    /// `numbers.deadline` once the deadline passes.
    pub fn charge_work(&mut self, units: u64) -> Result<(), Refusal> {
        self.debit_work(units)?;
        self.check_deadline()
    }

    /// Runs `step` and charges the ball and rational arithmetic it counted,
    /// at the decider's prices, to this request as proof work. Without it
    /// that arithmetic stays in [`crate::OperationWork::uncharged`] and is
    /// charged to nothing ("The count the number types keep" in
    /// `operation.rs`). Use it for arithmetic a required proof runs outside
    /// a decision. What is charged leaves that count, so `used + refunded +
    /// uncharged` still counts it once. Decisions inside the step charge
    /// themselves as usual and are not counted again.
    ///
    /// The step runs before its price is known, so keep each step small. A
    /// charge that does not fit refuses as [`Self::charge_work`] does, and the
    /// step's arithmetic then stays counted as uncharged.
    pub fn charge_counted<T>(&mut self, step: impl FnOnce(&Self) -> T) -> Result<T, Refusal> {
        let before = crate::operation::uncharged();
        let value = step(self);
        let counted = crate::operation::uncharged().wrapping_sub(before);
        // A reservation inside the step can take off more than it counted.
        let counted = if counted > u64::MAX / 2 { 0 } else { counted };
        self.charge_work(counted)?;
        crate::operation::reserved_arithmetic(counted);
        Ok(value)
    }

    /// Whether `charge_work(units)` fits, including its one operation
    /// checkpoint. Does not debit the request or mark its budget exhausted.
    pub fn can_charge_work(&self, units: u64) -> bool {
        self.exact_work_remaining
            .is_none_or(|remaining| units <= remaining)
            && crate::operation::work_fits(units.saturating_add(1))
    }

    /// Checks a fixed-price operation and its checkpoint together. A
    /// refused preflight marks the exhausted allowance but spends no work.
    pub fn check_work(&mut self, units: u64) -> Result<(), Refusal> {
        if self.exact_work_remaining.is_some_and(|left| units > left) {
            return self.debit_work(units); // refuses without a debit
        }
        let required = units.saturating_add(1);
        if !crate::operation::work_fits(required) {
            // Record the *refused* reservation for replay. Reserving only
            // `units` here could spend them without running the operation.
            crate::operation::charge(required);
            return Err(deadline());
        }
        self.check_deadline_if_set()
    }

    /// Checks that `units` fit what is left, and charges nothing. It is for
    /// the least a step can cost, asked before a setup that has to run
    /// before the step's own charge is known. Where the units do not fit,
    /// the refusal is the one their charge makes, and that charge takes
    /// nothing either. So the request has spent the same whether the setup
    /// had been done before or not.
    pub fn check_work_at_least(&mut self, units: u64) -> Result<(), Refusal> {
        if self
            .exact_work_remaining
            .is_some_and(|remaining| units > remaining)
            || !crate::operation::work_fits(units)
        {
            return self.charge_work(units);
        }
        self.check_deadline_if_set()
    }

    /// Charges visited index cells or candidates. The allowance charge checks
    /// cancellation itself. Read the clock only when a deadline was set.
    pub fn charge_traversal(&mut self, visits: u64) -> Result<(), Refusal> {
        self.debit_work(visits)?;
        self.check_deadline_if_set()
    }

    fn debit_work(&mut self, units: u64) -> Result<(), Refusal> {
        if self
            .exact_work_remaining
            .is_some_and(|remaining| units > remaining)
        {
            return Err(Refusal::new(
                "numbers.budget-exhausted",
                "exact geometric proof arithmetic stopped",
            ));
        }
        if crate::operation::charge(units) {
            return Err(deadline());
        }
        self.debit_exact_work(units);
        self.stats.work = self.stats.work.saturating_add(units);
        Ok(())
    }
    /// Refuses work, including a decision in progress, once its deadline passes.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn check_deadline(&self) -> Result<(), Refusal> {
        #[cfg(feature = "work-profile")]
        let _span = crate::profile::Span::enter("check_deadline");
        #[cfg(any(test, feature = "test-deadline"))]
        test_deadline::checkpoint(test_deadline::Point::Enclosure);
        if self.expired() {
            Err(deadline())
        } else {
            Ok(())
        }
    }

    /// Checks the wall-clock deadline without charging operation work.
    #[cfg_attr(feature = "work-profile", track_caller)]
    pub fn check_deadline_if_set(&self) -> Result<(), Refusal> {
        let Some(limit) = self.deadline else {
            return Ok(());
        };
        #[cfg(any(test, feature = "test-deadline"))]
        test_deadline::checkpoint(test_deadline::Point::Enclosure);
        if deadline_passed(limit) {
            Err(deadline())
        } else {
            Ok(())
        }
    }

    /// Reserves the existing exact-arithmetic cost before a producer performs
    /// rational addition or multiplication outside the numeric decision layer.
    /// This uses the caller's current operation allowance and per-decision cap.
    ///
    /// For a caller that runs the [`Rational`] operation itself, next. That
    /// operation counts itself when it runs, so a reservation that succeeds
    /// takes its price off [`crate::OperationWork::uncharged`], and what was
    /// charged is not counted a second time. A caller whose arithmetic will
    /// not count itself reserves with [`Self::reserve_uncounted_arithmetic`].
    pub fn reserve_exact_arithmetic(
        &mut self,
        a: &Rational,
        b: &Rational,
        multiply: bool,
    ) -> Result<(), Refusal> {
        self.reserve(a, b, multiply, true)
    }

    /// Adds exact rationals within the current work allowance.
    pub fn exact_add(&mut self, a: &Rational, b: &Rational) -> Result<Rational, Refusal> {
        if a.is_zero() || b.is_zero() {
            let value = if a.is_zero() { b } else { a };
            self.reserve_rational_copy(value)?;
            return Ok(value.clone());
        }
        self.reserve_exact_arithmetic(a, b, false)?;
        Ok(a + b)
    }

    /// Subtracts exact rationals within the current work allowance.
    pub fn exact_sub(&mut self, a: &Rational, b: &Rational) -> Result<Rational, Refusal> {
        if self.exact_eq(a, b)? {
            self.check_deadline_if_set()?;
            return Ok(Rational::zero());
        }
        if a.is_zero() {
            self.reserve_rational_copy(b)?;
            return Ok(-b);
        }
        if b.is_zero() {
            self.reserve_rational_copy(a)?;
            return Ok(a.clone());
        }
        self.reserve_exact_arithmetic(a, b, false)?;
        Ok(a - b)
    }

    /// Multiplies exact rationals within the current work allowance.
    pub fn exact_mul(&mut self, a: &Rational, b: &Rational) -> Result<Rational, Refusal> {
        if a.is_zero() || b.is_zero() {
            self.check_deadline_if_set()?;
            return Ok(Rational::zero());
        }
        let one = Rational::one();
        if a == &one || b == &one {
            let value = if a == &one { b } else { a };
            self.reserve_rational_copy(value)?;
            return Ok(value.clone());
        }
        self.reserve_exact_arithmetic(a, b, true)?;
        Ok(a * b)
    }

    /// Divides by a nonzero rational within the current work allowance.
    pub fn exact_div(&mut self, a: &Rational, b: &Rational) -> Result<Rational, Refusal> {
        let one = Rational::one();
        if a.is_zero() && !b.is_zero() {
            self.check_deadline_if_set()?;
            return Ok(Rational::zero());
        }
        if b == &one {
            self.reserve_rational_copy(a)?;
            return Ok(a.clone());
        }
        if !b.is_zero() && self.exact_eq(a, b)? {
            self.check_deadline_if_set()?;
            return Ok(one);
        }
        self.reserve_exact_arithmetic(a, b, true)?;
        Ok(a / b)
    }

    /// Compares two rationals, reserving any cross-products before computing them.
    pub fn exact_cmp(&mut self, a: &Rational, b: &Rational) -> Result<std::cmp::Ordering, Refusal> {
        let sign = a.sign().cmp(&b.sign());
        if !sign.is_eq() {
            self.charge_work(1)?;
            return Ok(sign);
        }
        if self.exact_integer_eq(a.denominator(), b.denominator())? {
            let limbs = a.numerator().bit_length().div_ceil(64);
            if a.numerator().bit_length() == b.numerator().bit_length() && limbs > 1 {
                self.reserve_numeric_work(|work| work.charge(limbs))?;
            }
            return Ok(a.numerator().cmp(b.numerator()));
        }
        self.reserve_uncounted_arithmetic(a, b, true)?;
        self.reserve_uncounted_arithmetic(a, b, true)?;
        Ok(a.cmp(b))
    }

    /// Finds the first knot above the parameter using charged comparisons.
    pub fn exact_knot_upper_bound(
        &mut self,
        knots: &[Rational],
        t: &Rational,
    ) -> Result<usize, Refusal> {
        let (mut lo, mut hi) = (0, knots.len());
        while lo < hi {
            self.reserve_exact_steps(1)?;
            let mid = lo + (hi - lo) / 2;
            if self.exact_cmp(&knots[mid], t)?.is_gt() {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        Ok(lo)
    }

    /// Copies an exact rational after reserving its limb work.
    pub fn exact_clone(&mut self, value: &Rational) -> Result<Rational, Refusal> {
        self.reserve_rational_copies([value])?;
        Ok(value.clone())
    }

    /// Reserves limb work for a batch of rational copies.
    pub fn reserve_rational_copies<'a>(
        &mut self,
        values: impl IntoIterator<Item = &'a Rational>,
    ) -> Result<(), Refusal> {
        let limbs = values
            .into_iter()
            .map(Rational::limbs)
            .filter(|&limbs| limbs > 2)
            .fold(0u64, u64::saturating_add);
        if limbs == 0 {
            return self.check_deadline_if_set();
        }
        self.reserve_numeric_work(|work| work.charge(limbs))
    }

    /// Compares canonical rationals with a reservation for wide integer scans.
    pub fn exact_eq(&mut self, a: &Rational, b: &Rational) -> Result<bool, Refusal> {
        Ok(self.exact_integer_eq(a.numerator(), b.numerator())?
            && self.exact_integer_eq(a.denominator(), b.denominator())?)
    }

    fn exact_integer_eq(
        &mut self,
        a: &crate::Integer,
        b: &crate::Integer,
    ) -> Result<bool, Refusal> {
        if std::ptr::eq(a, b) {
            return Ok(true);
        }
        if a.sign() != b.sign() || a.bit_length() != b.bit_length() {
            return Ok(false);
        }
        let limbs = a.bit_length().div_ceil(64);
        if limbs > 1 {
            self.reserve_numeric_work(|work| work.charge(limbs))?;
        }
        Ok(a == b)
    }

    /// Returns a rational square root when both reduced components are squares.
    pub fn exact_rational_sqrt(&mut self, value: &Rational) -> Result<Option<Rational>, Refusal> {
        if value.sign() == Sign::Negative {
            return Ok(None);
        }
        let limbs = value.limbs();
        self.reserve_numeric_work(|work| work.charge(limbs.saturating_mul(limbs)))?;
        let n = value.numerator().0.sqrt();
        let d = value.denominator().0.sqrt();
        if &n * &n != value.numerator().0 || &d * &d != value.denominator().0 {
            return Ok(None);
        }
        Ok(Some(Rational {
            n: crate::Integer(n),
            d: crate::Integer(d),
        }))
    }

    pub(crate) fn reserve_rational_copy(&mut self, value: &Rational) -> Result<(), Refusal> {
        self.reserve_numeric_work(|work| work.charge(value.limbs()))
    }

    /// Rounds a rational to a binary enclosure within the current allowance.
    pub fn exact_ball(&mut self, value: &Rational, precision: u32) -> Result<Ball, Refusal> {
        let precision = precision.max(1);
        self.reserve_numeric_work(|work| {
            work.ball(precision, true)?;
            work.exact(value, value, true)
        })?;
        Ok(Ball::from_rational(value, precision))
    }

    /// Converts the exact midpoint after reserving its expanded dyadic size.
    pub fn exact_ball_mid(&mut self, value: &Ball) -> Result<Rational, Refusal> {
        self.reserve_numeric_work(|work| work.charge(value.expanded_mid_bits().div_ceil(64)))?;
        Ok(value.mid())
    }

    /// Encloses a square root within the current allowance.
    pub fn exact_ball_sqrt(&mut self, value: &Ball) -> Result<Option<Ball>, Refusal> {
        let precision = value.precision();
        let bits = value
            .expanded_endpoint_bits()
            .saturating_add(u64::from(precision).saturating_mul(2));
        let limbs = bits.div_ceil(64);
        self.reserve_numeric_work(|work| {
            work.ball(precision, true)?;
            work.charge(limbs.saturating_mul(limbs).saturating_mul(4))
        })?;
        crate::operation::reserved_arithmetic(ball_cost(precision, true).saturating_add(1));
        Ok(value.sqrt())
    }

    /// Reserves fixed-cost entries before an exact algorithm visits or allocates
    /// them. Operand-dependent arithmetic is reserved separately.
    pub fn reserve_exact_steps(&mut self, count: u64) -> Result<(), Refusal> {
        self.reserve_numeric_work(|work| work.charge(count))
    }

    fn reserve_numeric_work(
        &mut self,
        reserve: impl FnOnce(&mut Work) -> Result<(), &'static str>,
    ) -> Result<(), Refusal> {
        let mut work = Work::new(self.exact_work_policy(), self.deadline);
        let result = reserve(&mut work);
        self.account(&work);
        result.map_err(|code| Refusal::new(code, "exact geometric proof arithmetic stopped"))
    }

    /// The same charge as [`Self::reserve_exact_arithmetic`], for exact
    /// arithmetic that does not count itself when it runs, so nothing is
    /// taken off [`crate::OperationWork::uncharged`]:
    ///
    /// - an operation of a [`Real`], which runs when the value's rational
    ///   form is first read, inside the value's own memo;
    /// - a comparison or an equality test of two rationals, which
    ///   cross-multiplies inside the comparison;
    /// - a shift by a power of two, a floor, a ceiling or a larger-of;
    /// - arithmetic on integers done directly.
    ///
    /// The count has no price for any of these, and taking the reservation
    /// off it would leave the count short by what was charged.
    pub fn reserve_uncounted_arithmetic(
        &mut self,
        a: &Rational,
        b: &Rational,
        multiply: bool,
    ) -> Result<(), Refusal> {
        self.reserve(a, b, multiply, false)
    }

    fn reserve(
        &mut self,
        a: &Rational,
        b: &Rational,
        multiply: bool,
        counts_itself: bool,
    ) -> Result<(), Refusal> {
        let mut work = Work::new(self.exact_work_policy(), self.deadline);
        let result = work.exact(a, b, multiply);
        self.account(&work);
        drop(work);
        if result.is_ok() && counts_itself {
            // The caller's operation counts itself when it runs. It is paid
            // for here: the limb rule, and the unit of the deadline check.
            crate::operation::reserved_arithmetic(exact_cost(a, b, multiply).saturating_add(1));
        }
        result.map_err(|code| Refusal::new(code, "exact geometric proof arithmetic stopped"))
    }
    fn expired(&self) -> bool {
        crate::operation::charge(1) || self.deadline.is_some_and(deadline_passed)
    }
    fn refused<T>(&mut self, r: Refusal) -> Outcome<T> {
        self.stats.refused += 1;
        Outcome::Refused(r)
    }
    fn account(&mut self, w: &Work) {
        self.debit_exact_work(w.used);
        self.stats.work = self.stats.work.saturating_add(w.used);
        self.stats.max_bits = self.stats.max_bits.max(w.bits);
    }
    fn sign_inner(&mut self, x: &Real, work: &mut Work) -> Outcome<StrictSign> {
        let mut stopped = work.charge(1).err();
        if stopped.is_none()
            && x.node.fast_defined
            && let Some(s) = x.approx().sign()
        {
            self.stats.filter += 1;
            return Outcome::Proven(s);
        }
        if stopped.is_none()
            && x.node.fast_defined
            && let Expr::Algebraic(value) = &x.node.expr
            && let AlgebraicRepr::Root(root) = &value.repr
        {
            // The root lies strictly inside its certified interval. A zero
            // endpoint still proves a strict sign without changing its enclosure.
            let sign = if root.lo.sign() != Sign::Negative {
                Some(StrictSign::Positive)
            } else if root.hi.sign() != Sign::Positive {
                Some(StrictSign::Negative)
            } else {
                None
            };
            if let Some(sign) = sign {
                self.stats.exact += 1;
                return Outcome::Proven(sign);
            }
        }
        if stopped.is_none()
            && let Some(r) = x.rational_ref()
        {
            if let Some(refusal) = unresolved(x, self.deadline)
                && (refusal.code == "numbers.division-by-zero"
                    || refusal.code == "numbers.sqrt-of-negative")
            {
                return Outcome::Refused(refusal);
            }
            if work.exact(r, &Rational::zero(), false).is_ok() {
                match r.sign() {
                    Sign::Zero => return coincident(ZeroProof::ExactArithmetic),
                    Sign::Negative => {
                        self.stats.exact += 1;
                        return Outcome::Proven(StrictSign::Negative);
                    }
                    Sign::Positive => {
                        self.stats.exact += 1;
                        return Outcome::Proven(StrictSign::Positive);
                    }
                }
            } else {
                stopped = Some("numbers.budget-exhausted");
            }
        }
        // A singleton certificate is sufficient once its entire definition
        // is known valid; an undefined factor must never disappear into zero.
        if stopped.is_none()
            && x.node.fast_defined
            && x.node.coarse_ref().is_some_and(Ball::is_exact_zero)
        {
            return coincident(ZeroProof::Algebraic);
        }
        // Only the new rational joint-system producer opts into this route.
        // Its already-defined expressions need no refinement to use the
        // certified equations. Legacy provenance keeps its existing order.
        let mut tried_identity = false;
        if stopped.is_none() && x.node.fast_defined && x.node.identity_atoms & 8 != 0 {
            tried_identity = true;
            match crate::identity::rational(x, work) {
                Ok(Some(value)) => match value.sign() {
                    Sign::Zero => return coincident(ZeroProof::Algebraic),
                    Sign::Negative => {
                        self.stats.exact += 1;
                        return Outcome::Proven(StrictSign::Negative);
                    }
                    Sign::Positive => {
                        self.stats.exact += 1;
                        return Outcome::Proven(StrictSign::Positive);
                    }
                },
                Ok(None) => {}
                Err(code) => stopped = Some(code),
            }
        }
        let mut best = x.node.coarse_ref().cloned();
        let mut defined = x.node.fast_defined;
        let mut pending = None;
        // Bounds and exact identities are independent of interval precision.
        let mut separation = None;
        let mut tried_exact = false;
        let mut p = 64u32.min(work.policy.max_precision_bits);
        while stopped.is_none() {
            if p == 0 {
                stopped = Some("numbers.precision-limit");
                break;
            }
            match evaluate(x, p, work, false) {
                Ok(b) => {
                    defined = true;
                    #[cfg(feature = "work-profile")]
                    crate::profile::first_enclosure();
                    best = Some(tighter(best, b.clone()));
                    pending = None;
                    if best.as_ref().is_some_and(Ball::is_exact_zero) {
                        return coincident(ZeroProof::Algebraic);
                    }
                    if let Some(s) = b.sign() {
                        self.stats.refined += 1;
                        return Outcome::Proven(s);
                    }
                    if !tried_exact {
                        tried_exact = true;
                        let exact = (if tried_identity {
                            Ok(None)
                        } else {
                            crate::identity::rational(x, work)
                        })
                        .and_then(|value| match value {
                            Some(value) => Ok(Some(value.sign())),
                            None => crate::tower::sign(x, work).and_then(|sign| match sign {
                                Some(s) => Ok(Some(s)),
                                None => {
                                    crate::quadratic::sign(x, work).and_then(|sign| match sign {
                                        Some(s) => Ok(Some(s)),
                                        None => {
                                            crate::generator::rational(x, work).and_then(
                                                |r| match r {
                                                    Some(r) => Ok(Some(r.sign())),
                                                    None => field_sign(x, work),
                                                },
                                            )
                                        }
                                    })
                                }
                            }),
                        });
                        match exact {
                            Ok(Some(Sign::Zero)) => return coincident(ZeroProof::Algebraic),
                            Ok(Some(s)) => {
                                self.stats.exact += 1;
                                return Outcome::Proven(if s == Sign::Negative {
                                    StrictSign::Negative
                                } else {
                                    StrictSign::Positive
                                });
                            }
                            Ok(None) | Err(_) => {}
                        }
                    }
                    if separation.is_none() {
                        // A failed reservation spends no work. Keep the work
                        // already performed, but never retry a failed attempt.
                        separation = Some(separation_bound(x, work).unwrap_or(None));
                    }
                    if separation
                        .as_ref()
                        .and_then(Option::as_ref)
                        .is_some_and(|bound| b.magnitude() < *bound)
                    {
                        return coincident(ZeroProof::SeparationBound);
                    }
                }
                Err(EvalError::Domain(r)) => return Outcome::Refused(r),
                Err(EvalError::Pending(r)) => pending = Some(r),
                Err(EvalError::Limit(code)) => {
                    stopped = Some(code);
                    break;
                }
            }
            if p == work.policy.max_precision_bits {
                stopped = Some("numbers.precision-limit");
                break;
            }
            p = p.saturating_mul(2).min(work.policy.max_precision_bits);
        }
        if !defined {
            return Outcome::Refused(
                pending
                    .or_else(|| unresolved(x, self.deadline))
                    .unwrap_or_else(|| {
                        Refusal::new(
                            "numbers.divisor-not-separated",
                            "definedness was not established",
                        )
                    }),
            );
        }
        if let Some(b) = best {
            Outcome::NotExact(NotExact {
                bound: b.magnitude(),
                code: stopped.unwrap_or("numbers.budget-exhausted"),
                detail: "certified enclosure retained at the first exhausted limit".into(),
            })
        } else {
            Outcome::Refused(
                pending
                    .or_else(|| unresolved(x, self.deadline))
                    .unwrap_or_else(|| {
                        Refusal::new(
                            "numbers.divisor-not-separated",
                            "no finite enclosure within budget",
                        )
                    }),
            )
        }
    }
}
fn deadline() -> Refusal {
    if crate::operation::exhausted() {
        return Refusal::new(
            "numbers.operation-budget",
            "operation work allowance exhausted",
        );
    }
    Refusal::new("numbers.deadline", "operation deadline passed")
}
fn coincident<T>(proof: ZeroProof) -> Outcome<T> {
    Outcome::ProvenCoincident(Coincidence { proof })
}
fn tighter(old: Option<Ball>, b: Ball) -> Ball {
    match old {
        Some(a) if a.rad() < b.rad() => a,
        _ => b,
    }
}

// Logical arithmetic costs. A rational's size includes numerator and denominator
// limbs. Ball add/sub cost 4L, multiply/divide/sqrt cost 8L^2, L=ceil(p/64).
// Polynomial division/GCD reserve dense coefficient-operation bounds before
// invoking exact routines. These conservative reservations are deterministic;
// failed reservations spend no work. Construction-time caches spend no decision
// budget and a cached interval decision costs one interval operation.
// Refinement memoizes successful evaluations of shared expression nodes at one
// precision, and annihilator construction memoizes their exact polynomials.
// Cache hits do no arithmetic work; errors are never cached. Node addresses are
// used only for lookups, never iteration or a numeric decision.
pub(crate) struct Work {
    pub policy: BudgetPolicy,
    deadline: Option<Instant>,
    pub used: u64,
    pub bits: u32,
    reuse_complete_enclosure: bool,
    // A decision charges its own arithmetic, so the number types do not count
    // it a second time while this account is open (`count_arithmetic`).
    _charged_here: crate::operation::Uncounted,
}
impl Work {
    pub fn new(policy: BudgetPolicy, deadline: Option<Instant>) -> Self {
        Self {
            policy,
            deadline,
            used: 0,
            bits: 0,
            reuse_complete_enclosure: false,
            _charged_here: crate::operation::Uncounted::enter(),
        }
    }
    fn unbounded_enclosure(precision: u32, deadline: Option<Instant>) -> Self {
        Self {
            reuse_complete_enclosure: true,
            ..Self::new(
                BudgetPolicy {
                    max_precision_bits: precision,
                    max_work: u64::MAX,
                },
                deadline,
            )
        }
    }
    /// A decision's accounting, resumed part-way for a replay (`ahead.rs`).
    pub(crate) fn resume(policy: BudgetPolicy, used: u64) -> Self {
        Self {
            policy,
            deadline: None,
            used,
            bits: 0,
            reuse_complete_enclosure: false,
            _charged_here: crate::operation::Uncounted::enter(),
        }
    }
    /// Takes over recorded cold arithmetic: its request work and its decision
    /// work, as one amount each. The caller has checked that both fit.
    pub(crate) fn adopt(&mut self, ops: u64, used: u64) {
        crate::operation::charge(ops);
        self.used += used;
    }
    pub fn check_deadline(&self) -> Result<(), &'static str> {
        #[cfg(any(test, feature = "test-deadline"))]
        test_deadline::checkpoint(test_deadline::Point::Work);
        if crate::operation::charge(1) {
            Err("numbers.operation-budget")
        } else if self.deadline.is_some_and(deadline_passed) {
            Err("numbers.deadline")
        } else {
            Ok(())
        }
    }
    pub fn charge(&mut self, n: u64) -> Result<(), &'static str> {
        self.check_deadline()?;
        if n > self.policy.max_work.saturating_sub(self.used) {
            Err("numbers.budget-exhausted")
        } else {
            if crate::operation::charge(n) {
                return Err("numbers.operation-budget");
            }
            self.used += n;
            Ok(())
        }
    }
    // Keep the per-decision cold-proof limit unchanged. The enclosing request
    // already owns this exact certificate, so its arithmetic is not paid twice.
    pub(crate) fn reuse_proof(&mut self, n: u64) -> Result<(), &'static str> {
        self.check_deadline()?;
        if n > self.policy.max_work.saturating_sub(self.used) {
            Err("numbers.budget-exhausted")
        } else {
            self.used += n;
            Ok(())
        }
    }

    pub fn exact(&mut self, a: &Rational, b: &Rational, mul: bool) -> Result<(), &'static str> {
        self.charge(exact_cost(a, b, mul))
    }
    pub fn ball(&mut self, p: u32, mul: bool) -> Result<(), &'static str> {
        if p > self.policy.max_precision_bits {
            return Err("numbers.precision-limit");
        }
        self.charge(ball_cost(p, mul))?;
        self.bits = self.bits.max(p);
        Ok(())
    }
    pub fn poly(&mut self, a: &UPoly, b: &UPoly) -> Result<(), &'static str> {
        let l = a
            .coefficients()
            .iter()
            .chain(b.coefficients())
            .map(limbs)
            .max()
            .unwrap_or(1);
        let n = (a.coefficients().len() + b.coefficients().len()).max(1) as u64;
        self.charge(
            n.saturating_mul(n)
                .saturating_mul(l)
                .saturating_mul(l)
                .saturating_mul(4),
        )
    }
    pub fn eval_poly(&mut self, p: &UPoly, x: &Rational) -> Result<Rational, &'static str> {
        let mut value = Rational::zero();
        for c in p.coefficients().iter().rev() {
            self.exact(&value, x, true)?;
            value = &value * x;
            self.exact(&value, c, false)?;
            value = &value + c;
        }
        Ok(value)
    }
    pub fn mpoly(&mut self, a: &MPoly, b: &MPoly) -> Result<(), &'static str> {
        let at = a.terms();
        let bt = b.terms();
        let l = at
            .iter()
            .chain(&bt)
            .map(|(_, c)| limbs(c))
            .max()
            .unwrap_or(1);
        let d = u64::from(a.total_degree().unwrap_or(0))
            .saturating_add(u64::from(b.total_degree().unwrap_or(0)))
            .max(1);
        self.charge(
            (at.len().max(1) as u64)
                .saturating_mul(bt.len().max(1) as u64)
                .saturating_mul(d.saturating_pow(3))
                .saturating_mul(l)
                .saturating_mul(l),
        )
    }
    pub fn system(&mut self, s: &PolySystem, p: u32) -> Result<(), &'static str> {
        self.ball(p, true)?;
        let n = s.dimension() as u64;
        let terms = s
            .equations()
            .iter()
            .map(|f| f.terms().len() as u64)
            .sum::<u64>();
        let l = u64::from(p).div_ceil(64).max(1);
        self.charge(
            n.saturating_pow(3)
                .saturating_add(terms.saturating_mul(n).saturating_mul(8))
                .saturating_mul(l)
                .saturating_mul(l)
                .saturating_mul(16),
        )
    }
}
fn limbs(r: &Rational) -> u64 {
    r.limbs()
}

// The limb rule for one exact rational operation: the product of the operands'
// limb counts for a product, their sum for a sum or a difference.
pub(crate) fn exact_cost(a: &Rational, b: &Rational, mul: bool) -> u64 {
    let a = limbs(a);
    let b = limbs(b);
    if mul {
        a.saturating_mul(b)
    } else {
        a.saturating_add(b)
    }
}

// The decider's price of one ball operation at working precision `p`: 4L for
// a sum or a difference and 8L^2 for a product, a quotient or a square root,
// with L = ceil(p / 64).
pub(crate) fn ball_cost(p: u32, mul: bool) -> u64 {
    let l = u64::from(p).div_ceil(64).max(1);
    if mul {
        l.saturating_mul(l).saturating_mul(8)
    } else {
        l.saturating_mul(4)
    }
}

enum EvalError {
    Limit(&'static str),
    Domain(Refusal),
    Pending(Refusal),
}
impl From<&'static str> for EvalError {
    fn from(code: &'static str) -> Self {
        Self::Limit(code)
    }
}
fn evaluate(x: &Real, p: u32, w: &mut Work, known_defined: bool) -> Result<Ball, EvalError> {
    let mut cache = HashMap::new();
    let value = evaluate_cached(x, p, w, &mut cache, known_defined)?;
    // No cached alias survives this evaluation; reclaim the root without copying it.
    drop(cache);
    Ok(Rc::unwrap_or_clone(value))
}
fn evaluate_cached(
    x: &Real,
    p: u32,
    w: &mut Work,
    cache: &mut HashMap<*const crate::real::Node, Rc<Ball>>,
    known_defined: bool,
) -> Result<Rc<Ball>, EvalError> {
    let key = Arc::as_ptr(&x.node);
    if let Some(b) = cache.get(&key) {
        return Ok(b.clone());
    }
    let shared = crate::operation::enclosure_reuse_active();
    let proof = shared
        .then(|| crate::operation::enclosure_proof(x, p, w.policy, known_defined))
        .flatten();
    if w.reuse_complete_enclosure
        && let Some(proof) = &proof
    {
        // These APIs have no per-decision work limit. The completed parent
        // already encloses its whole DAG, even after child cache eviction.
        // Bounded decisions still visit every child and count its cold cost.
        w.check_deadline()?;
        cache.insert(key, proof.ball.clone());
        return Ok(proof.ball.clone());
    }
    let mut children = [None, None];
    if !(x.node.fast_defined && x.rational_ref().is_some()) {
        match &x.node.expr {
            Expr::Neg(a) | Expr::Square(a) | Expr::Pow(a, _) | Expr::Sqrt(a) => {
                children[0] = Some(evaluate_cached(a, p, w, cache, known_defined)?);
            }
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
                children[0] = Some(evaluate_cached(a, p, w, cache, known_defined)?);
                children[1] = Some(evaluate_cached(b, p, w, cache, known_defined)?);
            }
            _ => {}
        }
    }
    let previous_bits = std::mem::take(&mut w.bits);
    let result: Result<Rc<Ball>, EvalError> = (|| {
        if let Some(proof) = proof {
            w.reuse_proof(proof.work)?;
            w.bits = w.bits.max(proof.bits);
            return Ok(proof.ball);
        }
        let before = w.used;
        let ball = Rc::new(evaluate_uncached(x, p, w, children, known_defined)?);
        if shared {
            crate::operation::record_enclosure_proof(
                x,
                p,
                w.policy,
                known_defined,
                crate::operation::EnclosureProof {
                    ball: ball.clone(),
                    work: w.used - before,
                    bits: w.bits,
                },
            );
        }
        Ok(ball)
    })();
    w.bits = w.bits.max(previous_bits);
    let b = result?;
    cache.insert(key, b.clone());
    Ok(b)
}
fn evaluate_uncached(
    x: &Real,
    p: u32,
    w: &mut Work,
    children: [Option<Rc<Ball>>; 2],
    known_defined: bool,
) -> Result<Ball, EvalError> {
    if x.node.fast_defined
        && let Some(r) = x.rational_ref()
    {
        // The exact construction cache includes every domain dependency.
        // Do not reevaluate an entire defined rational subtree.
        w.ball(p, true)?;
        w.exact(r, r, true)?;
        return Ok(Ball::from_rational(r, p));
    }
    match &x.node.expr {
        Expr::Rational(r) => {
            let r = &*r.value();
            w.ball(p, true)?;
            w.exact(r, r, true)?;
            Ok(Ball::from_rational(r, p))
        }
        Expr::Algebraic(a) => enclose_algebraic(a, p, w).map_err(Into::into),
        Expr::Coordinate(root, axis) => Ok(root.enclose_budgeted(p, w)?[*axis].clone()),
        Expr::Neg(_) => {
            let b = children[0].as_ref().unwrap();
            w.ball(p, false)?;
            Ok(-b.as_ref())
        }
        Expr::Square(_) => {
            let b = children[0].as_ref().unwrap();
            w.ball(p, true)?;
            Ok(b.square())
        }
        Expr::Pow(_, n) => {
            let b = children[0].as_ref().unwrap();
            for _ in 0..(64 - n.leading_zeros() * 2) {
                w.ball(p, true)?;
            }
            Ok(b.pow_u32(*n))
        }
        Expr::Sqrt(a) => {
            let mut b = children[0].as_ref().unwrap().clone();
            if b.hi().sign() == Sign::Negative {
                return Err(EvalError::Domain(Refusal::new(
                    "numbers.sqrt-of-negative",
                    "negative square-root argument",
                )));
            }
            // Clipping alone loses half the working bits at a zero radicand,
            // and another half at each nested root. Try only bounded field
            // arithmetic here, never an annihilator or separation bound.
            if known_defined
                && b.contains_zero()
                && !b.rad().is_zero()
                && match crate::tower::sign(a, w)? {
                    Some(sign) => sign == Sign::Zero,
                    None => field_sign(a, w)? == Some(Sign::Zero),
                }
            {
                b = Rc::new(Ball::from_rational(&Rational::zero(), p));
            }
            if !known_defined && b.lo().sign() == Sign::Negative {
                if zero_proof(a, &b, w)? {
                    b = Rc::new(Ball::from_rational(&Rational::zero(), p));
                } else {
                    return Err(EvalError::Pending(Refusal::new(
                        "numbers.sqrt-not-separated",
                        "square-root argument not proved nonnegative",
                    )));
                }
            }
            w.ball(p, true)?;
            Ok(b.sqrt().unwrap())
        }
        Expr::Add(_, b) | Expr::Sub(_, b) | Expr::Mul(_, b) | Expr::Div(_, b) => {
            let lhs = children[0].as_ref().unwrap();
            let rhs = children[1].as_ref().unwrap();
            if matches!(&x.node.expr, Expr::Div(..)) && rhs.contains_zero() {
                if !known_defined && zero_proof(b, rhs, w)? {
                    return Err(EvalError::Domain(Refusal::new(
                        "numbers.division-by-zero",
                        "exactly zero divisor",
                    )));
                }
                return Err(EvalError::Pending(Refusal::new(
                    "numbers.divisor-not-separated",
                    "divisor not separated from zero",
                )));
            }
            w.ball(p, matches!(&x.node.expr, Expr::Mul(..) | Expr::Div(..)))?;
            Ok(match &x.node.expr {
                Expr::Add(..) => lhs.as_ref() + rhs.as_ref(),
                Expr::Sub(..) => lhs.as_ref() - rhs.as_ref(),
                Expr::Mul(..) => lhs.as_ref() * rhs.as_ref(),
                Expr::Div(..) => lhs.checked_div(rhs).unwrap(),
                _ => unreachable!(),
            })
        }
    }
}
const ROOT_SIGN_FILTER_BITS: u32 = 512;

fn root_polynomial_sign(
    polynomial: &UPoly,
    x: &Rational,
    precision: u32,
    work: &mut Work,
) -> Result<Sign, &'static str> {
    let denominator = x.denominator();
    let bits = denominator.bit_length();
    if bits <= u64::from(ROOT_SIGN_FILTER_BITS)
        || bits
            - denominator
                .0
                .trailing_zeros()
                .expect("positive denominator")
            <= u64::from(ROOT_SIGN_FILTER_BITS)
    {
        return Ok(work.eval_poly(polynomial, x)?.sign());
    }
    work.ball(precision, true)?;
    let argument = Ball::from_rational(x, precision);
    let value = algebraic::eval_ball_checked(polynomial, &argument, work)?;
    match value.sign() {
        Some(StrictSign::Negative) => Ok(Sign::Negative),
        Some(StrictSign::Positive) => Ok(Sign::Positive),
        None => Ok(work.eval_poly(polynomial, x)?.sign()),
    }
}

pub(crate) fn enclose_algebraic(a: &Algebraic, p: u32, w: &mut Work) -> Result<Ball, &'static str> {
    w.ball(p, true)?;
    match &a.repr {
        AlgebraicRepr::Rational(r) => Ok(Ball::from_rational(r, p)),
        AlgebraicRepr::Root(root) => {
            if crate::ahead::recording() {
                return crate::ahead::record_root(root, p, w);
            }
            enclose_root(
                root,
                p,
                w,
                crate::ahead::shared_caches(),
                &mut |bracket, _, w| bisect_root(root, p, bracket, w),
            )
        }
    }
}

/// A certified bracket of an algebraic root.
#[derive(Clone)]
pub(crate) struct Bracket {
    lo: Rational,
    hi: Rational,
    lower_sign: Option<Sign>,
}
impl Bracket {
    /// The root's own isolating interval, where a cold proof starts.
    pub(crate) fn of_root(root: &AlgebraicRoot) -> Self {
        Self {
            lo: root.lo.clone(),
            hi: root.hi.clone(),
            lower_sign: None,
        }
    }
}

/// Continues a root's bisection from a bracket; the flag says whether the
/// bracket is the root's own interval.
pub(crate) type Refine<'a> =
    dyn FnMut(Bracket, bool, &mut Work) -> Result<(Ball, Bracket), &'static str> + 'a;

/// The cache protocol of one root enclosure: reuse a certificate this request
/// has paid for, replay one the root holds, or prove it with `refine`, which
/// gets the bracket to continue from and whether that is the root's own
/// interval. A replayed decision runs this same protocol with recorded cold
/// arithmetic as `refine` (`ahead.rs`), so it charges what a cold one does.
///
/// `own_cache` is false on a worker: the root is shared with the writer, and a
/// certificate left on it would change what the writer is charged.
pub(crate) fn enclose_root(
    root: &Arc<AlgebraicRoot>,
    p: u32,
    w: &mut Work,
    own_cache: bool,
    refine: &mut Refine<'_>,
) -> Result<Ball, &'static str> {
    if let Some(certificate) = crate::operation::root_proof(root, p)
        && certificate.cost <= w.policy.max_work.saturating_sub(w.used)
    {
        w.reuse_proof(certificate.cost)?;
        return Ok(certificate.ball.clone());
    }
    let filter_precision = p.min(ROOT_SIGN_FILTER_BITS);
    let start = w.used;
    let mut scratch = true;
    let bracket = if own_cache {
        let cache = root
            .enclosures
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let allowance = w.policy.max_work.saturating_sub(w.used);
        if let Some(certificate) = cache.get(&p)
            && certificate.cost <= allowance
        {
            w.charge(certificate.cost)?;
            crate::operation::record_root_proof(root, p, certificate);
            return Ok(certificate.ball.clone());
        }
        if let Some((prefix_precision, prefix)) = cache.range(..p).next_back()
            && (*prefix_precision).min(ROOT_SIGN_FILTER_BITS) == filter_precision
            && prefix.cost <= allowance
        {
            // Only identical sign-filter precision has identical
            // prefix work. Replay it before continuing the same
            // bisections; never substitute a later, tighter bracket.
            w.charge(prefix.cost)?;
            scratch = false;
            Bracket {
                lo: prefix.lo.clone(),
                hi: prefix.hi.clone(),
                lower_sign: prefix.lower_sign,
            }
        } else {
            Bracket::of_root(root)
        }
    } else {
        Bracket::of_root(root)
    };
    let (ball, Bracket { lo, hi, lower_sign }) = refine(bracket, scratch, w)?;
    let certificate = Arc::new(RootEnclosure {
        ball: ball.clone(),
        cost: w.used - start,
        lo,
        hi,
        lower_sign,
    });
    if own_cache {
        let mut cache = root
            .enclosures
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if cache.len() == 8 && !cache.contains_key(&p) {
            cache.pop_first();
        }
        crate::operation::record_root_proof(root, p, &certificate);
        cache.insert(p, certificate);
    } else {
        crate::operation::record_root_proof(root, p, &certificate);
    }
    Ok(ball)
}

/// Bisects a root's bracket to working precision `p`. Pure arithmetic: it
/// reads no cache, and its charges depend only on its arguments and on the
/// decision work already used.
pub(crate) fn bisect_root(
    root: &AlgebraicRoot,
    p: u32,
    bracket: Bracket,
    w: &mut Work,
) -> Result<(Ball, Bracket), &'static str> {
    let filter_precision = p.min(ROOT_SIGN_FILTER_BITS);
    let Bracket {
        mut lo,
        mut hi,
        mut lower_sign,
    } = bracket;
    let target = Rational::one().mul_pow2(-i64::from(p));
    let ball = if lower_sign == Some(Sign::Zero) {
        Ball::from_rational(&lo, p)
    } else if &hi - &lo <= target {
        Ball::bounds(lo.clone(), hi.clone(), p)
    } else {
        let s = match lower_sign {
            Some(s) => s,
            None => root_polynomial_sign(&root.polynomial, &lo, filter_precision, w)?,
        };
        lower_sign = Some(s);
        loop {
            w.exact(&lo, &hi, false)?;
            let mid = (&lo + &hi).mul_pow2(-1);
            let t = root_polynomial_sign(&root.polynomial, &mid, filter_precision, w)?;
            if t == Sign::Zero {
                lo = mid.clone();
                hi = mid;
                lower_sign = Some(Sign::Zero);
                break Ball::from_rational(&lo, p);
            }
            if t == s {
                lo = mid;
            } else {
                hi = mid;
            }
            if &hi - &lo <= target {
                break Ball::bounds(lo.clone(), hi.clone(), p);
            }
        }
    };
    Ok((ball, Bracket { lo, hi, lower_sign }))
}

/// Root isolation, or an adopted record of it. Isolation reads no cache, so
/// its record is the roots and the work as two amounts.
fn isolate(
    p: &UPoly,
    coarse_brackets: bool,
    work: &mut Work,
) -> Result<Vec<RealRoot>, &'static str> {
    if !crate::ahead::engaged() {
        return algebraic::isolate(p, coarse_brackets, work);
    }
    debug_assert_eq!(work.used, 0, "isolation opens its decision");
    let key = crate::ahead::Key {
        question: crate::ahead::Question::Roots(Arc::new(p.clone()), coarse_brackets),
        policy: work.policy,
    };
    let (isolated, adopted) = crate::ahead::decide(&mut Isolation(work), key, |host| {
        let roots = algebraic::isolate(p, coarse_brackets, host.0);
        Isolated {
            roots,
            used: host.0.used,
            bits: host.0.bits,
        }
    });
    if !adopted {
        return isolated.roots;
    }
    work.used += isolated.used;
    work.bits = work.bits.max(isolated.bits);
    // A cold isolation makes its roots; each adoption gets its own, so no
    // root carries certificates from another use of the record.
    isolated.roots.map(|roots| {
        roots
            .into_iter()
            .map(|root| RealRoot {
                value: root.value.unshared(),
                multiplicity: root.multiplicity,
            })
            .collect()
    })
}
// Definedness is checked left-first in postorder, including under multiplication
// by zero and exponent zero. This fallback reads only immutable caches.
fn unresolved(x: &Real, limit: Option<Instant>) -> Option<Refusal> {
    #[cfg(any(test, feature = "test-deadline"))]
    test_deadline::checkpoint(test_deadline::Point::Definedness);
    if limit.is_some_and(deadline_passed) {
        return Some(deadline());
    }
    if x.node.fast_defined {
        return None;
    }
    match &x.node.expr {
        Expr::Rational(_) | Expr::Algebraic(_) | Expr::Coordinate(..) => None,
        Expr::Neg(a) | Expr::Square(a) | Expr::Pow(a, _) => unresolved(a, limit),
        Expr::Sqrt(a) => unresolved(a, limit).or_else(|| {
            if let Some(r) = a.rational_ref() {
                return if r.sign() == Sign::Negative {
                    Some(Refusal::new(
                        "numbers.sqrt-of-negative",
                        "negative square-root argument",
                    ))
                } else {
                    None
                };
            }
            if a.approx().lo() < 0.0 {
                Some(Refusal::new(
                    "numbers.sqrt-not-separated",
                    "square-root argument not proved nonnegative",
                ))
            } else {
                None
            }
        }),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) => {
            unresolved(a, limit).or_else(|| unresolved(b, limit))
        }
        Expr::Div(a, b) => unresolved(a, limit)
            .or_else(|| unresolved(b, limit))
            .or_else(|| {
                if b.rational_ref().is_some_and(Rational::is_zero) {
                    Some(Refusal::new(
                        "numbers.division-by-zero",
                        "exactly zero divisor",
                    ))
                } else if b.approx().sign().is_none() {
                    Some(Refusal::new(
                        "numbers.divisor-not-separated",
                        "divisor not separated from zero",
                    ))
                } else {
                    None
                }
            }),
    }
}
fn zero_proof(x: &Real, b: &Ball, w: &mut Work) -> Result<bool, &'static str> {
    if let Some(r) = x.rational_ref() {
        w.exact(r, r, false)?;
        return Ok(r.is_zero());
    }
    if let Some(value) = crate::identity::rational(x, w)? {
        return Ok(value.is_zero());
    }
    if let Some(sign) = crate::tower::sign(x, w)? {
        return Ok(sign == Sign::Zero);
    }
    if crate::quadratic::zero(x, w)? {
        return Ok(true);
    }
    if crate::generator::rational(x, w)?.is_some_and(|r| r.is_zero()) {
        return Ok(true);
    }
    if let Some(sign) = field_sign(x, w)? {
        return Ok(sign == Sign::Zero);
    }
    Ok(separation_bound(x, w)?.is_some_and(|bound| b.magnitude() < bound))
}
/// Exact signs over the number field of an algebraic leaf of degree three or
/// more, tried after the other exact methods decline: first the modular zero
/// tests of `number_field.rs`, then the exact field coefficients of
/// `tower::field_sign`. Only an expression with such a leaf and no system
/// coordinate qualifies, so no other decision changes.
fn field_sign(x: &Real, w: &mut Work) -> Result<Option<Sign>, &'static str> {
    if x.node.identity_atoms & 3 != 1 {
        return Ok(None);
    }
    match crate::number_field::sign(x, w)? {
        Some(sign) => Ok(Some(sign)),
        None => crate::tower::field_sign(x, w),
    }
}
fn separation_bound(x: &Real, w: &mut Work) -> Result<Option<Rational>, &'static str> {
    if let Some(bound) = crate::height::separation(x, w)? {
        return Ok(Some(bound));
    }
    let Some(p) = annihilator(x, w)? else {
        return Ok(None);
    };
    let Some(k) = p.coefficients().iter().position(|c| !c.is_zero()) else {
        return Ok(None);
    };
    if k == 0 {
        return Ok(None);
    }
    let a = &p.coefficients()[k];
    let mut max = Rational::zero();
    for c in &p.coefficients()[k + 1..] {
        w.exact(c, a, true)?;
        max = max.max((c / a).abs());
    }
    // Cauchy's polynomial root bound, applied to the reciprocal polynomial.
    // For 0 < |x| < 1/(1+M), M=max_i>k |a_i/a_k|, the nonconstant
    // terms of P(x)/x^k have relative sum <= M|x|/(1-|x|) < 1.
    // Thus every nonzero root has |x| >= 1/(1+M). This proof uses
    // the actual annihilating polynomial, including system-coordinate leaves.
    let bound = (&Rational::one() + &max).recip().unwrap();
    Ok(Some(bound))
}
fn annihilator(x: &Real, w: &mut Work) -> Result<Option<UPoly>, &'static str> {
    annihilator_cached(x, w, &mut HashMap::new())
}
fn annihilator_cached(
    x: &Real,
    w: &mut Work,
    cache: &mut HashMap<*const crate::real::Node, Option<UPoly>>,
) -> Result<Option<UPoly>, &'static str> {
    let key = Arc::as_ptr(&x.node);
    if let Some(p) = cache.get(&key) {
        return Ok(p.clone());
    }
    let p = annihilator_uncached(x, w, cache)?;
    cache.insert(key, p.clone());
    Ok(p)
}
fn annihilator_uncached(
    x: &Real,
    w: &mut Work,
    cache: &mut HashMap<*const crate::real::Node, Option<UPoly>>,
) -> Result<Option<UPoly>, &'static str> {
    if let Some(r) = x.rational_ref() {
        w.exact(r, r, false)?;
        return Ok(Some(UPoly::new(vec![-r, Rational::one()])));
    }
    if !matches!(&x.node.expr, Expr::Algebraic(_) | Expr::Coordinate(..))
        && let Some(p) = crate::generator::annihilator(x, w)?
    {
        return Ok(Some(p));
    }
    let p = match &x.node.expr {
        Expr::Rational(r) => UPoly::new(vec![-&*r.value(), Rational::one()]),
        Expr::Algebraic(a) => a.defining_polynomial(),
        Expr::Coordinate(root, axis) => {
            return system::coordinate_polynomial(root.system(), *axis, false, w);
        }
        Expr::Neg(a) => {
            let Some(p) = annihilator_cached(a, w, cache)? else {
                return Ok(None);
            };
            UPoly::new(
                p.coefficients()
                    .iter()
                    .enumerate()
                    .map(|(i, c)| if i % 2 == 0 { c.clone() } else { -c })
                    .collect(),
            )
        }
        Expr::Sqrt(a) => {
            let Some(p) = annihilator_cached(a, w, cache)? else {
                return Ok(None);
            };
            let mut c = vec![Rational::zero(); 2 * p.coefficients().len()];
            for (i, a) in p.coefficients().iter().enumerate() {
                c[2 * i] = a.clone();
            }
            UPoly::new(c)
        }
        Expr::Square(a) => {
            let Some(p) = annihilator_cached(a, w, cache)? else {
                return Ok(None);
            };
            square_annihilator(&p, w)?
        }
        Expr::Pow(a, n) => {
            let Some(mut p) = annihilator_cached(a, w, cache)? else {
                return Ok(None);
            };
            let mut result = UPoly::new(vec![Rational::from_i64(-1), Rational::one()]);
            let mut n = *n;
            while n != 0 {
                if n & 1 != 0 {
                    result = combine(&result, &p, 2, w)?;
                }
                n >>= 1;
                if n != 0 {
                    p = square_annihilator(&p, w)?;
                }
            }
            result
        }
        Expr::Mul(a, b) if Arc::ptr_eq(&a.node, &b.node) => {
            let Some(p) = annihilator_cached(a, w, cache)? else {
                return Ok(None);
            };
            square_annihilator(&p, w)?
        }
        Expr::Sub(a, b) if Arc::ptr_eq(&a.node, &b.node) => UPoly::x(),
        Expr::Div(a, b) if Arc::ptr_eq(&a.node, &b.node) => {
            // Definedness has already proved the common operand nonzero.
            UPoly::new(vec![-Rational::one(), Rational::one()])
        }
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
            let Some(a) = annihilator_cached(a, w, cache)? else {
                return Ok(None);
            };
            let Some(b) = annihilator_cached(b, w, cache)? else {
                return Ok(None);
            };
            let op = match &x.node.expr {
                Expr::Add(..) => 0,
                Expr::Sub(..) => 1,
                Expr::Mul(..) => 2,
                _ => 3,
            };
            combine(&a, &b, op, w)?
        }
    };
    if p.is_zero() {
        return Ok(None);
    }
    w.poly(&p, &p)?;
    let gcd = p.gcd_checked(&p.derivative(), &|| w.check_deadline())?;
    let p = p.div_rem_checked(&gcd, &|| w.check_deadline())?.unwrap().0;
    Ok(Some(UPoly::new(
        p.primitive_integer_checked(&|| w.check_deadline())?
            .into_iter()
            .map(Rational::from_integer)
            .collect(),
    )))
}
fn square_annihilator(p: &UPoly, w: &mut Work) -> Result<UPoly, &'static str> {
    // P(t) = E(t²) + t O(t²). Therefore P(t)=0 implies
    // E(t²)² - t² O(t²)² = 0. Unlike treating two copies of t as
    // independent conjugates in a resultant, this keeps degree <= deg(P).
    let even = UPoly::new(p.coefficients().iter().step_by(2).cloned().collect());
    let odd = UPoly::new(
        p.coefficients()
            .iter()
            .skip(1)
            .step_by(2)
            .cloned()
            .collect(),
    );
    w.poly(&even, &even)?;
    w.poly(&odd, &odd)?;
    let even_squared = &even * &even;
    let odd_squared = &odd * &odd;
    w.poly(&UPoly::x(), &odd_squared)?;
    let shifted = &UPoly::x() * &odd_squared;
    w.poly(&even_squared, &shifted)?;
    Ok(&even_squared - &shifted)
}
fn combine(a: &UPoly, b: &UPoly, op: u8, w: &mut Work) -> Result<UPoly, &'static str> {
    // A degree-one annihilator fixes that operand to one rational value.
    // Substitute the inverse affine map rather than constructing a Sylvester
    // matrix. The resulting polynomial still vanishes at the exact result.
    if b.degree() == Some(1) {
        w.exact(&b.coefficients()[0], &b.coefficients()[1], true)?;
        let d = -(&b.coefficients()[0] / &b.coefficients()[1]);
        w.exact(&d, &Rational::one(), true)?;
        let inner = match op {
            0 => Some(UPoly::new(vec![-&d, Rational::one()])),
            1 => Some(UPoly::new(vec![d.clone(), Rational::one()])),
            2 if d.is_zero() => return Ok(UPoly::x()),
            2 => Some(UPoly::new(vec![Rational::zero(), d.recip().unwrap()])),
            3 if !d.is_zero() => Some(UPoly::new(vec![Rational::zero(), d])),
            _ => None,
        };
        if let Some(inner) = inner {
            return compose_budgeted(a, &inner, w);
        }
    }
    if a.degree() == Some(1) && op != 3 {
        w.exact(&a.coefficients()[0], &a.coefficients()[1], true)?;
        let c = -(&a.coefficients()[0] / &a.coefficients()[1]);
        w.exact(&c, &Rational::one(), true)?;
        let inner = match op {
            0 => UPoly::new(vec![-&c, Rational::one()]),
            1 => UPoly::new(vec![c, -Rational::one()]),
            2 if c.is_zero() => return Ok(UPoly::x()),
            2 => UPoly::new(vec![Rational::zero(), c.recip().unwrap()]),
            _ => unreachable!(),
        };
        return compose_budgeted(b, &inner, w);
    }
    let y = MPoly::var(2, 1);
    let x = MPoly::var(2, 0);
    let lift = |p: &UPoly| {
        MPoly::from_terms(
            2,
            p.coefficients()
                .iter()
                .enumerate()
                .map(|(i, c)| (vec![0, i as u32], c.clone()))
                .collect(),
        )
    };
    let (f, g) = match op {
        0 => (lift(a), lift(b).substitute(1, &(&x - &y))),
        1 => (lift(a), lift(b).substitute(1, &(&y - &x))),
        2 => {
            let n = b.degree().unwrap();
            (
                lift(a),
                MPoly::from_terms(
                    2,
                    b.coefficients()
                        .iter()
                        .enumerate()
                        .map(|(i, c)| (vec![i as u32, (n - i) as u32], c.clone()))
                        .collect(),
                ),
            )
        }
        _ => {
            let k = b.coefficients().iter().position(|c| !c.is_zero()).unwrap();
            (
                MPoly::from_terms(
                    2,
                    a.coefficients()
                        .iter()
                        .enumerate()
                        .map(|(i, c)| (vec![i as u32, i as u32], c.clone()))
                        .collect(),
                ),
                lift(&UPoly::new(b.coefficients()[k..].to_vec())),
            )
        }
    };
    w.mpoly(&f, &g)?;
    Ok(f.resultant_checked(&g, 1, &|| w.check_deadline())?
        .to_upoly(0)
        .unwrap())
}
fn compose_budgeted(p: &UPoly, inner: &UPoly, w: &mut Work) -> Result<UPoly, &'static str> {
    let mut result = UPoly::zero();
    for c in p.coefficients().iter().rev() {
        w.poly(&result, inner)?;
        result = &result * inner;
        let constant = UPoly::constant(c.clone());
        w.poly(&result, &constant)?;
        result = &result + &constant;
    }
    Ok(result)
}
