//! What ends a request before it is done: its deadline, whoever asked for it, or the steps
//! that it has gone.
//!
//! Exact arithmetic charges its work in the number types. A loop in binary64 charges nothing by
//! itself, so it calls [`tick`]. A tick is a subtraction most of the time. Every sixteenth looks
//! at the clock, at the cancel flag and at the number of steps, and ends the request if it has to.
//!
//! It ends by unwinding to the guard at the edge of the step ([`crate::guard`]), so a loop needs
//! no way to refuse, and nothing that was half made is ever read. Nothing is printed. Where a
//! panic aborts, as on the usual WebAssembly targets, a tick spends the allowance instead, and
//! the next charge refuses.

use crate::Refusal;
use std::{
    any::Any,
    cell::{Cell, RefCell},
    panic::{AssertUnwindSafe, catch_unwind, resume_unwind},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::Instant,
};

/// The refusal of a request that whoever asked for it does not want any more.
pub const CANCELLED: &str = "numbers.cancelled";

/// Ticks between two looks at the clock.
const LOOK: u32 = 16;

/// Why a request ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Why {
    Cancelled,
    Deadline,
    Steps,
    /// A helper thread whose writer has gone on without it.
    Abandoned,
}

impl Why {
    fn refusal(self) -> Refusal {
        match self {
            Self::Cancelled => Refusal::new(CANCELLED, "the request was cancelled"),
            Self::Deadline => Refusal::new("numbers.deadline", "operation deadline passed"),
            Self::Steps | Self::Abandoned => Refusal::new(
                "numbers.operation-budget",
                "operation work allowance exhausted",
            ),
        }
    }
}

/// What a tick unwinds with.
struct Stopped(Why);

/// One guard, with the limits of the guards around it.
#[derive(Debug)]
struct Scope {
    outer: Option<Arc<Scope>>,
    /// The earliest deadline of this guard and of those around it.
    deadline: Option<Instant>,
    cancel: Option<Arc<AtomicBool>>,
    /// Somebody inside was told to stop, so what comes out is not whole.
    told: AtomicBool,
}

impl Scope {
    fn over(&self) -> Option<Why> {
        let mut scope = Some(self);
        while let Some(own) = scope {
            if let Some(cancel) = &own.cancel
                && cancel.load(Ordering::Relaxed)
            {
                return Some(Why::Cancelled);
            }
            scope = own.outer.as_deref();
        }
        self.deadline
            .is_some_and(crate::decider::deadline_passed)
            .then_some(Why::Deadline)
    }
}

thread_local! {
    static LEFT: Cell<u32> = const { Cell::new(0) };
    static CHARGES: Cell<u32> = const { Cell::new(0) };
    /// Whether what a tick unwinds to on this thread takes it for what it is.
    static CAUGHT: Cell<bool> = const { Cell::new(false) };
    static SCOPE: RefCell<Option<Arc<Scope>>> = const { RefCell::new(None) };
}

/// The limits of the request that runs on this thread, for its helper threads.
#[derive(Clone, Debug, Default)]
pub struct Limits(Option<Arc<Scope>>);

impl Limits {
    /// Those of this thread.
    pub fn here() -> Self {
        Self(SCOPE.with(|scope| scope.borrow().clone()))
    }

    /// Runs the part of a helper thread under them. Its charges refuse once the request is
    /// over. Its ticks do not unwind, as nobody may be there who catches it.
    pub(crate) fn run<T>(&self, run: impl FnOnce() -> T) -> T {
        let _restore = Restore::install(self.0.clone(), false);
        run()
    }

    /// Runs the part of a helper thread under them, and catches what it unwinds with, a tick's
    /// or a fault's, for [`std::panic::resume_unwind`] on the thread that asked for it.
    pub fn catch<T>(&self, run: impl FnOnce() -> T) -> std::thread::Result<T> {
        let _restore = Restore::install(self.0.clone(), self.0.is_some());
        catch_unwind(AssertUnwindSafe(run))
    }
}

struct Restore(Option<Arc<Scope>>, bool);

impl Restore {
    fn install(scope: Option<Arc<Scope>>, caught: bool) -> Self {
        Self(
            SCOPE.with(|slot| slot.replace(scope)),
            CAUGHT.replace(caught),
        )
    }
}

impl Drop for Restore {
    fn drop(&mut self) {
        let outer = self.0.take();
        CAUGHT.set(self.1);
        let _ = SCOPE.try_with(|slot| *slot.borrow_mut() = outer);
    }
}

/// What is to be done about a request that is over.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Look {
    Go,
    Over(Why),
}

fn look() -> Look {
    SCOPE.with(|scope| {
        let scope = scope.borrow();
        let Some(scope) = scope.as_deref() else {
            return Look::Go;
        };
        scope.over().map_or(Look::Go, |why| {
            scope.told.store(true, Ordering::Relaxed);
            Look::Over(why)
        })
    })
}

/// Counts one step of a loop, and ends the request if it is over.
///
/// Every loop whose length hangs on the geometry calls it, and so does a closure that a helper
/// thread runs. It costs about a nanosecond and changes no answer, no refusal and no work count
/// of a request that goes on. Outside a guard it only counts.
#[inline]
pub fn tick() {
    let left = LEFT.get();
    if left == 0 {
        beat();
    } else {
        LEFT.set(left - 1);
    }
}

#[cold]
fn beat() {
    LEFT.set(LOOK - 1);
    // A value that is dropped while its thread unwinds may have loops of its own.
    if std::thread::panicking() {
        return;
    }
    let why = match look() {
        Look::Over(why) => why,
        Look::Go => match crate::operation::step(u64::from(LOOK)) {
            crate::operation::Step::Go => return,
            crate::operation::Step::Spent => Why::Steps,
            crate::operation::Step::Abandoned => Why::Abandoned,
        },
    };
    if CAUGHT.get() && cfg!(panic = "unwind") {
        resume_unwind(Box::new(Stopped(why)));
    }
    crate::operation::spend();
}

/// Whether the request on this thread is over: for a charge, which refuses then. It looks every
/// sixteenth time.
#[inline]
pub(crate) fn over() -> bool {
    let left = CHARGES.get();
    if left == 0 {
        CHARGES.set(LOOK - 1);
        look() != Look::Go
    } else {
        CHARGES.set(left - 1);
        false
    }
}

/// Runs `run` until it is done, until `deadline`, or until `cancel` is set, whichever comes
/// first. It is [`crate::guard`] with limits: a request that was stopped is refused with
/// `numbers.deadline` or [`CANCELLED`], and the caller drops what it was building.
///
/// An application gives its own flag here around each call of the kernel, and sets it from
/// another thread when its user cancels.
pub fn stoppable<T>(
    deadline: Option<Instant>,
    cancel: Option<Arc<AtomicBool>>,
    run: impl FnOnce() -> T,
) -> Result<T, Refusal> {
    enter(deadline, cancel, run).map_err(|panic| match panic.downcast::<Stopped>() {
        Ok(stopped) => stopped.0.refusal(),
        Err(panic) => crate::guard::fault(&*panic),
    })
}

fn enter<T>(
    deadline: Option<Instant>,
    cancel: Option<Arc<AtomicBool>>,
    run: impl FnOnce() -> T,
) -> Result<T, Box<dyn Any + Send>> {
    let outer = Limits::here().0;
    let limits = outer.iter().filter_map(|outer| outer.deadline);
    let scope = Arc::new(Scope {
        deadline: limits.chain(deadline).min(),
        outer: outer.clone(),
        cancel,
        told: AtomicBool::new(false),
    });
    let result = {
        let _restore = Restore::install(Some(scope.clone()), true);
        catch_unwind(AssertUnwindSafe(run))
    };
    // A helper thread that was stopped can end in a panic of its own on this thread.
    let told = scope.told.load(Ordering::Relaxed);
    let stopped = match &result {
        Ok(_) if !told => return result,
        Err(panic) if panic.is::<Stopped>() => true,
        _ => told,
    };
    if !stopped {
        return result;
    }
    // The step around this one is over too, so nobody may go on with another way.
    if let Some(outer) = &outer
        && let Some(why) = outer.over()
    {
        outer.told.store(true, Ordering::Relaxed);
        resume_unwind(Box::new(Stopped(why)));
    }
    match result {
        Err(panic) if panic.is::<Stopped>() => Err(panic),
        _ => Err(Box::new(Stopped(scope.over().unwrap_or(Why::Deadline)))),
    }
}
