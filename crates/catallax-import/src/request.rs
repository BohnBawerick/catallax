//! The deadline of the import in progress.
//!
//! Some steps of an import make a decider of their own, and [`crate::apply_source`]
//! takes none from its caller. Inside [`with_deadline`] they all stop at the
//! caller's deadline. Outside it nothing changes.

use std::cell::Cell;
use std::time::Instant;

use catallax_numbers::Decider;

thread_local! {
    static DEADLINE: Cell<Option<Instant>> = const { Cell::new(None) };
}

struct Restore(Option<Instant>);

impl Drop for Restore {
    fn drop(&mut self) {
        let _ = DEADLINE.try_with(|slot| slot.set(self.0));
    }
}

/// Runs `run` with every import inside it stopping at `deadline`.
pub fn with_deadline<T>(deadline: Option<Instant>, run: impl FnOnce() -> T) -> T {
    let _restore = Restore(DEADLINE.replace(deadline));
    run()
}

/// The step's own deadline, or the import's.
pub(crate) fn or_import(deadline: Option<Instant>) -> Option<Instant> {
    deadline.or_else(|| DEADLINE.get())
}

/// A decider that stops at the import's deadline.
pub(crate) fn decider() -> Decider {
    let mut dec = Decider::default();
    dec.set_deadline(DEADLINE.get());
    dec
}
