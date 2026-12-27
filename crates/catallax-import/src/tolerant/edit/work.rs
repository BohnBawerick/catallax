//! What reading splines costs an edit.
//!
//! Beside spline faces most of the time of an edit goes into reading splines in
//! binary64: a step of a search for the nearest point, or a part held in the
//! hull of its controls. No decision counts that. So each reading is noted on
//! its thread, and the next charge of the edit takes what was noted since the
//! last one. A request then has a price that grows with its time, and its
//! allowance and its deadline stop it.
//!
//! What a surface keeps once it was read, such as its boxes, is not noted: a
//! price must not depend on who read the surface before.

use std::cell::Cell;

use catallax_numbers::{Decider, Refusal};

/// Readings for one unit. A unit of exact arithmetic takes about as long as one
/// or two readings, so this is a low price: it bounds the time of a request and
/// leaves its allowance to the proofs.
const SHARE: u64 = 8;

thread_local! {
    static NOTED: Cell<u64> = const { Cell::new(0) };
}

/// Notes some readings of a spline.
pub(super) fn note(readings: u64) {
    NOTED.set(NOTED.get().saturating_add(readings));
}

/// Forgets what an earlier request left, at the start of an edit.
pub(super) fn begin() {
    NOTED.set(0);
}

/// Charges some units, and the readings noted since the last charge.
pub(super) fn charge(dec: &mut Decider, units: u64) -> Result<(), Refusal> {
    let noted = NOTED.get();
    NOTED.set(noted % SHARE);
    dec.charge_work(units + noted / SHARE)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn a_charge_takes_the_readings_before_it() {
        let used = |readings: u64| {
            begin();
            note(readings);
            let (_, work) = with_operation_budget(1_000, || charge(&mut Decider::default(), 3));
            work.used
        };
        assert_eq!(used(80 * SHARE) - used(0), 80);
        // Those of a request that ended are not the next one's.
        note(80 * SHARE);
        assert_eq!(used(0), used(SHARE - 1));
    }
}
