//! A memo filled inside a request costs that request nothing, and leaves its
//! later decisions charged as if the fill had not run.

use catallax_numbers::{
    Ball, Decider, Real, current_operation_work, uncharged_memo, with_operation_budget,
};

fn root() -> Real {
    Real::from_i64(2).sqrt()
}

#[test]
fn a_fill_is_charged_to_no_request_and_leaves_its_caches_cold() {
    // What two decisions cost a request that fills nothing.
    let (_, alone) = with_operation_budget(u64::MAX, || {
        let dec = Decider::default();
        dec.enclose_at(&root(), 96).unwrap();
        Ball::pi_checked(96, &dec).unwrap();
    });
    assert!(alone.used > 0);
    // The same two after a fill that made them both, under an allowance the
    // fill alone would have spent.
    let ((before, after), filled) = with_operation_budget(alone.used + 10, || {
        Decider::default().charge_work(9).unwrap();
        let before = current_operation_work();
        let kept = uncharged_memo(|| {
            let dec = Decider::default();
            let found = (
                dec.enclose_at(&root(), 96).unwrap(),
                Ball::pi_checked(96, &dec).unwrap(),
            );
            // Arithmetic outside a decision is not counted either.
            let _ = &found.0 * &found.1;
            Decider::default().charge_work(alone.used).unwrap();
            found
        });
        let after = current_operation_work();
        let dec = Decider::default();
        let again = (
            dec.enclose_at(&root(), 96).unwrap(),
            Ball::pi_checked(96, &dec).unwrap(),
        );
        assert_eq!(
            (kept.0.lo(), kept.0.hi(), kept.1.lo(), kept.1.hi()),
            (again.0.lo(), again.0.hi(), again.1.lo(), again.1.hi())
        );
        (before, after)
    });
    assert_eq!(before.used, 10);
    assert_eq!(
        (after.used, after.exhausted, after.refunded, after.uncharged),
        (before.used, false, 0, before.uncharged)
    );
    assert_eq!(filled.used, 10 + alone.used);
    // The decisions after the fill count what they count alone.
    assert!(!filled.exhausted && filled.refunded == 0);
    assert_eq!(filled.uncharged, alone.uncharged);
}

#[cfg(feature = "work-span")]
#[test]
fn memo_fill_charges_and_private_proof_events_stay_out_of_the_span() {
    use catallax_numbers::work_span::with_work_span_on_this_thread;

    let sample = |cold| {
        let (((), work), span) = with_work_span_on_this_thread(|| {
            with_operation_budget(100, || {
                let mut dec = Decider::default();
                if cold {
                    uncharged_memo(|| {
                        uncharged_memo(|| dec.enclose_at(&root(), 96).unwrap());
                        Ball::pi_checked(96, &dec).unwrap();
                    });
                }
                dec.charge_work(7).unwrap();
            })
        });
        assert_eq!(span.work, work.used);
        assert!(span.work > 0);
        span
    };
    assert_eq!(sample(true), sample(false));
}

#[test]
fn a_fill_outside_a_request_only_runs() {
    assert_eq!(uncharged_memo(|| 7), 7);
    assert_eq!(current_operation_work().used, 0);
}
