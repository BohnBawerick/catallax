//! What a chart writes when it is first read is written also where the request that
//! reads it has been cancelled: the request refuses at its next charge, and does not
//! crash on the way.
use catallax_numbers::{
    Decider, OperationTask, Rational, RecordedWork, Real, current_operation_work,
    with_operation_budget,
};
use catallax_shapes::{BSplineSurface, Point3, RationalAtlas};

#[test]
fn a_chart_is_written_for_a_request_that_was_cancelled() {
    let mut dec = Decider::default();
    // Two spans that meet at a crease, so that each chart is a part of the surface.
    let u = [0, 0, 1, 2, 2].map(Rational::from_i64).to_vec();
    let v = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
    let controls = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1)]
        .map(|(x, y)| {
            let z = Real::from_i64((x / 2) * (y + 1));
            Point3::new(Real::from_i64(x), Real::from_i64(y), z)
        })
        .to_vec();
    let source = BSplineSurface::new(
        [1, 1],
        [u, v],
        [3, 2],
        controls,
        vec![Real::one(); 6],
        &mut dec,
    )
    .unwrap();
    let atlas = RationalAtlas::partition_with_polynomial_bounds(source, [false; 2], &mut dec)
        .unwrap()
        .remove(0);
    let (controls, work) = with_operation_budget(1_000_000, || {
        cancel();
        assert!(current_operation_work().exhausted);
        let controls = atlas.charts()[0].patch().carrier().control_count();
        assert!(current_operation_work().exhausted);
        controls
    });
    assert!(work.exhausted);
    assert_eq!(controls, [2, 2]);
}

/// Stops the request as the app does: a task of it that does not come back.
fn cancel() {
    let task = OperationTask::capture();
    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _: RecordedWork<()> = task.run(|| std::panic::resume_unwind(Box::new(())));
    }));
}
