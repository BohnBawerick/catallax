//! Public partial-periodic export and unresolved-rounding boundaries.
mod common;
use catallax_numbers::with_operation_budget;
use common::*;

#[test]
fn cylinder_sphere_trim_preserves_the_existing_request_allowance() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let cylinder =
            cylinder(&mut model, n(1), r("11/4"), &translated("0", "0", "-11/8")).unwrap();
        let sphere = sphere(&mut model, r("7/4"), &translated("1/8", "0", "0")).unwrap();
        let body = catallax_boolean::boolean(
            &mut model,
            cylinder,
            sphere,
            catallax_boolean::BoolOp::Intersect,
            &mut dec,
        )
        .unwrap()
        .body;
        let mut bytes = Vec::new();
        let answer = write_step(
            &model,
            &[body],
            &StepOptions::default(),
            &mut dec,
            &mut bytes,
        )
        .unwrap();
        let report = answer.value;
        assert!(answer.marks.is_empty(), "{:?}", answer.marks);
        assert_eq!(
            (report.solids, report.faces, report.edges, report.vertices),
            (1, 5, 9, 6)
        );
        assert_eq!((report.added_edges, report.added_vertices), (3, 2));
        assert!(report.max_deviation <= r("1e-7"));
        let original = model.counts(body);
        assert_eq!(
            (original.faces, original.edges, original.vertices),
            (5, 6, 4)
        );
        assert!(model.check(body).is_empty());
    });
    assert!(work.used <= 100_000_000);
}

#[test]
fn unresolved_short_sliver_refuses_instead_of_writing_legacy_topology() {
    let (mut model, a, b) = boolean_pair(13);
    let mut dec = Decider::default();
    let body = catallax_boolean::boolean(
        &mut model,
        a,
        b,
        catallax_boolean::BoolOp::Intersect,
        &mut dec,
    )
    .unwrap()
    .body;
    let original = model.counts(body);
    assert_eq!(
        (original.faces, original.edges, original.vertices),
        (4, 6, 4)
    );
    assert_sub_tolerance_refusal(&model, &[body], &StepOptions::default());
}

#[test]
fn mixed_conical_scene_keeps_the_whole_export_on_legacy_topology() {
    let (mut model, a, b) = boolean_pair(36);
    let lens = catallax_boolean::boolean(
        &mut model,
        a,
        b,
        catallax_boolean::BoolOp::Intersect,
        &mut Decider::default(),
    )
    .unwrap()
    .body;
    let frustum = cone(&mut model, n(2), n(1), n(2), &translated("20", "0", "0")).unwrap();
    for bodies in [[lens, frustum], [frustum, lens]] {
        let mut bytes = Vec::new();
        let answer = write_step(
            &model,
            &bodies,
            &StepOptions::default(),
            &mut Decider::default(),
            &mut bytes,
        )
        .unwrap();
        let report = answer.value;
        assert_eq!(
            (report.solids, report.faces, report.edges, report.vertices),
            (2, 5, 3, 3)
        );
        assert_eq!(report.added_edges, 0);
    }
    assert!(model.check(lens).is_empty());
    assert!(model.check(frustum).is_empty());
}

/// A hole that just touches the pole of a ball leaves edges that close there. The file has
/// the ball about another axis, on which none of them has its corner.
#[test]
fn a_ball_drilled_at_its_pole_is_written_about_another_axis() {
    let mut model = Model::new();
    let mut dec = Decider::default();
    let ball = sphere(&mut model, n(2), &translated("0", "0", "0")).unwrap();
    let place = translated("0", "1/2", "-3");
    let tool = cylinder(&mut model, r("1/2"), n(6), &place).unwrap();
    let cut = catallax_boolean::BoolOp::Subtract;
    let body = catallax_boolean::boolean(&mut model, ball, tool, cut, &mut dec)
        .unwrap()
        .body;
    let mut bytes = Vec::new();
    let options = StepOptions::default();
    write_step(&model, &[body], &options, &mut dec, &mut bytes).unwrap();
    let text = String::from_utf8(bytes).unwrap();
    let entities: std::collections::BTreeMap<&str, &str> = (text.split(";\n"))
        .filter_map(|line| line.trim().strip_prefix('#')?.split_once('='))
        .map(|(id, body)| (id.trim(), body.trim()))
        .collect();
    let refs = |body: &str| -> Vec<String> {
        let ends = |c: char| !c.is_ascii_digit();
        let parts = body.split('#').skip(1);
        parts
            .filter_map(|part| part.split(ends).next().map(str::to_owned))
            .collect()
    };
    let numbers = |body: &str| -> Vec<f64> {
        let list = body.split(['(', ')']).find(|part| part.contains(','));
        let list = list.filter(|part| part.contains('.')).or_else(|| {
            body.split(['(', ')'])
                .find(|part| part.matches(',').count() == 2)
        });
        list.unwrap()
            .split(',')
            .filter_map(|x| x.trim().parse().ok())
            .collect()
    };
    let corners: Vec<Vec<f64>> = (entities.values())
        .filter(|body| body.starts_with("VERTEX_POINT"))
        .map(|body| numbers(entities[refs(body)[0].as_str()]))
        .collect();
    assert!(corners.contains(&vec![0.0, 0.0, 2.0]), "{corners:?}");
    let ball = (entities.values())
        .find(|body| body.starts_with("SPHERICAL_SURFACE"))
        .unwrap();
    let axis = numbers(entities[refs(entities[refs(ball)[0].as_str()])[1].as_str()]);
    for corner in corners {
        let along: f64 = corner.iter().zip(&axis).map(|(a, b)| a * b).sum();
        assert!(along.abs() < 1.99, "{corner:?} is on the axis {axis:?}");
    }
}
