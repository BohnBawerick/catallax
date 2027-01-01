//! Laying out a body within a tolerance and having it measured, through the application.

use catallax_app::{FittedBody, NumericalOptions};
use catallax_numbers::{BudgetPolicy, Decider, Refusal, with_operation_budget};
use catallax_shapes::{Curve, Point3, Surface};
use catallax_topology::{FaceId, Model};

mod numerical_cases;
use numerical_cases::parts::Parts;
use numerical_cases::{fixture, from_model, q, roof};

#[path = "../../catallax-import/tests/common/mod.rs"]
mod import_cases;

fn measured(parts: &Parts) -> Result<FittedBody, Refusal> {
    parts.solid(NumericalOptions::default(), &mut Decider::default())
}

/// The face on the curved carrier.
fn roof_of(body: &FittedBody) -> FaceId {
    let mut faces = body.model.faces_of_body(body.body).into_iter();
    faces
        .find(|face| body.model.face_key(*face) == Some("roof"))
        .unwrap()
}

#[test]
fn a_bulged_roof_gives_its_edges_the_gap_that_the_graph_has() {
    for delta in ["0", "0.001", "0.002"] {
        let body = measured(&fixture(delta)).unwrap();
        let count = body.model.counts(body.body);
        assert_eq!(
            (
                count.lumps,
                count.shells,
                count.faces,
                count.edges,
                count.vertices
            ),
            (1, 1, 6, 12, 8)
        );
        let edit = body.edit().unwrap();
        let face = edit
            .faces()
            .iter()
            .position(|face| *face == roof_of(&body))
            .unwrap();
        // Independent formula for the retained graph. Its unit-square trim is
        // strictly inside the carrier, rather than one of its complete rows. At
        // u = v = 1/2 the bump is as high as it gets on an edge with v = 1/3.
        let expected = q("4") * q("1/4") * q("1/3") * q("2/3") * q(delta) * q("11/10");
        for own in edit.uses(face).unwrap().iter().flatten() {
            let edge = body.model.edge(edit.edges()[own.edge]);
            let stored = edge.tolerance.as_ref().map(|t| t.mm().clone());
            if delta == "0" {
                assert!(stored.is_none_or(|mm| mm <= body.floor_mm));
                continue;
            }
            let stored = stored.expect("an edge beside the bulge has a gap");
            assert!(
                stored >= expected && &stored - &expected < q("1e-12"),
                "{stored}"
            );
            for end in [edge.start, edge.end] {
                let vertex = body.model.vertex(end.unwrap());
                assert!(*vertex.tolerance.as_ref().unwrap().mm() >= stored);
            }
        }
    }
}

#[test]
fn a_surface_that_is_too_far_from_its_edges_refuses() {
    let mut parts = fixture("0.001");
    let face = parts.faces.iter().position(|f| f.key == "roof").unwrap();
    parts.faces[face].surface = roof("0.1");
    assert_eq!(
        measured(&parts).unwrap_err().code,
        "numbers.numerical-tolerance-exceeded"
    );
}

#[test]
fn structural_and_trim_failures_are_not_hidden_by_numerical_acceptance() {
    let mut broken = fixture("0");
    let face = broken.faces.iter().position(|f| f.key == "roof").unwrap();
    broken.faces[face].loops[0].pop();
    assert_eq!(
        measured(&broken).unwrap_err().code,
        "topology.loop-not-closed"
    );
    for kind in ["crossing", "reversed", "outside", "missing"] {
        let mut parts = fixture("0");
        let boundary = &mut parts.faces[face].loops[0];
        let mut points: Vec<_> = boundary.iter().map(|t| t.uv[0].clone()).collect();
        match kind {
            "crossing" => points.swap(1, 2),
            "reversed" => points.reverse(),
            "outside" => {
                for p in &mut points {
                    p[0] = &p[0] + &q("2");
                }
            }
            _ => (),
        }
        for i in 0..4 {
            boundary[i].uv = [points[i].clone(), points[(i + 1) % 4].clone()];
        }
        if kind == "missing" {
            boundary[0].uv[1][0] = q("1/2");
        }
        let refusal = measured(&parts).unwrap_err();
        assert!(
            [
                "numbers.numerical-tolerance-exceeded",
                "numerical.invalid-trim"
            ]
            .contains(&refusal.code),
            "{kind}: {refusal:?}"
        );
    }
}

#[test]
fn work_exhaustion_and_invalid_definitions_return_no_body() {
    let parts = fixture("0.001");
    let (result, work) = with_operation_budget(0, || measured(&parts));
    assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
    assert!(work.exhausted);
    let mut parts = fixture("0");
    parts.edges[0].vertices[0] = usize::MAX;
    assert_eq!(measured(&parts).unwrap_err().code, "topology.edit");
}

#[test]
fn concave_interior_trim_keeps_all_six_edges_on_the_curved_carrier() {
    let footprint = [
        ["0", "0"],
        ["1", "0"],
        ["1", "0.4"],
        ["0.4", "0.4"],
        ["0.4", "1"],
        ["0", "1"],
    ];
    let lower: Vec<_> = footprint.iter().map(|p| [p[0], p[1], "0"]).collect();
    let upper: Vec<_> = footprint.iter().map(|p| [p[0], p[1], "1"]).collect();
    let mut rings = vec![lower.iter().rev().copied().collect(), upper.clone()];
    for i in 0..footprint.len() {
        let j = (i + 1) % footprint.len();
        rings.push(vec![lower[i], lower[j], upper[j], upper[i]]);
    }
    let source = import_cases::polyhedra_step(&[rings]);
    let file = catallax_import::read_step(source.as_bytes()).unwrap();
    let mut model = Model::new();
    let bodies = catallax_import::build_file(&mut model, &file, None).unwrap();
    assert!(model.check(bodies[0]).is_empty());
    let body = measured(&from_model(&model, bodies[0], "0.001")).unwrap();
    let counts = body.model.counts(body.body);
    assert_eq!((counts.faces, counts.edges, counts.vertices), (8, 18, 12));
    let edit = body.edit().unwrap();
    let face = (0..8).find(|face| edit.face_key(*face) == "roof").unwrap();
    let boundary = edit.uses(face).unwrap().concat();
    assert_eq!(boundary.len(), 6);
    // The retained boundary includes the reentrant physical corner (0.4, 0.4).
    let dec = Decider::default();
    assert!(boundary.iter().any(|own| {
        edit.use_ends(edit.surface(face), own, &dec).unwrap()[0] == [q("7/15"), q("7/15")]
    }));
}

#[test]
fn reversing_a_carrier_and_its_parameters_preserves_the_checked_body() {
    let mut parts = fixture("0.001");
    let Curve::Line(line) = &mut parts.edges[0].curve else {
        panic!("line")
    };
    line.dir = line.dir.scaled(&q("-1").into());
    for t in &mut parts.edges[0].parameters {
        *t = -t.clone();
    }
    let reversed = measured(&parts).unwrap();
    let plain = measured(&fixture("0.001")).unwrap();
    assert_eq!(
        reversed.model.counts(reversed.body),
        plain.model.counts(plain.body)
    );
    assert_eq!(reversed.largest_mm(), plain.largest_mm());
}

#[test]
fn absent_or_multiple_loops_refuse_without_discarding_a_boundary() {
    for multiple in [false, true] {
        let mut parts = fixture("0");
        let face = &mut parts.faces[0];
        if multiple {
            face.loops.push(face.loops[0].clone());
        } else {
            face.loops.clear();
        }
        let refusal = measured(&parts).unwrap_err();
        let (of_shells, of_faces) = ("numerical.shell-nesting", "topology.");
        assert!(
            refusal.code == of_shells || refusal.code.starts_with(of_faces),
            "{multiple}: {refusal:?}"
        );
    }
}

#[test]
fn lower_precision_cap_is_respected_without_reinterpreting_the_tolerance() {
    let mut dec = Decider::new(BudgetPolicy {
        max_precision_bits: 64,
        ..BudgetPolicy::default()
    });
    assert_eq!(
        fixture("0")
            .solid(NumericalOptions::default(), &mut dec)
            .unwrap_err()
            .code,
        "numbers.precision-limit"
    );
}

#[test]
fn a_support_that_its_edges_do_not_lie_on_refuses() {
    use catallax_shapes::{EllipticCylinder, Vector3};
    let mut parts = fixture("0");
    // This face has no elliptic rims to support an axial elliptic wall.
    parts.faces[0].surface = Surface::EllipticCylinder(
        EllipticCylinder::new(
            Point3::new(q("0").into(), q("0").into(), q("0").into()),
            Vector3::new(q("0").into(), q("0").into(), q("1").into()),
            Vector3::new(q("1").into(), q("0").into(), q("0").into()),
            q("4").into(),
            q("1").into(),
            &mut Decider::default(),
        )
        .unwrap(),
    );
    measured(&parts).unwrap_err();
}
