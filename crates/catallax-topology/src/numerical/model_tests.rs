//! What a laid-out body of the model gets when it is measured: tolerances on its vertices
//! and on the edges that do not lie on both their faces, and the checker's word.
use super::test_fixture::{bowed_copy, q, quarter};
use super::*;
use crate::parts::{Parts, within};
use crate::{BodyCheck, BodyKind, EdgeId, Loop, ToleranceBasis};

/// The body as a maker leaves it: the range of each edge, the copy of each use on a face
/// that is not flat, and no tolerance.
fn draft(parts: &Parts) -> (Model, BodyId) {
    let edit = parts.laid(false).unwrap();
    let shells = edit.solid_shells(&mut Decider::default()).unwrap();
    edit.finish(BodyKind::Solid, &shells).unwrap()
}

fn measured(model: &mut Model, body: BodyId, cap: &str) -> Result<MeasuredBody, Refusal> {
    measured_body(model, body, &q(cap), &q(cap), &mut Decider::default())
}

/// The quarter cylinder with its wall this far off its edges.
fn gapped(radius: &str) -> Parts {
    let mut parts = quarter();
    let Surface::Cylinder(wall) = &mut parts.faces[4].surface else {
        unreachable!()
    };
    wall.radius_sq = (&q(radius) * &q(radius)).into();
    parts
}

fn of(tolerance: &Option<Tolerance>) -> Option<Rational> {
    tolerance.as_ref().map(|t| t.mm().clone())
}

#[test]
fn edges_off_a_face_store_their_gap_and_the_others_none() {
    let (mut model, body) = draft(&gapped("1.004"));
    assert!(!model.check(body).is_empty());
    let out = measured(&mut model, body, "0.01").unwrap();
    let edges: Vec<_> = out
        .edges
        .values()
        .map(|e| &model.edge(*e).tolerance)
        .collect();
    // The four edges of the wall are 4 thousandths off it, and 1.1 times that is stored.
    let given: Vec<_> = edges.iter().filter_map(|t| t.as_ref()).collect();
    assert_eq!((edges.len(), given.len()), (9, 4));
    for tolerance in given {
        assert!((tolerance.mm() - &q("0.0044")).abs() < q("1e-12"));
        let basis = tolerance.basis();
        assert!(matches!(basis, ToleranceBasis::Measured { places } if places > 0));
    }
    // A vertex is a rounded point and always stores one, never under rule T1's floor.
    let floor = tolerance::floor_minimum_mm();
    let vertices = out
        .vertices
        .values()
        .map(|v| of(&model.vertex(*v).tolerance));
    assert!(vertices.into_iter().all(|t| t.is_some_and(|t| t >= floor)));
    // A face stores none: its surface is the authoritative copy.
    assert!(
        out.faces
            .values()
            .all(|f| model.face(*f).tolerance.is_none())
    );
    assert_eq!(model.check(out.body), Vec::new());
    assert!(
        model
            .passed_checks(out.body)
            .contains(&BodyCheck::Tolerances)
    );
    // What was given is as it was.
    let before = model.edges_of_body(body);
    assert!(before.iter().all(|e| model.edge(*e).tolerance.is_none()));

    // A body that has its tolerances is not measured again.
    let again = measured(&mut model, out.body, "0.01").unwrap();
    assert_eq!(again.body, out.body);
    assert!(again.edges.iter().all(|(from, to)| from == to));
}

#[test]
fn an_edge_whose_curve_lies_on_both_its_surfaces_is_exact_with_its_facts() {
    // Every edge of the quarter cylinder is a line or an arc of its two surfaces, in
    // rationals.
    let (mut model, body) = draft(&quarter());
    let body = measured(&mut model, body, "0.01").unwrap().body;
    let edges = model.edges_of_body(body);
    assert!(edges.iter().all(|e| model.edge(*e).tolerance.is_none()));
    // The checker asks an exact edge on an exact face for its fact.
    assert_eq!(model.check(body), Vec::new());
    let mut uses = 0;
    for face in model.faces_of_body(body) {
        for boundary in &model.face(face).loops {
            let Loop::Coedges(coedges) = model.loop_(*boundary) else {
                continue;
            };
            for coedge in coedges {
                let curve = model.edge(model.coedge(*coedge).edge).curve;
                assert!(model.geom().facts().holds(
                    catallax_numbers::FactKind::Incident,
                    catallax_shapes::GeomKey::Curve(curve),
                    catallax_shapes::GeomKey::Surface(model.face(face).surface),
                ));
                uses += 1;
            }
        }
    }
    assert_eq!(uses, 2 * edges.len());
}

#[test]
fn a_body_whose_tolerances_are_missing_is_not_sound() {
    // The same topology with no tolerance claims to be exact, and no fact was ever
    // recorded for it: the checker says so for every vertex on an edge and every edge on a
    // face.
    let (model, body) = draft(&quarter());
    let faults = model.check(body);
    assert_eq!(faults.len(), 4 * model.edges_of_body(body).len());
    let code = "topology.missing-incidence";
    assert!(faults.iter().all(|fault| fault.code == code));
}

#[test]
fn an_edge_with_a_tolerance_has_its_range_and_its_copy_on_the_wall() {
    let mut dec = Decider::default();
    let source = gapped("1.004").solid(within("0.01"), &mut dec).unwrap();
    let mut bare = source.model.clone();
    bare.edge_ranges.clear();
    bare.traces.clear();
    let codes: BTreeSet<_> = (bare.check(source.body).into_iter())
        .map(|fault| fault.code)
        .collect();
    assert_eq!(
        codes,
        BTreeSet::from(["topology.missing-range", "topology.missing-trace"])
    );
    let record = catallax_numbers::transfer::encode(&source.model, &mut dec).unwrap();
    let read: Model = catallax_numbers::transfer::decode(&record, &mut dec).unwrap();
    assert_eq!(read.check(source.body), Vec::new());
    let mut looked = 0;
    for edge in source.model.edges_of_body(source.body) {
        assert!(source.model.edge_range(edge).is_some());
        assert_eq!(read.edge_range(edge), source.model.edge_range(edge));
        // The copy is as far off as is stored, or nearer.
        if let Some(tolerance) = &source.model.edge(edge).tolerance {
            let (gap, _) = read.measured_edge_gap(edge, 8, &mut dec).unwrap().unwrap();
            assert!(gap > 0.003 && gap <= tolerance.mm().to_f64_nearest());
            looked += 1;
        }
    }
    assert_eq!(looked, 4);
    // The top holds a third of its area times its height about the first corner,
    // and the wall a third of its own area times its radius.
    let measured = read.shell_measures(source.body, &mut dec).unwrap();
    let volume = measured[0].unwrap().volume;
    let expected = std::f64::consts::PI * (1.0 / 12.0 + 1.004 * 1.004 / 6.0);
    assert!((volume - expected).abs() < 1e-9, "{volume} for {expected}");
}

#[test]
fn a_body_is_refused_over_a_cap_or_without_a_copy() {
    let refusal = |model: &mut Model, body, cap: &str| measured(model, body, cap).unwrap_err().code;
    let (mut model, body) = draft(&gapped("1.004"));
    assert_eq!(refusal(&mut model, body, "0.004"), TOLERANCE_EXCEEDED);
    let mut bare = model.clone();
    bare.traces.clear();
    assert_eq!(refusal(&mut bare, body, "0.01"), "numerical.invalid-trim");
    let mut bare = model.clone();
    bare.edge_ranges.clear();
    assert_eq!(refusal(&mut bare, body, "0.01"), "numerical.invalid-trim");

    // A vertex a hundredth off the ends that meet there.
    let mut parts = quarter();
    parts.vertices[4].position[0] = q("1.01");
    let (mut model, body) = draft(&parts);
    assert_eq!(refusal(&mut model, body, "0.01"), TOLERANCE_EXCEEDED);
    let out = measured(&mut model, body, "0.02").unwrap();
    let vertices = out.vertices.values();
    let widest = vertices
        .filter_map(|v| of(&model.vertex(*v).tolerance))
        .max();
    let widest = widest.unwrap().to_f64_nearest();
    assert!((widest - 0.011).abs() < 1e-12, "{widest}");
}

/// The bowed quarter cylinder, laid out, with its edge that has the bow.
fn bowed(bow: &str) -> (Model, BodyId, EdgeId) {
    let parts = quarter();
    let (copy, key) = bowed_copy(&parts, bow);
    let (model, body) = draft(&parts.with(vec![copy]));
    let mut edges = model.edges_of_body(body).into_iter();
    let edge = edges.find(|e| model.edge_key(*e) == Some(&key)).unwrap();
    (model, body, edge)
}

/// An edge that lies on its faces is still only as good as the copy that a face has
/// of it.
#[test]
fn a_copy_off_an_edge_that_lies_on_its_faces_gives_it_a_tolerance() {
    let (mut model, body, edge) = bowed("0.006");
    let out = measured(&mut model, body, "0.01").unwrap();
    let given = of(&model.edge(out.edges[&edge]).tolerance).unwrap();
    let given = given.to_f64_nearest();
    assert!((given - 0.00495).abs() < 1e-6, "{given}");
    let (mut model, body, _) = bowed("0.04");
    let refusal = measured(&mut model, body, "0.01").unwrap_err();
    assert_eq!(refusal.code, TOLERANCE_EXCEEDED);
}

#[test]
fn a_derived_copy_states_its_bound() {
    let mut parts = gapped("1.004");
    for own in parts.faces[4].loops.iter_mut().flatten() {
        own.tag = CopyTag::Derived {
            from: CopySource::Edge3d,
            rule: CopyRule::ExactComposition,
            bound: q("0.005"),
        };
    }
    let (mut model, body) = draft(&parts);
    let out = measured(&mut model, body, "0.01").unwrap();
    let edges = out.edges.values();
    let given: Vec<_> = edges
        .filter_map(|e| of(&model.edge(*e).tolerance))
        .collect();
    assert_eq!(given, vec![q("0.005"); 4]);
}
