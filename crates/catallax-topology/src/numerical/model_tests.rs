//! A numerical body's model is a body of the one model (section 4.5 of the
//! Checkpoint 2 decisions): its vertices and edges store the tolerances
//! admission measured, an edge between two exact surfaces is re-tightened to
//! exact, and `Model::check` is its checker.
use super::test_fixture::{q, quarter};
use super::*;

fn admitted() -> NumericalBody {
    build(
        quarter(),
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap()
}

/// The tolerance on each vertex and each edge of the body's model, in
/// definition order, and how many of its faces store one.
fn stored(body: &NumericalBody) -> (Vec<Option<Rational>>, Vec<Option<Rational>>, usize) {
    let mm = |tolerance: &Option<Tolerance>| tolerance.as_ref().map(|t| t.mm().clone());
    (
        body.model
            .vertex_handles()
            .into_iter()
            .map(|v| mm(&body.model.vertex(v).tolerance))
            .collect(),
        body.model
            .edge_handles()
            .into_iter()
            .map(|e| mm(&body.model.edge(e).tolerance))
            .collect(),
        body.model
            .faces_of_body(body.body)
            .into_iter()
            .filter(|f| body.model.face(*f).tolerance.is_some())
            .count(),
    )
}

/// What the report states for each vertex and each edge, in definition order.
fn reported(body: &NumericalBody) -> (Vec<Option<Rational>>, Vec<Option<Rational>>) {
    let of = |kind| {
        body.tolerances
            .entities
            .iter()
            .filter(|entity| entity.kind == kind)
            .map(|entity| Some(entity.tolerance_mm.clone()))
            .collect::<Vec<_>>()
    };
    (
        of(tolerance::EntityKind::Vertex),
        of(tolerance::EntityKind::Edge),
    )
}

/// What the model is to store: the report's value, or nothing for an edge
/// that is re-tightened.
fn expected(body: &NumericalBody) -> (Vec<Option<Rational>>, Vec<Option<Rational>>) {
    let (vertices, edges) = reported(body);
    let exact = retighten::exact_edges(&body.definition);
    (
        vertices,
        edges
            .into_iter()
            .zip(exact)
            .map(|(measured, exact)| measured.filter(|_| !exact))
            .collect(),
    )
}

#[test]
fn the_model_stores_what_admission_measured_and_the_one_checker_passes_it() {
    // The wall is 4 thousandths off its edges, so the edges on it keep what
    // admission measured, and the edges between two planes are exact.
    let body = build(
        gapped("1.004"),
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let (vertices, edges, faces) = stored(&body);
    assert_eq!((vertices.clone(), edges.clone()), expected(&body));
    assert_eq!(vertices.len(), body.definition.vertices.len());
    assert_eq!(edges.len(), body.definition.edges.len());
    // A face stores none: its surface is the authoritative copy.
    assert_eq!(faces, 0);
    // A stored value is never under rule T1's floor, also where the measured
    // distance is zero. A vertex is a rounded point and always stores one.
    let floor = tolerance::floor_minimum_mm();
    assert!(
        vertices
            .iter()
            .all(|value| value.as_ref().is_some_and(|value| *value >= floor))
    );
    assert!(edges.iter().flatten().all(|value| *value >= floor));
    let kept = edges.iter().flatten().count();
    assert!(0 < kept && kept < edges.len(), "{edges:?}");
    assert_eq!(body.model.check(body.body), Vec::new());
    assert_eq!(body.topology_faults(), Vec::new());
    // By key, as a caller reads it.
    let exact = retighten::exact_edges(&body.definition);
    for entity in &body.tolerances.entities {
        let retightened = entity.kind == tolerance::EntityKind::Edge
            && body
                .definition
                .edges
                .iter()
                .zip(&exact)
                .any(|(edge, exact)| edge.key == entity.key && *exact);
        assert_eq!(
            body.stored_tolerance(entity.kind, &entity.key)
                .map(Tolerance::mm),
            (!retightened).then_some(&entity.tolerance_mm)
        );
    }
    assert_eq!(
        body.stored_tolerance(tolerance::EntityKind::Face, &body.definition.faces[0].key),
        None
    );
    assert_eq!(
        body.stored_tolerance(tolerance::EntityKind::Edge, "no such edge"),
        None
    );
}

#[test]
fn an_edge_whose_curve_lies_on_both_its_surfaces_is_exact_with_its_facts() {
    // Every edge of the quarter cylinder is a line or an arc of its two
    // surfaces, in rationals: all of them are re-tightened.
    let body = admitted();
    let (vertices, edges, _) = stored(&body);
    assert!(edges.iter().all(Option::is_none), "{edges:?}");
    assert!(vertices.iter().all(Option::is_some));
    // The one checker asks an exact edge on an exact face for its fact, and
    // every use has one. The same edges with no fact are not sound, which is
    // the test below.
    assert_eq!(body.model.check(body.body), Vec::new());
    let model = &body.model;
    let mut uses = 0;
    for face in model.faces_of_body(body.body) {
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
    assert_eq!(uses, 2 * body.definition.edges.len());
}

#[test]
fn a_body_whose_tolerances_are_missing_is_not_sound() {
    // The same topology with no tolerance stored claims to be exact, and no
    // fact was ever recorded for it: the checker says so for every vertex on
    // an edge and every edge on a face.
    let body = admitted();
    let (unmeasured, id) = ModelGeometry::of(&body.definition).topology(
        &body.definition,
        body.kind(),
        &shells::of_kind(&body.definition, body.kind()),
        None,
    );
    let faults = unmeasured.check(id);
    let uses: usize = body
        .definition
        .faces
        .iter()
        .flat_map(|f| &f.loops)
        .map(Vec::len)
        .sum();
    assert_eq!(faults.len(), 2 * body.definition.edges.len() + uses);
    assert!(
        faults
            .iter()
            .all(|fault| fault.code == "topology.missing-incidence")
    );
}

#[test]
fn a_record_without_tolerances_gets_them_back_from_its_report() {
    // A handover written before format version 3 stored the model with no
    // tolerance on any entity.
    let source = admitted();
    let mut read = source.clone();
    let (model, id) = ModelGeometry::of(&read.definition).topology(
        &read.definition,
        read.kind(),
        &shells::of_kind(&read.definition, read.kind()),
        None,
    );
    (read.model, read.body) = (model, id);
    assert!(!read.topology_faults().is_empty());
    read.restore_model_tolerances().unwrap();
    assert_eq!(stored(&read), stored(&source));
    assert_eq!(read.topology_faults(), Vec::new());
    assert_eq!(read.counts(), source.counts());
    // Entity for entity, it is the model admission built.
    for vertex in source.model.vertex_handles() {
        assert_eq!(read.model.vertex(vertex), source.model.vertex(vertex));
    }
    for edge in source.model.edge_handles() {
        assert_eq!(read.model.edge(edge), source.model.edge(edge));
    }
    let faces = source.model.faces_of_body(source.body);
    assert_eq!(read.model.faces_of_body(read.body), faces);
    for face in faces {
        assert_eq!(read.model.face(face), source.model.face(face));
    }
}

#[test]
fn a_record_older_than_the_report_takes_its_largest_recorded_tolerance() {
    let source = build(
        gapped("1.004"),
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let mut read = source.clone();
    read.tolerances = ToleranceReport::default();
    read.restore_model_tolerances().unwrap();
    let largest = tolerance::largest_recorded(&source.evidence);
    assert!(largest > q("0.004"));
    assert_eq!(largest, source.tolerances.largest_mm());
    let (vertices, edges, faces) = stored(&read);
    assert!(
        vertices
            .iter()
            .all(|value| value.as_ref() == Some(&largest))
    );
    // An edge between two planes is exact again. The others take the value.
    assert!(edges.iter().flatten().all(|value| *value == largest));
    let kept = edges.iter().flatten().count();
    assert!(0 < kept && kept < edges.len(), "{edges:?}");
    assert_eq!(faces, 0);
    assert_eq!(read.topology_faults(), Vec::new());

    // Where every recorded distance is zero, rule T1's fixed 1e-7 mm.
    let mut clean = admitted();
    assert!(tolerance::largest_recorded(&clean.evidence) < tolerance::floor_minimum_mm());
    clean.tolerances = ToleranceReport::default();
    clean.restore_model_tolerances().unwrap();
    let (vertices, edges, _) = stored(&clean);
    assert!(
        vertices
            .iter()
            .all(|value| value.as_ref() == Some(&tolerance::floor_minimum_mm()))
    );
    assert!(edges.iter().all(Option::is_none));
}

#[test]
fn a_definition_with_a_missing_edge_is_refused_not_indexed() {
    let mut read = admitted();
    read.definition.faces[0].loops[0][0].edge = read.definition.edges.len();
    assert_eq!(
        read.restore_model_tolerances().unwrap_err().code,
        "handover.invalid-data"
    );
}

#[test]
fn certified_boolean_floors_the_gap_of_an_unchanged_tolerant_edge() {
    use tolerance::EntityKind;

    let mut dec = Decider::default();
    let mut definition = quarter();
    let floor = q("0.0000001");
    let gap = q("0.000000095");
    let half = q("1/2");
    let index = definition.faces[0].loops[0][0].edge;
    let [a, b] = definition.edges[index]
        .vertices
        .map(|vertex| definition.vertices[vertex].position.clone());
    let mut middle = std::array::from_fn(|i| (&a[i] + &b[i]) * half.clone());
    middle[2] = &middle[2] + &gap;
    definition.edges[index].curve = Curve::BSpline(
        catallax_shapes::BSplineCurve::new(
            1,
            vec![q("0"), q("0"), half, q("1"), q("1")],
            [a, middle, b]
                .into_iter()
                .map(|[x, y, z]| Point3::new(x.into(), y.into(), z.into()))
                .collect(),
            vec![catallax_numbers::Real::one(); 3],
            &mut dec,
        )
        .unwrap(),
    );
    let source = build(definition.clone(), NumericalOptions::default(), &mut dec).unwrap();
    let edge = &definition.edges[index];
    let ordinary = source
        .stored_tolerance(EntityKind::Edge, &edge.key)
        .unwrap();
    assert!(ordinary.mm() > &floor);

    let proved = source.boolean_edge_bounds(&mut dec).unwrap();
    let bound = &proved.as_map()[edge.key.as_str()];
    assert!(bound >= &gap && bound < &floor);
    let next = source
        .rebuild_with_certified_edges(definition.clone(), Vec::new(), &proved, &mut dec)
        .unwrap();
    assert_eq!(
        next.stored_tolerance(EntityKind::Edge, &edge.key)
            .unwrap()
            .mm(),
        &floor
    );
    for index in edge.vertices {
        let vertex = &definition.vertices[index];
        assert_eq!(
            next.stored_tolerance(EntityKind::Vertex, &vertex.key)
                .unwrap()
                .mm(),
            &floor
        );
    }
}

#[test]
fn a_certified_refit_accepts_and_reports_its_admitted_bound() {
    let definition = gapped("1.0006");
    let mut dec = Decider::default();
    let source = build(definition.clone(), NumericalOptions::default(), &mut dec).unwrap();
    let bounds = source.boolean_edge_bounds(&mut dec).unwrap();
    let body = source
        .rebuild_with_certified_edges(definition, Vec::new(), &bounds, &mut dec)
        .unwrap();
    let (_, rows) = body.refit_face_copies(&q("0.00059"), &mut dec).unwrap();
    assert!(rows.is_empty(), "{rows:?}");

    let definition = gapped("1.0006");
    let (copy, _) = test_fixture::bowed_copy(&definition, "0.003");
    let source = build_with_native_trims(
        definition.clone(),
        vec![copy.clone()],
        NumericalOptions::default(),
        &mut dec,
    )
    .unwrap();
    let bounds = source.boolean_edge_bounds(&mut dec).unwrap();
    let body = source
        .rebuild_with_certified_edges(definition, vec![copy], &bounds, &mut dec)
        .unwrap();
    let target = q("0.00075");
    let (refitted, rows) = body.refit_face_copies(&target, &mut dec).unwrap();
    assert!(!rows.is_empty());
    let proofs = tolerance::proved_uses(&refitted.definition, &refitted.evidence);
    for row in rows {
        let face = refitted
            .definition
            .faces
            .iter()
            .position(|face| face.key == row.face)
            .unwrap();
        let edge = refitted.definition.faces[face].loops[row.boundary][row.use_index].edge;
        assert_eq!(
            row.after_mm,
            proofs[&edge][&(face, row.boundary, row.use_index)]
        );
        assert!(q("0.0006") <= row.after_mm && row.after_mm <= target);
    }
}

#[test]
fn a_piece_of_a_proved_edge_keeps_its_bounds_on_the_same_face_copies() {
    use catallax_shapes::{BSplineCurve, Point3};

    let mut dec = Decider::default();
    // The wall's straight edge from (1, 0, 0) to (1, 0, 1), off the wall, its
    // wall copy bowed along the edge by 3 b t (1 - t), and its plane copy
    // exact.
    let definition = gapped("1.0006");
    let index = definition
        .edges
        .iter()
        .position(|edge| edge.vertices == [1, 4])
        .unwrap();
    let key = definition.edges[index].key.clone();
    let line = |controls: &[[&str; 2]]| {
        let degree = controls.len() - 1;
        let mut knots = vec![q("0"); degree + 1];
        knots.extend(vec![q("1"); degree + 1]);
        BSplineCurve::new(
            degree,
            knots,
            controls
                .iter()
                .map(|[u, v]| Point3::new(q(u).into(), q(v).into(), 0.into()))
                .collect(),
            vec![catallax_numbers::Real::one(); degree + 1],
            &mut Decider::default(),
        )
        .unwrap()
    };
    let wall = line(&[
        ["0", "0"],
        ["0", "1003/3000"],
        ["0", "2003/3000"],
        ["0", "1"],
    ]);
    let plane = line(&[["1", "0"], ["1", "1"]]);
    let native =
        |face: usize, use_index: usize, edge: &str, curve: &BSplineCurve| NumericalNativeTrim {
            face: format!("f{face}"),
            boundary: 0,
            use_index,
            edge: edge.into(),
            curve: curve.clone(),
            tag: CopyTag::Independent,
        };
    let source = build_with_native_trims(
        definition.clone(),
        vec![native(2, 1, &key, &plane), native(4, 3, &key, &wall)],
        NumericalOptions::default(),
        &mut dec,
    )
    .unwrap();
    let bounds = source.boolean_edge_bounds(&mut dec).unwrap();
    let whole = bounds.as_map()[key.as_str()].clone();
    assert!(whole > q("0.0007"), "{whole}");

    // Split it at a quarter of its height, where the bow is three quarters
    // of its largest.
    let split = |wall_lower: &BSplineCurve| {
        let mut next = definition.clone();
        next.vertices.push(NumericalVertex {
            key: "v6".into(),
            position: [q("1"), q("0"), q("1/4")],
        });
        let mut lower = next.edges[index].clone();
        lower.key = "lower".into();
        lower.parameters = [q("0"), q("1/4")];
        lower.vertices = [1, 6];
        let mut upper = next.edges[index].clone();
        upper.key = "upper".into();
        upper.parameters = [q("1/4"), q("1")];
        upper.vertices = [6, 4];
        next.edges[index] = lower;
        next.edges.push(upper);
        let upper = next.edges.len() - 1;
        let trim = |edge, sense, uv: [[&str; 2]; 2]| NumericalTrim {
            tag: CopyTag::Independent,
            edge,
            sense,
            uv: uv.map(|p| p.map(q)),
        };
        next.faces[2].loops[0].splice(
            1..2,
            [
                trim(index, Sense::Same, [["1", "0"], ["1", "1/4"]]),
                trim(upper, Sense::Same, [["1", "1/4"], ["1", "1"]]),
            ],
        );
        next.faces[4].loops[0].splice(
            3..4,
            [
                trim(upper, Sense::Reversed, [["0", "1"], ["0", "1/4"]]),
                trim(index, Sense::Reversed, [["0", "1/4"], ["0", "0"]]),
            ],
        );
        let natives = vec![
            native(2, 1, "lower", &plane),
            native(2, 2, "upper", &plane),
            native(4, 3, "upper", &wall),
            native(4, 4, "lower", wall_lower),
        ];
        let body = source
            .rebuild_with_certified_edges(next, natives, &bounds, &mut Decider::default())
            .unwrap();
        tolerance::proved_uses(&body.definition, &body.evidence)[&index]
            .values()
            .max()
            .unwrap()
            .clone()
    };
    // On the same copies the lower piece keeps the whole edge's bound.
    assert_eq!(split(&wall), whole);
    // A copy of its own is measured afresh, over the piece alone.
    let own = line(&[
        ["0", "0"],
        ["0", "2003/6000"],
        ["0", "4003/6000"],
        ["0", "1"],
    ]);
    let fresh = split(&own);
    assert!(fresh < whole, "{fresh} against {whole}");
}

/// The quarter cylinder with its wall this far off its edges.
fn gapped(radius: &str) -> NumericalDefinition {
    let mut definition = quarter();
    let Surface::Cylinder(wall) = &mut definition.faces[4].surface else {
        unreachable!()
    };
    wall.radius_sq = (&q(radius) * &q(radius)).into();
    definition
}
