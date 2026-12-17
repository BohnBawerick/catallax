//! A certified drawing section cuts the exact solid and views the retained half.

use std::collections::BTreeSet;
use std::num::NonZeroUsize;
use std::time::Instant;

use catallax_app::queries::{SectionPlane, SectionSource, section_solid};
use catallax_app::views::{StrokeSource, Visibility, hidden_line_view, stroke_drawing};
use catallax_boolean::{BoolOp, boolean};
use catallax_numbers::{Decider, Rational, Sign, set_threads, with_operation_budget};
use catallax_shapes::{Curve, Pose, RPoint3, RVector3, Rotation, Surface};
use catallax_topology::{BodyId, BodyKind, Loop, Model, Sense, block, cone, cylinder};

fn vector(x: i64, y: i64, z: i64) -> RVector3 {
    RVector3::new(x.into(), y.into(), z.into())
}

#[test]
fn fitted_sections_keep_the_cap_and_original_faces() {
    let recipe =
        catallax_recipe::Recipe::parse(include_str!("../../../parts/P5-flanged-housing.json"))
            .unwrap();
    let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
    let plane = SectionPlane {
        origin: RPoint3::new(0.into(), 15.into(), 0.into()),
        normal: vector(0, 1, 0),
    };
    let (result, work) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
        section_solid(&built.model, built.result, &plane, &mut Decider::default())
    });
    let cut = result.unwrap().value;
    assert!(!work.exhausted);
    assert!(cut.model.check(cut.body).is_empty());
    assert_eq!(
        cut.model.faces_of_body(cut.body).len(),
        cut.face_sources.len()
    );
    assert_eq!(
        cut.model.edges_of_body(cut.body).len(),
        cut.edge_sources.len()
    );
    let mut radii = BTreeSet::new();
    for (&edge, sources) in &cut.edge_sources {
        if let [SectionSource::Cap(face)] = sources.as_slice() {
            assert_eq!(cut.face_sources[face], [SectionSource::Cap(*face)]);
            let catallax_shapes::Curve::Circle(circle) =
                cut.model.geom().curve(cut.model.edge(edge).curve)
            else {
                panic!("the neck section must be circular");
            };
            assert_eq!(circle.center.y.as_rational(), Some(15.into()));
            radii.insert(circle.radius_sq.as_rational().unwrap());
        } else {
            assert_eq!(sources, &[SectionSource::Original(edge)]);
        }
    }
    assert_eq!(radii, BTreeSet::from([64.into(), 144.into()]));
    let (view, work) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
        hidden_line_view(&cut.model, cut.body, &plane.normal, &mut Decider::default())
    });
    let view = view.unwrap().value;
    assert!(!work.exhausted);
    for (&edge, sources) in &cut.edge_sources {
        if matches!(sources.as_slice(), [SectionSource::Cap(_)]) {
            assert!(
                view.strokes
                    .iter()
                    .any(|s| s.source == StrokeSource::Edge(edge))
            );
        }
    }
}

#[test]
fn ruled_loft_section_meets_both_original_rails_between_nodes() {
    let corpus: serde_json::Value =
        serde_json::from_str(include_str!("../../../tools/predictor/corpus.json")).unwrap();
    let loft = corpus
        .as_object()
        .unwrap()
        .values()
        .find_map(|v| {
            v.as_array()?
                .iter()
                .find(|item| item["id"] == "loft-ruled-fillet-r1_10")
        })
        .unwrap()["inline"]
        .to_string();
    let recipe = catallax_recipe::Recipe::parse(&loft).unwrap();
    let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
    let plane = SectionPlane {
        origin: RPoint3::new(0.into(), 0.into(), 1.into()),
        normal: vector(0, 0, 1),
    };
    let mut dec = Decider::default();
    let cut = section_solid(&built.model, built.result, &plane, &mut dec)
        .unwrap()
        .value;
    let model = &cut.model;
    assert!(model.check(cut.body).is_empty());
    let cap = cut
        .face_sources
        .iter()
        .find_map(|(&face, sources)| (sources == &[SectionSource::Cap(face)]).then_some(face))
        .unwrap();
    let Loop::Coedges(edges) = model.loop_(model.face(cap).loops[0]) else {
        panic!()
    };
    assert_eq!(edges.len(), 5);
    let mut rail_ends = BTreeSet::new();
    for &id in edges {
        let edge = model.edge(model.coedge(id).edge);
        if matches!(model.geom().curve(edge.curve), Curve::Intersection(_)) {
            for v in [edge.start.unwrap(), edge.end.unwrap()] {
                let p = model.geom().position(model.vertex(v).point);
                assert!(matches!(dec.sign(&(&p.z - &catallax_numbers::Real::one())),
                    catallax_numbers::Outcome::ProvenCoincident(proof)
                        if proof.proof != catallax_numbers::ZeroProof::SeparationBound));
                rail_ends.insert(v);
            }
        }
    }
    let (view, work) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
        hidden_line_view(model, cut.body, &plane.normal, &mut dec)
    });
    let view = view.unwrap().value;
    assert!(!work.exhausted);
    for &id in edges {
        let source = StrokeSource::Edge(model.coedge(id).edge);
        assert!(view.strokes.iter().any(|s| s.source == source));
    }
    assert_eq!(rail_ends.len(), 2);
    for v in rail_ends {
        assert!(cut.edge_sources.iter().any(|(&id, sources)| {
            let edge = model.edge(id);
            let [SectionSource::Original(old)] = sources.as_slice() else {
                return false;
            };
            (edge.start == Some(v) || edge.end == Some(v))
                && edge.curve == model.edge(*old).curve
                && matches!(model.geom().curve(edge.curve), Curve::BSpline(_))
        }));
    }
}

fn at(x: i64, y: i64, z: i64) -> Pose {
    Pose::from_rational(Rotation::identity(), vector(x, y, z))
}

fn flange(model: &mut Model, dec: &mut Decider) -> BodyId {
    let disk = cylinder(model, 30.into(), 6.into(), &at(0, 0, 0)).unwrap();
    let hub = cylinder(model, 12.into(), 12.into(), &at(0, 0, 4)).unwrap();
    let mut part = boolean(model, disk, hub, BoolOp::Unite, dec).unwrap().body;
    let bore = cylinder(model, 5.into(), 20.into(), &at(0, 0, -2)).unwrap();
    part = boolean(model, part, bore, BoolOp::Subtract, dec)
        .unwrap()
        .body;
    // Rational drawing coordinates on a five-hole bolt circle, including a
    // hole centered exactly on the 144-degree leg.
    for (x, y) in [
        (22_000_000, 0),
        (6_798_374, 20_923_243),
        (-17_798_374, 12_931_276),
        (-17_798_374, -12_931_276),
        (6_798_374, -20_923_243),
    ] {
        let ratio = |v| Rational::from_i64(v) / Rational::from_i64(1_000_000);
        let pose = Pose::from_rational(
            Rotation::identity(),
            RVector3::new(ratio(x), ratio(y), (-2).into()),
        );
        let drill = cylinder(model, 2.into(), 10.into(), &pose).unwrap();
        part = boolean(model, part, drill, BoolOp::Subtract, dec)
            .unwrap()
            .body;
    }
    part
}

fn check_cap(
    cut: &catallax_app::queries::SectionSolid,
    plane: &SectionPlane,
    view: &catallax_app::views::HiddenLineView,
    expected_faces: usize,
) {
    let model = &cut.model;
    let n = plane.normal.to_real();
    let o = plane.origin.to_real();
    let mut faces = 0;
    for face in model.faces_of_body(cut.body) {
        let face = model.face(face);
        let Surface::Plane(support) = model.geom().surface(face.surface) else {
            continue;
        };
        if !support
            .normal
            .cross(&n)
            .norm_squared()
            .rational_ref()
            .is_some_and(Rational::is_zero)
            || !support
                .origin
                .minus(&o)
                .dot(&n)
                .rational_ref()
                .is_some_and(Rational::is_zero)
        {
            continue;
        }
        let facing = support.normal.dot(&n);
        let facing = facing.rational_ref().unwrap().sign();
        assert_eq!(
            facing,
            if face.sense == Sense::Same {
                Sign::Positive
            } else {
                Sign::Negative
            }
        );
        faces += 1;
        for &lp in &face.loops {
            let Loop::Coedges(edges) = model.loop_(lp) else {
                continue;
            };
            for &coedge in edges {
                let edge = model.coedge(coedge).edge;
                assert!(
                    view.strokes
                        .iter()
                        .any(|s| s.source == StrokeSource::Edge(edge)
                            && s.visibility == Visibility::Visible),
                    "section edge {edge:?} must be visible from the cut side"
                );
            }
        }
    }
    assert_eq!(faces, expected_faces);
}

#[test]
fn inclined_sections_certify() {
    for (name, normals) in [
        (
            "flange",
            &[
                ("straight", [1, 0, 0], 2),
                ("135", [1, 1, 0], 2),
                ("143.13", [3, 4, 0], 3),
                ("144", [12_931_276, 17_798_374, 0], 3),
            ][..],
        ),
        ("cylinder", &[("ellipse", [2, 3, 1], 1)][..]),
        (
            "frustum",
            &[
                ("ellipse", [2, -3, 2], 1),
                ("hyperbola", [2, -3, 1], 1),
                ("parabola", [10, 0, 3], 1),
            ][..],
        ),
    ] {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let body = match name {
            "flange" => flange(&mut model, &mut dec),
            "cylinder" => cylinder(&mut model, 8.into(), 10.into(), &at(0, 0, -5)).unwrap(),
            "frustum" => cone(&mut model, 8.into(), 5.into(), 10.into(), &at(0, 0, -5)).unwrap(),
            _ => unreachable!(),
        };
        for &(angle, [x, y, z], cap_faces) in normals {
            let plane = SectionPlane {
                origin: RPoint3::origin(),
                normal: vector(x, y, z),
            };
            let mut cancelled = Decider::default();
            cancelled.set_deadline(Some(Instant::now()));
            assert_eq!(
                section_solid(&model, body, &plane, &mut cancelled)
                    .unwrap_err()
                    .refusal
                    .code,
                "numbers.deadline"
            );
            assert_eq!(
                hidden_line_view(&model, body, &plane.normal, &mut cancelled)
                    .unwrap_err()
                    .refusal
                    .code,
                "numbers.deadline"
            );
            let mut first = None;
            for workers in [1, 2, 4, 24] {
                set_threads(NonZeroUsize::new(workers));
                let mut dec = Decider::default();
                let start = Instant::now();
                let (cut, cut_work) = with_operation_budget(u64::MAX, || {
                    section_solid(&model, body, &plane, &mut dec)
                });
                let cut_time = start.elapsed();
                let cut = cut
                    .unwrap_or_else(|e| panic!("{name}/{angle} cut: {e:?}"))
                    .value;
                let start = Instant::now();
                let (view, view_work) = with_operation_budget(u64::MAX, || {
                    hidden_line_view(&cut.model, cut.body, &plane.normal, &mut dec)
                });
                let view_time = start.elapsed();
                eprintln!(
                    "{name}/{angle} {workers} workers: cut {} work {:.3} s; view {} work {:.3} s",
                    cut_work.used,
                    cut_time.as_secs_f64(),
                    view_work.used,
                    view_time.as_secs_f64(),
                );
                let view = view.unwrap_or_else(|e| panic!("{name}/{angle} view: {e:?}"));
                assert!(
                    !cut_work.exhausted && !view_work.exhausted,
                    "{name}/{angle}"
                );
                check_cap(&cut, &plane, &view.value, cap_faces);
                let strokes: Vec<_> = view
                    .value
                    .strokes
                    .iter()
                    .map(|stroke| {
                        let drawn = stroke_drawing(&view.value, stroke, &mut dec).unwrap();
                        assert!(drawn.value.fit.is_none());
                        (
                            stroke.source,
                            stroke.visibility,
                            stroke.smooth,
                            drawn.value.curve,
                        )
                    })
                    .collect();
                let mut step = Vec::new();
                catallax_step::write_step(
                    &cut.model,
                    &[cut.body],
                    &Default::default(),
                    &mut dec,
                    &mut step,
                )
                .unwrap_or_else(|e| panic!("{name}/{angle} STEP: {e:?}"));
                let record = (strokes, view.marks, step, cut_work.used, view_work.used);
                if let Some(base) = &first {
                    assert_eq!(base, &record, "{name}/{angle} with {workers} workers");
                } else {
                    first = Some(record);
                }
            }
        }
    }
    set_threads(None);
}

#[test]
fn inclined_flange_view_retains_original_ids_and_cap_ids() {
    let mut model = Model::new();
    let mut dec = Decider::default();
    let body = flange(&mut model, &mut dec);
    let input_faces: BTreeSet<_> = model.faces_of_body(body).into_iter().collect();
    let input_edges: BTreeSet<_> = model.edges_of_body(body).into_iter().collect();

    for (angle, normal, cap_count) in [
        (
            "144",
            vector(20_572_483_830_236_564, 28_315_594_803_123_158, 0),
            3,
        ),
        ("135", vector(1, 1, 0), 2),
    ] {
        let plane = SectionPlane {
            origin: RPoint3::new(0.into(), 0.into(), 10.into()),
            normal,
        };
        let cut = section_solid(&model, body, &plane, &mut dec)
            .unwrap_or_else(|e| panic!("{angle} section: {e}"))
            .value;
        let view = hidden_line_view(&cut.model, cut.body, &plane.normal, &mut dec)
            .unwrap_or_else(|e| panic!("{angle} view: {e}"));
        assert!(view.marks.is_empty(), "{angle}: {:?}", view.marks);
        check_cap(&cut, &plane, &view.value, cap_count);

        let faces = cut.model.faces_of_body(cut.body);
        let edges = cut.model.edges_of_body(cut.body);
        assert_eq!(cut.face_sources.len(), faces.len());
        assert_eq!(cut.edge_sources.len(), edges.len());
        let mut caps = BTreeSet::new();
        let mut cap_edges = BTreeSet::new();
        for face in faces {
            let sources = &cut.face_sources[&face];
            assert!(!sources.is_empty(), "{angle} face {face:?}");
            for &source in sources {
                match source {
                    SectionSource::Original(original) => {
                        assert!(input_faces.contains(&original));
                        assert_eq!(cut.model.face(face).surface, model.face(original).surface);
                    }
                    SectionSource::Cap(cap) => {
                        assert_eq!(face, cap);
                        caps.insert(cap);
                        for &lp in &cut.model.face(cap).loops {
                            if let Loop::Coedges(coedges) = cut.model.loop_(lp) {
                                cap_edges.extend(
                                    coedges.iter().map(|&c| (cut.model.coedge(c).edge, cap)),
                                );
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(caps.len(), cap_count);
        let mut inherited = false;
        let mut generated = false;
        for edge in edges {
            let sources = &cut.edge_sources[&edge];
            assert!(!sources.is_empty(), "{angle} edge {edge:?}");
            generated |= sources.iter().all(|s| matches!(s, SectionSource::Cap(_)));
            for &source in sources {
                match source {
                    SectionSource::Original(original) => {
                        inherited = true;
                        assert!(input_edges.contains(&original));
                        assert!(
                            catallax_intersect::same_curve(
                                cut.model.geom(),
                                cut.model.edge(edge).curve,
                                model.edge(original).curve,
                                &mut dec,
                            )
                            .is_coincident()
                        );
                    }
                    SectionSource::Cap(cap) => assert!(cap_edges.remove(&(edge, cap))),
                }
            }
        }
        assert!(inherited && generated && cap_edges.is_empty());
    }
}

#[test]
fn section_outside_body_reports_only_retained_topology() {
    let mut model = Model::new();
    let mut dec = Decider::default();
    let body = block(&mut model, [4.into(), 4.into(), 4.into()], &at(0, 0, 0)).unwrap();
    let mut plane = SectionPlane {
        origin: RPoint3::new((-1).into(), 0.into(), 0.into()),
        normal: vector(1, 1, 0),
    };
    let removed = section_solid(&model, body, &plane, &mut dec).unwrap().value;
    assert_eq!(removed.model.body(removed.body).kind, BodyKind::Empty);
    assert!(removed.face_sources.is_empty() && removed.edge_sources.is_empty());

    plane.origin.x = 9.into();
    let retained = section_solid(&model, body, &plane, &mut dec).unwrap().value;
    assert_eq!(retained.model.body(retained.body).kind, BodyKind::Solid);
    let mut faces: BTreeSet<_> = model.faces_of_body(body).into_iter().collect();
    for face in retained.model.faces_of_body(retained.body) {
        let [SectionSource::Original(original)] = retained.face_sources[&face].as_slice() else {
            panic!("uncut face {face:?} must have one original");
        };
        assert!(faces.remove(original));
    }
    let mut edges: BTreeSet<_> = model.edges_of_body(body).into_iter().collect();
    for edge in retained.model.edges_of_body(retained.body) {
        let [SectionSource::Original(original)] = retained.edge_sources[&edge].as_slice() else {
            panic!("uncut edge {edge:?} must have one original");
        };
        assert!(edges.remove(original));
    }
    assert!(faces.is_empty() && edges.is_empty());
}
