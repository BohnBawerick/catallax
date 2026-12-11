//! Imprint and split as user operations on exact solids.
mod common;
use common::*;

fn rp(x: i64, y: i64, z: i64) -> RPoint3 {
    RPoint3::new(r(x), r(y), r(z))
}

/// A wire body of straight segments through `corners`, in this model.
fn polyline(m: &mut Model, corners: &[RPoint3]) -> BodyId {
    let mut dec = Decider::default();
    let vertices: Vec<_> = corners
        .iter()
        .map(|corner| {
            let point = m.geom_mut().add_point(PointDef::Explicit(corner.to_real()));
            m.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        })
        .collect();
    let mut coedges = Vec::new();
    for (pair, ends) in corners.windows(2).zip(vertices.windows(2)) {
        let line = Line::new(
            pair[0].to_real(),
            pair[1].minus(&pair[0]).to_real(),
            &mut dec,
        )
        .unwrap();
        let curve = m.geom_mut().add_curve(Curve::Line(line));
        let edge = m.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: Some(ends[0]),
            end: Some(ends[1]),
            tolerance: None,
        });
        coedges.push(m.add_coedge(Coedge {
            edge,
            sense: Sense::Same,
        }));
    }
    m.add_body(Body {
        kind: BodyKind::Wire,
        lumps: Vec::new(),
        wires: vec![Wire { coedges }],
        marks: MarkLog::new(),
    })
}

/// A wire body of one whole circle in a plane of constant `z`.
fn ring(m: &mut Model, center: RPoint3, radius_sq: i64) -> BodyId {
    let curve = m.geom_mut().add_curve(Curve::Circle(Circle {
        center: center.to_real(),
        normal: v(0, 0, 1).to_real(),
        radius_sq: Real::from(r(radius_sq)),
        ref_dir: v(1, 0, 0).to_real(),
    }));
    let edge = m.add_edge(Edge {
        curve,
        sense: Sense::Same,
        start: None,
        end: None,
        tolerance: None,
    });
    let coedge = m.add_coedge(Coedge {
        edge,
        sense: Sense::Same,
    });
    m.add_body(Body {
        kind: BodyKind::Wire,
        lumps: Vec::new(),
        wires: vec![Wire {
            coedges: vec![coedge],
        }],
        marks: MarkLog::new(),
    })
}

fn moved(x: i64, y: i64, z: i64) -> Pose {
    Pose::from_rational(Rotation::identity(), RVector3::new(r(x), r(y), r(z)))
}

fn cube(m: &mut Model) -> BodyId {
    block(m, [r(10), r(10), r(10)], &Pose::identity()).unwrap()
}

#[test]
fn a_segment_across_the_top_of_a_box_splits_that_face_in_two() {
    let mut m = Model::new();
    let target = cube(&mut m);
    let tool = polyline(&mut m, &[rp(3, 0, 10), rp(3, 10, 10)]);
    let before = topology_snapshot(&m, &[target, tool]);
    let mut dec = Decider::default();
    let answer = imprint_body(&mut m, target, tool, &mut dec).unwrap();
    assert!(answer.marks.is_empty(), "{:?}", answer.marks);
    let got = m.counts(answer.body);
    assert_eq!((got.faces, got.edges, got.vertices), (7, 15, 10));
    assert_eq!(check_body(&m, answer.body, &mut dec).unwrap(), Vec::new());
    // The operands are unchanged and the result holds the same material.
    assert_eq!(before, topology_snapshot(&m, &[target, tool]));
    query(
        &mut m,
        answer.body,
        &p("5", "5", "5"),
        Location::Inside,
        &mut dec,
    );
    query(
        &mut m,
        answer.body,
        &p("3", "5", "10"),
        Location::On,
        &mut dec,
    );
    query(
        &mut m,
        answer.body,
        &p("5", "5", "11"),
        Location::Outside,
        &mut dec,
    );
}

#[test]
fn a_circle_on_the_top_and_a_cylinder_through_the_box_cut_disks() {
    let mut m = Model::new();
    let target = cube(&mut m);
    let circle = ring(&mut m, rp(5, 5, 10), 4);
    let mut dec = Decider::default();
    let answer = imprint_body(&mut m, target, circle, &mut dec).unwrap();
    let got = m.counts(answer.body);
    assert_eq!((got.faces, got.edges, got.vertices), (7, 13, 8));
    assert_eq!(check_body(&m, answer.body, &mut dec).unwrap(), Vec::new());
    let tool = cylinder(&mut m, r(2), r(20), &moved(5, 5, -5)).unwrap();
    let answer = imprint_body(&mut m, target, tool, &mut dec).unwrap();
    let got = m.counts(answer.body);
    assert_eq!((got.faces, got.edges, got.vertices), (8, 14, 8));
    assert_eq!(check_body(&m, answer.body, &mut dec).unwrap(), Vec::new());
    query(
        &mut m,
        answer.body,
        &p("5", "5", "5"),
        Location::Inside,
        &mut dec,
    );
    query(
        &mut m,
        answer.body,
        &p("5", "5", "0"),
        Location::On,
        &mut dec,
    );
}

#[test]
fn a_block_splits_a_box_into_the_parts_inside_and_outside_it() {
    let mut m = Model::new();
    let target = cube(&mut m);
    let tool = block(&mut m, [r(3), r(20), r(20)], &moved(-1, -5, -5)).unwrap();
    let mut dec = Decider::default();
    let answer = split_body(&mut m, target, tool, &mut dec).unwrap();
    assert!(answer.marks.is_empty(), "{:?}", answer.marks);
    for (body, inside, outside) in [
        (answer.inside, p("1", "5", "5"), p("5", "5", "5")),
        (answer.outside, p("5", "5", "5"), p("1", "5", "5")),
    ] {
        let got = m.counts(body);
        assert_eq!((got.faces, got.edges, got.vertices), (6, 12, 8));
        assert_eq!(check_body(&m, body, &mut dec).unwrap(), Vec::new());
        query(&mut m, body, &inside, Location::Inside, &mut dec);
        query(&mut m, body, &outside, Location::Outside, &mut dec);
        query(&mut m, body, &p("2", "5", "5"), Location::On, &mut dec);
    }
}

#[test]
fn a_curve_that_divides_nothing_refuses() {
    let mut m = Model::new();
    let target = cube(&mut m);
    let mut dec = Decider::default();
    for (corners, code) in [
        ([rp(3, 0, 10), rp(3, 5, 10)], "boolean.imprint-open-end"),
        ([rp(3, 0, 11), rp(3, 10, 11)], "boolean.imprint-off-body"),
    ] {
        let tool = polyline(&mut m, &corners);
        let refusal = imprint_body(&mut m, target, tool, &mut dec).unwrap_err();
        assert_eq!(refusal.refusal.code, code, "{}", refusal.refusal.detail);
    }
}

#[test]
fn a_plane_splits_a_box_on_its_cut() {
    let mut m = Model::new();
    let target = cube(&mut m);
    let mut dec = Decider::default();
    let answer = split_by_plane(&mut m, target, &moved(0, 0, 4), &mut dec).unwrap();
    for (body, inside, outside) in [
        (answer.inside, p("5", "5", "6"), p("5", "5", "2")),
        (answer.outside, p("5", "5", "2"), p("5", "5", "6")),
    ] {
        let got = m.counts(body);
        assert_eq!((got.faces, got.edges, got.vertices), (6, 12, 8));
        query(&mut m, body, &inside, Location::Inside, &mut dec);
        query(&mut m, body, &outside, Location::Outside, &mut dec);
        query(&mut m, body, &p("5", "5", "4"), Location::On, &mut dec);
    }
}

// RECIPE.md 1.4: the empty set is a body, and imprinting it gives the empty body.
#[test]
fn an_empty_part_of_a_split_takes_an_imprint_and_stays_empty() {
    let mut m = Model::new();
    let target = cube(&mut m);
    let mut dec = Decider::default();
    let answer = split_by_plane(&mut m, target, &moved(0, 0, 20), &mut dec).unwrap();
    assert_eq!(m.body(answer.inside).kind, BodyKind::Empty);
    let tool = ring(&mut m, rp(5, 5, 10), 4);
    let imprinted = imprint_body(&mut m, answer.inside, tool, &mut dec).unwrap();
    assert_eq!(m.body(imprinted.body).kind, BodyKind::Empty);
}

#[test]
fn a_closed_patch_section_trims_the_bowl_with_the_same_work_on_workers() {
    use catallax_numbers::{set_run_ahead_wait, set_threads, with_operation_budget};
    use std::num::NonZeroUsize;

    let mut baseline = None;
    for (threads, limits, needs_exact, allowance) in [
        (1, None, false, 20_000_000),
        (4, None, false, 20_000_000),
        (1, Some([0, 8]), false, 20_000_000),
        (1, Some([-1, 15]), false, 20_000_000),
        (1, None, true, 100_000_000),
        (1, None, true, 20_000_000),
    ] {
        let mut m = Model::new();
        let mut dec = Decider::default();
        let height = Rational::from_ratio(3, 8).unwrap();
        let clip = block(
            &mut m,
            [4.into(), 4.into(), &height + &Rational::one()],
            &moved(-2, -2, -1),
        )
        .unwrap();
        let controls = [(-1, 1), (0, -1), (1, 1)]
            .into_iter()
            .flat_map(|(x, xx)| {
                [(-1, 1), (0, -1), (1, 1)]
                    .map(|(y, yy)| Point3::new(x.into(), y.into(), (xx + yy).into()))
            })
            .collect();
        let [lo, hi] = limits.map_or([r(-1), r(1)], |ends| ends.map(|end| r(end).mul_pow2(-103)));
        let knots = [vec![lo; 3], vec![hi; 3]].concat();
        let patch = RationalPatch::new(
            BSplineSurface::new(
                [2, 2],
                [knots.clone(), knots],
                [3, 3],
                controls,
                vec![Real::one(); 9],
                &mut dec,
            )
            .unwrap(),
            &mut dec,
        )
        .unwrap();
        let corners = [(-1, -1), (1, -1), (1, 1), (-1, 1)].map(|(x, y)| {
            let point = m
                .geom_mut()
                .add_point(PointDef::Explicit(rp(x, y, 2).to_real()));
            m.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        });
        let mut coedges = Vec::new();
        for (side, a, b, sense) in [
            (SplineBoundary::VMin, 0, 1, Sense::Same),
            (SplineBoundary::UMax, 1, 2, Sense::Same),
            (SplineBoundary::VMax, 3, 2, Sense::Reversed),
            (SplineBoundary::UMin, 0, 3, Sense::Reversed),
        ] {
            let curve = m.geom_mut().add_curve(Curve::BSpline(patch.boundary(side)));
            let edge = m.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: Some(corners[a]),
                end: Some(corners[b]),
                tolerance: None,
            });
            coedges.push(m.add_coedge(Coedge { edge, sense }));
        }
        let boundary = m.add_loop(Loop::Coedges(coedges));
        let surface = m
            .geom_mut()
            .add_surface(Surface::BSpline(SplineSupport::RationalPatch(patch)));
        let face = m.add_face(Face {
            surface,
            sense: Sense::Same,
            loops: vec![boundary],
            tolerance: None,
        });

        set_threads(NonZeroUsize::new(threads));
        set_run_ahead_wait(threads > 1);
        let (answer, work) = with_operation_budget(allowance, || {
            trim_patch(
                &mut m,
                clip,
                face,
                |p, dec| match dec.sign(&(&p.z - &Real::from(height.clone()))) {
                    Outcome::Proven(catallax_numbers::StrictSign::Negative) if needs_exact => {
                        let cutoff = Real::from(&height - &Rational::one().mul_pow2(-10));
                        Ok((p.as_rational().is_none()
                            && matches!(
                                dec.sign(&(&p.z - &cutoff)),
                                Outcome::Proven(catallax_numbers::StrictSign::Negative)
                            ))
                        .then_some(true))
                    }
                    Outcome::Proven(side) => {
                        Ok(Some(side == catallax_numbers::StrictSign::Negative))
                    }
                    Outcome::ProvenCoincident(_) => Ok(None),
                    Outcome::NotExact(error) => Err(error.into()),
                    Outcome::Refused(error) => Err(error),
                },
                &mut dec,
            )
        });
        set_run_ahead_wait(false);
        set_threads(None);
        let answer = answer.unwrap_or_else(|error| {
            panic!("knot limits {limits:?}, threads {threads}, exact {needs_exact}, allowance {allowance}: {error:?}")
        });
        assert!(answer.marks.is_empty(), "{:?}", answer.marks);
        let faces = answer.value;
        assert!(!work.exhausted, "{work:?}");
        let [disk] = faces.as_slice() else {
            panic!("z = x² + y² below 3/8 leaves one disk, found {faces:?}");
        };
        let [lp] = m.face(*disk).loops.as_slice() else {
            panic!("the disk has one boundary");
        };
        let Loop::Coedges(edges) = m.loop_(*lp) else {
            panic!("the disk boundary is a curve");
        };
        let [coedge] = edges.as_slice() else {
            panic!("the cut is one closed section");
        };
        let edge = m.edge(m.coedge(*coedge).edge);
        assert!(edge.start.is_none() && edge.end.is_none());
        assert!(
            matches!(m.geom().curve(edge.curve), Curve::PatchSection(section) if section.is_closed())
        );
        match (limits.is_some() || needs_exact, baseline) {
            (false, Some(serial)) => assert_eq!(work.used, serial),
            (false, None) => baseline = Some(work.used),
            (true, _) => {}
        }
    }
}
