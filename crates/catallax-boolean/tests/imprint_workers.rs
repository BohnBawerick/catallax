//! Trimming a patch along a closed section, on one thread and on several.
mod common;
use common::*;

#[test]
fn a_closed_patch_section_trims_the_bowl_with_the_same_work_on_workers() {
    use catallax_numbers::{
        run_ahead_adopted, set_run_ahead_wait, set_threads, with_operation_budget,
    };
    use std::num::NonZeroUsize;

    let mut baseline = None;
    for (threads, limits, needs_exact) in [
        (1, None, false),
        (4, None, false),
        (1, Some([0, 8]), false),
        (1, Some([-1, 15]), false),
        (1, None, true),
    ] {
        let mut m = Model::new();
        let mut dec = Decider::default();
        let height = Rational::from_ratio(3, 8).unwrap();
        let clip = block(
            &mut m,
            [4.into(), 4.into(), &height + &Rational::one()],
            &Pose::from_rational(Rotation::identity(), RVector3::new(r(-2), r(-2), r(-1))),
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
                .add_point(PointDef::Explicit(RPoint3::new(r(x), r(y), r(2)).to_real()));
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
        let adopted_before = run_ahead_adopted();
        let (answer, work) = with_operation_budget(20_000_000, || {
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
        if threads > 1 {
            assert!(
                run_ahead_adopted() > adopted_before,
                "no worker decision adopted"
            );
        }
        set_run_ahead_wait(false);
        set_threads(None);
        let answer = answer.unwrap_or_else(|error| {
            panic!("knot limits {limits:?}, threads {threads}, exact {needs_exact}: {error:?}")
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
