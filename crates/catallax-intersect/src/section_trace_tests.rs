use super::*;
use catallax_numbers::{Real, with_operation_budget};
use catallax_shapes::{
    BSplineSurface, Curve, Plane, PointDef, RationalPatch, SectionSurface, Vector3,
};

fn r(n: i64) -> Rational {
    Rational::from_i64(n)
}
fn q(n: i64, d: i64) -> Rational {
    Rational::from_ratio(n, d).unwrap()
}
fn xyz(p: &Point3) -> [&Real; 3] {
    [&p.x, &p.y, &p.z]
}
fn zero(value: &Real, dec: &mut Decider) {
    assert!(dec.sign(value).is_coincident(), "{value:?}");
}

fn fixture(dec: &mut Decider) -> (GeomStore, CurveId) {
    let mut controls = Vec::new();
    for (x, zx) in [(-1, 1), (0, -1), (1, 1)] {
        for (y, zy) in [(-1, 1), (0, -1), (1, 1)] {
            controls.push(Point3::new(x.into(), y.into(), (zx + zy).into()));
        }
    }
    let knots = vec![r(-1), r(-1), r(-1), r(1), r(1), r(1)];
    let patch = RationalPatch::new(
        BSplineSurface::new(
            [2, 2],
            [knots.clone(), knots],
            [3, 3],
            controls,
            vec![Real::one(); 9],
            dec,
        )
        .unwrap(),
        dec,
    )
    .unwrap();
    // 3/8 has no rational two-square representation, so cell corners are off the cut.
    let cut = SectionSurface::Plane(Plane {
        origin: Point3::new(Real::zero(), Real::zero(), q(3, 8).into()),
        normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
        ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
    });
    let section = patch.sections(&cut, dec).unwrap();
    let branch = section
        .branches()
        .first()
        .expect("a closed regular section");
    assert!(branch.is_closed());
    let mut geom = GeomStore::new();
    let curve = geom.add_curve(Curve::PatchSection(branch.clone()));
    (geom, curve)
}

#[test]
fn retained_closed_section_traces_enclose_exact_points_and_implicit_jets() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut dec = Decider::default();
        let (geom, curve) = fixture(&mut dec);
        let traced = trace(&geom, curve, None, None, &mut dec).unwrap();
        assert!(traced.marks.is_empty());
        let pieces = traced.value.pieces();
        assert!(pieces.len() > 1);
        for (piece, next) in pieces.iter().zip(pieces.iter().cycle().skip(1)) {
            let join = piece.evaluate_exact(&r(1), &mut dec).unwrap();
            for (incident, end) in [(piece, 1), (next, 0)] {
                let parameter = incident
                    .section_parameter_of(&join, &mut dec)
                    .unwrap()
                    .expect("both incident pieces own the join");
                zero(&(&parameter - &Real::from_i64(end)), &mut dec);
            }
        }
        let mut first = None;
        let mut previous: Option<Point3> = None;
        for piece in traced.value.pieces() {
            let entire = Ball::from_rational(&r(0), 128).hull(&Ball::from_rational(&r(1), 128));
            let enclosure = piece.enclose(&entire, &dec).unwrap();
            let start = piece.evaluate_exact(&r(0), &mut dec).unwrap();
            if let Some(previous) = &previous {
                zero(&start.minus(previous).norm_squared(), &mut dec);
            }
            if first.is_none() {
                first = Some(start);
            }
            for t in [r(0), q(1, 2), r(1)] {
                let exact = piece.evaluate_exact(&t, &mut dec).unwrap();
                zero(&(&exact.z - &Real::from(q(3, 8))), &mut dec);
                zero(
                    &(&(&exact.x.square() + &exact.y.square()) - &Real::from(q(3, 8))),
                    &mut dec,
                );
                for (coordinate, bound) in xyz(&exact).into_iter().zip(&enclosure) {
                    for margin in [
                        coordinate - &Real::from(bound.lo()),
                        &Real::from(bound.hi()) - coordinate,
                    ] {
                        assert!(matches!(
                            dec.sign(&margin),
                            catallax_numbers::Outcome::Proven(
                                catallax_numbers::StrictSign::Positive
                            ) | catallax_numbers::Outcome::ProvenCoincident(_)
                        ));
                    }
                }
            }
            let jets = piece
                .taylor(&Ball::from_rational(&q(1, 2), 128), 3, &dec)
                .unwrap();
            assert!(jets[1][2].contains_zero());
            let tangent_contact = &(&jets[0][0] * &jets[1][0]) + &(&jets[0][1] * &jets[1][1]);
            assert!(tangent_contact.contains_zero());
            let speed = &jets[1][0].square() + &jets[1][1].square();
            assert!(speed.lo() > r(0));
            let filtered = piece
                .taylor_interval(catallax_numbers::Interval::point(0.5).unwrap(), 3, &dec)
                .unwrap()
                .unwrap();
            assert!(filtered[1][2].lo() <= 0.0 && filtered[1][2].hi() >= 0.0);
            previous = Some(piece.evaluate_exact(&r(1), &mut dec).unwrap());
        }
        zero(
            &first.unwrap().minus(&previous.unwrap()).norm_squared(),
            &mut dec,
        );
    });
    assert!(!work.exhausted);
}

#[test]
fn retained_section_trace_clips_interior_endpoints_instead_of_replaying_the_component() {
    let mut dec = Decider::default();
    let (mut geom, curve) = fixture(&mut dec);
    let whole = trace(&geom, curve, None, None, &mut dec).unwrap();
    let source = &whole.value.pieces()[0];
    let a = source.evaluate_exact(&q(1, 4), &mut dec).unwrap();
    let b = source.evaluate_exact(&q(3, 4), &mut dec).unwrap();
    let expected_middle = source.evaluate_exact(&q(1, 2), &mut dec).unwrap();
    let from = geom.add_point(PointDef::Explicit(a.clone()));
    let to = geom.add_point(PointDef::Explicit(b.clone()));
    let clipped = trace(&geom, curve, Some(from), Some(to), &mut dec).unwrap();
    let first = clipped.value.pieces().first().unwrap();
    let last = clipped.value.pieces().last().unwrap();
    zero(
        &first
            .evaluate_exact(&r(0), &mut dec)
            .unwrap()
            .minus(&a)
            .norm_squared(),
        &mut dec,
    );
    zero(
        &last
            .evaluate_exact(&r(1), &mut dec)
            .unwrap()
            .minus(&b)
            .norm_squared(),
        &mut dec,
    );
    zero(
        &first
            .evaluate_exact(&q(1, 2), &mut dec)
            .unwrap()
            .minus(&expected_middle)
            .norm_squared(),
        &mut dec,
    );
    assert_eq!(dec.stats().coincident_separation, 0);
}

#[test]
fn retained_section_meetings_keep_algebraic_cut_coefficients_exact() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut dec = Decider::default();
        let (geom, curve) = fixture(&mut dec);
        let Curve::PatchSection(branch) = geom.curve(curve) else {
            unreachable!()
        };
        let offset = Real::from(q(3, 8)).sqrt() * Real::from(q(1, 2));
        let cutting = SectionSurface::Plane(Plane {
            origin: Point3::new(offset.clone(), Real::zero(), Real::zero()),
            normal: Vector3::new(Real::one(), Real::zero(), Real::zero()),
            ref_dir: Vector3::new(Real::zero(), Real::one(), Real::zero()),
        });
        let catallax_shapes::SectionHits::Points(points) =
            branch.surface_hits(&cutting, &mut dec).unwrap()
        else {
            panic!("a transverse plane has finite circle meetings")
        };
        assert_eq!(points.len(), 2);
        let mut signs = Vec::new();
        for point in points {
            zero(&(&point.x - &offset), &mut dec);
            zero(&(&point.z - &Real::from(q(3, 8))), &mut dec);
            zero(
                &(&(&point.x.square() + &point.y.square()) - &Real::from(q(3, 8))),
                &mut dec,
            );
            signs.push(match dec.sign(&point.y) {
                catallax_numbers::Outcome::Proven(sign) => sign,
                other => panic!("a transverse meeting needs a strict side: {other:?}"),
            });
        }
        assert!(signs.contains(&catallax_numbers::StrictSign::Positive));
        assert!(signs.contains(&catallax_numbers::StrictSign::Negative));
        assert_eq!(dec.stats().coincident_separation, 0);
    });
    assert!(!work.exhausted);
}

#[test]
fn a_finite_straight_section_is_not_an_unbounded_line() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut dec = Decider::default();
        let mut controls = Vec::new();
        // S(u,v) = (u+u^2, 0, v+v^2). The cut x+z=3/4 is nonlinear
        // in UV, but its complete world-space component is a bounded line segment.
        for x in [r(0), q(1, 2), r(2)] {
            for z in [r(0), q(1, 2), r(2)] {
                controls.push(Point3::new(x.clone().into(), Real::zero(), z.into()));
            }
        }
        let carrier = BSplineSurface::new(
            [2, 2],
            [
                vec![r(0), r(0), r(0), r(1), r(1), r(1)],
                vec![r(0), r(0), r(0), r(1), r(1), r(1)],
            ],
            [3, 3],
            controls,
            vec![Real::one(); 9],
            &mut dec,
        )
        .unwrap();
        let patch = RationalPatch::new(carrier, &mut dec).unwrap();
        let section = patch
            .sections(
                &SectionSurface::Plane(Plane {
                    origin: Point3::new(Real::zero(), Real::zero(), q(3, 4).into()),
                    normal: Vector3::new(Real::one(), Real::zero(), Real::one()),
                    ref_dir: Vector3::new(Real::zero(), Real::one(), Real::zero()),
                }),
                &mut dec,
            )
            .unwrap();
        assert_eq!(section.branches().len(), 1);
        let branch = section.branches()[0].clone();
        for endpoint in branch.endpoints() {
            zero(&endpoint.y, &mut dec);
            zero(
                &(&(&endpoint.x + &endpoint.z) - &Real::from(q(3, 4))),
                &mut dec,
            );
        }
        let mut geom = GeomStore::new();
        let curve = geom.add_curve(Curve::PatchSection(branch));
        let chord = geom.add_curve(Curve::Line(catallax_shapes::Line {
            origin: Point3::new(Real::zero(), Real::zero(), q(3, 4).into()),
            dir: Vector3::new(Real::one(), Real::zero(), Real::from_i64(-1)),
        }));
        for (a, b) in [(curve, chord), (chord, curve)] {
            let relation = same_curve(&geom, a, b, &mut dec);
            assert!(
                matches!(relation, catallax_numbers::Outcome::Proven(Apart)),
                "{relation:?}"
            );
        }
        assert_eq!(dec.stats().coincident_separation, 0);
        let finite = geom.add_curve(Curve::BSpline(
            catallax_shapes::BSplineCurve::new(
                1,
                [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
                vec![
                    Point3::new(Real::zero(), Real::zero(), q(3, 4).into()),
                    Point3::new(q(3, 4).into(), Real::zero(), Real::zero()),
                ],
                vec![Real::one(); 2],
                &mut dec,
            )
            .unwrap(),
        ));
        for (a, b) in [(curve, finite), (finite, curve)] {
            let relation = same_curve(&geom, a, b, &mut dec);
            assert!(!matches!(relation, Outcome::Proven(Apart)), "{relation:?}");
        }
    });
    assert!(!work.exhausted);
}

#[test]
fn closed_section_witnesses_separate_nearby_circles_without_proving_equality() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut dec = Decider::default();
        let (mut geom, branch) = fixture(&mut dec);
        for (radius_sq, matching) in [(q(3, 8), true), (q(375001, 1000000), false)] {
            let circle = geom.add_curve(Curve::Circle(
                catallax_shapes::Circle::new(
                    Point3::new(Real::zero(), Real::zero(), q(3, 8).into()),
                    Vector3::new(Real::zero(), Real::zero(), Real::one()),
                    radius_sq.into(),
                    Vector3::new(Real::one(), Real::zero(), Real::zero()),
                    &mut dec,
                )
                .unwrap(),
            ));
            for (a, b) in [(branch, circle), (circle, branch)] {
                let answer = same_curve(&geom, a, b, &mut dec);
                if matching {
                    assert!(matches!(answer, Outcome::Refused(error)
                            if error.code == "intersect.parametric-coincidence"));
                } else {
                    assert!(matches!(answer, Outcome::Proven(catallax_shapes::Apart)));
                }
            }
        }
    });
    assert!(!work.exhausted, "{} work units", work.used);
}

#[test]
fn a_shared_endpoint_does_not_hide_a_section_witness_outside_the_spline_hull() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut dec = Decider::default();
        let (mut geom, curve) = fixture(&mut dec);
        let Curve::PatchSection(branch) = geom.curve(curve) else {
            unreachable!()
        };
        let first = branch.witnesses().next().unwrap();
        let opposite = Point3::new(-&first.x, -&first.y, first.z.clone());
        let diameter = geom.add_curve(Curve::BSpline(
            catallax_shapes::BSplineCurve::new(
                1,
                [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
                vec![first, opposite],
                vec![Real::one(); 2],
                &mut dec,
            )
            .unwrap(),
        ));
        for (a, b) in [(curve, diameter), (diameter, curve)] {
            assert!(matches!(
                same_curve(&geom, a, b, &mut dec),
                Outcome::Proven(Apart)
            ));
        }
    });
    assert!(!work.exhausted);
}

#[test]
fn spline_endpoints_on_a_cylinder_do_not_prove_whole_curve_coincidence() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut dec = Decider::default();
        let cut = SectionSurface::Cylinder(catallax_shapes::Cylinder {
            origin: Point3::new(Real::zero(), Real::zero(), Real::zero()),
            axis: Vector3::new(Real::zero(), Real::zero(), Real::one()),
            radius_sq: q(1, 2).into(),
            ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
        });
        let controls = [-1, 1]
            .into_iter()
            .flat_map(|x| [-1, 1].map(move |y| Point3::new(x.into(), y.into(), Real::zero())))
            .collect();
        let knots = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
        let patch = RationalPatch::new(
            BSplineSurface::new(
                [1, 1],
                [knots.clone(), knots.clone()],
                [2, 2],
                controls,
                vec![Real::one(); 4],
                &mut dec,
            )
            .unwrap(),
            &mut dec,
        )
        .unwrap();
        let branch = patch.sections(&cut, &mut dec).unwrap().branches()[0].clone();
        let curve = catallax_shapes::BSplineCurve::new(
            3,
            [0, 0, 0, 0, 1, 1, 1, 1].map(Rational::from_i64).to_vec(),
            vec![
                Point3::new(q(1, 2).into(), q(1, 2).into(), Real::zero()),
                Point3::new(2.into(), 2.into(), Real::zero()),
                Point3::new((-2).into(), (-2).into(), Real::zero()),
                Point3::new(q(-1, 2).into(), q(1, 2).into(), Real::zero()),
            ],
            vec![Real::one(); 4],
            &mut dec,
        )
        .unwrap();
        let generator = catallax_shapes::BSplineCurve::new(
            1,
            knots,
            vec![
                Point3::new(q(1, 2).into(), q(1, 2).into(), Real::zero()),
                Point3::new(q(1, 2).into(), q(1, 2).into(), Real::one()),
            ],
            vec![Real::one(), Real::from_i64(2)],
            &mut dec,
        )
        .unwrap();
        assert!(
            !cut.proves_curve_not_contained(&generator, &mut dec)
                .unwrap()
        );
        let mut geom = GeomStore::new();
        let branch = geom.add_curve(Curve::PatchSection(branch));
        let curve = geom.add_curve(Curve::BSpline(curve));
        for (a, b) in [(branch, curve), (curve, branch)] {
            assert!(matches!(
                same_curve(&geom, a, b, &mut dec),
                Outcome::Proven(Apart)
            ));
        }
    });
    assert!(!work.exhausted);
}

#[test]
fn a_clipped_section_encloses_its_end_at_four_bits() {
    let mut dec = Decider::default();
    let controls = [0, 4]
        .into_iter()
        .flat_map(|u| [0, 2].map(|v| Point3::new(u.into(), v.into(), (v - u + 1).into())))
        .collect();
    let surface = BSplineSurface::new(
        [1, 1],
        [vec![r(0), r(0), r(4), r(4)], vec![r(0), r(0), r(2), r(2)]],
        [2, 2],
        controls,
        vec![Real::one(); 4],
        &mut dec,
    )
    .unwrap();
    let atlases = catallax_shapes::RationalAtlas::partition(surface, [false; 2], &mut dec).unwrap();
    let cut = SectionSurface::Plane(Plane {
        origin: Point3::new(Real::zero(), Real::zero(), Real::zero()),
        normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
        ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
    });
    let section = atlases[0].sections_for_tracing(&cut, &mut dec).unwrap();
    let [branch] = section.branches() else {
        panic!("the plane cuts one oblique branch");
    };
    let branch = if branch.endpoints()[0].x.rational_ref() == Some(&r(3)) {
        branch.clone()
    } else {
        branch.reversed()
    };
    let start = Point3::new(q(67, 32).into(), q(35, 32).into(), Real::zero());
    let end = Point3::new(Real::one(), Real::zero(), Real::zero());
    let mut geom = GeomStore::new();
    let curve = geom.add_curve(Curve::PatchSection(branch));
    let start = geom.add_point(PointDef::Explicit(start));
    let end = geom.add_point(PointDef::Explicit(end));
    let traced = trace(&geom, curve, Some(start), Some(end), &mut dec).unwrap();
    let [piece] = traced.value.pieces() else {
        panic!("the clipped line stays in one cell");
    };

    let range = Ball::from_rational(&q(15, 16), 4).hull(&Ball::from_rational(&r(1), 4));
    assert!(Ball::from_rational(&range.mid(), 4).hi() > r(1));
    let uv = piece.section_parameters(&range, 0, &dec).unwrap().unwrap();
    let world = piece.enclose(&range, &dec).unwrap();
    for t in [q(15, 16), q(31, 32), r(1)] {
        let v = &q(35, 32) * &(r(1) - t);
        let u = &r(1) + &v;
        assert!(uv[0][0].contains(&u) && uv[0][1].contains(&v));
        assert!(world[0].contains(&u) && world[1].contains(&v) && world[2].contains_zero());
    }
}

#[test]
fn section_models_hold_the_root_on_their_panels_and_close_only_on_small_disks() {
    let ((), work) = with_operation_budget(50_000_000, || {
        let mut dec = Decider::default();
        let (geom, curve) = fixture(&mut dec);
        let traced = trace(&geom, curve, None, None, &mut dec).unwrap();
        for piece in traced.value.pieces() {
            let section = piece.section_piece().expect("a section piece");
            for (centre, half) in [(q(1, 2), q(1, 2)), (q(3, 8), q(1, 8))] {
                let model = section
                    .model(&centre, &half, 24, 128, &dec)
                    .unwrap()
                    .expect("a regular cell's model closes on its panel");
                assert!(
                    model.real_rest() < &q(1, 1 << 20),
                    "{:?}",
                    model.real_rest()
                );
                let axis = model.solved_axis();
                for step in [-4, -3, -1, 0, 2, 4] {
                    let offset = &half * &q(step, 4);
                    let point = Ball::from_rational(&(&centre + &offset), 128);
                    let exact = piece.section_parameters(&point, 0, &dec).unwrap().unwrap()[0]
                        [axis]
                        .clone();
                    let mut value = Ball::from_rational(&r(0), 128);
                    let s = Ball::from_rational(&offset, 128);
                    for coefficient in model.coefficients().iter().rev() {
                        value = &(&value * &s) + coefficient;
                    }
                    let low = &value.lo() - model.real_rest();
                    let high = &value.hi() + model.real_rest();
                    assert!(
                        exact.hi() >= low && exact.lo() <= high,
                        "step {step}: {exact:?} outside {value:?} +- {:?}",
                        model.real_rest()
                    );
                }
                // A wider disk has a larger rest, and one past the cell's
                // singularities does not close.
                let inner = model.rest(&half, &dec).unwrap().unwrap();
                let outer = model.rest(&half.mul_pow2(1), &dec).unwrap();
                assert!(outer.is_none_or(|outer| outer >= inner));
                assert!(model.rest(&r(64), &dec).unwrap().is_none());
            }
        }
    });
    assert!(!work.exhausted);
}
