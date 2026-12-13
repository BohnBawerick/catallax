//! One shared cylinder seam carries two explicit periodic pcurves.
#[path = "../../catallax-topology/tests/common/periodic.rs"]
mod fixture;
#[path = "../../catallax-topology/tests/common/native_annulus.rs"]
mod native_annulus;
#[path = "../../catallax-topology/tests/common/unit_circle.rs"]
mod unit_circle;
use catallax_numbers::{Ball, Decider, Rational};
use catallax_shapes::{Curve, Point3, Surface};
use catallax_step::numerical::{self as output, NumericalStepOptions};
use catallax_topology::{Sense, numerical as n};

#[test]
fn a_complete_bore_emits_one_seam_curve_with_two_uses() {
    let body = n::build(
        fixture::bore(),
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let file = output::build(
        &body,
        &NumericalStepOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let text = std::str::from_utf8(file.bytes()).unwrap();
    assert_eq!(text.matches("=SEAM_CURVE(").count(), 1);
    assert_eq!(file.report().counts, [7, 15, 10]);
    file.check_written(file.bytes(), &mut Decider::default())
        .unwrap();
    if let Ok(path) = std::env::var("CATALLAX_ANALYTIC_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&path).join("periodic-bore.step"),
            file.bytes(),
        )
        .unwrap();
    }
}

fn shifted_center_bore() -> n::NumericalDefinition {
    let mut definition = fixture::bore();
    let shift = catallax_numbers::Real::from(fixture::q("-1.0004"));
    let shifted = |p: &Point3| Point3::new(p.x.clone(), &p.y + &shift, p.z.clone());
    for vertex in &mut definition.vertices {
        vertex.position[1] = &vertex.position[1] + &fixture::q("-1.0004");
    }
    for edge in &mut definition.edges {
        match &mut edge.curve {
            Curve::Line(line) => line.origin = shifted(&line.origin),
            Curve::Circle(circle) => circle.center = shifted(&circle.center),
            _ => unreachable!(),
        }
    }
    for face in &mut definition.faces {
        match &mut face.surface {
            Surface::Plane(plane) => plane.origin = shifted(&plane.origin),
            Surface::Cylinder(cylinder) => cylinder.origin = shifted(&cylinder.origin),
            _ => unreachable!(),
        }
    }
    definition
}

#[test]
fn a_shifted_center_uses_the_written_center_for_its_zero_phase() {
    let body = n::build(
        shifted_center_bore(),
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    for digits in [4, 17] {
        let options = NumericalStepOptions {
            significant_digits: digits,
            max_scalar_rounding_error_mm: fixture::q("0.001"),
            ..Default::default()
        };
        let audit = output::audit_written(&body, &options, &mut Decider::default()).unwrap();
        let file = audit.file;
        let checks = audit
            .evidence
            .checks()
            .iter()
            .filter_map(|check| match check {
                catallax_numbers::NumericalCheck::Samples { name, samples, .. }
                    if name == "file.closed-circle-zero-phase-tangent-bound" =>
                {
                    Some(samples)
                }
                _ => None,
            })
            .collect::<Vec<_>>();
        assert_eq!(checks.len(), 2);
        assert!(
            checks
                .iter()
                .flat_map(|samples| samples.iter())
                .all(|sample| sample.distance_upper_mm <= fixture::q("0.000000001"))
        );
        if digits == 17
            && let Ok(path) = std::env::var("CATALLAX_ANALYTIC_EVIDENCE")
        {
            std::fs::write(
                std::path::Path::new(&path).join("periodic-bore-shifted-center.step"),
                file.bytes(),
            )
            .unwrap();
        }
    }
}

#[test]
fn a_direction_that_rounds_away_from_zero_phase_is_refused() {
    let mut definition = fixture::bore();
    let c = Rational::from_ratio(20, 29).unwrap();
    let s = Rational::from_ratio(21, 29).unwrap();
    let phase = Ball::atan2(&Ball::from_rational(&s, 128), &Ball::from_rational(&c, 128))
        .unwrap()
        .mid();
    let period = Ball::pi(128).mid() * Rational::from_i64(2);
    for vertex in &mut definition.vertices[8..10] {
        vertex.position[0] = c.clone();
        vertex.position[1] = s.clone();
    }
    for edge in &mut definition.edges {
        if matches!(edge.curve, Curve::Circle(_)) {
            edge.parameters = [phase.clone(), &phase + &period];
        } else if edge.key == "cylinder-u-seam"
            && let Curve::Line(line) = &mut edge.curve
        {
            line.origin = Point3::new(c.clone().into(), s.clone().into(), 0.into());
        }
    }
    for face in &mut definition.faces {
        if matches!(face.surface, Surface::Plane(_)) && face.loops.len() == 2 {
            face.loops[1][0].uv = [[c.clone(), s.clone()], [c.clone(), s.clone()]];
        } else if matches!(face.surface, Surface::Cylinder(_)) {
            for trim in face.loops.iter_mut().flatten() {
                for uv in &mut trim.uv {
                    uv[0] = &uv[0] + &phase;
                }
            }
        }
    }
    let body = n::build(
        definition,
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let coarse = NumericalStepOptions {
        significant_digits: 4,
        max_scalar_rounding_error_mm: fixture::q("0.001"),
        ..Default::default()
    };
    let error = output::build(&body, &coarse, &mut Decider::default()).unwrap_err();
    assert_eq!(error.code, "step.numerical-closed-circle-phase");
    let fine = output::build(
        &body,
        &NumericalStepOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    if let Ok(path) = std::env::var("CATALLAX_ANALYTIC_EVIDENCE") {
        std::fs::write(
            std::path::Path::new(&path).join("periodic-bore-oblique-anchor.step"),
            fine.bytes(),
        )
        .unwrap();
    }
}

#[test]
fn equivalent_closed_rim_directions_and_periods_emit_the_same_step() {
    let period = Ball::pi(128).mid() * Rational::from_i64(2);
    let export = |definition| {
        let body = n::build(
            definition,
            n::NumericalOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
        output::build(
            &body,
            &NumericalStepOptions::default(),
            &mut Decider::default(),
        )
        .unwrap()
    };
    // The negative direction is the real 00003390 failure. Period shifts also
    // exercise the natural range which a STEP reader reconstructs from vertices.
    for phased in [false, true] {
        let mut baseline = fixture::bore();
        let index = baseline
            .edges
            .iter()
            .position(|edge| edge.key == "rim-0")
            .unwrap();
        let start = if phased {
            let catallax_shapes::Curve::Circle(circle) = &mut baseline.edges[index].curve else {
                unreachable!()
            };
            circle.ref_dir = catallax_shapes::RVector3::new(0.into(), 1.into(), 0.into()).to_real();
            -(&period / &Rational::from_i64(4))
        } else {
            Rational::zero()
        };
        baseline.edges[index].parameters = [start.clone(), &start + &period];
        let expected = export(baseline.clone());
        if phased && let Ok(path) = std::env::var("CATALLAX_ANALYTIC_EVIDENCE") {
            std::fs::write(
                std::path::Path::new(&path).join("periodic-bore-phased.step"),
                expected.bytes(),
            )
            .unwrap();
        }
        for (direction, periods) in [(1, -1), (1, 1), (-1, -1), (-1, 0), (-1, 1)] {
            let mut definition = baseline.clone();
            let phase = &start + &(&period * &Rational::from_i64(periods));
            definition.edges[index].parameters = [
                phase.clone(),
                &phase + &(&period * &Rational::from_i64(direction)),
            ];
            if direction < 0 {
                for trim in definition
                    .faces
                    .iter_mut()
                    .flat_map(|face| face.loops.iter_mut().flatten())
                {
                    if trim.edge == index {
                        trim.sense = match trim.sense {
                            Sense::Same => Sense::Reversed,
                            Sense::Reversed => Sense::Same,
                        };
                    }
                }
            }
            let file = export(definition);
            assert!(
                file.bytes() == expected.bytes(),
                "phased={phased}, direction={direction}, periods={periods}"
            );
        }
    }
}

#[test]
fn multiple_bores_and_complete_annular_caps_write_checked_step() {
    for (name, definition, expected) in [
        (
            "multiple-bores",
            fixture::bores(&["-0.5", "0.5"], "0.4"),
            [8, 18, 12],
        ),
        ("annulus", fixture::annulus("2"), [4, 6, 4]),
    ] {
        let body = n::build(
            definition,
            n::NumericalOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let file = output::build(
            &body,
            &NumericalStepOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
        assert_eq!(file.report().counts, expected);
        file.check_written(file.bytes(), &mut Decider::default())
            .unwrap();
        if let Ok(path) = std::env::var("CATALLAX_ANALYTIC_EVIDENCE") {
            std::fs::write(
                std::path::Path::new(&path).join(format!("{name}.step")),
                file.bytes(),
            )
            .unwrap();
        }
    }
}

#[test]
fn cylinder_cells_keep_reader_compatible_charts_across_period_gauges() {
    let period = Ball::pi(128).mid() * Rational::from_i64(2);
    let export = |definition| {
        let body = n::build(
            definition,
            n::NumericalOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
        output::build(
            &body,
            &NumericalStepOptions::default(),
            &mut Decider::default(),
        )
        .unwrap()
    };
    for negative_height in [false, true] {
        let mut baseline = fixture::annulus("2");
        if negative_height {
            let height = fixture::q("2");
            let shift = catallax_numbers::Real::from(height.clone());
            for face in &mut baseline.faces {
                if let Surface::Cylinder(cylinder) = &mut face.surface {
                    cylinder.origin.z = &cylinder.origin.z + &shift;
                    for uv in face
                        .loops
                        .iter_mut()
                        .flatten()
                        .flat_map(|trim| &mut trim.uv)
                    {
                        uv[1] = &uv[1] - &height;
                    }
                }
            }
        }
        let expected = export(baseline.clone());
        for turns in [-2, -1, 0, 1, 2] {
            let mut definition = baseline.clone();
            let shift = &period * &Rational::from_i64(turns);
            for face in &mut definition.faces {
                if matches!(face.surface, Surface::Cylinder(_)) {
                    for uv in face
                        .loops
                        .iter_mut()
                        .flatten()
                        .flat_map(|trim| &mut trim.uv)
                    {
                        uv[0] = &uv[0] + &shift;
                    }
                }
            }
            let file = export(definition);
            assert_eq!(
                file.bytes(),
                expected.bytes(),
                "negative_height={negative_height}, turns={turns}"
            );
            if let Ok(path) = std::env::var("CATALLAX_ANALYTIC_EVIDENCE") {
                std::fs::write(
                    std::path::Path::new(&path)
                        .join(format!("period-gauge-{negative_height}-{turns}.step")),
                    file.bytes(),
                )
                .unwrap();
            }
        }
    }
}

#[test]
fn p22_review_authored_atlas_annulus_keeps_the_main_writer_refusal() {
    let body = native_annulus::native_annulus("1.1", true).unwrap();
    let Err(error) = output::build(
        &body,
        &NumericalStepOptions::default(),
        &mut Decider::default(),
    ) else {
        panic!("the writer accepted authored full-circle pcurves");
    };
    assert_eq!(error.code, "step.numerical-unsupported");
    assert_eq!(
        error.detail,
        "a closed circle with a fitted pcurve needs a jointly representable full-period knot domain"
    );
}

#[test]
fn p22_proved_winding_exports_after_handover() {
    use catallax_numbers::{Real, transfer};
    use catallax_shapes::{BSplineCurve, BSplineSurface, RationalAtlas, SplineSupport};

    let mut dec = Decider::default();
    for (axis, split) in [(0, false), (1, false), (0, true)] {
        let uv = |u: Rational, v: Rational| {
            if axis == 0 {
                [u, v]
            } else {
                [v, fixture::q("4") - u]
            }
        };
        let mut ring = unit_circle::RING;
        if axis == 1 {
            ring.reverse();
        }
        let control = |i: usize, z: i64| {
            let [x, y] = ring[i].map(fixture::q);
            Point3::new(x.into(), y.into(), z.into())
        };
        let angular_knots = [0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 4]
            .map(Rational::from_i64)
            .to_vec();
        let axial_knots = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
        let (degrees, knots, counts, controls) = if axis == 0 {
            (
                [3, 1],
                [angular_knots, axial_knots],
                [13, 2],
                (0..13)
                    .flat_map(|i| [control(i, 0), control(i, 1)])
                    .collect(),
            )
        } else {
            (
                [1, 3],
                [axial_knots, angular_knots],
                [2, 13],
                (0..2)
                    .flat_map(|z| (0..13).map(move |i| control(i, z)))
                    .collect(),
            )
        };
        let carrier = BSplineSurface::new(
            degrees,
            knots,
            counts,
            controls,
            vec![Real::one(); 26],
            &mut dec,
        )
        .unwrap();
        let [atlas]: [_; 1] =
            RationalAtlas::partition_with_polynomial_bounds(carrier, [false; 2], &mut dec)
                .unwrap()
                .try_into()
                .unwrap();
        let mut definition = fixture::bore();
        let wall = definition.faces.len() - 1;
        let face = definition.faces.last_mut().unwrap();
        assert_eq!(face.key, "bore-wall");
        face.surface = Surface::BSpline(SplineSupport::RationalAtlas(atlas));
        for trim in &mut face.loops[0] {
            for point in &mut trim.uv {
                let u = if point[0].is_zero() { "0" } else { "4" };
                *point = uv(fixture::q(u), point[1].clone());
            }
        }
        if split {
            split_winding_rims(&mut definition, wall);
        }
        let face = &definition.faces[wall];
        let mut bindings = Vec::new();
        for (use_index, trim) in face.loops[0].iter().enumerate() {
            let edge = &definition.edges[trim.edge];
            let [lo, hi] = edge.parameters.clone();
            let mut ends = trim.uv.clone();
            if trim.sense == Sense::Reversed {
                ends.reverse();
            }
            let points = ends
                .map(|[x, y]| Point3::new(x.into(), y.into(), 0.into()))
                .to_vec();
            bindings.push(n::NumericalNativeTrim {
                tag: n::CopyTag::Independent,
                face: face.key.clone(),
                boundary: 0,
                use_index,
                edge: edge.key.clone(),
                curve: BSplineCurve::new(
                    1,
                    vec![lo.clone(), lo, hi.clone(), hi],
                    points,
                    vec![Real::one(); 2],
                    &mut dec,
                )
                .unwrap(),
            });
        }
        let body = n::build_with_native_trims(
            definition,
            bindings,
            n::NumericalOptions {
                tolerance_mm: fixture::q("0.02"),
                vertex_tolerance_mm: None,
            },
            &mut dec,
        )
        .unwrap();
        // At sixteen digits 2π rounds inward. A winding pcurve's selector
        // must follow the outward end knot used to retain the whole rim.
        let options = NumericalStepOptions {
            significant_digits: 16,
            ..NumericalStepOptions::default()
        };
        let export = |body, dec: &mut Decider| output::build(body, &options, dec).unwrap();
        let before = export(&body, &mut dec);
        if split {
            if let Some(dir) = std::env::var_os("CATALLAX_ANALYTIC_EVIDENCE") {
                std::fs::write(
                    std::path::Path::new(&dir).join("split-winding-bore.step"),
                    before.bytes(),
                )
                .unwrap();
            }
            continue;
        }
        let encoded = transfer::encode(&body, &mut dec).unwrap();
        let restored: n::NumericalBody = transfer::decode(&encoded, &mut dec).unwrap();
        let after = export(&restored, &mut dec);
        assert_eq!(after.bytes(), before.bytes());
        assert_eq!(after.report().counts, [7, 15, 10]);
        after.check_written(after.bytes(), &mut dec).unwrap();
        if let Some(dir) = std::env::var_os("CATALLAX_ANALYTIC_EVIDENCE") {
            std::fs::create_dir_all(&dir).unwrap();
            std::fs::write(
                std::path::Path::new(&dir).join(format!("winding-bore-16-axis-{axis}.step")),
                after.bytes(),
            )
            .unwrap();
        }
    }
}

fn split_winding_rims(definition: &mut n::NumericalDefinition, wall: usize) {
    use fixture::q;

    for height in (0..2).rev() {
        let rim = 2 * height;
        let edge_index = definition.faces[wall].loops[0][rim].edge;
        let mut second_edge = definition.edges[edge_index].clone();
        let half = &second_edge.parameters[1] / &q("2");
        let opposite = definition.vertices.len();
        let z = Rational::from_i64(height as i64);
        definition.vertices.push(n::NumericalVertex {
            key: format!("opposite-{height}"),
            position: [q("-1"), q("0"), z.clone()],
        });
        definition.edges[edge_index].vertices[1] = opposite;
        definition.edges[edge_index].parameters[1] = half.clone();
        second_edge.key.push_str("-second");
        second_edge.vertices[0] = opposite;
        second_edge.parameters[0] = half;
        let second_index = definition.edges.len();
        definition.edges.push(second_edge);

        for (face, row, slot, midpoint) in [
            (wall, 0, rim, [q("2"), z]),
            (height, 1, 0, [q("-1"), q("0")]),
        ] {
            let boundary = &mut definition.faces[face].loops[row];
            let mut second = boundary[slot].clone();
            second.edge = second_index;
            if second.sense == Sense::Same {
                boundary[slot].uv[1] = midpoint.clone();
                second.uv[0] = midpoint;
                boundary.insert(slot + 1, second);
            } else {
                boundary[slot].uv[0] = midpoint.clone();
                second.uv[1] = midpoint;
                boundary.insert(slot, second);
            }
        }
    }
    definition.faces[wall].loops[0].rotate_left(3);
}
