//! One shared cylinder seam carries two explicit periodic pcurves.
#[path = "../../catallax-topology/tests/common/periodic.rs"]
mod fixture;
#[path = "../../catallax-topology/tests/common/native_annulus.rs"]
mod native_annulus;
#[path = "../../catallax-topology/tests/common/unit_circle.rs"]
mod unit_circle;
#[path = "../../catallax-topology/tests/common/winding_bore.rs"]
mod winding_bore;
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
    assert!(
        output::build_for_selection(&body, &coarse, &mut Decider::default())
            .unwrap_err()
            .allows_native_fallback()
    );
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
fn p22_review_ordinary_bisected_atlas_keeps_the_main_writer_refusal() {
    use catallax_shapes::{BSplineCurve, BSplineSurface, RationalAtlas};

    let mut dec = Decider::default();
    let [lo, cut, hi] = ["79/64", "1265/1024", "633/512"].map(fixture::q);
    let mut definition = fixture::bore();
    let face = &mut definition.faces[2];
    let mut controls = Vec::new();
    for (i, x) in ["-2", "-2/3", "2/3", "2"].into_iter().enumerate() {
        for (x, z) in [(x, "0"), (["-2", "3", "-3", "2"][i], "0.5"), (x, "1")] {
            controls.push(Point3::new(
                fixture::q(x).into(),
                (-2).into(),
                fixture::q(z).into(),
            ));
        }
    }
    let carrier = BSplineSurface::new(
        [3, 2],
        [
            [vec![lo.clone(); 4], vec![hi.clone(); 4]].concat(),
            ["0", "0", "0", "1", "1", "1"].map(fixture::q).to_vec(),
        ],
        [4, 3],
        controls,
        vec![1.into(); 12],
        &mut dec,
    )
    .unwrap();
    let [atlas]: [_; 1] = RationalAtlas::partition(carrier, [false; 2], &mut dec)
        .unwrap()
        .try_into()
        .unwrap();
    assert!(
        atlas
            .charts()
            .iter()
            .any(|chart| chart.patch().domain()[0].contains(&cut))
    );
    face.surface = Surface::BSpline(atlas.into());

    let mut bindings = Vec::new();
    for (use_index, trim) in face.loops[0].iter_mut().enumerate() {
        for [u, _] in &mut trim.uv {
            *u = if u.sign() == catallax_numbers::Sign::Negative {
                lo.clone()
            } else {
                hi.clone()
            };
        }
        let mut ends = trim.uv.clone();
        if trim.sense == Sense::Reversed {
            ends.reverse();
        }
        let edge = &definition.edges[trim.edge];
        bindings.push(n::NumericalNativeTrim {
            tag: n::CopyTag::Independent,
            face: face.key.clone(),
            boundary: 0,
            use_index,
            edge: edge.key.clone(),
            curve: BSplineCurve::new(
                1,
                edge.parameters
                    .iter()
                    .flat_map(|value| [value.clone(), value.clone()])
                    .collect(),
                ends.map(|[u, v]| Point3::new(u.into(), v.into(), 0.into()))
                    .to_vec(),
                vec![1.into(); 2],
                &mut dec,
            )
            .unwrap(),
        });
    }
    let body =
        n::build_with_native_trims(definition, bindings, Default::default(), &mut dec).unwrap();
    let options = NumericalStepOptions::default();
    output::build(&body, &options, &mut dec).unwrap();
    let coarse = NumericalStepOptions {
        significant_digits: 3,
        max_scalar_rounding_error_mm: fixture::q("1/1000"),
        ..options
    };
    let Err(error) = output::build(&body, &coarse, &mut dec) else {
        panic!("the writer accepted a moved cut on an ordinary atlas");
    };
    assert_eq!(error.code, "step.numerical-rounding-topology");
    assert!(
        error
            .detail
            .ends_with("the written atlas source no longer has the original charts")
    );
    assert!(
        output::build_for_selection(&body, &coarse, &mut Decider::default())
            .unwrap_err()
            .allows_native_fallback()
    );
}

#[test]
fn p22_review_authored_annuli_keep_the_main_full_circle_refusal() {
    for use_atlas in [false, true] {
        let body = native_annulus::native_annulus("1.1", use_atlas).unwrap();
        let Err(error) = output::build(
            &body,
            &NumericalStepOptions::default(),
            &mut Decider::default(),
        ) else {
            panic!("the writer accepted authored full-circle pcurves, atlas={use_atlas}");
        };
        assert_eq!(error.code, "step.numerical-unsupported");
        assert_eq!(
            error.detail,
            "a closed circle with a fitted pcurve needs a jointly representable full-period knot domain"
        );
        // A closed-circle atlas without exact winding is not promoted.
        // RationalPatch is still outside the winding writer's family.
        assert_eq!(
            output::build_for_selection(
                &body,
                &NumericalStepOptions::default(),
                &mut Decider::default()
            )
            .unwrap_err()
            .allows_native_fallback(),
            use_atlas
        );
    }
}

#[test]
fn stale_handover_native_trim_addresses_are_refused() {
    use catallax_numbers::transfer;

    let mut dec = Decider::default();
    let body = winding_bore::body(0, false, &mut dec);
    let binding = &body.native_trims()[0];
    let encoded = transfer::encode(&body, &mut dec).unwrap();
    let digest_start = encoded.len() - 32;
    let missing_edge = "x".repeat(binding.edge.len());
    let missing_face = "x".repeat(binding.face.len());
    let face = binding.face.as_str();
    let edge = binding.edge.as_str();
    let stale_slot = "native trim has a stale loop/use address";
    let rounding = "step.numerical-rounding-topology";
    let seam = &body.native_trims()[1];
    let second_seam = &body.native_trims()[3];
    assert_eq!(seam.edge, second_seam.edge);
    for (index, face, boundary, slot, edge, code, detail) in [
        (
            0,
            face,
            0,
            0,
            missing_edge.as_str(),
            rounding,
            "native trim lost its stable edge",
        ),
        (
            0,
            missing_face.as_str(),
            0,
            0,
            edge,
            rounding,
            "native trim lost its stable face",
        ),
        (0, face, 10, 0, edge, rounding, stale_slot),
        (0, face, 0, 10, edge, rounding, stale_slot),
        (
            0,
            face,
            0,
            0,
            "rim-1",
            rounding,
            "native trim address names a different edge",
        ),
        (
            3,
            &seam.face,
            seam.boundary,
            seam.use_index,
            &seam.edge,
            "numerical.invalid-trim",
            "duplicate native trim binding",
        ),
    ] {
        let binding = &body.native_trims()[index];
        let original = handover_trim_address(
            &binding.face,
            binding.boundary,
            binding.use_index,
            &binding.edge,
        );
        let offset = encoded[..digest_start]
            .windows(original.len())
            .rposition(|window| window == original)
            .unwrap();
        let mut bytes = encoded.clone();
        bytes[offset..offset + original.len()]
            .copy_from_slice(&handover_trim_address(face, boundary, slot, edge));
        let restored = decode_edited_handover(bytes, &mut dec);
        let trim = &restored.native_trims()[index];
        assert_eq!(
            (
                trim.face.as_str(),
                trim.boundary,
                trim.use_index,
                trim.edge.as_str()
            ),
            (face, boundary, slot, edge)
        );
        let error = output::build(&restored, &Default::default(), &mut dec).unwrap_err();
        assert_eq!(error.code, code);
        assert_eq!(error.detail, detail);
    }
}

/// A count in a handover: one byte each for the small ones here.
fn handover_count(value: usize) -> [u8; 1] {
    assert!(value < 0x80);
    [value as u8]
}

fn handover_trim_address(face: &str, boundary: usize, slot: usize, edge: &str) -> Vec<u8> {
    [
        &handover_count(face.len())[..],
        face.as_bytes(),
        &handover_count(boundary),
        &handover_count(slot),
        &handover_count(edge.len()),
        edge.as_bytes(),
    ]
    .concat()
}

fn decode_edited_handover(mut bytes: Vec<u8>, dec: &mut Decider) -> n::NumericalBody {
    let digest_start = bytes.len() - 32;
    let digest = catallax_import::sha256_hex(&bytes[..digest_start]);
    for (i, byte) in bytes[digest_start..].iter_mut().enumerate() {
        *byte = u8::from_str_radix(&digest[i * 2..i * 2 + 2], 16).unwrap();
    }
    catallax_numbers::transfer::decode(&bytes, dec).unwrap()
}

#[test]
fn stale_handover_rim_cannot_extend_its_curve_to_the_finite_edge() {
    use catallax_numbers::transfer;
    use catallax_shapes::BSplineCurve;
    use fixture::q;

    let mut dec = Decider::default();
    let body = winding_bore::body(0, false, &mut dec);
    let mut bindings = body.native_trims().to_vec();
    let rim = &mut bindings[0].curve;
    let [start, end] = rim.domain().map(Rational::clone);
    let half = &end / &q("2");
    let quarter = &half / &q("2");
    let knots = |middle: &Rational, end: &Rational| {
        vec![
            start.clone(),
            start.clone(),
            middle.clone(),
            end.clone(),
            end.clone(),
        ]
    };
    let full = knots(&half, &end);
    let short = knots(&quarter, &half);
    let first = rim.control(0).clone();
    let last = rim.control(1).clone();
    *rim = BSplineCurve::new(
        1,
        full.clone(),
        vec![
            first.clone(),
            Point3::new(2.into(), first.y, 0.into()),
            last,
        ],
        vec![1.into(); 3],
        &mut dec,
    )
    .unwrap();
    let body = n::build_with_native_trims(
        body.definition().clone(),
        bindings,
        body.options().clone(),
        &mut dec,
    )
    .unwrap();
    output::build(&body, &Default::default(), &mut dec).unwrap();

    let mut encoded = transfer::encode(&body, &mut dec).unwrap();
    let knot_record = |knots: &Vec<Rational>, dec: &mut Decider| {
        let archive = transfer::encode(knots, dec).unwrap();
        // The version, the type's name after its length, and no shared record.
        let name = std::any::type_name::<Vec<Rational>>().len();
        let root = 12 + handover_count(name).len() + name + 2;
        // Its length is replaced with it.
        let record = archive[root..archive.len() - 32].to_vec();
        assert_eq!(record[0..1], handover_count(record.len() - 1));
        record
    };
    let original = knot_record(&full, &mut dec);
    let replacement = knot_record(&short, &mut dec);
    let mut offsets = encoded
        .windows(original.len())
        .enumerate()
        .filter_map(|(offset, window)| (window == original).then_some(offset));
    let offset = offsets.next().unwrap();
    assert_eq!(offsets.next(), None);
    encoded.splice(offset..offset + original.len(), replacement);
    let restored = decode_edited_handover(encoded, &mut dec);
    assert_eq!(restored.native_trims()[0].curve.knots(), short);
    let error = output::build(&restored, &Default::default(), &mut dec).unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    assert_eq!(
        error.detail,
        "native trim does not cover the complete finite edge interval"
    );
}

#[test]
fn stale_handover_rim_cannot_use_the_opposite_rims_pcurve() {
    let mut dec = Decider::default();
    let body = winding_bore::body(0, false, &mut dec);
    let mut encoded = catallax_numbers::transfer::encode(&body, &mut dec).unwrap();
    let curve_range = |bytes: &[u8], pair: &[n::NumericalNativeTrim]| {
        let address = |binding: &n::NumericalNativeTrim| {
            handover_trim_address(
                &binding.face,
                binding.boundary,
                binding.use_index,
                &binding.edge,
            )
        };
        let offset = |key: &[u8]| {
            bytes[..bytes.len() - 32]
                .windows(key.len())
                .rposition(|window| window == key)
                .unwrap()
        };
        let key = address(&pair[0]);
        offset(&key) + key.len()..offset(&address(&pair[1]))
    };
    let bindings = body.native_trims();
    let lower = curve_range(&encoded, &bindings[0..2]);
    let upper = curve_range(&encoded, &bindings[2..4]);
    assert_eq!(lower.len(), upper.len());
    encoded.copy_within(upper, lower.start);
    let restored = decode_edited_handover(encoded, &mut dec);
    let rim = &restored.native_trims()[0];
    assert_eq!(rim.edge, "rim-0");
    assert_eq!(rim.curve.knots(), bindings[0].curve.knots());
    assert!(
        rim.curve
            .controls()
            .all(|uv| uv.y.as_rational() == Some(1.into()))
    );
    let error = output::build(&restored, &Default::default(), &mut dec).unwrap_err();
    assert_eq!(error.code, "numbers.numerical-tolerance-exceeded");
    assert!(error.detail.contains("trim.native-endpoint-position"));
}

#[test]
fn p22_proved_winding_exports_after_handover() {
    use catallax_numbers::transfer;

    let mut dec = Decider::default();
    for (axis, split) in [(0, false), (1, false), (0, true)] {
        let body = winding_bore::body(axis, split, &mut dec);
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
