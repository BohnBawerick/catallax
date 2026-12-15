//! Complete circular rims need an explicit paired seam before a cylinder chart closes.
#[path = "common/periodic.rs"]
mod fixture;
#[path = "common/native_annulus.rs"]
mod native_annulus;
#[path = "common/unit_circle.rs"]
mod unit_circle;
use native_annulus::native_annulus;

use catallax_numbers::Decider;
use catallax_topology::numerical::{self as n, NumericalOptions};

#[test]
fn complete_rims_and_one_paired_seam_admit_a_closed_bore() {
    let body = n::build(
        fixture::bore(),
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let counts = body.counts();
    assert_eq!((counts.faces, counts.edges, counts.vertices), (7, 15, 10));
    assert_eq!((counts.shells, counts.lumps), (1, 1));
    assert_eq!(body.evidence().tolerance_mm(), &fixture::q("1/100"));
}

#[test]
fn elliptic_wall_requires_both_rims_to_be_single_ellipse_edges() {
    use catallax_shapes::{Curve, Ellipse, EllipticCylinder, Surface};
    use fixture::q;

    let mut definition = fixture::bore();
    let wall = definition.faces.len() - 1;
    let lower = definition.faces[wall].loops[0][0].edge;
    let upper = definition.faces[wall].loops[0][2].edge;
    let circle_edge = definition.edges[upper].clone();
    let minor = q("0.9999999");
    let minor_sq = &minor * &minor;
    let Surface::Cylinder(cylinder) = &definition.faces[wall].surface else {
        panic!("expected a cylinder");
    };
    definition.faces[wall].surface = Surface::EllipticCylinder(EllipticCylinder {
        origin: cylinder.origin.clone(),
        axis: cylinder.axis.clone(),
        major_dir: cylinder.ref_dir.clone(),
        major_sq: cylinder.radius_sq.clone(),
        minor_sq: minor_sq.clone().into(),
    });
    for index in [lower, upper] {
        let edge = &mut definition.edges[index];
        let Curve::Circle(circle) = &edge.curve else {
            panic!("expected a circular rim");
        };
        edge.curve = Curve::Ellipse(Ellipse {
            center: circle.center.clone(),
            normal: circle.normal.clone(),
            major_dir: circle.ref_dir.clone(),
            major_sq: circle.radius_sq.clone(),
            minor_sq: minor_sq.clone().into(),
        });
    }
    let build = |definition| {
        n::build(
            definition,
            NumericalOptions::default(),
            &mut Decider::default(),
        )
    };
    build(definition.clone()).unwrap();

    let period = circle_edge.parameters[1].clone();
    let half = &period / &q("2");
    let [anchor, _] = circle_edge.vertices;
    let opposite = definition.vertices.len();
    definition.vertices.push(n::NumericalVertex {
        key: "opposite-upper-anchor".into(),
        position: [q("-1"), q("0"), q("1")],
    });
    definition.edges[upper] = n::NumericalEdge {
        parameters: [q("0"), half.clone()],
        vertices: [anchor, opposite],
        ..circle_edge.clone()
    };
    let second_upper = definition.edges.len();
    definition.edges.push(n::NumericalEdge {
        key: "second-upper-semicircle".into(),
        parameters: [half.clone(), period.clone()],
        vertices: [opposite, anchor],
        ..circle_edge
    });
    let boundary = &mut definition.faces[wall].loops[0];
    let mut second = boundary[2].clone();
    second.edge = second_upper;
    boundary[2].uv[1] = [half, q("1")];
    second.uv[0] = boundary[2].uv[1].clone();
    boundary.insert(3, second);

    let cap = &mut definition.faces[1].loops[1];
    let mut second = cap[0].clone();
    second.edge = second_upper;
    cap[0].uv[0] = [q("-1"), q("0")];
    second.uv[1] = cap[0].uv[0].clone();
    cap.insert(0, second);

    let error = build(definition).unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(error.detail.contains("two complete rims"), "{error:?}");
}

#[test]
fn closed_partial_arcs_extra_turns_and_implicit_closure_refuse() {
    for kind in 0..3 {
        let mut definition = fixture::bore();
        let rim = definition
            .edges
            .iter()
            .position(|e| e.key == "rim-0")
            .unwrap();
        match kind {
            0 => definition.edges[rim].parameters[1] = fixture::q("1"),
            1 => {
                definition.edges[rim].parameters[1] =
                    &definition.edges[rim].parameters[1] * &fixture::q("2")
            }
            _ => {
                let mut coincident = definition.vertices[8].clone();
                coincident.key = "unsewn-coincident-anchor".into();
                definition.edges[rim].vertices[1] = definition.vertices.len();
                definition.vertices.push(coincident);
            }
        }
        assert!(
            n::build(
                definition,
                NumericalOptions::default(),
                &mut Decider::default()
            )
            .is_err()
        );
    }
}

#[test]
fn separate_seam_edges_wrong_winding_and_double_period_cells_refuse() {
    for kind in 0..3 {
        let mut definition = fixture::bore();
        let wall = definition.faces.len() - 1;
        match kind {
            0 => {
                let mut duplicate = definition.edges.last().unwrap().clone();
                duplicate.key = "unshared-seam".into();
                definition.faces[wall].loops[0][3].edge = definition.edges.len();
                definition.edges.push(duplicate);
            }
            1 => definition.faces[wall].loops[0][3].sense = catallax_topology::Sense::Same,
            _ => {
                for trim in &mut definition.faces[wall].loops[0] {
                    for uv in &mut trim.uv {
                        uv[0] = &uv[0] * &fixture::q("2");
                    }
                }
            }
        }
        assert!(
            n::build(
                definition,
                NumericalOptions::default(),
                &mut Decider::default()
            )
            .is_err()
        );
    }
}

#[test]
fn translated_seam_branches_may_slope_within_the_numerical_tolerance() {
    let mut definition = fixture::bore();
    for trim in definition
        .faces
        .last_mut()
        .unwrap()
        .loops
        .iter_mut()
        .flatten()
    {
        for uv in &mut trim.uv {
            uv[0] = &uv[0] + &(&uv[1] * &fixture::q("1/100000000"));
        }
    }
    n::build(
        definition,
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
}

#[test]
fn a_shared_seam_cannot_fall_back_to_a_near_turn_chart() {
    let mut definition = fixture::bore();
    for trim in definition
        .faces
        .last_mut()
        .unwrap()
        .loops
        .iter_mut()
        .flatten()
    {
        for uv in &mut trim.uv {
            if uv[0] > fixture::q("1") {
                uv[0] = &uv[0] - &fixture::q("1/1000");
            }
        }
    }
    let error = n::build(
        definition,
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(error.detail.contains("paired seam"));
}

#[test]
fn continuous_circle_clearance_respects_the_requested_tolerance() {
    let definition = fixture::bore_with_radius("399/200");
    assert!(
        n::build(
            definition.clone(),
            NumericalOptions::default(),
            &mut Decider::default()
        )
        .is_err()
    );
    let body = n::build(
        definition,
        NumericalOptions {
            tolerance_mm: fixture::q("1/1000"),
            vertex_tolerance_mm: None,
        },
        &mut Decider::default(),
    )
    .unwrap();
    assert!(body.evidence().checks().iter().any(|check| matches!(check,
        catallax_numbers::NumericalCheck::Passed { name,.. } if name=="trim.continuous-circle-hole-clearance")));
}

#[test]
fn a_split_circular_hole_cannot_hide_a_nested_elliptic_hole() {
    use catallax_numbers::Ball;
    use catallax_shapes::{Curve, Ellipse, Point3, Vector3};
    use fixture::q;

    let mut definition = fixture::bore();
    definition.faces.truncate(1);
    let mut rim = definition.edges[definition.faces[0].loops[1][0].edge].clone();
    let trim = definition.faces[0].loops[1][0].clone();
    definition.vertices.truncate(4);
    definition.edges.truncate(4);
    let minus = [q("-1"), q("0")];
    let plus = [q("1"), q("0")];
    let center = [&q("99/100") * &q("99/101"), &q("99/100") * &q("20/101")];
    let major = q("3/2000");
    let minor = q("1/1000");
    let anchor = [&center[0] + &major, center[1].clone()];
    for (index, [x, y]) in [plus.clone(), minus.clone(), anchor.clone()]
        .into_iter()
        .enumerate()
    {
        definition.vertices.push(n::NumericalVertex {
            key: format!("rim-anchor-{index}"),
            position: [x, y, 0.into()],
        });
    }
    let pi = Ball::pi(128).mid();
    let period = &pi * &q("2");
    rim.vertices = [4, 5];
    rim.parameters = [0.into(), pi.clone()];
    definition.edges.push(rim.clone());
    rim.key = "second semicircle".into();
    rim.vertices = [5, 4];
    rim.parameters = [pi, period.clone()];
    definition.edges.push(rim);
    definition.edges.push(n::NumericalEdge {
        key: "nested ellipse".into(),
        curve: Curve::Ellipse(Ellipse {
            center: Point3::new(center[0].clone().into(), center[1].clone().into(), 0.into()),
            normal: Vector3::new(0.into(), 0.into(), 1.into()),
            major_dir: Vector3::new(1.into(), 0.into(), 0.into()),
            major_sq: (&major * &major).into(),
            minor_sq: (&minor * &minor).into(),
        }),
        vertices: [6, 6],
        parameters: [0.into(), period],
    });
    let boundary = |edge, uv| n::NumericalTrim {
        edge,
        uv,
        ..trim.clone()
    };
    definition.faces[0].loops[1] = vec![
        boundary(4, [plus.clone(), minus.clone()]),
        boundary(5, [minus, plus]),
    ];
    definition.faces[0]
        .loops
        .push(vec![boundary(6, [anchor.clone(), anchor])]);
    let error = n::build_surface(
        definition,
        NumericalOptions {
            tolerance_mm: q("1/10000"),
            vertex_tolerance_mm: None,
        },
        &mut Decider::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(error.detail.contains("elliptic clearance"), "{error:?}");
}

#[test]
fn multiple_bores_require_pairwise_clearance_under_the_requested_tolerance() {
    let body = n::build(
        fixture::bores(&["-0.5", "0.5"], "0.4"),
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let counts = body.counts();
    assert_eq!((counts.faces, counts.edges, counts.vertices), (8, 18, 12));
    assert_eq!(body.definition().faces[0].loops.len(), 3);
    for (tolerance, passes) in [("0.01", false), ("0.001", true)] {
        let result = n::build(
            fixture::bores(&["-0.4025", "0.4025"], "0.4"),
            NumericalOptions {
                tolerance_mm: fixture::q(tolerance),
                vertex_tolerance_mm: None,
            },
            &mut Decider::default(),
        );
        if passes {
            result.unwrap();
        } else {
            assert_eq!(result.unwrap_err().code, "numerical.invalid-trim");
        }
    }
    for centers in [["0", "0"], ["-0.2", "0.2"], ["0", "2"]] {
        let error = n::build(
            fixture::bores(&centers, "0.4"),
            NumericalOptions::default(),
            &mut Decider::default(),
        )
        .unwrap_err();
        assert_eq!(error.code, "numerical.invalid-trim");
    }
}

#[test]
fn a_thin_annulus_uses_its_actual_rims_not_crossing_inscribed_chords() {
    let mut definition = fixture::annulus("1.03");
    let reference =
        catallax_shapes::RVector3::new(fixture::q("3/5"), fixture::q("4/5"), fixture::q("0"))
            .to_real();
    for vertex in &mut definition.vertices[..2] {
        vertex.position[0] = fixture::q("3/5");
        vertex.position[1] = fixture::q("4/5");
    }
    for edge in &mut definition.edges[..2] {
        let catallax_shapes::Curve::Circle(circle) = &mut edge.curve else {
            unreachable!()
        };
        circle.ref_dir = reference.clone();
    }
    let catallax_shapes::Curve::Line(seam) = &mut definition.edges[2].curve else {
        unreachable!()
    };
    seam.origin =
        catallax_shapes::RPoint3::new(fixture::q("3/5"), fixture::q("4/5"), fixture::q("0"))
            .to_real();
    for cap in &mut definition.faces[..2] {
        cap.loops[1][0].uv = [
            [fixture::q("3/5"), fixture::q("4/5")],
            [fixture::q("3/5"), fixture::q("4/5")],
        ];
    }
    let catallax_shapes::Surface::Cylinder(wall) = &mut definition.faces[2].surface else {
        unreachable!()
    };
    wall.ref_dir = reference;
    let body = n::build(
        definition,
        NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let counts = body.counts();
    assert_eq!((counts.faces, counts.edges, counts.vertices), (4, 6, 4));
    for (tolerance, passes) in [("0.01", false), ("0.001", true)] {
        let result = n::build(
            fixture::annulus("1.015"),
            NumericalOptions {
                tolerance_mm: fixture::q(tolerance),
                vertex_tolerance_mm: None,
            },
            &mut Decider::default(),
        );
        if passes {
            result.unwrap();
        } else {
            assert_eq!(result.unwrap_err().code, "numerical.invalid-trim");
        }
    }
}

#[test]
fn rational_patch_native_circles_retain_only_sampled_boundary_evidence() {
    use catallax_numbers::NumericalCheck;
    let body = native_annulus("1.1", false).unwrap();
    let passed = |name: &str, scope: &str| {
        body.evidence().checks().iter().any(|check| {
            matches!(check, NumericalCheck::Passed { name: actual, scope: actual_scope }
            if actual == name && actual_scope == scope)
        })
    };
    assert!(passed("trim.sampled-hole-contained-disjoint", "f0"));
    for name in [
        "trim.sampled-boundaries-with-continuous-circle-clearance",
        "trim.continuous-circle-hole-clearance",
        "trim.continuous-circle-outer-clearance",
    ] {
        assert!(!passed(name, "f0"));
    }
    assert!(passed("trim.continuous-circle-hole-clearance", "f1"));
    assert!(passed("trim.continuous-circle-outer-clearance", "f1"));
}

/// Rule T5 (Checkpoint 2 decisions, section 4.3) on the annulus: its two rims
/// share no topology and each stores about 0.008 mm. At 0.03 mm apart their
/// tolerances add up to more than half the distance: an error. At 0.05 mm
/// they add up to more than a fifth: a warning. At 0.1 mm the pair is clear.
#[test]
fn the_pair_rule_refuses_warns_and_clears_with_the_rims_distance() {
    let refused = native_annulus("1.03", false).unwrap_err();
    assert_eq!(refused.code, "numerical.tolerance-pair");
    let warned = native_annulus("1.05", false).unwrap();
    let pairs: Vec<_> = warned
        .tolerances()
        .warnings
        .iter()
        .filter_map(|warning| match warning {
            n::ToleranceWarning::Pair(pair) => Some(pair),
            _ => None,
        })
        .collect();
    assert!(!pairs.is_empty());
    for pair in &pairs {
        let d = pair.distance_mm.to_f64_nearest();
        let sum = pair.tolerance_sum_mm.to_f64_nearest();
        assert!(sum > d / 5.0 && sum <= d / 2.0, "{pair:?}");
    }
    let clear = native_annulus("1.1", false).unwrap();
    assert!(
        !clear
            .tolerances()
            .warnings
            .iter()
            .any(|warning| matches!(warning, n::ToleranceWarning::Pair(_)))
    );
}
