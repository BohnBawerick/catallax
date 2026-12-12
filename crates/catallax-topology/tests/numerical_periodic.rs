//! Complete circular rims need an explicit paired seam before a cylinder chart closes.
#[path = "common/periodic.rs"]
mod fixture;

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

/// An annulus on a flat rational patch, inner radius 1 and the given outer
/// radius, each rim a cubic u/v approximation of its circle. The cubic is
/// about 0.008 mm off the circle, so each rim stores about that tolerance.
fn native_annulus(outer: &str) -> Result<n::NumericalBody, catallax_numbers::Refusal> {
    use catallax_numbers::Real;
    use catallax_shapes::{
        BSplineCurve, BSplineSurface, Point3, RationalPatch, SplineSupport, Surface,
    };
    let mut definition = fixture::annulus(outer);
    let mut dec = Decider::default();
    let patch = BSplineSurface::new(
        [1, 1],
        [
            vec![
                fixture::q("-2"),
                fixture::q("-2"),
                fixture::q("2"),
                fixture::q("2"),
            ],
            vec![
                fixture::q("-2"),
                fixture::q("-2"),
                fixture::q("2"),
                fixture::q("2"),
            ],
        ],
        [2, 2],
        [[-2, -2, 0], [-2, 2, 0], [2, -2, 0], [2, 2, 0]]
            .into_iter()
            .map(|[x, y, z]| Point3::new(x.into(), y.into(), z.into()))
            .collect(),
        vec![Real::one(); 4],
        &mut dec,
    )
    .unwrap();
    definition.faces[0].surface = Surface::BSpline(SplineSupport::RationalPatch(
        RationalPatch::new(patch, &mut dec).unwrap(),
    ));
    let period = catallax_numbers::Ball::pi(128).mid() * fixture::q("2");
    let quarter = &period / &fixture::q("4");
    let knots = std::iter::repeat_n(fixture::q("0"), 4)
        .chain((1..4).flat_map(|i| {
            std::iter::repeat_n(&quarter * &catallax_numbers::Rational::from_i64(i), 3)
        }))
        .chain(std::iter::repeat_n(period, 4))
        .collect::<Vec<_>>();
    const K: &str = "0.5522847498307936";
    const M: &str = "-0.5522847498307936";
    const CONTROLS: [[&str; 2]; 13] = [
        ["1", "0"],
        ["1", K],
        [K, "1"],
        ["0", "1"],
        [M, "1"],
        ["-1", K],
        ["-1", "0"],
        ["-1", M],
        [M, "-1"],
        ["0", "-1"],
        [K, "-1"],
        ["1", M],
        ["1", "0"],
    ];
    let mut bindings = Vec::new();
    for (boundary, radius) in [(0, outer), (1, "1")] {
        let radius = fixture::q(radius);
        let controls = CONTROLS
            .into_iter()
            .map(|[u, v]| {
                Point3::new(
                    (&fixture::q(u) * &radius).into(),
                    (&fixture::q(v) * &radius).into(),
                    0.into(),
                )
            })
            .collect();
        bindings.push(n::NumericalNativeTrim {
            tag: catallax_topology::numerical::CopyTag::Independent,
            face: definition.faces[0].key.clone(),
            boundary,
            use_index: 0,
            edge: definition.edges[definition.faces[0].loops[boundary][0].edge]
                .key
                .clone(),
            curve: BSplineCurve::new(3, knots.clone(), controls, vec![Real::one(); 13], &mut dec)
                .unwrap(),
        });
    }
    n::build_with_native_trims(definition, bindings, NumericalOptions::default(), &mut dec)
}

#[test]
fn rational_patch_native_circles_retain_only_sampled_boundary_evidence() {
    use catallax_numbers::NumericalCheck;
    let body = native_annulus("1.1").unwrap();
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
    let refused = native_annulus("1.03").unwrap_err();
    assert_eq!(refused.code, "numerical.tolerance-pair");
    let warned = native_annulus("1.05").unwrap();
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
    let clear = native_annulus("1.1").unwrap();
    assert!(
        !clear
            .tolerances()
            .warnings
            .iter()
            .any(|warning| matches!(warning, n::ToleranceWarning::Pair(_)))
    );
}
