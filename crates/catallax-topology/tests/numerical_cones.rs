//! Cone chart constraints through the public native-trim build entry.
#[allow(dead_code)]
#[path = "common/cones.rs"]
mod fixture;

use catallax_numbers::{Decider, Real};
use catallax_shapes::{BSplineCurve, Curve, Point3, Surface};
use catallax_topology::{Sense, numerical as n};

fn native_seam(d: &n::NumericalDefinition) -> n::NumericalNativeTrim {
    let face = d
        .faces
        .iter()
        .find(|f| matches!(f.surface, Surface::Cone(_) | Surface::Cylinder(_)))
        .unwrap();
    let (use_index, trim) = face.loops[0]
        .iter()
        .enumerate()
        .find(|(_, t)| matches!(d.edges[t.edge].curve, Curve::Line(_)))
        .unwrap();
    let edge = &d.edges[trim.edge];
    let mut ends = trim.uv.clone();
    if trim.sense == Sense::Reversed {
        ends.reverse();
    }
    let mut interval = edge.parameters.clone();
    if interval[0] > interval[1] {
        interval.reverse();
        ends.reverse();
    }
    let curve = BSplineCurve::new(
        1,
        vec![
            interval[0].clone(),
            interval[0].clone(),
            interval[1].clone(),
            interval[1].clone(),
        ],
        ends.map(|[u, v]| Point3::new(u.into(), v.into(), Real::zero()))
            .to_vec(),
        vec![Real::one(); 2],
        &mut Decider::default(),
    )
    .unwrap();
    n::NumericalNativeTrim {
        tag: catallax_topology::numerical::CopyTag::Independent,
        face: face.key.clone(),
        boundary: 0,
        use_index,
        edge: edge.key.clone(),
        curve,
    }
}

#[test]
fn native_cone_trims_keep_complete_positive_height_and_periodic_domains() {
    let positive = fixture::positive_bore();
    n::build(
        positive.clone(),
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let negative = fixture::negative_height_bore();
    let error = n::build(
        negative.clone(),
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    let body = n::build_with_native_trims(
        positive.clone(),
        vec![native_seam(&positive)],
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let counts = body.counts();
    assert_eq!((counts.faces, counts.edges, counts.vertices), (7, 15, 10));
    let error = n::build_with_native_trims(
        negative.clone(),
        vec![native_seam(&negative)],
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "numerical.native-cone-domain-unverified");

    // Positive endpoints do not authorize an interior apex crossing or a
    // second angular turn hidden in the native parameter-curve hull.
    for apex in [true, false] {
        let mut binding = native_seam(&positive);
        let controls: Vec<_> = binding.curve.controls().cloned().collect();
        let mut middle = controls[0].clone();
        if apex {
            middle.y = Real::from_i64(-8);
        } else {
            middle.x = (catallax_numbers::Ball::pi(128).mid().mul_pow2(2)).into();
        }
        let [lo, hi] = binding.curve.domain();
        binding.curve = BSplineCurve::new(
            2,
            vec![
                lo.clone(),
                lo.clone(),
                lo.clone(),
                hi.clone(),
                hi.clone(),
                hi.clone(),
            ],
            vec![controls[0].clone(), middle, controls[1].clone()],
            vec![Real::one(); 3],
            &mut Decider::default(),
        )
        .unwrap();
        let error = n::build_with_native_trims(
            positive.clone(),
            vec![binding],
            n::NumericalOptions::default(),
            &mut Decider::default(),
        )
        .unwrap_err();
        assert_eq!(error.code, "numerical.native-cone-domain-unverified");
    }
}

#[test]
fn nearly_full_cylinder_keeps_an_authored_curve_whose_hull_crosses_one_turn() {
    check_authored_cylinder(2);
    check_authored_cylinder(3);
}

fn check_authored_cylinder(steps: i64) {
    use catallax_numbers::{Ball, Rational};
    let q = Rational::from_i64;
    let epsilon = Rational::parse("0.00000001").unwrap();
    let u = &Ball::pi(128).mid().mul_pow2(1) - &epsilon;
    use catallax_shapes::{Circle, Cylinder, Line, Vector3};
    // Put the left and right generators at disjoint heights. Their physical
    // separation then satisfies T5 independently of the angular trim test.
    let uv = [
        [q(0), q(0)],
        [q(3), q(0)],
        [q(3), q(2)],
        [u.clone(), q(2)],
        [u.clone(), q(3)],
        [q(2), q(3)],
        [q(2), q(1)],
        [q(0), q(1)],
    ];
    let vertices: Vec<_> = uv
        .iter()
        .enumerate()
        .map(|(i, [angle, z])| {
            let phase = Ball::from_rational(angle, 128);
            n::NumericalVertex {
                key: format!("v{i}"),
                position: [phase.cos().mid(), phase.sin().mid(), z.clone()],
            }
        })
        .collect();
    let z_axis = Vector3::new(0.into(), 0.into(), 1.into());
    let x_axis = Vector3::new(1.into(), 0.into(), 0.into());
    let mut edges = Vec::new();
    let mut trims = Vec::new();
    for i in 0..uv.len() {
        let j = (i + 1) % uv.len();
        let (curve, parameters) = if uv[i][1] == uv[j][1] {
            (
                Curve::Circle(Circle {
                    center: Point3::new(0.into(), 0.into(), uv[i][1].clone().into()),
                    normal: z_axis.clone(),
                    radius_sq: 1.into(),
                    ref_dir: x_axis.clone(),
                }),
                [uv[i][0].clone(), uv[j][0].clone()],
            )
        } else {
            let p = &vertices[i].position;
            (
                Curve::Line(Line {
                    origin: Point3::new(p[0].clone().into(), p[1].clone().into(), 0.into()),
                    dir: z_axis.clone(),
                }),
                [uv[i][1].clone(), uv[j][1].clone()],
            )
        };
        edges.push(n::NumericalEdge {
            key: format!("e{i}"),
            curve,
            parameters,
            vertices: [i, j],
        });
        trims.push(n::NumericalTrim {
            tag: n::CopyTag::Independent,
            edge: i,
            sense: Sense::Same,
            uv: [uv[i].clone(), uv[j].clone()],
        });
    }
    let face = n::NumericalFace {
        key: "wall".into(),
        surface: Surface::Cylinder(Cylinder {
            origin: Point3::new(0.into(), 0.into(), 0.into()),
            axis: z_axis,
            radius_sq: 1.into(),
            ref_dir: x_axis,
        }),
        sense: Sense::Same,
        loops: vec![trims],
    };
    let source = n::NumericalDefinition {
        name: "open-nearly-full-cylinder".into(),
        vertices,
        edges,
        faces: vec![face],
    };
    let curve = |offset: i64| {
        let controls = [
            u.clone(),
            &u + &(&epsilon * &q(offset)),
            u.clone(),
            u.clone(),
        ]
        .into_iter()
        .enumerate()
        .map(|(j, angle)| {
            Point3::new(
                angle.into(),
                Rational::from_ratio(6 + j as i64, 3).unwrap().into(),
                0.into(),
            )
        })
        .collect();
        BSplineCurve::new(
            3,
            [2, 2, 2, 2, 3, 3, 3, 3].map(q).to_vec(),
            controls,
            vec![Real::one(); 4],
            &mut Decider::default(),
        )
        .unwrap()
    };
    let binding = n::NumericalNativeTrim {
        face: source.faces[0].key.clone(),
        boundary: 0,
        use_index: 3,
        edge: source.edges[3].key.clone(),
        curve: curve(steps),
        tag: n::CopyTag::Independent,
    };
    let options = n::NumericalOptions {
        tolerance_mm: Rational::parse("0.000001").unwrap(),
        vertex_tolerance_mm: None,
    };
    let mut dec = Decider::default();
    if steps == 3 {
        let mut fitted = binding.clone();
        fitted.tag = n::CopyTag::FittedCylinder;
        fitted.curve = curve(0);
        let initial = n::build_surface_with_native_trims(
            source.clone(),
            vec![fitted],
            options.clone(),
            &mut dec,
        )
        .unwrap();
        let mut replacement = initial.native_trims().to_vec();
        replacement[0].curve = binding.curve.clone();
        let rebuilt = initial
            .rebuild_with_native_trims(source.clone(), replacement, options.clone(), &mut dec)
            .unwrap();
        assert_eq!(rebuilt.native_trims()[0].tag, n::CopyTag::Independent);
    }
    let patch =
        n::build_surface_with_native_trims(source, vec![binding], options, &mut dec).unwrap();
    assert_eq!(
        (
            patch.counts().faces,
            patch.counts().edges,
            patch.counts().vertices
        ),
        (1, 8, 8)
    );
}

#[test]
fn authored_bore_seams_can_bend_together_outside_the_affine_cell() {
    let d = fixture::periodic::bore();
    let wall = d.faces.last().unwrap();
    let bend = catallax_numbers::Rational::parse("0.00000001").unwrap();
    let bindings = [1, 3].map(|use_index| {
        let trim = &wall.loops[0][use_index];
        let angle = &trim.uv[0][0];
        n::NumericalNativeTrim {
            face: wall.key.clone(),
            boundary: 0,
            use_index,
            edge: d.edges[trim.edge].key.clone(),
            tag: n::CopyTag::Independent,
            curve: BSplineCurve::new(
                2,
                [0, 0, 0, 1, 1, 1]
                    .map(catallax_numbers::Rational::from_i64)
                    .to_vec(),
                vec![
                    Point3::new(angle.clone().into(), 0.into(), 0.into()),
                    Point3::new(
                        (angle + &bend).into(),
                        catallax_numbers::Rational::one().mul_pow2(-1).into(),
                        0.into(),
                    ),
                    Point3::new(angle.clone().into(), 1.into(), 0.into()),
                ],
                vec![Real::one(); 3],
                &mut Decider::default(),
            )
            .unwrap(),
        }
    });
    let body = n::build_with_native_trims(
        d,
        bindings.into(),
        n::NumericalOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(body.native_trims().len(), 2);
    let c = body.counts();
    assert_eq!((c.faces, c.edges, c.vertices), (7, 15, 10));
}

#[test]
fn sloping_paired_cells_bound_the_complete_native_hull_not_its_u_box() {
    for (definition, error) in [
        (
            fixture::positive_bore(),
            "numerical.native-cone-domain-unverified",
        ),
        (
            fixture::periodic::bore(),
            "numerical.native-cylinder-domain-unverified",
        ),
    ] {
        check_sloping_cell(definition, error);
    }
}

fn check_sloping_cell(mut definition: n::NumericalDefinition, expected: &str) {
    use catallax_numbers::Rational;
    let drift = Rational::parse("0.000000000001").unwrap();
    let face = definition
        .faces
        .iter_mut()
        .find(|face| matches!(face.surface, Surface::Cone(_) | Surface::Cylinder(_)))
        .unwrap();
    for uv in face
        .loops
        .iter_mut()
        .flatten()
        .flat_map(|trim| &mut trim.uv)
    {
        uv[0] = &uv[0] + &(&drift * &uv[1]);
    }
    let fitted_cylinder = matches!(face.surface, Surface::Cylinder(_));
    let mut binding = native_seam(&definition);
    if fitted_cylinder {
        binding.tag = n::CopyTag::FittedCylinder;
    }
    let options = n::NumericalOptions {
        tolerance_mm: Rational::parse("0.0000001").unwrap(),
        vertex_tolerance_mm: None,
    };
    let body = n::build_with_native_trims(
        definition.clone(),
        vec![binding.clone()],
        options.clone(),
        &mut Decider::default(),
    )
    .unwrap();
    let counts = body.counts();
    assert_eq!((counts.faces, counts.edges, counts.vertices), (7, 15, 10));

    // The forged control leaves the sloping cut between valid endpoints, but
    // remains inside the unchanged global u bounds and physical tolerance.
    let controls: Vec<_> = binding.curve.controls().cloned().collect();
    let x = controls
        .iter()
        .map(|p| p.x.as_rational().unwrap())
        .collect::<Vec<_>>();
    let y = controls
        .iter()
        .map(|p| p.y.as_rational().unwrap())
        .collect::<Vec<_>>();
    let face = definition
        .faces
        .iter()
        .find(|face| matches!(face.surface, Surface::Cone(_) | Surface::Cylinder(_)))
        .unwrap();
    let mut values = face
        .loops
        .iter()
        .flatten()
        .flat_map(|trim| &trim.uv)
        .map(|uv| &uv[0]);
    let first = values.next().unwrap();
    let (lo, hi) = values.fold((first, first), |(lo, hi), value| {
        (lo.min(value), hi.max(value))
    });
    let high_cut = x[0] > (lo + hi).mul_pow2(-1);
    let bulge = (&x[1] - &x[0]).abs().mul_pow2(-2);
    let middle = Point3::new(
        ((&x[0] + &x[1]).mul_pow2(-1) + if high_cut { bulge.clone() } else { -bulge }).into(),
        (&y[0] + &y[1]).mul_pow2(-1).into(),
        Real::zero(),
    );
    let [lo, hi] = binding.curve.domain();
    binding.curve = BSplineCurve::new(
        2,
        vec![
            lo.clone(),
            lo.clone(),
            lo.clone(),
            hi.clone(),
            hi.clone(),
            hi.clone(),
        ],
        vec![controls[0].clone(), middle, controls[1].clone()],
        vec![Real::one(); 3],
        &mut Decider::default(),
    )
    .unwrap();
    let error =
        n::build_with_native_trims(definition, vec![binding], options, &mut Decider::default())
            .unwrap_err();
    assert_eq!(error.code, expected);
}
