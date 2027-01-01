//! Fillet admission preserves requested tolerance and untouched periodic seam uses.

use catallax_features::fillet::numerical as fillet;
use catallax_numbers::{Decider, Rational, Real, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve, Line, Point3, RationalAtlas, SplineSupport, Surface,
    Vector3,
};
use catallax_topology::numerical::{FittedBody, NumericalOptions};
use catallax_topology::{BodyEdit, BodyKind, EdgeUse, Sense, Shells, UseCopy};
use serde_json::json;

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

// A closed C1 cubic extrusion gives a real periodic support without requiring
// the plane/spline-only exact-body embedding to convert an analytic cylinder.
fn add_periodic_bore(edit: &mut BodyEdit, dec: &mut Decider) {
    let xy = [
        [2, 0],
        [2, 1],
        [1, 2],
        [0, 2],
        [-1, 2],
        [-2, 1],
        [-2, 0],
        [-2, -1],
        [-1, -2],
        [0, -2],
        [1, -2],
        [2, -1],
        [2, 0],
    ];
    let point = |i: usize, z: i64| {
        Point3::new(
            (q("3/2") + Rational::from_ratio(xy[i][0], 4).unwrap()).into(),
            (q("3/2") + Rational::from_ratio(xy[i][1], 4).unwrap()).into(),
            z.into(),
        )
    };
    let knots: Vec<_> = [0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 4]
        .map(Rational::from_i64)
        .to_vec();
    let carrier = BSplineSurface::new(
        [3, 1],
        [knots.clone(), vec![q("0"), q("0"), q("3"), q("3")]],
        [13, 2],
        (0..13).flat_map(|i| [point(i, 0), point(i, 3)]).collect(),
        vec![Real::one(); 26],
        dec,
    )
    .unwrap();
    let [atlas]: [_; 1] = RationalAtlas::partition(carrier, [true, false], dec)
        .unwrap()
        .try_into()
        .unwrap();
    let mut arcs = [[0; 4]; 2];
    for (end, z) in [0, 3].into_iter().enumerate() {
        let vertices: Vec<usize> = (0..4)
            .map(|i| {
                let p = point(3 * i, z);
                let position = [p.x, p.y, p.z].map(|value| value.as_rational().unwrap());
                edit.add_vertex(&format!("bore/v/{end}/{i}"), position)
            })
            .collect();
        let world = BSplineCurve::new(
            3,
            knots.clone(),
            (0..13).map(|i| point(i, z)).collect(),
            vec![Real::one(); 13],
            dec,
        )
        .unwrap();
        for i in 0..4 {
            let range = [i as i64, i as i64 + 1].map(Rational::from_i64);
            arcs[end][i] = edit
                .add_edge(
                    &format!("bore/arc/{end}/{i}"),
                    Curve::BSpline(world.clone()),
                    [vertices[i], vertices[(i + 1) % 4]],
                    range,
                )
                .unwrap();
        }
        let cap = (0..edit.faces().len())
            .find(|face| {
                matches!(edit.surface(*face), Surface::Plane(plane)
                if plane.normal.z.as_rational().is_some_and(|n| n != q("0"))
                    && plane.origin.z.as_rational() == Some(Rational::from_i64(z)))
            })
            .unwrap();
        let (order, sense) = if end == 0 {
            ([0, 1, 2, 3], Sense::Same)
        } else {
            ([3, 2, 1, 0], Sense::Reversed)
        };
        let row = order.map(|i| EdgeUse::new(arcs[end][i], sense, UseCopy::Foot));
        let mut loops = edit.uses(cap).unwrap();
        loops.push(row.to_vec());
        edit.set_uses(cap, &loops).unwrap();
    }
    let ends = [arcs[0][0], arcs[1][0]].map(|arc| edit.edge_ends(arc)[0]);
    let seam = Curve::Line(Line {
        origin: point(0, 0),
        dir: Vector3::new(0.into(), 0.into(), 1.into()),
    });
    let seam = edit
        .add_edge("bore/seam", seam, ends, [q("0"), q("3")])
        .unwrap();
    let own = |edge: usize, sense: Sense, ends: [[i64; 2]; 2]| {
        let ends = ends.map(|uv| uv.map(Rational::from_i64));
        EdgeUse::new(edge, sense, UseCopy::Straight(ends))
    };
    let mut row = vec![own(seam, Sense::Same, [[0, 0], [0, 3]])];
    for i in 0..4 {
        let u = i as i64;
        row.push(own(arcs[1][i], Sense::Same, [[u, 3], [u + 1, 3]]));
    }
    row.push(own(seam, Sense::Reversed, [[4, 3], [4, 0]]));
    for i in (0..4).rev() {
        let u = i as i64;
        row.push(own(arcs[0][i], Sense::Reversed, [[u + 1, 0], [u, 0]]));
    }
    let surface = Surface::BSpline(SplineSupport::RationalAtlas(atlas));
    edit.add_face("bore", surface, Sense::Reversed, &[row], Vec::new())
        .unwrap();
}

/// A cube of side 3 with its sides as spline surfaces, and the name of its edge on the
/// z axis. With a gap, a border of that edge's end lies beside its vertices.
fn source(bore: bool, gap: bool, dec: &mut Decider) -> (BodyEdit, Shells, String) {
    let value = json!({"format":"catallax-recipe/5","name":"fillet admission controls","steps":[
        {"id":"stock","op":"block","size":["3","3","3"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}
    ],"result":"stock"});
    let recipe = Recipe::parse(&value.to_string()).unwrap();
    let built = catallax_features::evaluate(&recipe, dec).unwrap();
    let (mut edit, shells) = catallax_features::numerical_embedding::embedded(
        &built.model,
        built.result,
        &q("1/10000000"),
        dec,
    )
    .unwrap();
    if bore {
        add_periodic_bore(&mut edit, dec);
    }
    let along = |edit: &BodyEdit, axis: usize| {
        (0..edit.edges().len())
            .find(|edge| {
                let [a, b] = edit.edge_ends(*edge).map(|end| edit.position(end).unwrap());
                (0..3).all(|i| {
                    if i == axis {
                        a[i] != b[i]
                    } else {
                        a[i] == q("0") && b[i] == q("0")
                    }
                })
            })
            .unwrap()
    };
    let selected = along(&edit, 2);
    for face in 0..edit.faces().len() {
        let mut loops = edit.uses(face).unwrap();
        if !loops.iter().flatten().any(|own| own.edge == selected) {
            continue;
        }
        let surface = edit.surface(face).clone();
        let Surface::Plane(plane) = &surface else {
            panic!("box sides are planar")
        };
        let mut points = Vec::new();
        for own in loops.iter_mut().flatten() {
            let ends = edit.use_ends(&surface, own, dec).unwrap();
            points.extend(ends.clone());
            own.copy = UseCopy::Straight(ends);
        }
        let bounds: [[Rational; 2]; 2] = std::array::from_fn(|axis| {
            [
                points.iter().map(|p| p[axis].clone()).min().unwrap(),
                points.iter().map(|p| p[axis].clone()).max().unwrap(),
            ]
        });
        let vertical = &plane.normal.cross(&plane.ref_dir);
        let controls = bounds[0]
            .iter()
            .flat_map(|u| {
                bounds[1].iter().map(move |v| {
                    plane
                        .origin
                        .plus(&plane.ref_dir.scaled(&Real::from(u.clone())))
                        .plus(&vertical.scaled(&Real::from(v.clone())))
                })
            })
            .collect();
        let knots = bounds
            .each_ref()
            .map(|b| vec![b[0].clone(), b[0].clone(), b[1].clone(), b[1].clone()]);
        let carrier =
            BSplineSurface::new([1, 1], knots, [2, 2], controls, vec![Real::one(); 4], dec)
                .unwrap();
        let [atlas]: [_; 1] = RationalAtlas::partition(carrier, [false; 2], dec)
            .unwrap()
            .try_into()
            .unwrap();
        edit.set_surface(face, Surface::BSpline(SplineSupport::RationalAtlas(atlas)))
            .unwrap();
        edit.set_uses(face, &loops).unwrap();
    }
    if gap {
        let border = along(&edit, 0);
        let Curve::Line(mut line) = edit.curve(border).clone() else {
            panic!("box border is linear")
        };
        line.origin.z = &line.origin.z + &Real::from(q("1/10000"));
        let parameters = edit.parameters(border).map(Clone::clone);
        edit.set_curve(border, Curve::Line(line), parameters)
            .unwrap();
    }
    let key = edit.edge_key(selected).to_owned();
    (edit, shells, key)
}

fn measured(edit: BodyEdit, shells: &Shells, dec: &mut Decider) -> FittedBody {
    let shells = edit.shells_with_new(shells.clone()).unwrap();
    let options = NumericalOptions {
        tolerance_mm: q("1/10000000"),
        vertex_tolerance_mm: None,
    };
    FittedBody::measured(edit, BodyKind::Solid, &shells, options, dec).unwrap()
}

#[test]
fn a_stricter_fillet_request_refuses_a_loose_source_border() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let (radius, tolerance, within) = (q("1/10"), q("1/10000000"), q("1/1000"));
        let (sharp, shells, key) = source(false, false, &mut dec);
        let round = |source: &BodyEdit, key: &str, dec: &mut Decider| {
            fillet::build(source, key, "round", &radius, &tolerance, &within, dec)
        };
        let tight = round(&sharp, &key, &mut dec).unwrap();
        measured(tight.edit, &shells, &mut dec);
        let (loose, _, key) = source(false, true, &mut dec);
        let refused = round(&loose, &key, &mut dec).unwrap_err();
        assert_eq!(refused.code, "fillet.numerical-body");
    });
    assert!(!work.exhausted, "{work:?}");
    println!("strict tolerance control: {work:?}");
}

#[test]
fn rounding_an_outer_edge_preserves_both_untouched_periodic_seam_uses() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let (bored, shells, key) = source(true, false, &mut dec);
        // The places of the seam on the bore, by the two uses of it.
        let seam = |body: &BodyEdit| -> Vec<_> {
            let face = (0..body.faces().len())
                .find(|face| body.face_key(*face) == "bore")
                .unwrap();
            let uses = body.uses(face).unwrap().concat();
            let seams = uses
                .iter()
                .filter(|own| body.edge_key(own.edge) == "bore/seam");
            seams
                .map(|own| {
                    let ends = body.use_ends(body.surface(face), own, &Decider::default());
                    (own.sense, ends.unwrap())
                })
                .collect()
        };
        let before = seam(&bored);
        assert_eq!(before.len(), 2);
        assert_ne!(before[0].1[0][0], before[1].1[0][0]);
        let (radius, tolerance) = (q("1/10"), q("1/10000000"));
        let rounded = fillet::build(
            &bored, &key, "round", &radius, &tolerance, &tolerance, &mut dec,
        )
        .unwrap();
        let body = measured(rounded.edit, &shells, &mut dec);
        assert_eq!(seam(&body.edit().unwrap()), before);
    });
    assert!(!work.exhausted, "{work:?}");
    println!("retained periodic seam control: {work:?}");
}
