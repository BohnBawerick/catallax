//! Authored stock with full circular trims on a rational spline wall.
use super::{fixture, unit_circle};
use catallax_numbers::{Decider, Rational, Real};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Point3, RationalAtlas, SplineSupport, Surface,
};
use catallax_topology::{Sense, numerical as n};

pub fn body(axis: usize, split: bool, dec: &mut Decider) -> n::NumericalBody {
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
    let carrier =
        BSplineSurface::new(degrees, knots, counts, controls, vec![Real::one(); 26], dec).unwrap();
    let [atlas]: [_; 1] = RationalAtlas::partition_with_polynomial_bounds(carrier, [false; 2], dec)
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
                dec,
            )
            .unwrap(),
        });
    }
    n::build_with_native_trims(
        definition,
        bindings,
        n::NumericalOptions {
            tolerance_mm: fixture::q("0.02"),
            vertex_tolerance_mm: None,
        },
        dec,
    )
    .unwrap()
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
