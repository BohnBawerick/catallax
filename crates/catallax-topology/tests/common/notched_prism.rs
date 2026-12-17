//! A rectangle with a hole, as one planar face or as a prism of height 1.
//! The hole's unit arc runs clockwise from 9/16 to -7/16 of a half turn, so
//! its eighth-span polygon samples straddle its rightmost point (1, 0). With the rectangle's right side at x = 0.99 the arc crosses that
//! side between two samples while every sample stays left of it.
#![allow(dead_code)]
use catallax_numbers::{Ball, Rational, Real};
use catallax_shapes::{Circle, Curve, Cylinder, Line, Plane, RPoint3, RVector3, Surface};
use catallax_topology::{
    Sense,
    numerical::{
        CopyTag, NumericalDefinition, NumericalEdge, NumericalFace, NumericalTrim, NumericalVertex,
    },
};

type Uv = [Rational; 2];

fn q(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}

/// `pi * n / d`, rounded at 1,024 bits.
fn angle(n: i64, d: i64) -> Rational {
    &Ball::pi(1024).mid() * &Rational::from_ratio(n, d).unwrap()
}

fn on_unit_circle(t: &Rational) -> Uv {
    let t = Ball::from_rational(t, 1024);
    [t.cos().mid(), t.sin().mid()]
}

fn point(uv: &Uv, z: &Rational) -> catallax_shapes::Point3 {
    RPoint3::new(uv[0].clone(), uv[1].clone(), z.clone()).to_real()
}

fn vector(x: Rational, y: Rational, z: Rational) -> catallax_shapes::Vector3 {
    RVector3::new(x, y, z).to_real()
}

/// The boundaries, counterclockwise outside and clockwise for the hole. Each
/// piece starts at its point and ends at the next one; an arc carries its
/// parameters on the unit circle about the origin.
fn profile(right: &str) -> Vec<Vec<(Uv, Option<[Rational; 2]>)>> {
    let p = |x: &str, y: &str| [q(x), q(y)];
    let (start, end) = (angle(9, 16), angle(-7, 16));
    let first = on_unit_circle(&start);
    let last = on_unit_circle(&end);
    // Axis lines close the hole without meeting the circle again: a corner on
    // it would leave the solid's faces in contact along a whole line.
    let below = [last[0].clone(), q("-1.2")];
    let across = [q("-0.5"), first[1].clone()];
    // The circles' reference direction is -x, so the arc's parameters are
    // its angles less a half turn and the cylinder's seam misses the hole.
    let half = angle(1, 1);
    let parameters = [&start - &half, &end - &half];
    vec![
        vec![
            (p("-2", "-2"), None),
            (p(right, "-2"), None),
            (p(right, "2"), None),
            (p("-2", "2"), None),
        ],
        vec![
            (first, Some(parameters)),
            (last, None),
            (below, None),
            (p("-0.5", "-1.2"), None),
            (across, None),
        ],
    ]
}

fn plane(z: &Rational) -> Surface {
    Surface::Plane(Plane {
        origin: point(&[q("0"), q("0")], z),
        normal: vector(q("0"), q("0"), q("1")),
        ref_dir: vector(q("1"), q("0"), q("0")),
    })
}

fn curve(from: &Uv, to: &Uv, arc: &Option<[Rational; 2]>, z: &Rational) -> (Curve, [Rational; 2]) {
    match arc {
        None => (
            Curve::Line(Line {
                origin: point(from, z),
                dir: vector(&to[0] - &from[0], &to[1] - &from[1], q("0")),
            }),
            [q("0"), q("1")],
        ),
        Some(angles) => (
            Curve::Circle(Circle {
                center: point(&[q("0"), q("0")], z),
                normal: vector(q("0"), q("0"), q("1")),
                radius_sq: Real::one(),
                ref_dir: vector(q("-1"), q("0"), q("0")),
            }),
            angles.clone(),
        ),
    }
}

fn empty(name: &str) -> NumericalDefinition {
    NumericalDefinition {
        name: name.into(),
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    }
}

fn vertex(def: &mut NumericalDefinition, uv: &Uv, z: &Rational) -> usize {
    def.vertices.push(NumericalVertex {
        key: format!("v{}", def.vertices.len()),
        position: [uv[0].clone(), uv[1].clone(), z.clone()],
    });
    def.vertices.len() - 1
}

fn edge(
    def: &mut NumericalDefinition,
    (curve, parameters): (Curve, [Rational; 2]),
    vertices: [usize; 2],
) -> usize {
    def.edges.push(NumericalEdge {
        key: format!("e{}", def.edges.len()),
        curve,
        parameters,
        vertices,
    });
    def.edges.len() - 1
}

fn trim(edge: usize, sense: Sense, uv: [Uv; 2]) -> NumericalTrim {
    NumericalTrim {
        tag: CopyTag::Independent,
        edge,
        sense,
        uv,
    }
}

/// The profile as one planar face in z = 0.
pub fn face(right: &str) -> NumericalDefinition {
    let mut def = empty("notched-face");
    let zero = q("0");
    let mut boundaries = Vec::new();
    for lp in profile(right) {
        let ids: Vec<usize> = lp.iter().map(|(p, _)| vertex(&mut def, p, &zero)).collect();
        let n = lp.len();
        let mut trims = Vec::new();
        for i in 0..n {
            let (from, arc) = &lp[i];
            let to = &lp[(i + 1) % n].0;
            let index = edge(
                &mut def,
                curve(from, to, arc, &zero),
                [ids[i], ids[(i + 1) % n]],
            );
            trims.push(trim(index, Sense::Same, [from.clone(), to.clone()]));
        }
        boundaries.push(trims);
    }
    def.faces.push(NumericalFace {
        key: "notched".into(),
        surface: plane(&zero),
        sense: Sense::Same,
        loops: boundaries,
    });
    def
}

/// The profile swept from z = 0 to z = 1: a closed solid of nine faces.
pub fn prism(right: &str) -> NumericalDefinition {
    let mut def = empty("notched-prism");
    let heights = [q("0"), q("1")];
    let loops = profile(right);
    let mut top = Vec::new();
    let mut bottom = Vec::new();
    let mut sides = Vec::new();
    for lp in &loops {
        let n = lp.len();
        let ids: Vec<[usize; 2]> = lp
            .iter()
            .map(|(p, _)| {
                [
                    vertex(&mut def, p, &heights[0]),
                    vertex(&mut def, p, &heights[1]),
                ]
            })
            .collect();
        let uprights: Vec<usize> = (0..n)
            .map(|i| {
                let origin = &lp[i].0;
                let line = Curve::Line(Line {
                    origin: point(origin, &heights[0]),
                    dir: vector(q("0"), q("0"), q("1")),
                });
                edge(&mut def, (line, [q("0"), q("1")]), ids[i])
            })
            .collect();
        let mut upper = Vec::new();
        let mut lower = Vec::new();
        for i in 0..n {
            let j = (i + 1) % n;
            let (from, arc) = &lp[i];
            let to = &lp[j].0;
            let [low, high] = [0, 1].map(|level| {
                let shape = curve(from, to, arc, &heights[level]);
                edge(&mut def, shape, [ids[i][level], ids[j][level]])
            });
            upper.push(trim(high, Sense::Same, [from.clone(), to.clone()]));
            lower.push(trim(low, Sense::Reversed, [to.clone(), from.clone()]));
            // The side face: along the piece at the bottom, up its end, back
            // along the top and down its start, seen from outside the solid.
            let (surface, sense, ends) = match arc {
                None => {
                    let d = [&to[0] - &from[0], &to[1] - &from[1]];
                    let length = &d[0].abs() + &d[1].abs();
                    let along = d.each_ref().map(|c| c / &length);
                    // Right of travel is outside the material on both loops.
                    let surface = Surface::Plane(Plane {
                        origin: point(from, &heights[0]),
                        normal: vector(along[1].clone(), -&along[0], q("0")),
                        ref_dir: vector(along[0].clone(), along[1].clone(), q("0")),
                    });
                    (surface, Sense::Same, [q("0"), length])
                }
                Some(angles) => {
                    // The hole's wall faces the axis: the material is outside.
                    let surface = Surface::Cylinder(Cylinder {
                        origin: point(&[q("0"), q("0")], &heights[0]),
                        axis: vector(q("0"), q("0"), q("1")),
                        radius_sq: Real::one(),
                        ref_dir: vector(q("-1"), q("0"), q("0")),
                    });
                    (surface, Sense::Reversed, angles.clone())
                }
            };
            let [a, b] = ends;
            let (z0, z1) = (heights[0].clone(), heights[1].clone());
            sides.push(NumericalFace {
                key: format!("side-{}", sides.len()),
                surface,
                sense,
                loops: vec![vec![
                    trim(
                        low,
                        Sense::Same,
                        [[a.clone(), z0.clone()], [b.clone(), z0.clone()]],
                    ),
                    trim(
                        uprights[j],
                        Sense::Same,
                        [[b.clone(), z0.clone()], [b.clone(), z1.clone()]],
                    ),
                    trim(
                        high,
                        Sense::Reversed,
                        [[b, z1.clone()], [a.clone(), z1.clone()]],
                    ),
                    trim(uprights[i], Sense::Reversed, [[a.clone(), z1], [a, z0]]),
                ]],
            });
        }
        lower.reverse();
        top.push(upper);
        bottom.push(lower);
    }
    def.faces.push(NumericalFace {
        key: "bottom".into(),
        surface: plane(&heights[0]),
        sense: Sense::Reversed,
        loops: bottom,
    });
    def.faces.push(NumericalFace {
        key: "top".into(),
        surface: plane(&heights[1]),
        sense: Sense::Same,
        loops: top,
    });
    def.faces.extend(sides);
    def
}
