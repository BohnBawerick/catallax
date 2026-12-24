//! A binary64 solid as the shapes IGES has.

use std::sync::Arc;

use catallax_iges::tolerant as iges;
use catallax_numbers::{Decider, Refusal};
use catallax_recipe::Role;
use catallax_topology::FaceStyle;

use super::geom::{Curve, Frame, Patch, Spline, Surface, V, add, along, mul};
use super::read::seams;
use super::solid::Solid;
use super::write::{as_written, lumps, outer_loop};

/// The solid as one IGES body. `style` gives a face's style by its name.
pub(crate) fn body(
    solid: &Solid,
    name: Option<String>,
    style: &dyn Fn(&str) -> Option<FaceStyle>,
    dec: &mut Decider,
) -> Result<iges::Body, Refusal> {
    let mut solid = solid.clone();
    for face in &mut solid.faces {
        let written = as_written(&face.surface);
        face.surface = Arc::new(match written {
            Surface::Revolution { curve, f, range } => {
                Surface::Patch(turned(&curve.spline(range), &f))
            }
            other => other,
        });
    }
    seams(&mut solid, dec)?;
    let shells = solid.shells();
    let solids = lumps(&solid, &shells, dec)?
        .into_iter()
        .map(|(outer, voids)| {
            std::iter::once(outer)
                .chain(voids)
                .map(|i| shells[i].clone())
                .collect()
        })
        .collect();
    let edges = solid
        .edges
        .iter()
        .map(|e| {
            let curve = match &*e.curve {
                Curve::Line { .. } => iges::Curve::Line(e.range.map(|t| e.curve.point(t))),
                other => match (other, other.radius()) {
                    (Curve::Ellipse { f, .. }, Some(radius)) => iges::Curve::Circle {
                        frame: frame(f),
                        radius,
                    },
                    _ => {
                        let s = other.spline(e.range);
                        iges::Curve::Spline {
                            degree: s.degree,
                            knots: s.knots,
                            controls: s.controls,
                            weights: s.weights,
                        }
                    }
                },
            };
            iges::Edge {
                curve,
                range: e.range,
                ends: e.ends,
            }
        })
        .collect();
    let faces = solid
        .faces
        .iter()
        .enumerate()
        .map(|(i, face)| iges::Face {
            surface: match &*face.surface {
                Surface::Plane(f) => iges::Surface::Plane(frame(f)),
                Surface::Cylinder { f, r } => iges::Surface::Cylinder(frame(f), *r),
                Surface::Cone { f, r, slope } => {
                    iges::Surface::Cone(frame(f), *r, libm::atan(*slope))
                }
                Surface::Sphere { f, r } => iges::Surface::Sphere(frame(f), *r),
                Surface::Torus { f, major, minor } => {
                    iges::Surface::Torus(frame(f), *major, *minor)
                }
                Surface::Patch(p) => iges::Surface::Patch {
                    degree: p.degree,
                    knots: p.knots.clone(),
                    controls: p.controls.clone(),
                    weights: p.weights.clone(),
                },
                Surface::Revolution { .. } => unreachable!("written as a patch"),
            },
            outward: face.same,
            loops: face
                .loops
                .iter()
                .map(|row| row.iter().map(|u| (u.edge, u.forward)).collect())
                .collect(),
            outer: outer_loop(&solid, i),
            style: face.origins.first().and_then(|origin| match &origin.role {
                Role::Imported { key } => style(key),
                _ => None,
            }),
        })
        .collect();
    Ok(iges::Body {
        name,
        vertices: solid.vertices.iter().map(|v| v.p).collect(),
        edges,
        faces,
        solids,
    })
}

fn frame(f: &Frame) -> iges::Frame {
    iges::Frame {
        origin: f.o,
        x: f.x,
        y: f.y,
        z: f.z,
    }
}

/// A curve turned once round an axis, as four quarter arcs of rational
/// quadratics. The first direction is the angle.
fn turned(curve: &Spline<3>, f: &Frame) -> Patch {
    let side = std::f64::consts::FRAC_1_SQRT_2;
    let quarter = std::f64::consts::FRAC_PI_2;
    let (mut controls, mut weights) = (Vec::new(), Vec::new());
    for k in 0..9 {
        // The corner between two quarters is the sum of their arms.
        let (c, s) = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ][k];
        let own = if k % 2 == 0 { 1.0 } else { side };
        let turn = |p: &V| {
            let l = f.local(*p);
            f.point([l[0] * c - l[1] * s, l[0] * s + l[1] * c, l[2]])
        };
        controls.push(curve.controls.iter().map(turn).collect());
        weights.push(match &curve.weights {
            Some(w) => w.iter().map(|w| w * own).collect(),
            None => vec![own; curve.controls.len()],
        });
    }
    let mut knots = vec![0.0; 3];
    for k in 1..4 {
        knots.extend([f64::from(k) * quarter; 2]);
    }
    knots.extend([4.0 * quarter; 3]);
    Patch {
        degree: [2, curve.degree],
        knots: [knots, curve.knots.clone()],
        controls,
        weights: Some(weights),
        samples: Default::default(),
    }
}

impl Curve {
    /// The curve over a range as a spline. A conic gives rational quadratics
    /// that pass the same points, at the same parameters where they join.
    fn spline(&self, range: [f64; 2]) -> Spline<3> {
        let [a, b] = range;
        let (count, corner): (usize, Box<dyn Fn(f64, f64) -> (V, f64)>) = match self {
            Self::Spline(s) => return s.clone(),
            Self::Line { .. } => {
                return Spline {
                    degree: 1,
                    knots: vec![a, a, b, b],
                    controls: vec![self.point(a), self.point(b)],
                    weights: None,
                };
            }
            Self::Ellipse { f, .. } => (
                ((b - a) / std::f64::consts::FRAC_PI_2 - 1e-9)
                    .ceil()
                    .max(1.0) as usize,
                Box::new(move |m, h| {
                    let w = libm::cos(h);
                    (out(f.o, self.point(m), 1.0 / w), w)
                }),
            ),
            Self::Hyperbola { f, .. } => (
                (b - a).ceil().max(1.0) as usize,
                Box::new(move |m, h| {
                    let w = libm::cosh(h);
                    (out(f.o, self.point(m), 1.0 / w), w)
                }),
            ),
            Self::Parabola { f, focal } => (
                1,
                // The end tangents meet at the product and mean of the ends.
                Box::new(move |m, h| {
                    (
                        f.point([focal * (m * m - h * h), 2.0 * focal * m, 0.0]),
                        1.0,
                    )
                }),
            ),
        };
        let at = |k: usize| a + (b - a) * k as f64 / count as f64;
        let mut knots = vec![a; 3];
        let mut controls = vec![self.point(a)];
        let mut weights = vec![1.0];
        for k in 1..=count {
            let (from, to) = (at(k - 1), at(k));
            let (p, w) = corner(0.5 * (from + to), 0.5 * (to - from));
            controls.extend([p, self.point(to)]);
            weights.extend([w, 1.0]);
            knots.extend([to; 2]);
        }
        knots.push(b);
        Spline {
            degree: 2,
            knots,
            controls,
            weights: Some(weights),
        }
    }
}

/// A point moved away from a centre by a factor.
fn out(o: V, p: V, factor: f64) -> V {
    add(mul(p, factor), mul(along(o, o, -factor), 1.0))
}
