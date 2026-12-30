//! A binary64 solid as the shapes IGES has.

use std::sync::Arc;

use catallax_iges::tolerant as iges;
use catallax_numbers::{Decider, Refusal};
use catallax_recipe::Role;
use catallax_topology::FaceStyle;

use super::geom::{Curve, Frame, Patch, Spline, Surface, V, along, dist, sub};
use super::solid::Solid;
use super::taken::seams;
use super::write::{longer_or_own, lumps, outer_loop, surface_written};

/// The solid as one IGES body, and the widest gap in it as written, in
/// millimetres. `style` gives a face's style by its name.
pub(crate) fn body(
    solid: &Solid,
    name: Option<String>,
    style: &dyn Fn(&str) -> Option<FaceStyle>,
    dec: &mut Decider,
) -> Result<(iges::Body, f64), Refusal> {
    longer_or_own(solid, dec, |solid, dec| {
        shaped(solid, name.clone(), style, dec)
    })
}

/// [`body`], with the patches that the solid has.
fn shaped(
    solid: &Solid,
    name: Option<String>,
    style: &dyn Fn(&str) -> Option<FaceStyle>,
    dec: &mut Decider,
) -> Result<(iges::Body, f64), Refusal> {
    let mut solid = solid.clone();
    for i in 0..solid.faces.len() {
        let written = surface_written(&solid, i);
        solid.faces[i].surface = Arc::new(match written {
            Surface::Revolution { curve, f, range } => {
                Surface::Patch(turned(&curve.spline(range), &f))
            }
            other => other,
        });
    }
    seams(&mut solid, dec)?;
    let gap = widest_gap(&solid, dec)?;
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
            points: face.points.clone(),
            style: face.origins.first().and_then(|origin| match &origin.role {
                Role::Imported { key } => style(key),
                _ => None,
            }),
        })
        .collect();
    let body = iges::Body {
        name,
        vertices: solid.vertices.iter().map(|v| v.p).collect(),
        edges,
        faces,
        solids,
    };
    Ok((body, gap))
}

/// How far an edge's ends lie from its corners, and its points and a face's
/// lone corners from the face's surface. A file that keeps no tolerance on its
/// corners and edges can leave them farther off than the stored ones say.
fn widest_gap(solid: &Solid, dec: &mut Decider) -> Result<f64, Refusal> {
    let mut widest = 0.0f64;
    for edge in &solid.edges {
        dec.charge_work(2)?;
        for (t, v) in edge.range.into_iter().zip(edge.ends) {
            widest = widest.max(dist(edge.curve.point(t), solid.vertices[v].p));
        }
    }
    for face in &solid.faces {
        for &v in &face.points {
            dec.charge_work(1)?;
            let off = face.surface.foot(solid.vertices[v].p, None).signed;
            widest = widest.max(off.abs());
        }
        for u in face.loops.iter().flatten() {
            let edge = &solid.edges[u.edge];
            let mut near = None;
            for t in edge.curve.samples(edge.range) {
                dec.charge_work(8)?;
                let foot = face.surface.foot_after(edge.curve.point(t), near);
                widest = widest.max(foot.signed.abs());
                near = Some(foot.uv);
            }
        }
    }
    Ok(widest)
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
pub(super) fn turned(curve: &Spline<3>, f: &Frame) -> Patch {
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
        let count = match self {
            Self::Spline(s) => return s.clone(),
            Self::Line { .. } => {
                return Spline {
                    degree: 1,
                    knots: vec![a, a, b, b],
                    controls: vec![self.point(a), self.point(b)],
                    weights: None,
                    kept: Default::default(),
                };
            }
            Self::Ellipse { .. } => (b - a) / std::f64::consts::FRAC_PI_2 - 1e-9,
            Self::Hyperbola { .. } => b - a,
            Self::Parabola { .. } => 1.0,
        };
        let count = count.ceil().max(1.0) as usize;
        // Where the end tangents of a piece meet, from its middle and half
        // its length, and the weight there.
        let corner = |m: f64, h: f64| {
            let away = |f: &Frame, w: f64| (along(f.o, sub(self.point(m), f.o), 1.0 / w), w);
            match self {
                Self::Ellipse { f, .. } => away(f, libm::cos(h)),
                Self::Hyperbola { f, .. } => away(f, libm::cosh(h)),
                Self::Parabola { f, focal } => (
                    f.point([focal * (m * m - h * h), 2.0 * focal * m, 0.0]),
                    1.0,
                ),
                _ => (self.point(m), 1.0),
            }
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
            kept: Default::default(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::drill::{DrillBand, solid};
    use crate::tolerant::edit::geom::along;

    /// A corner off its faces that no stored tolerance tells of: the gap is
    /// read from what is written.
    #[test]
    fn a_gap_is_measured_where_no_tolerance_says_it() {
        let band = DrillBand {
            depth: [0.0, 8.0],
            radius: [3.0; 2],
            wall: Vec::new(),
            end: Vec::new(),
        };
        let mut rod = solid([0.0; 3], [0.0, 0.0, 1.0], &[band]).unwrap();
        rod.vertices[0].p = along(rod.vertices[0].p, [0.0, 0.0, 1.0], -0.003);
        let (_, gap) = body(&rod, None, &|_| None, &mut Decider::default()).unwrap();
        assert_eq!(rod.tolerance(), 0.0);
        assert!((gap - 0.003).abs() < 1e-9, "{gap}");
    }
}
