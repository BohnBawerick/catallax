//! Where a hole starts in the field (docs/RECIPE.md section 4.3).
//!
//! The field has no boundary to ask, so it asks its own values: whether any of
//! a grid of places over the mouth and in front of the start face is in the
//! material. Where none is, the tool that goes on past the body is kept. The
//! grid can miss a sliver, and then a comparison with the B-rep says so.

use catallax_features::hole::HoleTool;
use catallax_numbers::Refusal;
use catallax_shapes::{Plane, Surface};

use super::{BooleanKind, Instruction, Plan};
use crate::metric::Deterministic;

type V = [f64; 3];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn along(a: V, b: V, s: f64) -> V {
    std::array::from_fn(|i| a[i] + b[i] * s)
}
fn unit(a: V) -> V {
    let length = dot(a, a).sqrt();
    a.map(|x| x / length)
}

fn point(p: &catallax_shapes::Point3) -> V {
    [&p.x, &p.y, &p.z].map(|x| x.approx().mid())
}
fn direction(v: &catallax_shapes::Vector3) -> V {
    unit([&v.x, &v.y, &v.z].map(|x| x.approx().mid()))
}

/// How a tool's first band is built.
pub(crate) enum Start {
    /// Past the body.
    Beyond,
    /// Not at all: the tool starts level with the placement point.
    Level,
    /// Only behind this plane, given by its outward normal.
    Behind(Plane),
}

impl Plan {
    fn inside(&self, node: usize, point: V) -> bool {
        let mut values: Vec<f64> = Vec::with_capacity(node + 1);
        for instruction in &self.instructions[..=node] {
            values.push(match *instruction {
                Instruction::Empty => f64::INFINITY,
                Instruction::Leaf(i) => self.leaves[i].fast_distance::<Deterministic>(point),
                Instruction::Boolean { kind, a, b } => match kind {
                    BooleanKind::Union => values[a].min(values[b]),
                    BooleanKind::Intersect => values[a].max(values[b]),
                    BooleanKind::Subtract => values[a].max(-values[b]),
                },
            });
        }
        values[node] < -1e-9
    }

    pub(crate) fn hole_start(
        &self,
        target: usize,
        tool: &HoleTool,
        bound: f64,
    ) -> Result<Start, Refusal> {
        let (p, w) = (point(&tool.point), direction(&tool.axis));
        let x = direction(&tool.reference);
        let y = [
            w[1] * x[2] - w[2] * x[1],
            w[2] * x[0] - w[0] * x[2],
            w[0] * x[1] - w[1] * x[0],
        ];
        let r = tool.bands[0].radius[0].approx().mid();
        let around = |share: f64, turn: f64| {
            let (sin, cos) = (turn * std::f64::consts::TAU).sin_cos();
            along(along(p, x, share * r * cos), y, share * r * sin)
        };
        // The flat face the point is on: material behind it all round the
        // point, and none in front.
        let step = 1e-3 * r;
        let mut on: Option<Plane> = None;
        for face in &self.faces {
            let Surface::Plane(plane) = &face.surface else {
                continue;
            };
            let (o, n) = (point(&plane.origin), direction(&plane.normal));
            let lean = dot(n, w);
            let off = |q: V| dot(along(q, o, -1.0), n);
            if lean.abs() < 1e-6 || off(p).abs() > 1e-9 {
                continue;
            }
            let bounds = (0..3).all(|k| {
                let q = around(1e-2, 0.05 + f64::from(k) / 3.0);
                let q = along(q, w, -off(q) / lean);
                self.inside(target, along(q, w, step)) && !self.inside(target, along(q, w, -step))
            });
            if bounds {
                let mut plane = plane.clone();
                if lean > 0.0 {
                    plane.normal = plane.normal.scaled(&catallax_numbers::Real::from_i64(-1));
                }
                on = Some(plane);
                break;
            }
        }
        let front = |q: V| match &on {
            None => true,
            Some(plane) => {
                dot(
                    along(q, point(&plane.origin), -1.0),
                    direction(&plane.normal),
                ) > 1e-6
            }
        };
        let far = bound + dot(p, p).sqrt();
        let places = (0..12).flat_map(|k| [0.35, 0.7, 0.995].map(|s| (s, f64::from(k) / 12.0)));
        let blocked = std::iter::once((0.0, 0.0))
            .chain(places)
            .any(|(share, turn)| {
                (0..256).any(|k| {
                    let q = along(around(share, turn), w, -far * (f64::from(k) + 0.5) / 256.0);
                    front(q) && self.inside(target, q)
                })
            });
        if !blocked {
            return Ok(Start::Beyond);
        }
        match on {
            Some(plane) => Ok(if dot(direction(&plane.normal), w) < -1.0 + 1e-14 {
                Start::Level
            } else {
                Start::Behind(plane)
            }),
            None if !self.inside(target, along(p, w, step))
                && !self.inside(target, along(p, w, -step)) =>
            {
                Ok(Start::Level)
            }
            None => Err(Refusal::new(
                "field.hole-start",
                "a hole that starts on a curved face, or inside the material, below another part of the body has no field",
            )),
        }
    }
}
