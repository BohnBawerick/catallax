//! Where a hole starts in the field (docs/RECIPE.md section 4.3).
//!
//! The rule is the B-rep's: the start face is the nearest one the axis crosses
//! that the hole can enter there, in the face or in an opening of it. The field
//! has no boundary to ask, so it asks its own values. Along a line, its value can
//! change sides only where the line crosses the surface of one of its faces, and
//! those places are the roots of the faces' equations on the line. So one value
//! between each two of them tells the whole line, wherever the part is and however
//! thin its walls are. The lines are a pattern over the mouth. What stands between
//! them unseen shows as a difference from the B-rep.

use catallax_features::hole::HoleTool;
use catallax_numbers::{Rational, Refusal};
use catallax_shapes::{Plane, Surface};

use super::{BooleanKind, Face, Instruction, Plan};
use crate::metric::Deterministic;

type V = [f64; 3];

/// A place is written to three or four decimals: this near, in millimetres, two
/// are one.
const NEAR: f64 = 1e-3;
/// Closer than this, in millimetres, a place is on a face.
const ON: f64 = 1e-6;
/// How many directions round the axis are asked.
const AROUND: usize = 16;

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

/// The positive roots of a polynomial, by its coefficients from the constant up:
/// between two places where its derivative is zero it has at most one.
fn roots(coefficients: &[f64]) -> Vec<f64> {
    let Some(degree) = coefficients.iter().rposition(|c| *c != 0.0) else {
        return Vec::new();
    };
    if degree == 0 {
        return Vec::new();
    }
    let own = &coefficients[..=degree];
    let slope: Vec<f64> = (1..=degree).map(|i| own[i] * i as f64).collect();
    let most = own[..degree]
        .iter()
        .fold(0.0f64, |most, c| most.max((c / own[degree]).abs()));
    let value = |t: f64| own.iter().rev().fold(0.0, |sum, c| sum * t + c);
    let mut stops = vec![0.0];
    stops.extend(roots(&slope));
    stops.push(2.0 + 2.0 * most);
    let mut out = Vec::new();
    for pair in stops.windows(2) {
        let (mut low, mut high) = (pair[0], pair[1]);
        let from = value(low);
        if from * value(high) > 0.0 {
            // A root of even order is a touch, and changes no side.
            continue;
        }
        for _ in 0..200 {
            let middle = 0.5 * (low + high);
            if from * value(middle) > 0.0 {
                low = middle;
            } else {
                high = middle;
            }
        }
        out.push(high);
    }
    out
}

/// A face's equation along a line from `from`, by powers of the distance. The sum
/// is exact, as far from the origin its terms nearly cancel.
fn on_line(face: &Face, from: V, way: V) -> Option<Vec<f64>> {
    let exact = |x: f64| Rational::from_f64_exact(x);
    let mut line = Vec::with_capacity(3);
    for i in 0..3 {
        line.push([exact(from[i])?, exact(way[i])?]);
    }
    let mut out = vec![Rational::zero()];
    for (powers, c) in face.polynomial.terms() {
        let c = c.rational_ref().cloned().or_else(|| exact(c.to_f64()))?;
        let mut term = vec![c];
        for (i, power) in powers.exponents().iter().enumerate() {
            for _ in 0..*power {
                let mut next = vec![Rational::zero(); term.len() + 1];
                for (k, value) in term.iter().enumerate() {
                    next[k] = &next[k] + &(value * &line[i][0]);
                    next[k + 1] = &next[k + 1] + &(value * &line[i][1]);
                }
                term = next;
            }
        }
        if out.len() < term.len() {
            out.resize(term.len(), Rational::zero());
        }
        for (sum, value) in out.iter_mut().zip(&term) {
            *sum = &*sum + value;
        }
    }
    Some(out.iter().map(Rational::to_f64_nearest).collect())
}

/// The target of a hole as the hole's rule asks about it.
struct Asked<'a> {
    plan: &'a Plan,
    node: usize,
    p: V,
    /// The drilling direction.
    w: V,
    /// Two directions across it.
    across: [V; 2],
    r: f64,
}

/// A flat face the axis crosses.
struct Crossing {
    height: f64,
    plane: Plane,
    /// Whether the face is there, and not only round there.
    held: bool,
}

impl Asked<'_> {
    fn inside(&self, point: V) -> bool {
        let mut values: Vec<f64> = Vec::with_capacity(self.node + 1);
        for instruction in &self.plan.instructions[..=self.node] {
            values.push(match *instruction {
                Instruction::Empty => f64::INFINITY,
                Instruction::Leaf(i) => self.plan.leaves[i].fast_distance::<Deterministic>(point),
                Instruction::Boolean { kind, a, b } => match kind {
                    BooleanKind::Union => values[a].min(values[b]),
                    BooleanKind::Intersect => values[a].max(values[b]),
                    BooleanKind::Subtract => values[a].max(-values[b]),
                },
            });
        }
        values[self.node] < 0.0
    }

    /// Places across the axis within the mouth, by their direction round it.
    fn round_about(&self) -> impl Iterator<Item = (usize, V)> + '_ {
        (0..AROUND).flat_map(move |k| {
            let turn = std::f64::consts::TAU * (k as f64 + 0.31) / AROUND as f64;
            let (sin, cos) = turn.sin_cos();
            [0.35, 0.7, 0.985].map(|share| {
                let [x, y] = self.across;
                (
                    k,
                    along(x.map(|c| c * share * self.r * cos), y, share * self.r * sin),
                )
            })
        })
    }

    /// The parts of a line in the material, back against the drilling from
    /// beside the placement point.
    fn spans(&self, aside: V) -> Vec<[f64; 2]> {
        let (from, up) = (along(self.p, aside, 1.0), self.w.map(|x| -x));
        let mut stops = vec![0.0];
        for face in &self.plan.faces {
            stops.extend(on_line(face, from, up).iter().flat_map(|c| roots(c)));
        }
        stops.sort_by(f64::total_cmp);
        let mut out: Vec<[f64; 2]> = Vec::new();
        for pair in stops.windows(2) {
            let [a, b] = [pair[0], pair[1]];
            if b - a > 1e-9 && self.inside(along(from, up, 0.5 * (a + b))) {
                match out.last_mut() {
                    Some(last) if a - last[1] <= 1e-9 => last[1] = b,
                    _ => out.push([a, b]),
                }
            }
        }
        out
    }

    /// Whether a plane bounds the material at a place, which is behind it.
    fn bounds(&self, plane: &Plane, near: V) -> bool {
        let (o, n) = (point(&plane.origin), direction(&plane.normal));
        let at = along(near, self.w, dot(along(o, near, -1.0), n) / dot(n, self.w));
        let step = 1e-4 * self.r;
        self.inside(along(at, n, -step)) && !self.inside(along(at, n, step))
    }

    fn crossings(&self) -> Vec<Crossing> {
        let mut out: Vec<Crossing> = Vec::new();
        for face in &self.plan.faces {
            let Surface::Plane(plane) = &face.surface else {
                continue;
            };
            let mut plane = plane.clone();
            if dot(direction(&plane.normal), self.w) > 0.0 {
                plane.normal = plane.normal.scaled(&catallax_numbers::Real::from_i64(-1));
            }
            let (o, n) = (point(&plane.origin), direction(&plane.normal));
            let lean = -dot(n, self.w);
            if lean < 1e-6 {
                continue;
            }
            let height = dot(along(o, self.p, -1.0), n) / lean;
            let at = along(self.p, self.w, -height);
            let held = (0..3).all(|k| {
                let (sin, cos) = (2.1 * f64::from(k) + 0.3).sin_cos();
                let [x, y] = self.across;
                let r = 1e-3 * self.r;
                self.bounds(&plane, along(along(at, x, r * cos), y, r * sin))
            });
            let mut seen = [false; AROUND];
            if !held {
                for (k, aside) in self.round_about() {
                    seen[k] |= self.bounds(&plane, along(at, aside, 1.0));
                }
            }
            if held || (0..AROUND).all(|k| (0..AROUND / 2).any(|i| seen[(k + i) % AROUND])) {
                out.push(Crossing {
                    height,
                    plane,
                    held,
                });
            }
        }
        out.sort_by(|a, b| a.height.abs().total_cmp(&b.height.abs()));
        out
    }

    /// The flat start face.
    fn start(&self) -> Option<Plane> {
        let all = self.crossings();
        let near = all.first().is_some_and(|c| c.height.abs() <= NEAR);
        let within = !near && self.inside(self.p);
        all.into_iter()
            .find(|c| {
                if c.height.abs() <= NEAR {
                    return true;
                }
                // The material goes up to the face without a break.
                let rises = |aside: V| {
                    let (o, n) = (point(&c.plane.origin), direction(&c.plane.normal));
                    let from = along(self.p, aside, 1.0);
                    let height = dot(along(o, from, -1.0), n) / -dot(n, self.w);
                    let first = self.spans(aside).first().copied();
                    first.is_some_and(|[a, b]| a <= ON && (b - height).abs() <= NEAR)
                };
                if within {
                    c.held && c.height > 0.0 && rises([0.0; 3])
                } else if c.height > 0.0 {
                    !c.held && self.round_about().any(|(_, aside)| rises(aside))
                } else {
                    true
                }
            })
            .map(|c| c.plane)
    }
}

impl Plan {
    pub(crate) fn hole_start(&self, target: usize, tool: &HoleTool) -> Result<Start, Refusal> {
        let w = direction(&tool.axis);
        let x = direction(&tool.reference);
        let asked = Asked {
            plan: self,
            node: target,
            p: point(&tool.point),
            w,
            across: [
                x,
                [
                    w[1] * x[2] - w[2] * x[1],
                    w[2] * x[0] - w[0] * x[2],
                    w[0] * x[1] - w[1] * x[0],
                ],
            ],
            r: tool.bands[0].radius[0].approx().mid(),
        };
        let lines: Vec<(V, Vec<[f64; 2]>)> = std::iter::once([0.0; 3])
            .chain(asked.round_about().map(|(_, aside)| aside))
            .map(|aside| (aside, asked.spans(aside)))
            .collect();
        let high = lines.iter().flat_map(|(_, spans)| spans).any(|s| s[1] > ON);
        if !high {
            return Ok(Start::Beyond);
        }
        if let Some(plane) = asked.start() {
            let (o, n) = (point(&plane.origin), direction(&plane.normal));
            let lean = -dot(n, w);
            // How high the plane is over each line, and anything above that.
            let blocked = lines.iter().any(|(aside, spans)| {
                let from = along(asked.p, *aside, 1.0);
                let height = (dot(along(o, from, -1.0), n) / lean).max(0.0);
                spans.iter().any(|s| s[1] > height + 2.0 * ON)
            });
            let level = dot(along(o, asked.p, -1.0), n) / lean;
            let lip = asked.r * (1.0 - lean * lean).max(0.0).sqrt() / lean;
            return Ok(if !blocked {
                Start::Beyond
            } else if level + lip <= 1e-9 {
                Start::Level
            } else {
                Start::Behind(plane)
            });
        }
        // Without a flat start face, what is not joined to the level of the
        // placement point stands in front.
        let floating = lines.iter().flat_map(|(_, spans)| spans).any(|s| s[0] > ON);
        let rising = lines
            .iter()
            .flat_map(|(_, spans)| spans)
            .any(|s| s[0] <= ON);
        match (floating, rising) {
            (false, _) => Ok(Start::Beyond),
            (true, false) => Ok(Start::Level),
            (true, true) => Err(Refusal::new(
                "field.hole-start",
                "a hole that starts on a curved face below another part of the body has no field",
            )),
        }
    }
}
