//! A pad that a sketch makes when it is wrapped onto a cylinder or a cone, which
//! both unroll flat without stretching.
//!
//! The sketch is read on a plane beside the surface, and its outline rolled onto
//! it: on a cylinder along the axis and by arc length round it, on a cone by
//! the cone's own development about its apex. The pad stands between the
//! surface, or an offset of it, and another offset, with walls square to the
//! surface. What is done with the pad is an ordinary Boolean.

use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{Origin, OriginPattern};

use super::geom::{
    Curve, Frame, Node, Patch, Spline, Surface, V, add, cross, dist, dot, mul, norm, sub, unit,
};
use super::solid::{Edge, Face, Place, Read, Solid, Use, Vertex, refuse};
use super::strip::FIT;
use super::{EditSolid, level};

/// A piece of a sketch's outline, from its first point at 0 to its last at 1,
/// with the names of the wall it makes.
pub struct Piece<'a> {
    /// The point of the sketch at a share of the way.
    pub at: &'a dyn Fn(f64) -> [f64; 2],
    /// The names of the wall.
    pub wall: Vec<Origin>,
}

/// A loop of a sketch's outline.
pub struct Outline<'a> {
    /// The pieces, each going on from the one before.
    pub pieces: Vec<Piece<'a>>,
    /// Whether it bounds a hole of the outline.
    pub hole: bool,
}

/// Where the sketch lies and what its pad is.
pub struct Sketch<'a> {
    /// The sketch's origin.
    pub base: [f64; 3],
    /// Its two directions.
    pub axes: [[f64; 3]; 2],
    /// Its outline.
    pub loops: Vec<Outline<'a>>,
    /// The names of the pad's two ends: the one on the side of the material,
    /// and the one away from it.
    pub ends: [Vec<Origin>; 2],
}

/// The surface that a sketch unrolls onto, as this module reads it.
struct Roll {
    /// A point of the axis, and the way of the axis along which a cone opens.
    origin: V,
    axis: V,
    /// The way from the axis to where the sketch's own angle is zero, and the
    /// way that angles run from there.
    front: V,
    side: V,
    /// A cylinder's radius, and for a cone the sine and cosine of its half
    /// angle with its apex.
    radius: f64,
    cone: Option<[f64; 2]>,
    /// 1 where the material lies inside the surface, and -1 where outside.
    out: f64,
}

impl Roll {
    /// The place of a sketch point on the flat, as the surface unrolls.
    fn flat(&self, sketch: &Sketch<'_>, [x, y]: [f64; 2]) -> [f64; 2] {
        let p = add(
            sketch.base,
            add(mul(sketch.axes[0], x), mul(sketch.axes[1], y)),
        );
        let from = sub(p, self.origin);
        match self.cone {
            None => [dot(from, self.side), dot(from, self.axis)],
            // Square onto the tangent plane along the generator in front.
            Some([sine, cosine]) => {
                let generator = add(mul(self.axis, cosine), mul(self.front, sine));
                [dot(from, self.side), dot(from, generator)]
            }
        }
    }

    /// The point `high` off the surface, away from the material, over a place of
    /// the flat.
    fn point(&self, [u, v]: [f64; 2], high: f64) -> V {
        let radial = |angle: f64| {
            let (s, c) = libm::sincos(angle);
            add(mul(self.front, c), mul(self.side, s))
        };
        let high = high * self.out;
        match self.cone {
            None => {
                let way = radial(u / self.radius);
                add(
                    add(self.origin, mul(self.axis, v)),
                    mul(way, self.radius + high),
                )
            }
            Some([sine, cosine]) => {
                let way = radial(u.atan2(v) / sine);
                let along = add(mul(self.axis, cosine), mul(way, sine));
                let normal = sub(mul(way, cosine), mul(self.axis, sine));
                add(self.origin, add(mul(along, u.hypot(v)), mul(normal, high)))
            }
        }
    }

    /// The angle about the axis of a place of the flat.
    fn angle(&self, [u, v]: [f64; 2]) -> f64 {
        match self.cone {
            None => u / self.radius,
            Some([sine, _]) => u.atan2(v) / sine,
        }
    }

    /// How far a pad may sink at a place before it reaches the axis.
    fn depth(&self, [u, v]: [f64; 2]) -> f64 {
        match self.cone {
            None => self.radius,
            Some([sine, cosine]) => u.hypot(v) * sine / cosine,
        }
    }
}

/// A piece as it is fitted on both ends of the pad.
pub(super) struct Fitted {
    pub knots: Vec<f64>,
    pub controls: Vec<[f64; 6]>,
}

/// Two curves over one parameter from 0 to 1, fitted together.
pub(super) fn fitted(at: &dyn Fn(f64) -> [f64; 6], dec: &mut Decider) -> Result<Fitted, Refusal> {
    let node = |t: f64| {
        const H: f64 = 1e-5;
        let (m, p, q) = (at(t), at(t + H), at(t - H));
        let d: [f64; 6] = std::array::from_fn(|k| (p[k] - q[k]) / (2.0 * H));
        Node { t, p: m, d: [d, d] }
    };
    let mut nodes: Vec<Node<6>> = (0..=4).map(|k| node(f64::from(k) / 4.0)).collect();
    loop {
        dec.charge_work(8 * nodes.len() as u64)?;
        let fit = Spline::hermite(&nodes);
        let mut more = Vec::with_capacity(2 * nodes.len());
        for pair in nodes.windows(2) {
            more.push(pair[0]);
            let far = [0.3, 0.5, 0.7].into_iter().any(|s| {
                let t = pair[0].t + s * (pair[1].t - pair[0].t);
                let (have, want) = (fit.at(t).0, at(t));
                (0..6).any(|k| (have[k] - want[k]).abs() > FIT)
            });
            if far {
                more.push(node(0.5 * (pair[0].t + pair[1].t)));
            }
        }
        if more.len() == nodes.len() - 1 {
            return Ok(Fitted {
                knots: fit.knots,
                controls: fit.controls,
            });
        }
        if more.len() > 1000 {
            return Err(refuse(
                "wrap.precision",
                "the wrapped outline bends too tightly to fit",
            ));
        }
        more.push(nodes[nodes.len() - 1]);
        nodes = more;
    }
}

impl EditSolid {
    /// The pad that a sketch makes on the one cylinder or cone face that a
    /// pattern names, from `from` to `to` off the face, away from the material.
    /// `None` where the face is neither.
    pub fn wrapped_pad(
        &self,
        pattern: &OriginPattern,
        sketch: &Sketch<'_>,
        [from, to]: [f64; 2],
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let mut given = self.solid.clone();
        level::joined(&mut given);
        let mut named = given.faces().iter().enumerate().filter(|(_, face)| {
            let origins = face.origins.iter();
            origins.into_iter().any(|origin| pattern.matches(origin))
        });
        let (Some((index, face)), None) = (named.next(), named.next()) else {
            return Err(refuse(
                "wrap.face",
                "the wrap's face pattern must match exactly one face of the body",
            ));
        };
        let read = Read::new(&given, dec)?;
        let (frame, radius, slope) = match &*face.surface {
            Surface::Cylinder { f, r } => (*f, *r, 0.0),
            Surface::Cone { f, r, slope } => (*f, *r, *slope),
            _ => return Ok(None),
        };
        let solid = pad(
            &read,
            index,
            (frame, radius, slope),
            sketch,
            [from, to],
            dec,
        )?;
        Ok(Some(Self {
            solid,
            kept: None,
            copies: None,
        }))
    }
}

fn pad(
    read: &Read<'_>,
    index: usize,
    (frame, radius, slope): (Frame, f64, f64),
    sketch: &Sketch<'_>,
    [from, to]: [f64; 2],
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let face = &read.solid.faces()[index];
    let plane = |why: &'static str| refuse("wrap.sketch-plane", why);
    let normal = unit(cross(sketch.axes[0], sketch.axes[1]))
        .ok_or_else(|| plane("the sketch has no plane"))?;
    // The surface's own normal points away from its axis.
    let level = frame.o;
    let probe = add(level, add(mul(frame.x, radius), mul(frame.z, 0.0)));
    let away = dot(face.surface.foot(probe, None).normal, frame.x) > 0.0;
    let out = if away == face.same { 1.0 } else { -1.0 };
    let roll = if slope == 0.0 {
        if dot(normal, frame.z).abs() > 1e-9 {
            return Err(plane(
                "a wrap onto a cylinder needs a sketch plane parallel to its axis",
            ));
        }
        // From the axis to the plane.
        let beside = dot(sub(sketch.base, frame.o), normal);
        let front = if beside < 0.0 {
            mul(normal, -1.0)
        } else {
            normal
        };
        Roll {
            origin: frame.o,
            axis: frame.z,
            front,
            side: cross(frame.z, front),
            radius,
            cone: None,
            out,
        }
    } else {
        // The way along which the cone opens, from its apex.
        let (axis, steep) = if slope > 0.0 {
            (frame.z, slope)
        } else {
            (mul(frame.z, -1.0), -slope)
        };
        let cosine = 1.0 / steep.hypot(1.0);
        let sine = steep * cosine;
        let apex = add(frame.o, mul(frame.z, -radius / slope));
        let lean = dot(normal, axis);
        if (lean.abs() - sine).abs() > 1e-9 {
            return Err(plane(
                "a wrap onto a cone needs a sketch plane parallel to one of its tangent planes",
            ));
        }
        let outward = if lean > 0.0 {
            mul(normal, -1.0)
        } else {
            normal
        };
        let front = unit(add(outward, mul(axis, sine)))
            .ok_or_else(|| plane("the sketch plane faces along the axis"))?;
        Roll {
            origin: apex,
            axis,
            front,
            side: cross(axis, front),
            radius: 0.0,
            cone: Some([sine, cosine]),
            out,
        }
    };
    let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
    for piece in sketch.loops.iter().flat_map(|l| &l.pieces) {
        for i in 0..=32 {
            let at = roll.flat(sketch, (piece.at)(f64::from(i) / 32.0));
            let angle = roll.angle(at);
            least = least.min(angle);
            most = most.max(angle);
            // Away from the material is towards the axis in a bore.
            let inward = if roll.out > 0.0 { -from } else { to };
            if inward > 0.0 && roll.depth(at) <= inward * (1.0 + 1e-9) {
                return Err(refuse("wrap.height", "the wrap reaches the axis"));
            }
            let on = roll.point(at, 0.0);
            if face.surface.foot(on, None).signed.abs() > 1e-6
                || read.beside(index, on, 1e-6) == Place::Out
            {
                return Err(refuse(
                    "wrap.outside-face",
                    "the wrapped outline leaves the face",
                ));
            }
        }
    }
    if most - least >= std::f64::consts::TAU {
        return Err(refuse(
            "wrap.overlap",
            "the wrapped outline goes all the way round and overlaps itself",
        ));
    }
    let offset = |high: f64| -> Arc<Surface> {
        if high == 0.0 {
            return Arc::clone(&face.surface);
        }
        let high = high * out;
        Arc::new(match roll.cone {
            None => Surface::Cylinder {
                f: frame,
                r: radius + high,
            },
            Some([_, cosine]) => Surface::Cone {
                f: frame,
                r: radius + high / cosine,
                slope,
            },
        })
    };
    let mut solid = Solid::default();
    // The loops of the two ends.
    let mut low: Vec<Vec<Use>> = Vec::new();
    let mut high: Vec<Vec<Use>> = Vec::new();
    let mut walls: Vec<Face> = Vec::new();
    for outline in &sketch.loops {
        // Each piece in at least three parts, so that no wall closes on itself.
        let parts = 3usize.div_ceil(outline.pieces.len().max(1));
        let spans: Vec<(&Piece<'_>, f64, f64)> = outline
            .pieces
            .iter()
            .flat_map(|piece| {
                (0..parts).map(move |k| {
                    let share = |k: usize| k as f64 / parts as f64;
                    (piece, share(k), share(k + 1))
                })
            })
            .collect();
        let mut area = 0.0;
        for (piece, a, b) in &spans {
            for i in 0..16 {
                let at = |i: u32| roll.flat(sketch, (piece.at)(a + (b - a) * f64::from(i) / 16.0));
                let (p, q) = (at(i), at(i + 1));
                area += p[0] * q[1] - q[0] * p[1];
            }
        }
        // Counterclockwise about the way out of the material, and a hole's
        // loop the other way.
        let turned = (area * out > 0.0) == outline.hole;
        let spans: Vec<_> = if turned {
            spans.into_iter().rev().map(|(p, a, b)| (p, b, a)).collect()
        } else {
            spans
        };
        let n = spans.len();
        let first = solid.vertices().len();
        for (piece, a, _) in &spans {
            let at = roll.flat(sketch, (piece.at)(*a));
            for h in [from, to] {
                solid.vertices_mut().push(Vertex {
                    p: roll.point(at, h),
                    tol: 2.0 * FIT,
                });
            }
        }
        let start = solid.edges().len();
        let mut fits = Vec::with_capacity(n);
        for (i, (piece, a, b)) in spans.iter().enumerate() {
            let both = |t: f64| {
                let at = roll.flat(sketch, (piece.at)(a + (b - a) * t));
                let (p, q) = (roll.point(at, from), roll.point(at, to));
                [p[0], p[1], p[2], q[0], q[1], q[2]]
            };
            let fit = fitted(&both, dec)?;
            let next = (i + 1) % n;
            for (k, at) in [0, 3].into_iter().enumerate() {
                solid.edges_mut().push(Edge {
                    curve: Arc::new(Curve::Spline(Spline {
                        degree: 3,
                        knots: fit.knots.clone(),
                        controls: fit
                            .controls
                            .iter()
                            .map(|c| [c[at], c[at + 1], c[at + 2]])
                            .collect(),
                        weights: None,
                        kept: Default::default(),
                    })),
                    range: [0.0, 1.0],
                    ends: [first + 2 * i + k, first + 2 * next + k],
                    tol: 2.0 * FIT,
                });
            }
            fits.push(fit);
        }
        let uprights = solid.edges().len();
        for i in 0..n {
            let ends = [first + 2 * i, first + 2 * i + 1];
            let [p, q] = ends.map(|v| solid.vertices()[v].p);
            let way =
                unit(sub(q, p)).ok_or_else(|| refuse("wrap.height", "the wrap has no height"))?;
            debug_assert!(norm(way) > 0.0);
            solid.edges_mut().push(Edge {
                curve: Arc::new(Curve::Line { o: p, d: way }),
                range: [0.0, dist(p, q)],
                ends,
                tol: 2.0 * FIT,
            });
        }
        let one = |edge: usize, forward: bool| Use { edge, forward };
        low.push((0..n).rev().map(|i| one(start + 2 * i, false)).collect());
        high.push((0..n).map(|i| one(start + 2 * i + 1, true)).collect());
        for (i, (fit, (piece, ..))) in fits.into_iter().zip(&spans).enumerate() {
            let next = (i + 1) % n;
            let surface = Surface::Patch(Patch {
                degree: [3, 1],
                knots: [fit.knots, vec![0.0, 0.0, 1.0, 1.0]],
                controls: fit
                    .controls
                    .iter()
                    .map(|c| vec![[c[0], c[1], c[2]], [c[3], c[4], c[5]]])
                    .collect(),
                weights: None,
                samples: Default::default(),
            });
            walls.push(Face {
                surface: Arc::new(surface),
                same: true,
                loops: vec![vec![
                    one(start + 2 * i, true),
                    one(uprights + next, true),
                    one(start + 2 * i + 1, false),
                    one(uprights + i, false),
                ]],
                points: Vec::new(),
                origins: piece.wall.clone(),
                tol: 2.0 * FIT,
                moved: 0.0,
                body: 0,
            });
        }
    }
    let outward = out > 0.0;
    for (k, (loops, h)) in [(low, from), (high, to)].into_iter().enumerate() {
        solid.faces_mut().push(Face {
            surface: offset(h),
            // The surface looks away from its axis.
            same: (k == 1) == outward,
            loops,
            points: Vec::new(),
            origins: sketch.ends[k].clone(),
            tol: 2.0 * FIT,
            moved: 0.0,
            body: 0,
        });
    }
    solid.faces_mut().extend(walls);
    Ok(solid)
}
