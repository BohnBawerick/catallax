//! A hole of any shape in a tolerant body, at any angle.
//!
//! The hole's tool is a closed solid of revolution: cylinders, cones and
//! flat rings on one axis. It is written straight into a definition in a
//! rational frame and subtracted by the tolerant Boolean
//! ([`crate::boolean_tolerant::measured`]), which finds where the tool goes
//! through planes, cylinders, cones, spheres, tori and spline faces, and
//! across their edges.
//!
//! A tilted face has no rational unit normal. The tool's frame is then the
//! rational rotation nearest the drilling direction, which is within 1e-15
//! of it. That is far inside the tolerance of any face it is square to.
//!
//! Four places where a tool made to size would only touch the body are
//! moved apart first, by a length the tolerances cannot tell from zero:
//!
//! - A countersink's cone goes on a little way above the face it starts in,
//!   so its rim is not in that face. Above that the way in has the
//!   countersink's own width.
//! - A floor or a shoulder in the plane of a face goes a little past it when
//!   the tool leaves the body there, and stops a little short otherwise.
//! - A wall that lies in the wall of a bore the body has is made that little
//!   narrower, so the old wall stays, or wider where it goes on past the old
//!   wall's end.
//! - A drill point on a face, as where a blind hole is centred on an edge, is
//!   cut off just before the point.

use catallax_numbers::{Ball, Decider, Rational, Real, Refusal};
use catallax_recipe::{BooleanKind, HolePart};
use catallax_shapes::{Circle, Cone, Curve, Cylinder, Line, Plane, Point3, Surface, Vector3};
use catallax_topology::{
    Sense,
    numerical::{
        CopyTag, NumericalDefinition, NumericalEdge, NumericalFace, NumericalTrim, NumericalVertex,
    },
};

use super::HoleTool;
pub use crate::boolean_tolerant::stock::{Admit, Stock};
use crate::boolean_tolerant::{ToolShell, measured};

/// What two surfaces are kept apart by beyond their own tolerances, in
/// millimetres.
const CLEAR: f64 = 1e-5;

/// Precision of the tool's irrational sizes and of half a turn, in bits: what
/// admission encloses at.
const BITS: u32 = 128;

fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

/// The frame of a tool: a point and three unit directions, all rational.
#[derive(Clone)]
struct Frame {
    origin: [Rational; 3],
    axis: [Rational; 3],
    across: [[Rational; 3]; 2],
}

type V = [f64; 3];

fn near(value: &[Rational; 3]) -> V {
    value.each_ref().map(Rational::to_f64_nearest)
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: V) -> Option<V> {
    let length = dot(a, a).sqrt();
    (length.is_finite() && length > 1e-300).then(|| a.map(|c| c / length))
}

/// A real number as a rational: itself, or the middle of its enclosure.
fn rational(value: &Real, dec: &mut Decider) -> Result<Rational, Refusal> {
    match value.as_rational() {
        Some(value) => Ok(value),
        None => Ok(dec.enclose_budgeted_at(value, BITS)?.mid()),
    }
}

fn exact(value: f64) -> Result<Rational, Refusal> {
    Rational::from_f64_exact(value)
        .ok_or_else(|| refuse("hole.numerical-frame", "the hole has no finite frame"))
}

/// The rational rotation nearest three orthonormal binary64 directions, as
/// its three columns. The nine products of four rational numbers divided by
/// the sum of their squares are an exact rotation (Shepperd, "Quaternion
/// from rotation matrix", 1978, gives the four numbers).
fn rotation([x, y, z]: [V; 3]) -> Result<[[Rational; 3]; 3], Refusal> {
    let trace = x[0] + y[1] + z[2];
    let choices = [trace, x[0], y[1], z[2]];
    let largest = (0..4)
        .max_by(|a, b| choices[*a].total_cmp(&choices[*b]))
        .expect("four choices");
    let q = match largest {
        0 => [1.0 + trace, y[2] - z[1], z[0] - x[2], x[1] - y[0]],
        1 => [
            y[2] - z[1],
            1.0 + 2.0 * x[0] - trace,
            x[1] + y[0],
            z[0] + x[2],
        ],
        2 => [
            z[0] - x[2],
            x[1] + y[0],
            1.0 + 2.0 * y[1] - trace,
            y[2] + z[1],
        ],
        _ => [
            x[1] - y[0],
            z[0] + x[2],
            y[2] + z[1],
            1.0 + 2.0 * z[2] - trace,
        ],
    };
    let scale = q.iter().fold(0.0f64, |most, c| most.max(c.abs()));
    let grid = 2.0f64.powi(52);
    let [w, a, b, c] = q.map(|value| exact((value / scale * grid).round() / grid));
    let (w, a, b, c) = (w?, a?, b?, c?);
    let sum = &w * &w + &a * &a + &b * &b + &c * &c;
    let two = Rational::from_i64(2);
    let entry = |value: Rational| &(&two * &value) / &sum;
    let diagonal = |value: Rational| &value / &sum;
    Ok([
        [
            diagonal(&w * &w + &a * &a - &b * &b - &c * &c),
            entry(&a * &b + &w * &c),
            entry(&a * &c - &w * &b),
        ],
        [
            entry(&a * &b - &w * &c),
            diagonal(&w * &w - &a * &a + &b * &b - &c * &c),
            entry(&b * &c + &w * &a),
        ],
        [
            entry(&a * &c + &w * &b),
            entry(&b * &c - &w * &a),
            diagonal(&w * &w - &a * &a - &b * &b + &c * &c),
        ],
    ])
}

impl Frame {
    /// The tool's frame with its seam direction turned by `turn` radians.
    fn of(tool: &HoleTool, turn: f64, dec: &mut Decider) -> Result<Self, Refusal> {
        let real = |v: &Vector3, dec: &mut Decider| -> Result<[Rational; 3], Refusal> {
            Ok([
                rational(&v.x, dec)?,
                rational(&v.y, dec)?,
                rational(&v.z, dec)?,
            ])
        };
        let origin = [
            rational(&tool.point.x, dec)?,
            rational(&tool.point.y, dec)?,
            rational(&tool.point.z, dec)?,
        ];
        let lost = || refuse("hole.numerical-frame", "the hole has no finite frame");
        let axis = unit(near(&real(&tool.axis, dec)?)).ok_or_else(lost)?;
        let seam = near(&real(&tool.reference, dec)?);
        let along = dot(seam, axis);
        let first = unit(std::array::from_fn(|i| seam[i] - along * axis[i])).ok_or_else(lost)?;
        let second = cross(axis, first);
        let (sin, cos) = libm::sincos(turn);
        let x: V = std::array::from_fn(|i| cos * first[i] + sin * second[i]);
        let [x, y, z] = rotation([x, cross(axis, x), axis])?;
        Ok(Self {
            origin,
            axis: z,
            across: [x, y],
        })
    }

    /// The point `depth` along the axis and `out` along the seam direction.
    fn at(&self, depth: &Rational, out: &Rational) -> [Rational; 3] {
        std::array::from_fn(|i| {
            &(&self.origin[i] + &(&self.axis[i] * depth)) + &(&self.across[0][i] * out)
        })
    }
}

fn point(p: &[Rational; 3]) -> Point3 {
    let [x, y, z] = p.clone();
    Point3::new(x.into(), y.into(), z.into())
}

fn vector(p: &[Rational; 3]) -> Vector3 {
    let [x, y, z] = p.clone();
    Vector3::new(x.into(), y.into(), z.into())
}

fn turned(p: &[Rational; 3]) -> [Rational; 3] {
    p.each_ref().map(|value| -value)
}

/// One lateral face of the tool: its two depths, the radius at each, and the
/// recipe's names for its parts with the depths each runs between.
#[derive(Clone, Debug)]
struct Band {
    depth: [Rational; 2],
    radius: [Rational; 2],
    parts: Vec<(HolePart, [Rational; 2])>,
    /// The names of the flat ring or floor at its lower end.
    end: Vec<HolePart>,
}

impl Band {
    fn round(&self) -> bool {
        self.radius[0] == self.radius[1]
    }
}

/// The tool's bands with neighbours of one radius joined.
fn bands(tool: &HoleTool, dec: &mut Decider) -> Result<Vec<Band>, Refusal> {
    let mut made: Vec<Band> = Vec::with_capacity(tool.bands.len());
    for band in &tool.bands {
        dec.charge_work(1)?;
        let mut depth = [
            rational(&band.depth[0], dec)?,
            rational(&band.depth[1], dec)?,
        ];
        let mut radius = [
            rational(&band.radius[0], dec)?,
            rational(&band.radius[1], dec)?,
        ];
        if let Some(last) = made.last_mut() {
            depth[0] = last.depth[1].clone();
            // The two readings of one irrational radius are one radius.
            let gap = (&last.radius[1] - &radius[0]).abs();
            if gap.to_f64_nearest() < 1e-20 {
                if (&radius[0] - &radius[1]).abs().to_f64_nearest() < 1e-20 {
                    radius[1] = last.radius[1].clone();
                }
                radius[0] = last.radius[1].clone();
            }
            if last.round()
                && last.end.is_empty()
                && radius[0] == radius[1]
                && radius[0] == last.radius[1]
            {
                last.parts.push((band.part, depth.clone()));
                last.depth[1] = depth[1].clone();
                last.end = band.end.clone();
                continue;
            }
        }
        made.push(Band {
            parts: vec![(band.part, depth.clone())],
            depth,
            radius,
            end: band.end.clone(),
        });
    }
    Ok(made)
}

/// Where the body is along the tool's axis, and what the tool is moved clear
/// of. All lengths are in millimetres.
struct Around {
    /// The least and the greatest depth of any part of the body.
    span: [f64; 2],
    /// Planes square to the axis: the depth, whether the tool leaves the
    /// material there, and how far apart two planes have to be to be two.
    planes: Vec<(f64, bool, f64)>,
    /// Bores on the axis: the radius, and the same length.
    bores: Vec<(f64, f64)>,
    /// The length that is clear of every tolerance of the body.
    step: f64,
    /// Where the drill's point is on a face, the radius its cone is cut at.
    point: Option<f64>,
}

impl Around {
    fn read(
        stock: &Stock<'_>,
        frame: &Frame,
        bands: &[Band],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let definition = stock.definition;
        dec.charge_work((definition.vertices.len() + definition.faces.len()) as u64)?;
        let (origin, axis) = (near(&frame.origin), near(&frame.axis));
        let depth = |p: V| dot(std::array::from_fn(|i| p[i] - origin[i]), axis);
        let mut span = [f64::INFINITY, f64::NEG_INFINITY];
        let mut size = 0.0f64;
        for frame_point in catallax_topology::numerical::tolerance::BodyFrame::of(definition, dec)
            .map(|body| {
                let half = body.extent_mm.to_f64_nearest();
                (near(&body.centre), half)
            })
            .into_iter()
        {
            // The box of the body is at most this far from its middle.
            let (centre, extent) = frame_point;
            let reach = extent * 3.0f64.sqrt() / 2.0;
            size = extent;
            span = [depth(centre) - reach, depth(centre) + reach];
        }
        if !(span[0].is_finite() && span[1].is_finite()) {
            return Err(refuse(
                "hole.numerical-frame",
                "the body has no finite size",
            ));
        }
        let vector = |v: &Vector3, dec: &mut Decider| -> Result<Option<V>, Refusal> {
            Ok(unit([
                rational(&v.x, dec)?.to_f64_nearest(),
                rational(&v.y, dec)?.to_f64_nearest(),
                rational(&v.z, dec)?.to_f64_nearest(),
            ]))
        };
        let place = |p: &Point3, dec: &mut Decider| -> Result<V, Refusal> {
            Ok([
                rational(&p.x, dec)?.to_f64_nearest(),
                rational(&p.y, dec)?.to_f64_nearest(),
                rational(&p.z, dec)?.to_f64_nearest(),
            ])
        };
        let mut planes = Vec::new();
        let mut bores = Vec::new();
        let tip = bands
            .last()
            .filter(|band| band.radius[1].is_zero())
            .map(|band| near(&frame.at(&band.depth[1], &Rational::zero())));
        let mut point: Option<f64> = None;
        for face in &definition.faces {
            let slack = 1e-6
                + 4.0
                    * face
                        .loops
                        .iter()
                        .flatten()
                        .map(|trim| stock.edge_tolerance(&definition.edges[trim.edge].key))
                        .fold(0.0, f64::max);
            let side = if face.sense == Sense::Same { 1.0 } else { -1.0 };
            if let Some(tip) = tip
                && crate::boolean_tolerant::beside(&face.surface, tip, dec)?
                    .is_some_and(|away| away <= slack + 1e-4)
            {
                // Two microns at least: other systems drop a shorter edge.
                let by = 4.0 * (slack + 5e-4);
                point = Some(point.map_or(by, |old| old.max(by)));
            }
            match &face.surface {
                Surface::Plane(plane) => {
                    let Some(normal) = vector(&plane.normal, dec)? else {
                        continue;
                    };
                    let square = dot(normal, axis);
                    if square.abs() > 1.0 - 1e-12 {
                        planes.push((
                            depth(place(&plane.origin, dec)?),
                            square * side > 0.0,
                            slack,
                        ));
                    }
                }
                Surface::Cylinder(cylinder) if side < 0.0 => {
                    let Some(own) = vector(&cylinder.axis, dec)? else {
                        continue;
                    };
                    let at = place(&cylinder.origin, dec)?;
                    let from: V = std::array::from_fn(|i| at[i] - origin[i]);
                    let off = cross(from, axis);
                    let tilt = cross(own, axis);
                    if dot(tilt, tilt).sqrt() * size <= slack && dot(off, off).sqrt() <= slack {
                        bores.push((
                            rational(&cylinder.radius_sq, dec)?.to_f64_nearest().sqrt(),
                            slack,
                        ));
                    }
                }
                _ => {}
            }
        }
        Ok(Self {
            span,
            planes,
            bores,
            step: 1e-5 + 8.0 * stock.largest_mm(),
            point,
        })
    }

    /// Cuts the tool to the body's length and moves it clear of what it
    /// would only touch.
    ///
    /// Returns the bands whose wall lies in an old one. Such a wall is taken
    /// just inside the old one, or just outside it with `widen`.
    fn clear(&self, bands: &mut [Band], widen: bool) -> Result<Vec<usize>, Refusal> {
        let mut shared = Vec::new();
        // The rim of a countersink: the cone goes on above the face.
        for i in 1..bands.len() {
            let (before, after) = bands.split_at_mut(i);
            let (above, cone) = (&mut before[i - 1], &mut after[0]);
            if above.round()
                && above.end.is_empty()
                && !cone.round()
                && cone.radius[0] > cone.radius[1]
                && cone.parts[0].0 == HolePart::Countersink
            {
                // On a round face the rim goes in and out of the face, so it is
                // taken far enough above it to cross at a clear angle.
                let at = cone.depth[0].to_f64_nearest();
                let slack = self
                    .planes
                    .iter()
                    .filter(|(plane, _, slack)| (plane - at).abs() <= *slack)
                    .map(|(_, _, slack)| slack + CLEAR)
                    .fold(CLEAR, f64::max);
                let step = exact(slack.max(2e-3 * cone.radius[0].to_f64_nearest()))?;
                let slope =
                    &(&cone.radius[0] - &cone.radius[1]) / &(&cone.depth[1] - &cone.depth[0]);
                let depth = &cone.depth[0] - &step;
                let radius = &cone.radius[0] + &(&slope * &step);
                above.depth[1] = depth.clone();
                above.end = vec![HolePart::Countersink];
                cone.depth[0] = depth;
                cone.radius[0] = radius;
            }
        }
        // Rings, shoulders and floors in the plane of a face.
        let last = bands.len() - 1;
        for i in 0..bands.len() {
            let tip = bands[i].radius[1].is_zero();
            if tip {
                continue;
            }
            let depth = bands[i].depth[1].to_f64_nearest();
            let Some((_, leaves, slack)) = self
                .planes
                .iter()
                .find(|(plane, _, slack)| (plane - depth).abs() <= *slack)
            else {
                continue;
            };
            let by = exact(slack + CLEAR)?;
            let moved = if *leaves {
                &bands[i].depth[1] + &by
            } else {
                &bands[i].depth[1] - &by
            };
            if moved <= bands[i].depth[0] || (i < last && moved >= bands[i + 1].depth[1]) {
                continue;
            }
            bands[i].depth[1] = moved.clone();
            if i < last {
                bands[i + 1].depth[0] = moved;
            }
        }
        for i in 0..bands.len() {
            if !bands[i].round() {
                continue;
            }
            let radius = bands[i].radius[0].to_f64_nearest();
            let Some(slack) = self
                .bores
                .iter()
                .filter(|(bore, slack)| (bore - radius).abs() <= *slack)
                .map(|(_, slack)| *slack)
                .reduce(f64::max)
            else {
                continue;
            };
            shared.push(i);
            let by = exact(slack + CLEAR)?;
            let old = bands[i].radius[0].clone();
            let new = if widen { &old + &by } else { &old - &by };
            if new <= Rational::zero() {
                continue;
            }
            // A cone that meets the wall goes on meeting it.
            if i > 0 && !bands[i - 1].round() && bands[i - 1].radius[1] == old {
                bands[i - 1].radius[1] = new.clone();
            }
            if i < last && !bands[i + 1].round() && bands[i + 1].radius[0] == old {
                bands[i + 1].radius[0] = new.clone();
            }
            bands[i].radius = [new.clone(), new];
        }
        // A drill point on a face: two lines through one point are no clean
        // section, so the point is cut off just before it.
        if let Some(by) = self.point
            && bands[last].radius[1].is_zero()
        {
            let band = &mut bands[last];
            let flat = exact(by)?;
            if flat < band.radius[0] {
                let share = &flat / &band.radius[0];
                band.depth[1] = &band.depth[1] - &(&(&band.depth[1] - &band.depth[0]) * &share);
                band.radius[1] = flat;
                band.end = vec![HolePart::Tip];
            }
        }
        // The ends outside the body.
        let widest = bands
            .iter()
            .map(|band| band.radius[0].to_f64_nearest())
            .fold(0.0, f64::max);
        let margin = 1.0 + widest;
        let start = exact(self.span[0] - margin)?.min(&bands[0].depth[1] - &exact(margin)?);
        bands[0].depth[0] = start;
        if bands[last].end.is_empty() && !bands[last].radius[1].is_zero() {
            let end = exact(self.span[1] + margin)?.max(&bands[last].depth[0] + &exact(margin)?);
            bands[last].depth[1] = end;
        }
        Ok(shared)
    }
}

/// The tables of the tool while it is written.
struct Lathe<'a> {
    frame: &'a Frame,
    half: Rational,
    whole: Rational,
    made: NumericalDefinition,
}

/// A circle of the tool: its two vertices and its two half circles.
#[derive(Clone)]
struct Ring {
    depth: Rational,
    radius: Rational,
    vertices: [usize; 2],
    arcs: [usize; 2],
}

impl Lathe<'_> {
    fn ring(&mut self, name: &str, depth: &Rational, radius: &Rational) -> Ring {
        let vertices = [0, 1].map(|k| {
            let out = if k == 0 { radius.clone() } else { -radius };
            self.made.vertices.push(NumericalVertex {
                key: format!("ring/{name}/v{k}"),
                position: self.frame.at(depth, &out),
            });
            self.made.vertices.len() - 1
        });
        let curve = Curve::Circle(Circle {
            center: point(&self.frame.at(depth, &Rational::zero())),
            normal: vector(&self.frame.axis),
            radius_sq: Real::from_rational(radius * radius),
            ref_dir: vector(&self.frame.across[0]),
        });
        let arcs = [0, 1].map(|k| {
            self.made.edges.push(NumericalEdge {
                key: format!("ring/{name}/arc{k}"),
                curve: curve.clone(),
                vertices: [vertices[k], vertices[1 - k]],
                parameters: if k == 0 {
                    [Rational::zero(), self.half.clone()]
                } else {
                    [self.half.clone(), self.whole.clone()]
                },
            });
            self.made.edges.len() - 1
        });
        Ring {
            depth: depth.clone(),
            radius: radius.clone(),
            vertices,
            arcs,
        }
    }

    fn line(&mut self, key: String, vertices: [usize; 2]) -> usize {
        let [from, to] = vertices.map(|index| self.made.vertices[index].position.clone());
        self.made.edges.push(NumericalEdge {
            key,
            curve: Curve::Line(Line {
                origin: point(&from),
                dir: vector(&std::array::from_fn(|i| &to[i] - &from[i])),
            }),
            vertices,
            parameters: [Rational::zero(), Rational::one()],
        });
        self.made.edges.len() - 1
    }

    fn face(
        &mut self,
        key: String,
        surface: Surface,
        loops: Vec<Vec<(usize, Sense, [[Rational; 2]; 2])>>,
    ) {
        self.made.faces.push(NumericalFace {
            key,
            surface,
            sense: Sense::Same,
            loops: loops
                .into_iter()
                .map(|row| {
                    row.into_iter()
                        .map(|(edge, sense, uv)| NumericalTrim {
                            edge,
                            sense,
                            uv,
                            tag: CopyTag::Independent,
                        })
                        .collect()
                })
                .collect(),
        });
    }

    /// A flat face at `depth`: a disk, or a ring round `inner`. `down` says
    /// that its outside is along the drilling direction.
    fn flat(&mut self, key: String, outer: &Ring, inner: Option<&Ring>, down: bool) {
        let normal = if down {
            self.frame.axis.clone()
        } else {
            turned(&self.frame.axis)
        };
        let circle = |ring: &Ring, forward: bool| {
            let ends = [
                [ring.radius.clone(), Rational::zero()],
                [-&ring.radius, Rational::zero()],
            ];
            if forward {
                vec![
                    (ring.arcs[0], Sense::Same, ends.clone()),
                    (
                        ring.arcs[1],
                        Sense::Same,
                        [ends[1].clone(), ends[0].clone()],
                    ),
                ]
            } else {
                vec![
                    (ring.arcs[1], Sense::Reversed, ends.clone()),
                    (
                        ring.arcs[0],
                        Sense::Reversed,
                        [ends[1].clone(), ends[0].clone()],
                    ),
                ]
            }
        };
        let mut loops = vec![circle(outer, down)];
        if let Some(inner) = inner {
            loops.push(circle(inner, !down));
        }
        let surface = Surface::Plane(Plane {
            origin: point(&self.frame.at(&outer.depth, &Rational::zero())),
            normal: vector(&normal),
            ref_dir: vector(&self.frame.across[0]),
        });
        self.face(key, surface, loops);
    }

    /// The two halves of a cylinder or a cone from `low` to `high`, or to
    /// the cone's apex.
    fn side(&mut self, name: &str, low: &Ring, high: Result<&Ring, &Rational>) {
        let zero = Rational::zero();
        let (end_depth, end_radius) = match high {
            Ok(ring) => (ring.depth.clone(), ring.radius.clone()),
            Err(depth) => (depth.clone(), zero.clone()),
        };
        // A cone's chart starts at its apex, and turns the other way when
        // the apex is below. Every cone of a hole narrows downwards.
        let (surface, apex) = if low.radius == end_radius {
            (
                Surface::Cylinder(Cylinder {
                    origin: point(&self.frame.origin),
                    axis: vector(&self.frame.axis),
                    radius_sq: Real::from_rational(&low.radius * &low.radius),
                    ref_dir: vector(&self.frame.across[0]),
                }),
                None,
            )
        } else {
            let slope = &(&low.radius - &end_radius) / &(&end_depth - &low.depth);
            let apex = &low.depth + &(&low.radius / &slope);
            (
                Surface::Cone(Cone {
                    apex: point(&self.frame.at(&apex, &zero)),
                    axis: vector(&turned(&self.frame.axis)),
                    slope: slope.into(),
                    ref_dir: vector(&self.frame.across[0]),
                }),
                Some(apex),
            )
        };
        let uv = |angle: &Rational, depth: &Rational| match &apex {
            None => [angle.clone(), depth.clone()],
            Some(apex) => [-angle, apex - depth],
        };
        let tops = match high {
            Ok(ring) => ring.vertices,
            Err(depth) => {
                self.made.vertices.push(NumericalVertex {
                    key: format!("wall/{name}/apex"),
                    position: self.frame.at(depth, &zero),
                });
                [self.made.vertices.len() - 1; 2]
            }
        };
        let lines =
            [0, 1].map(|k| self.line(format!("wall/{name}/line{k}"), [low.vertices[k], tops[k]]));
        let angles = [zero.clone(), self.half.clone(), self.whole.clone()];
        for k in 0..2 {
            let (from, to) = (&angles[k], &angles[k + 1]);
            let (a, b) = (&low.depth, &end_depth);
            let mut row = vec![
                (low.arcs[k], Sense::Same, [uv(from, a), uv(to, a)]),
                (lines[1 - k], Sense::Same, [uv(to, a), uv(to, b)]),
            ];
            if let Ok(ring) = high {
                row.push((ring.arcs[k], Sense::Reversed, [uv(to, b), uv(from, b)]));
            }
            row.push((lines[k], Sense::Reversed, [uv(from, b), uv(from, a)]));
            self.face(format!("wall/{name}/half{k}"), surface.clone(), vec![row]);
        }
    }
}

/// The tool as one closed shell.
fn shell(frame: &Frame, bands: &[Band]) -> ToolShell {
    let half = Ball::pi(BITS).mid();
    let mut lathe = Lathe {
        frame,
        whole: half.mul_pow2(1),
        half,
        made: NumericalDefinition {
            name: "hole".into(),
            vertices: Vec::new(),
            edges: Vec::new(),
            faces: Vec::new(),
        },
    };
    let mut low = lathe.ring("start", &bands[0].depth[0], &bands[0].radius[0]);
    lathe.flat("cap/start".into(), &low, None, false);
    for (i, band) in bands.iter().enumerate() {
        let name = i.to_string();
        if band.radius[1].is_zero() {
            lathe.side(&name, &low, Err(&band.depth[1]));
            break;
        }
        let high = lathe.ring(&name, &band.depth[1], &band.radius[1]);
        lathe.side(&name, &low, Ok(&high));
        low = match bands.get(i + 1) {
            Some(next) if next.radius[0] == band.radius[1] => high,
            Some(next) => {
                let other = lathe.ring(&format!("{i}-in"), &next.depth[0], &next.radius[0]);
                // A shoulder faces down the hole where the tool gets narrower,
                // and up where it gets wider.
                if next.radius[0] < band.radius[1] {
                    lathe.flat(format!("floor/{i}"), &high, Some(&other), true);
                } else {
                    lathe.flat(format!("floor/{i}"), &other, Some(&high), false);
                }
                other
            }
            None => {
                lathe.flat(format!("floor/{i}"), &high, None, true);
                high
            }
        };
    }
    ToolShell {
        definition: lathe.made,
        native_trims: Vec::new(),
        origins: Default::default(),
    }
}

/// The wider cut was asked for where no wall is shared. Never returned.
const NOT_SHARED: &str = "hole.numerical-no-shared-wall";

/// Whether a refusal can come from where the tool's own lines happen to be.
fn near_miss(refusal: &Refusal) -> bool {
    matches!(
        refusal.code,
        "boolean.tolerant-contact"
            | "boolean.tolerant-seam"
            | "boolean.tolerant-section"
            | "boolean.tolerant-fit"
            | "numerical.invalid-trim"
    )
}

/// Bores `tool` out of a tolerant body. `key` names the new entities.
///
/// A tool that takes nothing away leaves the body as it is, with no walls.
pub fn bore(
    stock: &Stock<'_>,
    key: &str,
    tool: &HoleTool,
    dec: &mut Decider,
) -> Result<super::through_tolerant::Drilled, Refusal> {
    // Where the tool's own rulings are is free. A ruling that runs through a
    // corner of the body, or along one of its edges, is turned away from it.
    //
    // Where every turn only touches the body, as a wall that just grazes an
    // edge does, the hole is made wider or narrower by a length no tolerance
    // here can tell from zero.
    let mut first = None;
    for (turn, wider) in [
        (0.0, 0.0),
        (0.734, 0.0),
        (1.911, 0.0),
        (0.0, 2.0 * CLEAR),
        (0.0, -2.0 * CLEAR),
    ] {
        let place = Place { turn, wider };
        // A wall in an old bore's wall leaves the old one as it is. Where
        // some of the new wall is left in the result it went on past the old
        // one, and both are cut a little wider, with no ledge between them.
        let cut = match bore_turned(stock, key, tool, place, false, dec) {
            Ok((_, true)) => bore_turned(stock, key, tool, place, true, dec),
            Err(refusal) if near_miss(&refusal) => {
                match bore_turned(stock, key, tool, place, true, dec) {
                    Err(wider) if near_miss(&wider) || wider.code == NOT_SHARED => Err(refusal),
                    cut => cut,
                }
            }
            cut => cut,
        };
        match cut.map(|(drilled, _)| drilled) {
            Err(refusal) if near_miss(&refusal) => {
                if std::env::var_os("BORE_DEBUG").is_some() {
                    eprintln!("DEBUG turn {turn}: {refusal:?}");
                }
                first.get_or_insert(refusal);
            }
            result => return result,
        }
    }
    Err(first.expect("a refusal of the first turn"))
}

/// Where a try puts the tool's own rulings, and what it adds to every radius,
/// in millimetres.
#[derive(Clone, Copy)]
struct Place {
    turn: f64,
    wider: f64,
}

fn bore_turned(
    stock: &Stock<'_>,
    key: &str,
    tool: &HoleTool,
    place: Place,
    widen: bool,
    dec: &mut Decider,
) -> Result<(super::through_tolerant::Drilled, bool), Refusal> {
    let frame = Frame::of(tool, place.turn, dec)?;
    let mut bands = bands(tool, dec)?;
    let wider = exact(place.wider)?;
    for radius in bands.iter_mut().flat_map(|band| &mut band.radius) {
        if !radius.is_zero() {
            *radius = &*radius + &wider;
        }
    }
    let around = Around::read(stock, &frame, &bands, dec)?;
    let shared = around.clear(&mut bands, widen)?;
    if widen && shared.is_empty() {
        return Err(refuse(NOT_SHARED, "no wall of the hole lies in an old one"));
    }
    let shell = shell(&frame, &bands);
    let built = measured(
        stock,
        &[shell],
        BooleanKind::Subtract,
        key,
        &|_| Vec::new(),
        dec,
    )?;
    let definition = built.body.definition();
    let (origin, axis) = (near(&frame.origin), near(&frame.axis));
    let mut walls = Vec::new();
    let mut parts = Vec::new();
    let mut left_over = false;
    for face in &definition.faces {
        let Some(name) = face
            .key
            .strip_prefix(key)
            .and_then(|rest| rest.strip_prefix('/'))
        else {
            continue;
        };
        let mut words = name.split('/');
        let (Some(kind), Some(Ok(index))) = (words.next(), words.next().map(str::parse::<usize>))
        else {
            continue;
        };
        let Some(band) = bands.get(index) else {
            continue;
        };
        if kind == "floor" {
            parts.push((face.key.clone(), band.end.clone()));
            continue;
        }
        if kind != "wall" {
            continue;
        }
        left_over |= shared.contains(&index);
        // The part of the axis the wall is beside, from points of its edges.
        let mut span = [f64::INFINITY, f64::NEG_INFINITY];
        for trim in face.loops.iter().flatten() {
            dec.charge_work(1)?;
            let edge = &definition.edges[trim.edge];
            let [from, to] = edge.parameters.each_ref();
            for i in 0..=8 {
                let share = Rational::from_ratio(i, 8).expect("eight parts");
                let t = from + &(&(to - from) * &share);
                let Some(p) = edge.curve.evaluate(&Ball::from_rational(&t, 64), dec)? else {
                    continue;
                };
                let p = p.map(|value| value.mid().to_f64_nearest());
                let depth = dot(std::array::from_fn(|k| p[k] - origin[k]), axis);
                span = [span[0].min(depth), span[1].max(depth)];
            }
        }
        // A part of the wall no longer than the body's tolerances is not one.
        let names: Vec<HolePart> = band
            .parts
            .iter()
            .filter(|(_, depth)| {
                let [low, high] = depth.each_ref().map(Rational::to_f64_nearest);
                span[1].min(high) - span[0].max(low) > 2.0 * around.step
            })
            .map(|(part, _)| *part)
            .collect();
        parts.push((
            face.key.clone(),
            if names.is_empty() {
                vec![band.parts[band.parts.len() - 1].0]
            } else {
                names
            },
        ));
        walls.push((face.key.clone(), [exact(span[0])?, exact(span[1])?]));
    }
    // A face the hole cuts in pieces: each new piece with the face it is of.
    let old: std::collections::BTreeSet<&str> = stock
        .definition
        .faces
        .iter()
        .map(|face| face.key.as_str())
        .collect();
    let pieces = definition
        .faces
        .iter()
        .filter(|face| !old.contains(face.key.as_str()))
        .filter_map(|face| {
            let whole = face
                .key
                .char_indices()
                .rev()
                .filter(|(_, c)| matches!(c, '/' | ':'))
                .find_map(|(at, _)| old.get(&face.key[..at]))?;
            Some((face.key.clone(), (*whole).to_owned()))
        })
        .collect();
    let drilled = super::through_tolerant::Drilled {
        body: built.body,
        walls,
        pieces,
        parts,
        stages: Default::default(),
        boxes: 0,
    };
    Ok((drilled, left_over))
}
