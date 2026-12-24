//! Reads an opened body, or a numerical definition, as a binary64 solid.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Ball, Decider, Rational, Real, Refusal};
use catallax_recipe::Origin;
use catallax_shapes as shapes;
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense, VertexId, numerical as n};

use super::geom::{
    Curve, Frame, Patch, Spline, Surface, V, cross, dist, dot, mul, norm, sub, unit,
};
use super::roots::bisect;
use super::solid::{Edge, Face, Solid, Use, Vertex, refuse};
use crate::geometry_source::{self as source, AngleUnit, EntityId, Geometry, KnotData, ParsedStep};
use crate::tolerant::TolerantBody;

fn unread(detail: impl Into<String>) -> Refusal {
    refuse("tolerant.geometry", detail)
}

/// Geometry instances of one parsed file, in millimetres and radians.
struct Carriers<'a> {
    parsed: &'a ParsedStep,
    scale: f64,
    angle: f64,
}

fn number(value: &Rational) -> f64 {
    value.to_f64_nearest()
}

impl Carriers<'_> {
    fn geometry(&self, id: EntityId, dec: &mut Decider) -> Result<Geometry, Refusal> {
        self.parsed
            .geometry(id, dec)
            .map_err(|e| unread(format!("#{id}: {e:?}")))
    }
    fn point(&self, id: EntityId, dec: &mut Decider) -> Result<V, Refusal> {
        match self.geometry(id, dec)? {
            Geometry::Point(p) if p.len() == 3 => {
                Ok(std::array::from_fn(|i| number(&p[i]) * self.scale))
            }
            _ => Err(unread(format!("#{id} is not a point in space"))),
        }
    }
    fn direction(&self, id: EntityId, dec: &mut Decider) -> Result<V, Refusal> {
        match self.geometry(id, dec)? {
            Geometry::Direction(d) if d.len() == 3 => unit(std::array::from_fn(|i| number(&d[i])))
                .ok_or_else(|| unread(format!("#{id} has no direction"))),
            _ => Err(unread(format!("#{id} is not a direction in space"))),
        }
    }
    fn placement(&self, id: EntityId, dec: &mut Decider) -> Result<Frame, Refusal> {
        let (origin, axis, x) = match self.geometry(id, dec)? {
            Geometry::Axis2Placement3d(o, z, x) => (o, z, x),
            Geometry::Axis1Placement(o, z) => (o, z, None),
            _ => return Err(unread(format!("#{id} is not a placement"))),
        };
        let o = self.point(origin, dec)?;
        let z = axis
            .map(|z| self.direction(z, dec))
            .transpose()?
            .unwrap_or([0.0, 0.0, 1.0]);
        let x = x.map(|x| self.direction(x, dec)).transpose()?;
        // STEP takes the X axis where no reference direction is written.
        let x = x.unwrap_or(if norm(cross(z, [1.0, 0.0, 0.0])) > 1e-9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        });
        Frame::new(o, z, Some(x)).ok_or_else(|| unread(format!("#{id} has no frame")))
    }
    /// The curve and whether it runs the way the instance says.
    fn curve(
        &self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<(Curve, bool, Option<[f64; 2]>), Refusal> {
        let Geometry::Curve(curve) = self.geometry(id, dec)? else {
            return Err(unread(format!("#{id} is not a curve")));
        };
        let plain = |curve| Ok((curve, true, None));
        match curve {
            source::Curve::Line(origin, vector) => {
                let Geometry::Vector(direction, size) = self.geometry(vector, dec)? else {
                    return Err(unread(format!("#{id} has no vector")));
                };
                plain(Curve::Line {
                    o: self.point(origin, dec)?,
                    d: mul(self.direction(direction, dec)?, number(&size) * self.scale),
                })
            }
            source::Curve::Circle(at, r) => plain(Curve::circle(
                self.placement(at, dec)?,
                number(&r) * self.scale,
            )),
            source::Curve::Ellipse(at, a, b) => plain(Curve::Ellipse {
                f: self.placement(at, dec)?,
                a: number(&a) * self.scale,
                b: number(&b) * self.scale,
            }),
            source::Curve::Hyperbola(at, a, b) => plain(Curve::Hyperbola {
                f: self.placement(at, dec)?,
                a: number(&a) * self.scale,
                b: number(&b) * self.scale,
            }),
            source::Curve::Parabola(at, focal) => plain(Curve::Parabola {
                f: self.placement(at, dec)?,
                focal: number(&focal) * self.scale,
            }),
            source::Curve::BSpline(s) => {
                let controls = s
                    .controls
                    .iter()
                    .map(|p| self.point(*p, dec))
                    .collect::<Result<Vec<_>, _>>()?;
                let knots = knots(&s.knots, s.degree, controls.len())
                    .ok_or_else(|| unread(format!("#{id} has no readable knots")))?;
                plain(Curve::Spline(Spline {
                    degree: s.degree,
                    knots,
                    controls,
                    weights: s.weights.map(|w| w.iter().map(number).collect()),
                }))
            }
            source::Curve::SurfaceCurve(basis, ..) => self.curve(basis, dec),
            source::Curve::Polyline(points) => {
                let controls = points
                    .iter()
                    .map(|p| self.point(*p, dec))
                    .collect::<Result<Vec<_>, _>>()?;
                let last = controls.len() as f64 - 1.0;
                let mut knots = vec![0.0];
                knots.extend((0..controls.len()).map(|i| i as f64));
                knots.push(last);
                plain(Curve::Spline(Spline {
                    degree: 1,
                    knots,
                    controls,
                    weights: None,
                }))
            }
            source::Curve::Trimmed(basis, trims, sense, _) => {
                let (curve, forward, _) = self.curve(basis, dec)?;
                let turn = curve.period().map_or(1.0, |_| self.angle);
                let mut ends = [0.0; 2];
                for (end, trim) in ends.iter_mut().zip(&trims) {
                    let mut value = None;
                    for select in trim {
                        match select {
                            source::TrimSelect::Parameter(t) => value = Some(number(t) * turn),
                            source::TrimSelect::Point(p) if value.is_none() => {
                                value = Some(curve.project(self.point(*p, dec)?, 0.0));
                            }
                            source::TrimSelect::Point(_) => {}
                        }
                    }
                    *end = value.ok_or_else(|| unread(format!("#{id} has no trim")))?;
                }
                if !sense {
                    ends.swap(0, 1);
                }
                if let Some(period) = curve.period() {
                    while ends[1] <= ends[0] + 1e-12 {
                        ends[1] += period;
                    }
                }
                Ok((curve, forward == sense, Some(ends)))
            }
            _ => Err(unread(format!(
                "#{id} is a curve of a kind that cannot be edited"
            ))),
        }
    }
    fn surface(&self, id: EntityId, dec: &mut Decider) -> Result<Surface, Refusal> {
        let Geometry::Surface(surface) = self.geometry(id, dec)? else {
            return Err(unread(format!("#{id} is not a surface")));
        };
        Ok(match surface {
            source::Surface::Plane(at) => Surface::Plane(self.placement(at, dec)?),
            source::Surface::Cylinder(at, r) => Surface::Cylinder {
                f: self.placement(at, dec)?,
                r: number(&r) * self.scale,
            },
            source::Surface::Cone(at, r, half) => Surface::Cone {
                f: self.placement(at, dec)?,
                r: number(&r) * self.scale,
                slope: libm::tan(number(&half) * self.angle),
            },
            source::Surface::Sphere(at, r) => Surface::Sphere {
                f: self.placement(at, dec)?,
                r: number(&r) * self.scale,
            },
            source::Surface::Torus(at, major, minor) => Surface::Torus {
                f: self.placement(at, dec)?,
                major: number(&major) * self.scale,
                minor: number(&minor) * self.scale,
            },
            source::Surface::BSpline(s) => {
                let mut controls = Vec::with_capacity(s.controls.len());
                for row in &s.controls {
                    controls.push(
                        row.iter()
                            .map(|p| self.point(*p, dec))
                            .collect::<Result<Vec<_>, _>>()?,
                    );
                }
                let count = [controls.len(), controls[0].len()];
                let bad = || unread(format!("#{id} has no readable knots"));
                Surface::Patch(Patch {
                    degree: s.degree,
                    knots: [
                        knots(&s.knots[0], s.degree[0], count[0]).ok_or_else(bad)?,
                        knots(&s.knots[1], s.degree[1], count[1]).ok_or_else(bad)?,
                    ],
                    controls,
                    weights: s.weights.map(|w| {
                        w.iter()
                            .map(|row| row.iter().map(number).collect())
                            .collect()
                    }),
                    samples: Default::default(),
                })
            }
            source::Surface::Extrusion(basis, vector) => {
                let (curve, ..) = self.curve(basis, dec)?;
                let Geometry::Vector(direction, _) = self.geometry(vector, dec)? else {
                    return Err(unread(format!("#{id} has no vector")));
                };
                extrusion(&curve, self.direction(direction, dec)?).ok_or_else(|| {
                    unread(format!("#{id} is a swept surface that cannot be edited"))
                })?
            }
            source::Surface::Revolution(basis, axis) => {
                let (curve, _, range) = self.curve(basis, dec)?;
                let f = self.placement(axis, dec)?;
                let range = range
                    .or_else(|| match &curve {
                        Curve::Spline(s) => Some(s.domain()),
                        Curve::Ellipse { .. } => Some([0.0, std::f64::consts::TAU]),
                        _ => None,
                    })
                    .ok_or_else(|| unread(format!("#{id} turns a curve without ends")))?;
                Surface::Revolution {
                    curve: Box::new(curve),
                    f,
                    range,
                }
            }
            source::Surface::RectangularTrim(basis, ..) => self.surface(basis, dec)?,
            _ => {
                return Err(unread(format!(
                    "#{id} is a surface of a kind that cannot be edited"
                )));
            }
        })
    }
}

/// A line or circle swept along a direction is a plane or a cylinder where
/// the direction allows; a spline gives a ruled patch.
fn extrusion(curve: &Curve, d: V) -> Option<Surface> {
    match curve {
        Curve::Line { o, d: along } => {
            let x = unit(*along)?;
            Some(Surface::Plane(Frame::new(*o, cross(x, d), Some(x))?))
        }
        Curve::Ellipse { f, a, .. } if curve.radius().is_some() && norm(cross(f.z, d)) < 1e-12 => {
            Some(Surface::Cylinder {
                f: Frame::new(f.o, d, Some(f.x))?,
                r: *a,
            })
        }
        Curve::Spline(s) => {
            // Long enough for any part, and trimmed by its boundary.
            let reach = 1e4;
            Some(Surface::Patch(Patch {
                degree: [s.degree, 1],
                knots: [s.knots.clone(), vec![-reach, -reach, reach, reach]],
                controls: s
                    .controls
                    .iter()
                    .map(|p| {
                        vec![
                            super::geom::along(*p, d, -reach),
                            super::geom::along(*p, d, reach),
                        ]
                    })
                    .collect(),
                weights: s
                    .weights
                    .as_ref()
                    .map(|w| w.iter().map(|w| vec![*w, *w]).collect()),
                samples: Default::default(),
            }))
        }
        _ => None,
    }
}

fn knots(data: &KnotData, degree: usize, count: usize) -> Option<Vec<f64>> {
    let whole = count + degree + 1;
    let out: Vec<f64> = match data {
        KnotData::Explicit(times, values, _) => times
            .iter()
            .zip(values)
            .flat_map(|(times, value)| std::iter::repeat_n(number(value), *times))
            .collect(),
        KnotData::Uniform => (0..whole).map(|i| i as f64 - degree as f64).collect(),
        KnotData::QuasiUniform | KnotData::Bezier => {
            let repeated = if *data == KnotData::Bezier { degree } else { 1 };
            let inner = (count - degree - 1) / repeated;
            let mut out = vec![0.0; degree + 1];
            for i in 1..=inner {
                out.extend(std::iter::repeat_n(i as f64, repeated));
            }
            out.extend(std::iter::repeat_n(inner as f64 + 1.0, degree + 1));
            out
        }
    };
    (out.len() == whole && count > degree).then_some(out)
}

/// An edge from its curve and its two ends in the direction it is travelled.
/// Returns the edge and whether it is travelled with its parameter.
fn edge_between(
    curve: Curve,
    ends: [usize; 2],
    with: bool,
    vertices: &[Vertex],
    tol: f64,
) -> Result<(Edge, bool), Refusal> {
    let [a, b] = if with { ends } else { [ends[1], ends[0]] };
    let (pa, pb) = (vertices[a].p, vertices[b].p);
    let range = match curve.period() {
        Some(period) => {
            let start = curve.project(pa, 0.0);
            let end = if a == b {
                start + period
            } else {
                let mut end = curve.project(pb, start);
                while end <= start + 1e-12 {
                    end += period;
                }
                while end > start + period + 1e-12 {
                    end -= period;
                }
                end
            };
            [start, end]
        }
        None => match &curve {
            Curve::Spline(s) => {
                let domain = s.domain();
                if a == b {
                    domain
                } else {
                    let mut start = curve.project(pa, 0.0);
                    let mut end = curve.project(pb, 0.0);
                    // The ends of a closed spline share a point.
                    if dist(curve.point(domain[0]), curve.point(domain[1])) < 1e-6 {
                        let span = domain[1] - domain[0];
                        if start > domain[1] - 1e-6 * span {
                            start = domain[0];
                        }
                        if end < domain[0] + 1e-6 * span {
                            end = domain[1];
                        }
                    }
                    [start, end]
                }
            }
            _ => [curve.project(pa, 0.0), curve.project(pb, 0.0)],
        },
    };
    if range[1] > range[0] {
        return Ok((
            Edge {
                curve: Arc::new(curve),
                range,
                ends: [a, b],
                tol,
            },
            with,
        ));
    }
    if range[1] < range[0] {
        // The curve runs from the last vertex to the first.
        return Ok((
            Edge {
                curve: Arc::new(curve),
                range: [range[1], range[0]],
                ends: [b, a],
                tol,
            },
            !with,
        ));
    }
    Err(unread("an edge has no length"))
}

/// The entity number of a name such as `#12`.
fn entity(name: &str) -> Option<EntityId> {
    let digits = name.strip_prefix('#')?;
    let end = digits
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(digits.len());
    digits[..end].parse().ok()
}

/// Reads one source body. `origin` names a face from its source identity.
pub(crate) fn source_body(
    body: &TolerantBody,
    parsed: &ParsedStep,
    mm_per_unit: &Rational,
    angles: &AngleUnit,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let carriers = Carriers {
        parsed,
        scale: number(mm_per_unit),
        angle: match angles {
            AngleUnit::Radians => 1.0,
            AngleUnit::Degrees => std::f64::consts::PI / 180.0,
            AngleUnit::ScaledRadians(scale) => number(scale),
        },
    };
    let mut solid = Solid {
        vertices: body
            .vertices()
            .iter()
            .map(|v| Vertex {
                p: v.source.point.each_ref().map(number),
                tol: number(v.tolerance_mm()),
            })
            .collect(),
        ..Solid::default()
    };
    // Each source edge's place in the table, and whether it is travelled with
    // its own parameter. A collapsed edge has none.
    let mut places: BTreeMap<usize, Option<(usize, bool)>> = BTreeMap::new();
    let mut surfaces: BTreeMap<EntityId, Arc<Surface>> = BTreeMap::new();
    for face in body.shells().iter().flat_map(|shell| &shell.faces) {
        dec.charge_work(4)?;
        let id = entity(&face.name)
            .ok_or_else(|| unread(format!("face {} has no source", face.name)))?;
        let source::Topology::Face {
            surface: Some(carrier),
            ..
        } = parsed
            .topology(id, dec)
            .map_err(|e| unread(format!("{}: {e:?}", face.name)))?
        else {
            return Err(unread(format!("face {} has no surface", face.name)));
        };
        let surface = match surfaces.get(&carrier) {
            Some(surface) => Arc::clone(surface),
            None => {
                let surface = Arc::new(carriers.surface(carrier, dec)?);
                surfaces.insert(carrier, Arc::clone(&surface));
                surface
            }
        };
        let mut loops = Vec::new();
        let mut points = Vec::new();
        for boundary in &face.loops {
            if let Some(vertex) = boundary.vertex {
                points.push(vertex);
                continue;
            }
            let mut row = Vec::new();
            for usage in &boundary.edges {
                if let std::collections::btree_map::Entry::Vacant(slot) = places.entry(usage.edge) {
                    let e = &body.edges()[usage.edge];
                    if e.degenerate {
                        slot.insert(None);
                    } else {
                        let id = entity(&e.name)
                            .ok_or_else(|| unread(format!("edge {} has no source", e.name)))?;
                        let source::Topology::Edge {
                            curve: Some(carrier),
                            ..
                        } = parsed
                            .topology(id, dec)
                            .map_err(|error| unread(format!("{}: {error:?}", e.name)))?
                        else {
                            return Err(unread(format!("edge {} has no curve", e.name)));
                        };
                        let (curve, with, _) = carriers.curve(carrier, dec)?;
                        let (edge, along) = edge_between(
                            curve,
                            e.vertices,
                            with == e.curve_same_sense,
                            &solid.vertices,
                            number(e.tolerance_mm()),
                        )?;
                        slot.insert(Some((solid.edges.len(), along)));
                        solid.edges.push(edge);
                    }
                }
                if let Some((edge, along)) = places[&usage.edge] {
                    row.push(Use {
                        edge,
                        forward: usage.forward == along,
                    });
                }
            }
            if !boundary.orientation {
                row.reverse();
                for u in &mut row {
                    u.forward = !u.forward;
                }
            }
            if !row.is_empty() {
                loops.push(row);
            }
        }
        solid.faces.push(Face {
            surface,
            same: face.same_sense,
            loops,
            points,
            origins: origin(&face.name),
            tol: 0.0,
        });
    }
    settle(&mut solid)?;
    seams(&mut solid, dec)?;
    Ok(solid)
}

/// Moves the borders of closed patches off their faces. A file may let a face
/// run across them, but a path on a patch stops at its borders.
///
/// A border may stand where no edge crosses it: in a gap between the edges,
/// or at a corner that edges start from, where a loop goes all the way round.
/// Where every place has an edge across it, those edges are cut there.
pub(crate) fn seams(solid: &mut Solid, dec: &mut Decider) -> Result<(), Refusal> {
    const STEPS: usize = 24;
    for f in 0..solid.faces.len() {
        for i in 0..2 {
            let edges = &solid.edges;
            let face = &solid.faces[f];
            let Surface::Patch(patch) = &*Arc::clone(&face.surface) else {
                break;
            };
            if !patch.closed()[i] {
                continue;
            }
            let [from, to] = patch.domain()[i];
            let turn = to - from;
            // Each edge's path in this parameter, unbroken.
            let mut paths: Vec<Vec<f64>> = Vec::new();
            let uses: Vec<usize> = face.loops.iter().flatten().map(|u| u.edge).collect();
            for u in face.loops.iter().flatten() {
                dec.charge_work(8 * STEPS as u64)?;
                let e = &edges[u.edge];
                let mut path: Vec<f64> = Vec::with_capacity(STEPS + 1);
                for k in 0..=STEPS {
                    let s = k as f64 / STEPS as f64;
                    let p = e.curve.point(e.range[0] + s * (e.range[1] - e.range[0]));
                    let x = face.surface.foot(p, None).uv[i];
                    path.push(match path.last() {
                        Some(last) => x + ((last - x) / turn).round() * turn,
                        None => x,
                    });
                }
                paths.push(path);
            }
            // How many edges cross a border at `cut`, and how far the nearest
            // edge stays from it.
            let slack = 1e-6 * turn;
            let read = |cut: f64| -> (usize, f64) {
                let mut crossed = 0;
                let mut clear = f64::INFINITY;
                for path in &paths {
                    let low = path.iter().copied().fold(f64::INFINITY, f64::min);
                    let high = path.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    let first = cut + ((low - cut) / turn).ceil() * turn;
                    let inside = (0..)
                        .map(|k| first + f64::from(k) * turn)
                        .take_while(|at| *at <= high)
                        .any(|at| at > low + slack && at < high - slack);
                    crossed += usize::from(inside);
                    clear = path
                        .iter()
                        .map(|x| ((x - cut) / turn - ((x - cut) / turn).round()).abs() * turn)
                        .fold(clear, f64::min);
                }
                (crossed, clear)
            };
            if read(from).0 == 0 {
                continue;
            }
            let into = |x: f64| from + (x - from).rem_euclid(turn);
            let mut all: Vec<f64> = paths.iter().flatten().map(|x| into(*x)).collect();
            all.sort_by(f64::total_cmp);
            let gaps = all.windows(2).map(|w| 0.5 * (w[0] + w[1]));
            let corners = paths.iter().map(|path| into(path[0]));
            let Some(((crossed, _), cut)) = gaps
                .chain(corners)
                .map(|cut| (read(cut), cut))
                .min_by(|a, b| a.0.0.cmp(&b.0.0).then(b.0.1.total_cmp(&a.0.1)))
            else {
                continue;
            };
            let mut cuts: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
            if crossed > 0 {
                for (edge, path) in uses.iter().zip(&paths) {
                    let e = &edges[*edge];
                    let at =
                        |k: usize| e.range[0] + k as f64 / STEPS as f64 * (e.range[1] - e.range[0]);
                    for k in 0..STEPS {
                        let (x, y) = (path[k], path[k + 1]);
                        let border = cut + ((x.min(y) - cut) / turn).ceil() * turn;
                        if border > x.max(y) {
                            continue;
                        }
                        dec.charge_work(64)?;
                        let mut value = |t: f64| {
                            let z = face.surface.foot(e.curve.point(t), None).uv[i];
                            Some(z + ((x - z) / turn).round() * turn - border)
                        };
                        let Some(t) = bisect(&mut value, [at(k), at(k + 1)]) else {
                            continue;
                        };
                        // An edge that ends on the border needs no cut.
                        let p = e.curve.point(t);
                        if e.ends
                            .iter()
                            .all(|v| dist(solid.vertices[*v].p, p) > 1e-6 + e.tol)
                        {
                            cuts.entry(*edge).or_default().push(t);
                        }
                    }
                }
            }
            if cut > from && cut < to {
                solid.faces[f].surface = Arc::new(Surface::Patch(patch.rolled(i, cut)));
            }
            for (edge, places) in cuts {
                split(solid, edge, places);
            }
        }
    }
    Ok(())
}

/// Cuts an edge at some of its parameters, in every face that uses it.
fn split(solid: &mut Solid, edge: usize, mut places: Vec<f64>) {
    places.sort_by(f64::total_cmp);
    places.dedup_by(|a, b| (*a - *b).abs() < 1e-12 * (1.0 + b.abs()));
    let whole = solid.edges[edge].clone();
    let mut pieces = vec![edge];
    for t in places {
        let last = pieces[pieces.len() - 1];
        solid.vertices.push(Vertex {
            p: whole.curve.point(t),
            tol: whole.tol,
        });
        let v = solid.vertices.len() - 1;
        let own = &mut solid.edges[last];
        let (end, far) = (own.range[1], own.ends[1]);
        own.range[1] = t;
        own.ends[1] = v;
        solid.edges.push(Edge {
            curve: Arc::clone(&whole.curve),
            range: [t, end],
            ends: [v, far],
            tol: whole.tol,
        });
        pieces.push(solid.edges.len() - 1);
    }
    for row in solid.faces.iter_mut().flat_map(|f| &mut f.loops) {
        *row = row
            .iter()
            .flat_map(|u| {
                let mut uses: Vec<Use> = if u.edge == edge {
                    pieces
                        .iter()
                        .map(|p| Use {
                            edge: *p,
                            forward: u.forward,
                        })
                        .collect()
                } else {
                    vec![*u]
                };
                if !u.forward {
                    uses.reverse();
                }
                uses
            })
            .collect();
    }
}

/// Turns the loops of a solid so that the material of each face is on their
/// left. Writers differ on whether a loop runs about the face's normal or
/// its surface's. The plane faces of the solid tell which.
fn settle(solid: &mut Solid) -> Result<(), Refusal> {
    let mut votes = [0.0f64; 2];
    for face in &solid.faces {
        let Some(f) = face.surface.plane_frame() else {
            continue;
        };
        let mut area = [0.0; 3];
        for u in face.loops.iter().flatten() {
            let e = &solid.edges[u.edge];
            let n = if matches!(*e.curve, Curve::Line { .. }) {
                1
            } else {
                12
            };
            for k in 0..n {
                let at = |k: i32| {
                    let s = f64::from(k) / f64::from(n);
                    let p = e.curve.point(e.range[0] + s * (e.range[1] - e.range[0]));
                    sub(p, f.o)
                };
                let c = cross(at(k), at(k + 1));
                let c = if u.forward { c } else { mul(c, -1.0) };
                area = super::geom::add(area, c);
            }
        }
        let own = dot(area, f.z);
        let outward = if face.same { own } else { -own };
        votes[0] += outward;
        votes[1] += own;
    }
    let turn: Box<dyn Fn(&Face) -> bool> = if votes[1].abs() > votes[0].abs() * (1.0 + 1e-9) {
        // The loops run about the surface's normal.
        let back = votes[1] < 0.0;
        Box::new(move |face: &Face| face.same == back)
    } else {
        let back = votes[0] < 0.0;
        Box::new(move |_: &Face| back)
    };
    for face in &mut solid.faces {
        if turn(face) {
            for row in &mut face.loops {
                row.reverse();
                for u in row {
                    u.forward = !u.forward;
                }
            }
        }
    }
    solid
        .check_closed()
        .map_err(|why| unread(format!("the opened body is not closed: {why}")))
}

fn real(value: &Real, dec: &mut Decider) -> Result<f64, Refusal> {
    if let Some(q) = value.as_rational() {
        return Ok(number(&q));
    }
    let ball: Ball = dec.enclose_at(value, 128)?;
    Ok(number(&ball.mid()))
}

fn point3(p: &shapes::Point3, dec: &mut Decider) -> Result<V, Refusal> {
    Ok([real(&p.x, dec)?, real(&p.y, dec)?, real(&p.z, dec)?])
}

fn vector3(p: &shapes::Vector3, dec: &mut Decider) -> Result<V, Refusal> {
    Ok([real(&p.x, dec)?, real(&p.y, dec)?, real(&p.z, dec)?])
}

fn frame(o: V, z: V, x: V) -> Result<Frame, Refusal> {
    Frame::new(o, z, Some(x)).ok_or_else(|| unread("a surface has no axis"))
}

fn exact_curve(curve: &shapes::Curve, dec: &mut Decider) -> Result<Curve, Refusal> {
    Ok(match curve {
        shapes::Curve::Line(l) => Curve::Line {
            o: point3(&l.origin, dec)?,
            d: vector3(&l.dir, dec)?,
        },
        shapes::Curve::Circle(c) => Curve::circle(
            frame(
                point3(&c.center, dec)?,
                vector3(&c.normal, dec)?,
                vector3(&c.ref_dir, dec)?,
            )?,
            real(&c.radius_sq, dec)?.sqrt(),
        ),
        shapes::Curve::Ellipse(e) => Curve::Ellipse {
            f: frame(
                point3(&e.center, dec)?,
                vector3(&e.normal, dec)?,
                vector3(&e.major_dir, dec)?,
            )?,
            a: real(&e.major_sq, dec)?.sqrt(),
            b: real(&e.minor_sq, dec)?.sqrt(),
        },
        shapes::Curve::BSpline(s) => {
            let controls = s
                .controls()
                .map(|p| point3(p, dec))
                .collect::<Result<Vec<_>, _>>()?;
            let weights = s
                .weights()
                .map(|w| real(w, dec))
                .collect::<Result<Vec<_>, _>>()?;
            Curve::Spline(Spline {
                degree: s.degree(),
                knots: s.knots().iter().map(number).collect(),
                controls,
                weights: Some(weights),
            })
        }
        _ => return Err(unread("a tool edge has no finite curve")),
    })
}

fn exact_surface(surface: &shapes::Surface, dec: &mut Decider) -> Result<Surface, Refusal> {
    let patch = |s: &shapes::BSplineSurface, dec: &mut Decider| {
        let [m, k] = s.control_count();
        let mut controls = Vec::with_capacity(m);
        let mut weights = Vec::with_capacity(m);
        for i in 0..m {
            controls.push(
                (0..k)
                    .map(|j| point3(&s.controls()[i * k + j], dec))
                    .collect::<Result<Vec<_>, _>>()?,
            );
            weights.push(
                (0..k)
                    .map(|j| real(&s.weights()[i * k + j], dec))
                    .collect::<Result<Vec<_>, _>>()?,
            );
        }
        Ok::<_, Refusal>(Surface::Patch(Patch {
            degree: s.degrees(),
            knots: s.knots().map(|k| k.iter().map(number).collect()),
            controls,
            weights: Some(weights),
            samples: Default::default(),
        }))
    };
    Ok(match surface {
        shapes::Surface::Plane(p) => Surface::Plane(frame(
            point3(&p.origin, dec)?,
            vector3(&p.normal, dec)?,
            vector3(&p.ref_dir, dec)?,
        )?),
        shapes::Surface::Cylinder(c) => Surface::Cylinder {
            f: frame(
                point3(&c.origin, dec)?,
                vector3(&c.axis, dec)?,
                vector3(&c.ref_dir, dec)?,
            )?,
            r: real(&c.radius_sq, dec)?.sqrt(),
        },
        shapes::Surface::Cone(c) => Surface::Cone {
            f: frame(
                point3(&c.apex, dec)?,
                vector3(&c.axis, dec)?,
                vector3(&c.ref_dir, dec)?,
            )?,
            r: 0.0,
            slope: real(&c.slope, dec)?,
        },
        shapes::Surface::Sphere(s) => Surface::Sphere {
            f: frame(
                point3(&s.center, dec)?,
                vector3(&s.axis, dec)?,
                vector3(&s.ref_dir, dec)?,
            )?,
            r: real(&s.radius, dec)?,
        },
        shapes::Surface::Torus(t) => Surface::Torus {
            f: frame(
                point3(&t.center, dec)?,
                vector3(&t.axis, dec)?,
                vector3(&t.ref_dir, dec)?,
            )?,
            major: real(&t.major, dec)?,
            minor: real(&t.minor, dec)?,
        },
        // The spline a face is written and drawn with, whatever law it was
        // built to follow.
        shapes::Surface::BSpline(s) => patch(s.carrier(), dec)?,
        _ => return Err(unread("a face has a surface that cannot be edited yet")),
    })
}

/// Reads a numerical definition: an opened body the numerical checks took, or
/// a tool of the recipe. `tolerance` gives an entity's stored tolerance.
pub(crate) fn definition(
    body: &n::NumericalDefinition,
    tolerance: &dyn Fn(n::tolerance::EntityKind, &str) -> f64,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    use n::tolerance::EntityKind;
    dec.charge_work((body.vertices.len() + body.edges.len() + body.faces.len()) as u64)?;
    let vertices: Vec<Vertex> = body
        .vertices
        .iter()
        .map(|v| Vertex {
            p: v.position.each_ref().map(number),
            tol: tolerance(EntityKind::Vertex, &v.key),
        })
        .collect();
    let mut edges = Vec::with_capacity(body.edges.len());
    let mut along = Vec::with_capacity(body.edges.len());
    for e in &body.edges {
        // The definition's own parameters are in the exact curve's units, so
        // the range is read again from the ends and one point between them.
        let forward = e.parameters[0] < e.parameters[1];
        let curve = exact_curve(&e.curve, dec)?;
        let (edge, with) = edge_between(
            curve,
            e.vertices,
            forward,
            &vertices,
            tolerance(EntityKind::Edge, &e.key),
        )?;
        edges.push(edge);
        along.push(with);
    }
    let mut faces = Vec::with_capacity(body.faces.len());
    for face in &body.faces {
        let surface = Arc::new(exact_surface(&face.surface, dec)?);
        faces.push(Face {
            surface,
            same: face.sense == Sense::Same,
            loops: face
                .loops
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|trim| Use {
                            edge: trim.edge,
                            forward: (trim.sense == Sense::Same) == along[trim.edge],
                        })
                        .collect()
                })
                .collect(),
            points: Vec::new(),
            origins: origin(&face.key),
            tol: 0.0,
        });
    }
    let mut solid = Solid {
        vertices,
        edges,
        faces,
        ..Solid::default()
    };
    settle(&mut solid)?;
    Ok(solid)
}

/// Reads an exact body: the recipe's own geometry, as a tool or a target.
pub(crate) fn model(
    model: &Model,
    body: BodyId,
    origin: &dyn Fn(FaceId) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let geometry = model.geom();
    let mut solid = Solid::default();
    let mut vertices: BTreeMap<VertexId, usize> = BTreeMap::new();
    for id in model.vertices_of_body(body) {
        dec.charge_work(1)?;
        vertices.insert(id, solid.vertices.len());
        solid.vertices.push(Vertex {
            p: point3(&geometry.position(model.vertex(id).point), dec)?,
            tol: 0.0,
        });
    }
    let mut edges: BTreeMap<EdgeId, (usize, bool)> = BTreeMap::new();
    for id in model.edges_of_body(body) {
        dec.charge_work(4)?;
        let e = model.edge(id);
        let with = e.sense == Sense::Same;
        let known: Vec<usize> = [e.start, e.end]
            .into_iter()
            .flatten()
            .map(|v| vertices[&v])
            .collect();
        let curve = match geometry.curve(e.curve) {
            shapes::Curve::Intersection(cut) => {
                let pair = cut
                    .surfaces
                    .map(|s| exact_surface(geometry.surface(s), dec));
                let [a, b] = pair;
                let (a, b) = (a?, b?);
                let witness = point3(&geometry.position(cut.witness), dec)?;
                let mut place = super::geom::Bounds::EMPTY;
                for v in &solid.vertices {
                    place.take(v.p);
                }
                place.take(witness);
                let place = place.grown(1.0 + place.size());
                let mut through: Vec<V> = known.iter().map(|v| solid.vertices[*v].p).collect();
                through.push(witness);
                let found =
                    super::section::sections(&a, &b, &place, &through, dec)?;
                let curve = found
                    .curves
                    .into_iter()
                    .find(|s| {
                        through
                            .iter()
                            .all(|p| dist(s.curve.point(s.curve.project(*p, 0.0)), *p) < 1e-5)
                    })
                    .ok_or_else(|| unread("a tool edge could not be followed"))?
                    .curve;
                // The natural direction is the cross product of the two
                // surfaces' normals, the way the walk runs.
                let t = curve.project(witness, 0.0);
                let way = cross(a.foot(witness, None).normal, b.foot(witness, None).normal);
                if curve.tangent(t).is_some_and(|d| dot(d, way) < 0.0) {
                    return Err(unread("a tool edge runs against its surfaces"));
                }
                curve
            }
            other => exact_curve(other, dec)?,
        };
        let ends = match known[..] {
            [a, b] => [a, b],
            _ => {
                // A full turn without a vertex starts at its parameter zero.
                let at = match &curve {
                    Curve::Spline(s) => curve.point(s.domain()[0]),
                    _ => curve.point(0.0),
                };
                solid.vertices.push(Vertex { p: at, tol: 0.0 });
                [solid.vertices.len() - 1; 2]
            }
        };
        let (edge, along) = edge_between(curve, ends, with, &solid.vertices, 0.0)?;
        edges.insert(id, (solid.edges.len(), along));
        solid.edges.push(edge);
    }
    for id in model.faces_of_body(body) {
        dec.charge_work(4)?;
        let face = model.face(id);
        let mut loops = Vec::new();
        let mut points = Vec::new();
        for boundary in &face.loops {
            match model.loop_(*boundary) {
                Loop::Vertex(v) => points.push(vertices[v]),
                Loop::Coedges(row) => loops.push(
                    row.iter()
                        .map(|c| {
                            let c = model.coedge(*c);
                            let (edge, along) = edges[&c.edge];
                            Use {
                                edge,
                                forward: (c.sense == Sense::Same) == along,
                            }
                        })
                        .collect(),
                ),
            }
        }
        solid.faces.push(Face {
            surface: Arc::new(exact_surface(geometry.surface(face.surface), dec)?),
            same: face.sense == Sense::Same,
            loops,
            points,
            origins: origin(id),
            tol: 0.0,
        });
    }
    settle(&mut solid)?;
    Ok(solid)
}
