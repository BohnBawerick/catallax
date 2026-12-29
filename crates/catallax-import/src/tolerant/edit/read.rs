//! Reads an opened body, or a numerical definition, as a binary64 solid.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Ball, Decider, Rational, Real, Refusal};
use catallax_recipe::Origin;
use catallax_shapes as shapes;
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense, VertexId, numerical as n};

use super::geom::{Bounds, Curve, Frame, Patch, Spline, Surface, V, dist, dot};
use super::roots::bisect;
use super::solid::{Edge, Face, Solid, Use, Vertex, refuse};
use crate::geometry_source::{self as source, AngleUnit, EntityId, ParsedStep, rules};
use crate::tolerant::TolerantBody;
use crate::tolerant::plain::{Meter, PlainReader, PlainSurface};

fn unread(detail: impl Into<String>) -> Refusal {
    refuse("tolerant.geometry", detail)
}

fn number(value: &Rational) -> f64 {
    value.to_f64_nearest()
}

/// An edge from its curve and its two ends in the direction it is travelled,
/// where the vertices and the shared rule for edges ([`rules::edge_range`]) say.
/// Returns the edge and whether it is travelled with its parameter.
fn edge_between(
    curve: Curve,
    ends: [usize; 2],
    with: bool,
    vertices: &[Vertex],
    tol: f64,
) -> Result<(Edge, bool), Refusal> {
    let limits = match &curve {
        Curve::Spline(s) => Some(s.domain()),
        _ => None,
    };
    let extent = rules::Extent {
        turn: curve.period(),
        limits,
    };
    let closes = || {
        Ok::<_, Refusal>(
            limits.is_some_and(|[low, high]| dist(curve.point(low), curve.point(high)) < 1e-6),
        )
    };
    let at = ends.map(|v| curve.project(vertices[v].p, 0.0));
    let [from, to] = rules::edge_range(at, with, ends[0] == ends[1], &extent, closes)?;
    let along = to > from;
    if (to - from).abs() <= 0.0 {
        return Err(unread("an edge has no length"));
    }
    let (mut range, ends) = if along {
        ([from, to], ends)
    } else {
        ([to, from], [ends[1], ends[0]])
    };
    // A closed spline has no parameters past its ends, so one that an edge goes
    // over the start of starts with the edge instead.
    let curve = match curve {
        Curve::Spline(s) if range[1] > s.domain()[1] + 1e-9 * (range[1] - range[0]) => {
            let [low, high] = s.domain();
            let turn = high - low;
            let mut start = low + (range[0] - low).rem_euclid(turn);
            // The end of the curve is its start. An edge from there runs from
            // the start, and has nothing of the curve past the end.
            if high - start <= 1e-9 * turn {
                start = low;
            }
            range = [start, start + range[1] - range[0]];
            Curve::Spline(s.rolled(start))
        }
        curve => curve,
    };
    Ok((
        Edge {
            curve: Arc::new(curve),
            range,
            ends,
            tol,
        },
        along,
    ))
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
    source_body_named(body, parsed, mm_per_unit, angles, origin, dec).map(|(solid, _)| solid)
}

/// [`source_body`], and which edge of the body each edge of the solid is, or is a
/// part of.
pub(crate) fn source_body_named(
    body: &TolerantBody,
    parsed: &ParsedStep,
    mm_per_unit: &Rational,
    angles: &AngleUnit,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<(Solid, Vec<usize>), Refusal> {
    let mut read = as_marked(body, parsed, mm_per_unit, angles, origin, dec)?;
    read.solid
        .check_closed()
        .map_err(|why| unread(format!("the opened body is not closed: {why}")))?;
    read.measure(dec)?;
    Ok((read.solid, read.sources))
}

/// Reads one source body whose marks are not to be trusted yet, for
/// [`super::sides::settle`]. It need not be closed.
pub(super) fn unsided_body(
    body: &TolerantBody,
    parsed: &ParsedStep,
    mm_per_unit: &Rational,
    angles: &AngleUnit,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let mut read = as_marked(body, parsed, mm_per_unit, angles, &|_| Vec::new(), dec)?;
    read.measure(dec)?;
    Ok(read.solid)
}

/// A source body as its file marks it.
struct AsMarked {
    solid: Solid,
    /// The edges that lie on a fitted carrier.
    fitted: BTreeSet<usize>,
    /// Which edge of the body each edge of the solid is, or is a part of.
    sources: Vec<usize>,
}

impl AsMarked {
    /// Measures the edges, and puts the borders of the patches where few edges cross them.
    fn measure(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        // A fitted carrier is off the file's own by the error of its fit.
        self.solid
            .measure(&|edge| self.fitted.contains(&edge), dec)?;
        for whole in seams(&mut self.solid, dec)? {
            self.sources.push(self.sources[whole]);
        }
        Ok(())
    }
}

fn as_marked(
    body: &TolerantBody,
    parsed: &ParsedStep,
    mm_per_unit: &Rational,
    angles: &AngleUnit,
    origin: &dyn Fn(&str) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<AsMarked, Refusal> {
    let mut sources = Vec::new();
    let mut carriers = PlainReader::new(parsed, mm_per_unit, angles);
    let mut meter = Meter::default();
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
    let mut surfaces: BTreeMap<EntityId, (Arc<PlainSurface>, Arc<Surface>)> = BTreeMap::new();
    // Every surface reaches as far as the body can.
    let mut place = Bounds::EMPTY;
    for v in &solid.vertices {
        place.take(v.p);
    }
    let place = if solid.vertices.is_empty() {
        place
    } else {
        place.grown(place.size() + 1e-3)
    };
    let mut fitted: BTreeSet<usize> = BTreeSet::new();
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
        if let std::collections::btree_map::Entry::Vacant(slot) = surfaces.entry(carrier) {
            let refused = || {
                unread(format!(
                    "#{carrier} is a surface that could not be followed closely enough to edit"
                ))
            };
            let plain = carriers
                .surface(carrier, dec)
                .map_err(super::from_import)?
                .ok_or_else(refused)?;
            let surface = plain.carried(&place, &mut meter);
            meter.charge(dec).map_err(super::from_import)?;
            slot.insert((plain, Arc::new(surface.ok_or_else(refused)?)));
        }
        let (plain, surface) = &surfaces[&carrier];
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
                        let plain = carriers.curve_of(e, dec).map_err(super::from_import)?;
                        let curve = plain.as_ref().and_then(|plain| plain.carried(&mut meter));
                        meter.charge(dec).map_err(super::from_import)?;
                        let (Some(plain), Some(curve)) = (plain, curve) else {
                            return Err(unread(format!(
                                "edge {} has a curve that could not be followed closely enough to edit",
                                e.name
                            )));
                        };
                        let (edge, along) = edge_between(
                            curve,
                            e.vertices,
                            plain.runs_back() != e.curve_same_sense,
                            &solid.vertices,
                            number(e.tolerance_mm()),
                        )?;
                        if plain.is_fitted() {
                            fitted.insert(solid.edges.len());
                        }
                        slot.insert(Some((solid.edges.len(), along)));
                        solid.edges.push(edge);
                        sources.push(usage.edge);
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
        let same = facing(plain, surface, &solid, &loops, &mut meter)
            .ok_or_else(|| unread(format!("face {} has no normal", face.name)))?
            == face.same_sense;
        meter.charge(dec).map_err(super::from_import)?;
        if plain.is_fitted() {
            fitted.extend(loops.iter().flatten().map(|u| u.edge));
        }
        solid.faces.push(Face {
            surface: Arc::clone(surface),
            same,
            loops,
            points,
            origins: origin(&face.name),
            tol: plain.strays(),
            body: 0,
        });
    }
    own_halves(&mut solid);
    Ok(AsMarked {
        solid,
        fitted,
        sources,
    })
}

/// Whether a surface's own normal is the one its file means, read at the
/// clearest of some points of a face.
///
/// What a file can write to turn a normal round (the sense of a trim or of a
/// profile, the way of a sweep, a circle about the other axis, a copy that
/// mirrors) is told by the reader of its forms. The normals of the two are
/// compared, so no form needs a rule here.
fn facing(
    plain: &PlainSurface,
    surface: &Surface,
    solid: &Solid,
    loops: &[Vec<Use>],
    meter: &mut Meter,
) -> Option<bool> {
    let on_edges = loops.iter().flatten().flat_map(|u| {
        let e = &solid.edges[u.edge];
        [0.5, 0.21, 0.83].map(|s| e.curve.point(e.range[0] + s * (e.range[1] - e.range[0])))
    });
    let mut best = 0.0f64;
    for p in on_edges
        .collect::<Vec<_>>()
        .into_iter()
        .chain([plain.somewhere(meter)])
    {
        let Some((point, normal)) = plain.outward(p, meter) else {
            continue;
        };
        let lean = dot(surface.foot(point, None).normal, normal);
        if lean.abs() > best.abs() {
            best = lean;
        }
        if best.abs() > 0.99 {
            break;
        }
    }
    (best.abs() > 0.5).then_some(best > 0.0)
}

/// Moves the borders of closed patches off their faces. A file may let a face
/// run across them, but a path on a patch stops at its borders.
///
/// A border may stand where no edge crosses it: in a gap between the edges,
/// or at a corner that edges start from, where a loop goes all the way round.
/// Where every place has an edge across it, those edges are cut there. Returns the
/// edge that each new one was cut from.
pub(crate) fn seams(solid: &mut Solid, dec: &mut Decider) -> Result<Vec<usize>, Refusal> {
    let mut parents = Vec::new();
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
            // Each edge's path in this parameter, unbroken: read four times in
            // each of its smooth pieces, so that no step is half a turn.
            let mut paths: Vec<Vec<f64>> = Vec::new();
            let uses: Vec<usize> = face.loops.iter().flatten().map(|u| u.edge).collect();
            for u in face.loops.iter().flatten() {
                let e = &edges[u.edge];
                let at = e.curve.samples(e.range);
                dec.charge_work(8 * at.len() as u64)?;
                let mut path: Vec<f64> = Vec::with_capacity(at.len());
                for t in at {
                    let p = e.curve.point(t);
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
                    let at = e.curve.samples(e.range);
                    for k in 0..at.len() - 1 {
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
                        let Some(t) = bisect(&mut value, [at[k], at[k + 1]]) else {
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
                let before = solid.edges.len();
                split(solid, edge, places);
                parents.extend((before..solid.edges.len()).map(|_| edge));
            }
        }
    }
    Ok(parents)
}

/// Cuts an edge at some of its parameters, in every face that uses it.
pub(super) fn split(solid: &mut Solid, edge: usize, mut places: Vec<f64>) {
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

/// Readies a body whose loops go round the outward normal of their faces, with the face on
/// the left: a model's, a definition's, and one read from a file, where
/// [`super::sides`] has seen to it.
fn settle(solid: &mut Solid) -> Result<(), Refusal> {
    own_halves(solid);
    solid
        .check_closed()
        .map_err(|why| unread(format!("the opened body is not closed: {why}")))
}

/// States every cone by the half that its face is on: the radius is above zero
/// there. A cone has two halves, and a reader of its form may start from
/// either. The normal is away from the axis in both statements.
fn own_halves(solid: &mut Solid) {
    let Solid { edges, faces, .. } = solid;
    for face in faces {
        let Surface::Cone { f, r, slope } = &*face.surface else {
            continue;
        };
        let on = face.loops.iter().flatten().map(|u| {
            let e = &edges[u.edge];
            r + slope * f.local(e.curve.point(e.middle()))[2]
        });
        if on.sum::<f64>() < 0.0 {
            face.surface = Arc::new(Surface::Cone {
                f: *f,
                r: -r,
                slope: -slope,
            });
        }
    }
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
            let spline = Spline {
                degree: s.degree(),
                knots: s.knots().iter().map(number).collect(),
                controls,
                weights: Some(weights),
                kept: Default::default(),
            };
            if !spline.is_sound() {
                return Err(unread("a spline edge has knots too close to tell apart"));
            }
            Curve::Spline(spline.ended())
        }
        _ => return Err(unread("a tool edge has no finite curve")),
    })
}

/// How well the numbers of an edge have to say where it runs.
const FOLLOWED: f64 = 1e-9;

/// The part of a circle or an ellipse between two ends, where its centre and
/// axes are too large to follow it from there: a line where it is one, and
/// else the rational curve of the second degree it is.
fn far_conic(
    curve: &shapes::Curve,
    ends: [&shapes::Point3; 2],
    dec: &mut Decider,
) -> Result<Option<Curve>, Refusal> {
    let Some(arc) = shapes::ConicArc::beyond_binary64(curve, ends, FOLLOWED, dec)? else {
        return Ok(None);
    };
    let [a, b] = ends;
    if real(&arc.bend_sq(), dec)?.sqrt() <= FOLLOWED {
        let (o, d) = (point3(a, dec)?, vector3(&b.minus(a), dec)?);
        let d = super::geom::unit(d).ok_or_else(|| unread("an edge has no length"))?;
        return Ok(Some(Curve::Line { o, d }));
    }
    let spline = Spline {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        controls: vec![
            point3(a, dec)?,
            point3(&arc.corner(), dec)?,
            point3(b, dec)?,
        ],
        weights: Some(vec![1.0, real(&arc.weight(), dec)?, 1.0]),
        kept: Default::default(),
    };
    Ok(Some(Curve::Spline(spline.ended())))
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
        let patch = Patch {
            degree: s.degrees(),
            knots: s.knots().map(|k| k.iter().map(number).collect()),
            controls,
            weights: Some(weights),
            samples: Default::default(),
        };
        patch
            .sound()
            .map(|patch| Surface::Patch(patch.ended()))
            .ok_or_else(|| unread("a spline face has knots too close to tell apart"))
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

/// How far the spline of a face may be from the surface that it was fitted to.
fn off(surface: &shapes::Surface) -> f64 {
    match surface {
        shapes::Surface::BSpline(spline) => {
            spline.fitted().map_or(0.0, |bound| number(&bound.upper))
        }
        _ => 0.0,
    }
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
            tol: off(&face.surface),
            body: 0,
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
    let mut solid = faces_of(model, body, origin, dec)?;
    settle(&mut solid)?;
    Ok(solid)
}

/// Reads the faces of an exact body that need not close.
pub(crate) fn sheet(
    model: &Model,
    body: BodyId,
    origin: &dyn Fn(FaceId) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let mut solid = faces_of(model, body, origin, dec)?;
    own_halves(&mut solid);
    Ok(solid)
}

fn faces_of(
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
        // An edge that is no line or conic but the meeting of two surfaces
        // is followed from its start to its end ([`super::section::edge`]).
        let (curve, range, with) = match geometry.curve(e.curve) {
            shapes::Curve::Intersection(cut) => {
                let pair = cut
                    .surfaces
                    .map(|s| exact_surface(geometry.surface(s), dec));
                let [a, b] = pair;
                let (a, b) = (a?, b?);
                let own = point3(&geometry.position(cut.witness), dec)?;
                let ends = match known[..] {
                    [s, e] => [Some(solid.vertices[s].p), Some(solid.vertices[e].p)],
                    _ => [None, None],
                };
                let read = super::section::edge(&a, &b, ends, own, with, dec)?;
                (read.curve, read.range, read.along)
            }
            other => {
                let ends = match [e.start, e.end] {
                    [Some(a), Some(b)] if a != b => {
                        let [a, b] = [a, b].map(|v| geometry.position(model.vertex(v).point));
                        Some(if with { [a, b] } else { [b, a] })
                    }
                    _ => None,
                };
                let part = match &ends {
                    Some([a, b]) => far_conic(other, [a, b], dec)?,
                    None => None,
                };
                let curve = part.map_or_else(|| exact_curve(other, dec), Ok)?;
                (curve, None, with)
            }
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
        let (edge, along) = match range {
            // A walked edge is all of its curve, from its start to its end.
            Some(range) => {
                let ends = if with { ends } else { [ends[1], ends[0]] };
                let edge = Edge {
                    curve: Arc::new(curve),
                    range,
                    ends,
                    tol: 0.0,
                };
                (edge, with)
            }
            None => edge_between(curve, ends, with, &solid.vertices, 0.0)?,
        };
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
            tol: off(geometry.surface(face.surface)),
            body: 0,
        });
    }
    Ok(solid)
}
