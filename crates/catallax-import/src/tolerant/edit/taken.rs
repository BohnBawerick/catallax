//! The working solid of an edit, taken from a body of the one model.
//!
//! The model never changes, and an edit moves corners, parts edges and turns
//! faces over many times before it is done. So a command works on tables of its
//! own ([`Solid`]) and this fills them. Whether the body came from a file, a fit
//! or a recipe makes no difference: every curve and surface is read from its one
//! binary64 form.
//!
//! A line, a conic, a spline, a round surface and what they sweep keep their own
//! kind. An offset that is no other kind is fitted once with cubics, and its
//! edges are measured again.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_recipe::Origin;
use catallax_shapes as shapes;
use catallax_shapes::binary64::{self, CurveForm, Round, SurfaceForm, Tube};
use catallax_topology::{
    BodyId, EdgeId, FaceId, Loop, Model, Sense, Tolerance, ToleranceBasis, VertexId,
};

use super::geom::{
    Bounds, Curve, Frame, Patch, Profile, Spline, Surface, V, add, along as beside, cross, dist,
    dot, mul, norm, sub, unit,
};
use super::roots::bisect;
use super::solid::{Edge, Face, Solid, Use, Vertex, refuse};
use super::{fitted, swept};
use crate::geometry_source::{RingPart, rules};

fn unread(detail: impl Into<String>) -> Refusal {
    refuse("tolerant.geometry", detail)
}

/// What an edit goes by for a stored tolerance. One that was measured is the widest
/// gap at some places, and between them it can be a little wider: a tenth more, as
/// for every edge that an edit measures itself ([`Solid::measure`]).
fn mm(tolerance: Option<&Tolerance>) -> f64 {
    tolerance.map_or(0.0, |t| {
        let share = match t.basis() {
            ToleranceBasis::Measured { .. } => 1.1,
            _ => 1.0,
        };
        share * t.mm().to_f64_nearest()
    })
}

fn position(p: &shapes::Point3, dec: &mut Decider) -> Result<V, Refusal> {
    let read = |x: &Real| -> Result<f64, Refusal> {
        Ok(match x.rational_ref() {
            Some(x) => x.to_f64_nearest(),
            None => dec.enclose_at(x, 128)?.mid().to_f64_nearest(),
        })
    };
    Ok([read(&p.x)?, read(&p.y)?, read(&p.z)?])
}

fn framed(f: &binary64::Frame) -> Frame {
    let binary64::Frame { o, x, y, z } = *f;
    Frame { o, x, y, z }
}

/// A curve or a surface as an edit works with it.
struct Taken<T> {
    shape: T,
    /// Whether it is a fit, so that its edges have to be measured again.
    fitted: bool,
}

fn own<T>(shape: T) -> Taken<T> {
    Taken {
        shape,
        fitted: false,
    }
}

/// A curve from its form. `None` where it cannot be followed closely enough.
fn curve_of(form: &CurveForm) -> Option<Taken<Curve>> {
    use binary64::Conic;
    Some(own(match form {
        CurveForm::Line(o, d) => Curve::Line { o: *o, d: *d },
        CurveForm::Conic(f, conic) => {
            let f = framed(f);
            match *conic {
                Conic::Ellipse([a, b]) => Curve::Ellipse { f, a, b },
                Conic::Hyperbola([a, b]) => Curve::Hyperbola { f, a, b },
                Conic::Parabola(focal) => Curve::Parabola { f, focal },
            }
        }
        CurveForm::Spline(strand, _) => {
            let (axis, controls) = (strand.net().axis(0), strand.net().controls());
            let spline = Spline {
                degree: axis.degree(),
                knots: axis.knots().to_vec(),
                controls: controls.iter().map(place).collect(),
                weights: Some(controls.iter().map(|c| c[3]).collect()),
                kept: Default::default(),
            };
            Curve::Spline(spline.is_sound().then_some(spline)?.ended())
        }
        CurveForm::Offset(basis, reference, distance) => {
            if let CurveForm::Line(o, d) = &**basis {
                let aside = unit(cross(*d, *reference))?;
                return Some(own(Curve::Line {
                    o: add(*o, mul(aside, *distance)),
                    d: *d,
                }));
            }
            let all = form.limits().or(form.period().map(|turn| [0.0, turn]))?;
            let shape = fitted::curve(form.breaks(all), &mut |t| {
                let [p, d, _] = form.jet(t);
                [p, d]
            })?;
            return Some(Taken {
                shape: Curve::Spline(shape),
                fitted: true,
            });
        }
    }))
}

fn place(c: &[f64; 4]) -> V {
    [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
}

/// The parameters of a curve that a place can reach.
fn reach(curve: &Curve, place: &Bounds) -> [f64; 2] {
    let far = place
        .corners()
        .iter()
        .map(|c| norm(sub(*c, curve.point(0.0))))
        .fold(0.0, f64::max);
    match curve {
        Curve::Spline(s) => s.domain(),
        Curve::Ellipse { .. } => [0.0, TAU],
        Curve::Line { d, .. } => [-1.0, 1.0].map(|s| s * far / norm(*d)),
        Curve::Hyperbola { a, b, .. } => {
            let t = libm::asinh(far / a.min(*b)) + 1.0;
            [-t, t]
        }
        Curve::Parabola { focal, .. } => {
            let t = (far / focal).sqrt() + 1.0;
            [-t, t]
        }
    }
}

/// The part of a closed profile on one side of the axis it is turned about,
/// with `at` in it: all of it where it does not cross the axis. A profile that
/// crosses draws every point twice, once with each side out.
fn one_side(profile: &Curve, f: &Frame, at: f64) -> [f64; 2] {
    const STEPS: usize = 64;
    let local = |t: f64| f.local(profile.point(t));
    let [x, y, _] = local(at);
    let far = libm::hypot(x, y);
    if far <= 0.0 {
        return [at, at + TAU];
    }
    // How far out on the side that `at` is on.
    let mut out = |t: f64| {
        let [a, b, _] = local(t);
        Some((a * x + b * y) / far)
    };
    let mut ends = [None; 2];
    for (end, way) in ends.iter_mut().zip([-1.0, 1.0]) {
        for k in 0..STEPS {
            let [from, to] = [k, k + 1].map(|k| at + way * TAU * k as f64 / STEPS as f64);
            if out(to).is_some_and(|x| x < 0.0) {
                *end = bisect(&mut out, [from, to]);
                break;
            }
        }
    }
    match ends {
        [Some(low), Some(high)] => {
            let turns = (low / TAU + 1e-9).floor() * TAU;
            [low - turns, high - turns]
        }
        // Its joint is where the face is not.
        _ => [at - 0.5 * TAU, at + 0.5 * TAU],
    }
}

/// A surface from its form, wide enough for a place. Its normal may be either
/// way. `beside` is a place of the face along the second parameter. `None` where
/// it cannot be followed closely enough.
fn surface_of(form: &SurfaceForm, place: &Bounds, at: Option<f64>) -> Option<Taken<Surface>> {
    Some(own(match form {
        SurfaceForm::Round(f, round) => {
            let f = framed(f);
            match *round {
                Round::Plane => Surface::Plane(f),
                Round::Cylinder(r) => Surface::Cylinder { f, r },
                Round::Cone { r, slope } => Surface::Cone { f, r, slope },
                Round::Sphere(r) => Surface::Sphere { f, r },
                Round::Torus { major, minor, tube } => {
                    if minor < 1e-9 {
                        return None;
                    }
                    let part = match tube {
                        Tube::Whole => RingPart::Whole,
                        Tube::Outer => RingPart::Outer,
                        Tube::Inner => RingPart::Inner,
                    };
                    match rules::ring_tube([major, minor], part) {
                        None => Surface::Torus { f, major, minor },
                        // One part of a ring that crosses its axis.
                        Some(range) => Surface::Revolution {
                            curve: Profile::from(Curve::circle(
                                Frame::new(beside(f.o, f.x, major), cross(f.x, f.z), Some(f.x))?,
                                minor,
                            )),
                            f,
                            range,
                        },
                    }
                }
                // No part of a file or a recipe has one yet.
                Round::EllipticCylinder(_) => return None,
            }
        }
        SurfaceForm::Spline(net, _) => {
            let ([u, v], controls) = ([net.axis(0), net.axis(1)], net.controls());
            let patch = Patch {
                degree: [u.degree(), v.degree()],
                knots: [u.knots().to_vec(), v.knots().to_vec()],
                controls: controls
                    .chunks(v.count())
                    .map(|row| row.iter().map(self::place).collect())
                    .collect(),
                weights: Some(
                    controls
                        .chunks(v.count())
                        .map(|row| row.iter().map(|c| c[3]).collect())
                        .collect(),
                ),
                samples: Default::default(),
            };
            Surface::Patch(patch.sound()?.ended())
        }
        SurfaceForm::Extruded(curve, d) => {
            let profile = curve_of(curve)?;
            let run = reach(&profile.shape, place);
            return Some(Taken {
                shape: swept::along(&profile.shape, unit(*d)?, run, place)?,
                fitted: profile.fitted,
            });
        }
        SurfaceForm::Revolved(curve, about) => {
            let f = Frame::new(about.o, about.z, None)?;
            let profile = curve_of(curve)?;
            let line = match &profile.shape {
                Curve::Line { o, d } => swept::turned_line(&f, *o, *d),
                curve => swept::turned_circle(&f, curve),
            };
            return Some(Taken {
                fitted: profile.fitted,
                shape: line.unwrap_or_else(|| {
                    let range = match (&profile.shape, at) {
                        (Curve::Ellipse { .. }, Some(at)) => one_side(&profile.shape, &f, at),
                        (curve, _) => reach(curve, place),
                    };
                    Surface::Revolution {
                        range,
                        curve: Profile::from(profile.shape),
                        f,
                    }
                }),
            });
        }
        SurfaceForm::Offset(basis, distance) => {
            let inside = surface_of(basis, &place.grown(distance.abs()), at)?;
            if let Some(shape) = alike(basis, &inside.shape, *distance) {
                return Some(Taken {
                    shape,
                    fitted: inside.fitted,
                });
            }
            let shape = fitted::surface(cells(form, place)?, &mut |uv| form.point(uv))?;
            return Some(Taken {
                shape: Surface::Patch(shape),
                fitted: true,
            });
        }
    }))
}

/// An offset that is a surface of the same kind.
fn alike(basis: &SurfaceForm, surface: &Surface, distance: f64) -> Option<Surface> {
    // The distance along the taken surface's own normal.
    let uv = basis.limited().map(|[low, high]| low + 0.62 * (high - low));
    let own = surface.foot(basis.point(uv), None).normal;
    let by = distance * dot(basis.normal(uv)?, own).signum();
    Some(match surface {
        Surface::Plane(f) => Surface::Plane(Frame {
            o: beside(f.o, f.z, by),
            ..*f
        }),
        Surface::Cylinder { f, r } if r + by > 0.0 => Surface::Cylinder { f: *f, r: r + by },
        Surface::Cone { f, r, slope } => Surface::Cone {
            f: *f,
            r: r + by * slope.hypot(1.0),
            slope: *slope,
        },
        Surface::Sphere { f, r } if r + by > 0.0 => Surface::Sphere { f: *f, r: r + by },
        Surface::Torus { f, major, minor } if minor + by > 0.0 && minor + by < *major => {
            Surface::Torus {
                f: *f,
                major: *major,
                minor: minor + by,
            }
        }
        _ => return None,
    })
}

/// Where a surface may change its law in each parameter, over what it has or a
/// place needs.
fn cells(form: &SurfaceForm, place: &Bounds) -> Option<[Vec<f64>; 2]> {
    let (limits, periods) = (form.limits(), form.periods());
    let wide = form.limited();
    let near: Vec<[f64; 2]> = place
        .corners()
        .into_iter()
        .filter_map(|c| form.nearest(wide, c, None, || true))
        .map(|found| found.at.uv)
        .collect();
    let mut out = [Vec::new(), Vec::new()];
    for (axis, cells) in out.iter_mut().enumerate() {
        let range = match (limits[axis], periods[axis]) {
            (Some([low, _]), Some(turn)) => [low, low + turn],
            (None, Some(turn)) => [0.0, turn],
            (Some(ends), None) if ends.iter().all(|end| end.is_finite()) => ends,
            _ => {
                let ends = near.iter().map(|uv| uv[axis]);
                let low = ends.clone().fold(f64::INFINITY, f64::min);
                let high = ends.fold(f64::NEG_INFINITY, f64::max);
                (high > low).then_some([low, high])?
            }
        };
        *cells = form.breaks(axis, range);
    }
    Some(out)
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

/// Takes a body of the model. `origin` names a face.
pub(crate) fn taken(
    model: &Model,
    body: BodyId,
    origin: &dyn Fn(FaceId) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let geometry = model.geom();
    let mut solid = Solid::default();
    let mut vertices: BTreeMap<VertexId, usize> = BTreeMap::new();
    // In the order in which they were made, which is that of a file.
    let mut own = model.vertices_of_body(body);
    own.sort_unstable();
    for id in own {
        dec.charge_work(1)?;
        let v = model.vertex(id);
        vertices.insert(id, solid.vertices.len());
        solid.vertices.push(Vertex {
            p: position(&geometry.position(v.point), dec)?,
            tol: mm(v.tolerance.as_ref()),
        });
    }
    // Each edge's ends. An edge that goes all the way round with no vertex on it
    // gets one where its curve starts, and its place among the vertices now, in
    // the order of the edges.
    let mut ids: Vec<EdgeId> = model.edges_of_body(body);
    ids.sort_unstable();
    let mut slots: Vec<(Vec<usize>, [usize; 2], bool)> = Vec::with_capacity(ids.len());
    for id in &ids {
        dec.charge_work(4)?;
        let e = model.edge(*id);
        let known: Vec<usize> = [e.start, e.end]
            .into_iter()
            .flatten()
            .map(|v| vertices[&v])
            .collect();
        let slot = match known[..] {
            [a, b] => (known, [a, b], false),
            _ => {
                let p = [f64::NAN; 3];
                solid.vertices.push(Vertex { p, tol: 0.0 });
                (known, [solid.vertices.len() - 1; 2], true)
            }
        };
        slots.push(slot);
    }
    let finish = |solid: &mut Solid, k: usize, curve: Curve, with: bool| {
        let (_, ends, own) = &slots[k];
        if *own {
            // A full turn without a vertex starts at its parameter zero.
            solid.vertices[ends[0]].p = match &curve {
                Curve::Spline(s) => curve.point(s.domain()[0]),
                _ => curve.point(0.0),
            };
        }
        let tol = mm(model.edge(ids[k]).tolerance.as_ref());
        edge_between(curve, *ends, with, &solid.vertices, tol)
    };
    // The edges with a curve of their own first, each into its place.
    let mut fitted: BTreeSet<usize> = BTreeSet::new();
    let mut made: Vec<Option<(Edge, bool)>> = vec![None; ids.len()];
    for (k, id) in ids.iter().enumerate() {
        let e = model.edge(*id);
        let Some(form) = geometry.curve_form(e.curve, dec)? else {
            continue;
        };
        let curve = curve_of(form)
            .ok_or_else(|| unread("a curve could not be followed closely enough to edit"))?;
        if curve.fitted {
            fitted.insert(k);
        }
        made[k] = Some(finish(&mut solid, k, curve.shape, e.sense == Sense::Same)?);
    }
    // As far as the body is known by now: its corners, the edges read above, and
    // a point of every edge still to read.
    let mut place = Bounds::EMPTY;
    for v in solid.vertices.iter().filter(|v| v.p[0].is_finite()) {
        place.take(v.p);
    }
    for (edge, _) in made.iter().flatten() {
        for t in edge.curve.samples(edge.range) {
            place.take(edge.curve.point(t));
        }
    }
    for id in &ids {
        if let shapes::Curve::Intersection(cut) = geometry.curve(model.edge(*id).curve) {
            place.take(position(&geometry.position(cut.witness), dec)?);
        }
    }
    let empty = place.size().is_nan() || place.low[0] > place.high[0];
    let wide = if empty {
        place
    } else {
        place.grown(place.size() + 1e-3)
    };
    // The surfaces, each once for every side of it that a face is on.
    let mut known: BTreeMap<(shapes::SurfaceId, Option<u64>), (Arc<Surface>, bool)> =
        BTreeMap::new();
    let mut surfaces: BTreeMap<FaceId, (Arc<Surface>, bool)> = BTreeMap::new();
    for id in model.faces_of_body(body) {
        dec.charge_work(4)?;
        let stored = model.face(id).surface;
        let form = geometry.surface_form(stored, dec)?;
        let at = match form {
            SurfaceForm::Revolved(CurveForm::Conic(..), _) => Some(across(model, id, dec)?),
            _ => None,
        };
        let key = (stored, at.map(f64::to_bits));
        if let std::collections::btree_map::Entry::Vacant(slot) = known.entry(key) {
            let surface = surface_of(form, &wide, at)
                .ok_or_else(|| unread("a surface could not be followed closely enough to edit"))?;
            slot.insert((Arc::new(surface.shape), surface.fitted));
        }
        surfaces.insert(id, known[&key].clone());
    }
    // An edge where two surfaces meet is followed inside a box, and what is found
    // of it ends at the box. So the box holds the whole edge: balls and rings say
    // how far a body can reach, and it is grown by its own size.
    for (surface, _) in surfaces.values() {
        let (o, reach) = match &**surface {
            Surface::Sphere { f, r } => (f.o, *r),
            Surface::Torus { f, major, minor } => (f.o, major + minor),
            _ => continue,
        };
        place.take(o.map(|x| x - reach));
        place.take(o.map(|x| x + reach));
    }
    let place = place.grown(1.0 + place.size());
    for (k, id) in ids.iter().enumerate() {
        let e = model.edge(*id);
        if made[k].is_some() {
            continue;
        }
        let shapes::Curve::Intersection(cut) = geometry.curve(e.curve) else {
            return Err(unread("an edge has no finite curve"));
        };
        let mut pair = Vec::with_capacity(2);
        for surface in cut.surfaces {
            let form = geometry.surface_form(surface, dec)?;
            let surface = surface_of(form, &place, None)
                .ok_or_else(|| unread("a surface could not be followed closely enough to edit"))?;
            pair.push(surface.shape);
        }
        let witness = position(&geometry.position(cut.witness), dec)?;
        let (known, ends, _) = &slots[k];
        let mut through: Vec<V> = known.iter().map(|v| solid.vertices[*v].p).collect();
        through.push(witness);
        let round = ends[0] == ends[1];
        let (curve, against) = followed([&pair[0], &pair[1]], &through, round, place, dec)?;
        let with = (e.sense == Sense::Same) != against;
        made[k] = Some(finish(&mut solid, k, curve, with)?);
    }
    let mut edges: BTreeMap<EdgeId, (usize, bool)> = BTreeMap::new();
    for (id, read) in ids.iter().zip(made) {
        let (edge, along) = read.expect("every edge is read in one of the two rounds");
        edges.insert(*id, (solid.edges.len(), along));
        solid.edges.push(edge);
    }
    for (piece, lump) in model.body(body).lumps.iter().enumerate() {
        for shell in &model.lump(*lump).shells {
            for id in &model.shell(*shell).faces {
                dec.charge_work(4)?;
                let (surface, fit) = &surfaces[id];
                let face = model.face(*id);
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
                // A face that is all of a closed surface has no edge. Where the
                // surface is one point there, an edit has to know it, and of each
                // of them: a cut can leave the part with either.
                if loops.is_empty() && points.is_empty() {
                    let form = geometry.surface_form(face.surface, dec)?;
                    for uv in poles(form) {
                        points.push(solid.vertices.len());
                        solid.vertices.push(Vertex {
                            p: form.point(uv),
                            tol: 0.0,
                        });
                    }
                }
                if *fit {
                    fitted.extend(loops.iter().flatten().map(|u: &Use| u.edge));
                }
                let as_stored = facing(model, *id, surface, dec)?
                    .ok_or_else(|| unread("a face has no normal"))?;
                solid.faces.push(Face {
                    surface: Arc::clone(surface),
                    same: (face.sense == Sense::Same) == as_stored,
                    loops,
                    points,
                    origins: origin(*id),
                    tol: mm(face.tolerance.as_ref()),
                    body: piece,
                });
            }
        }
    }
    settle(&mut solid)?;
    // A fitted surface is off the model's own by the error of its fit.
    solid.measure(&|edge| fitted.contains(&edge), dec)?;
    seams(&mut solid, dec)?;
    Ok(solid)
}

/// The places where a surface is one point.
fn poles(form: &SurfaceForm) -> Vec<[f64; 2]> {
    let at = form.limited().map(|[low, _]| low);
    let mut out = Vec::new();
    for (axis, poles) in form.poles(1e-7).into_iter().enumerate() {
        for pole in poles {
            let mut uv = at;
            uv[axis] = pole;
            out.push(uv);
        }
    }
    out
}

/// The curve where two surfaces meet, through some points, and whether it runs
/// against the cross product of their normals.
fn followed(
    [a, b]: [&Surface; 2],
    through: &[V],
    round: bool,
    place: Bounds,
    dec: &mut Decider,
) -> Result<(Curve, bool), Refusal> {
    // An edge that goes all the way round is read whole or not at all. Where the
    // curve found for it ends at the box, the box is too small for it, and a
    // larger one is searched.
    let mut wide = place;
    let mut tries = 0;
    let curve = loop {
        let found = super::section::sections(a, b, &wide, through, dec)?;
        let hit = found.curves.into_iter().find(|s| {
            through
                .iter()
                .all(|p| dist(s.curve.point(s.curve.project(*p, 0.0)), *p) < 1e-5)
        });
        match hit {
            None => return Err(unread("a tool edge could not be followed")),
            Some(section) if section.closed || !round => break section.curve,
            Some(_) if tries == 3 => {
                return Err(unread(
                    "an edge that goes all the way round could not be followed all the way",
                ));
            }
            Some(_) => {
                tries += 1;
                wide = wide.grown(wide.size());
            }
        }
    };
    // The curve found is a line, a conic or a traced spline with a direction of
    // its own, which may be either. It is held against the product of the normals
    // where they stand farthest apart: where the surfaces come near to touching,
    // their product says little.
    let mut told: Option<(f64, bool)> = None;
    for p in through {
        let way = cross(a.foot(*p, None).normal, b.foot(*p, None).normal);
        let Some(d) = curve.tangent(curve.project(*p, 0.0)) else {
            continue;
        };
        if told.is_none_or(|(clear, _)| norm(way) > clear) {
            told = Some((norm(way), dot(d, way) < 0.0));
        }
    }
    match told {
        Some((clear, against)) if clear > 1e-9 => Ok((curve, against)),
        _ => Err(unread(
            "an edge lies where its two surfaces touch, and neither tells which way it runs",
        )),
    }
}

/// Some places of a face in the parameters of its surface: on its edges, or in
/// the middle of a surface without any.
fn places(model: &Model, face: FaceId, dec: &mut Decider) -> Result<Vec<[f64; 2]>, Refusal> {
    let stored = model.face(face);
    let geometry = model.geom();
    let form = geometry.surface_form(stored.surface, dec)?;
    let mut out = Vec::new();
    for boundary in &stored.loops {
        let Loop::Coedges(row) = model.loop_(*boundary) else {
            continue;
        };
        for coedge in row {
            let edge = model.coedge(*coedge).edge;
            let (Some(range), Some(curve)) = (
                model.edge_range(edge),
                geometry.curve_form(model.edge(edge).curve, dec)?,
            ) else {
                continue;
            };
            let [low, high] = range.each_ref().map(Rational::to_f64_nearest);
            for s in [0.5, 0.21, 0.83] {
                let t = low + s * (high - low);
                match model.trace(*coedge) {
                    Some(trace) => out.push(trace.place([low, high], t, dec)?),
                    None => out.extend(
                        form.nearest(form.limited(), curve.point(t), None, || true)
                            .map(|found| found.at.uv),
                    ),
                }
            }
        }
    }
    out.push(form.limited().map(|[low, high]| low + 0.62 * (high - low)));
    Ok(out)
}

/// The middle of a face along the second parameter. Where that repeats, the face
/// may run over the start of a turn, so its places are first brought onto one.
fn across(model: &Model, face: FaceId, dec: &mut Decider) -> Result<f64, Refusal> {
    let mut places = places(model, face, dec)?;
    // The last is one of the surface alone.
    if places.len() > 1 {
        places.pop();
    }
    let form = model.geom().surface_form(model.face(face).surface, dec)?;
    let period = form.periods()[1];
    let mut held = [f64::INFINITY, f64::NEG_INFINITY];
    let mut last = places[0][1];
    for [_, v] in places {
        let turns = period.map_or(0.0, |period| ((last - v) / period).round() * period);
        last = v + turns;
        held = [held[0].min(last), held[1].max(last)];
    }
    Ok(0.5 * (held[0] + held[1]))
}

/// Whether a surface's own normal is the one that the model's gives, read at the
/// clearest of some places of a face.
fn facing(
    model: &Model,
    face: FaceId,
    surface: &Surface,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let form = model.geom().surface_form(model.face(face).surface, dec)?;
    // The same numbers with the same parameters look the same way.
    if let (SurfaceForm::Spline(..), Surface::Patch(_))
    | (SurfaceForm::Round(_, Round::Plane | Round::Cylinder(_) | Round::Cone { .. }), _)
    | (SurfaceForm::Round(_, Round::Sphere(_)), _)
    | (SurfaceForm::Round(..), Surface::Torus { .. }) = (form, surface)
    {
        return Ok(Some(true));
    }
    let mut best = 0.0f64;
    for uv in places(model, face, dec)? {
        let Some(normal) = form.normal(uv) else {
            continue;
        };
        let lean = dot(surface.foot(form.point(uv), None).normal, normal);
        if lean.abs() > best.abs() {
            best = lean;
        }
        if best.abs() > 0.99 {
            break;
        }
    }
    Ok((best.abs() > 0.5).then_some(best > 0.0))
}

/// Moves the borders of closed patches off their faces. A file may let a face
/// run across them, but a path on a patch stops at its borders.
///
/// A border may stand where no edge crosses it: in a gap between the edges,
/// or at a corner that edges start from, where a loop goes all the way round.
/// Where every place has an edge across it, those edges are cut there.
pub(crate) fn seams(solid: &mut Solid, dec: &mut Decider) -> Result<(), Refusal> {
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
                split(solid, edge, places);
            }
        }
    }
    Ok(())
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

/// Turns the loops of a solid so that the material of each face is on their
/// left. Writers differ on whether a loop runs about the face's normal or
/// its surface's. The plane faces of the solid tell which.
fn settle(solid: &mut Solid) -> Result<(), Refusal> {
    own_halves(solid);
    let mut votes = [0.0f64; 2];
    for face in &solid.faces {
        let Some(f) = face.surface.plane_frame() else {
            continue;
        };
        // The area inside the face's loops, each edge's share as its curve
        // gives it. A ring's area is what its outer loop holds less what its
        // hole does, and in a thin ring the two differ by little: chords
        // would make a rim in two arcs larger than the same rim in one, and
        // by more than the ring is wide.
        let own: f64 = face.loops.iter().map(|row| solid.held(row, f)).sum();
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

/// States every cone where its face is, by the half that the face is on: the radius
/// is above zero there. A cone has two halves, and a reader of its form may start
/// from either. One that opens slowly has its tip far away, and places measured
/// from there would lose their last digits. The normal is away from the axis in
/// every statement.
fn own_halves(solid: &mut Solid) {
    let Solid { edges, faces, .. } = solid;
    for face in faces {
        let Surface::Cone { f, r, slope } = &*face.surface else {
            continue;
        };
        let heights: Vec<f64> = face
            .loops
            .iter()
            .flatten()
            .map(|u| {
                let e = &edges[u.edge];
                f.local(e.curve.point(e.middle()))[2]
            })
            .collect();
        if heights.is_empty() {
            continue;
        }
        let height = heights.iter().sum::<f64>() / heights.len() as f64;
        let wide = r + slope * height;
        let sign = if wide < 0.0 { -1.0 } else { 1.0 };
        face.surface = Arc::new(Surface::Cone {
            f: Frame {
                o: beside(f.o, f.z, height),
                ..*f
            },
            r: sign * wide,
            slope: sign * slope,
        });
    }
}
