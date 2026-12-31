//! The bodies of a model as faces and edges in binary64.

use super::skins::{Bent, Meeting, NetSkin, RoundSkin, Straight, Threaded};
use super::{Boundary, Carrier, Edge, Face, Jet, Path, Use, Uv, Way, refuse};
use catallax_intersect::{CurveForm, curve_form};
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::binary64::vector::{V, cross, length, sub, unit};
use catallax_shapes::binary64::{Conic, Frame, Net, Round, Strand, Tube};
use catallax_shapes::{ConicArc, Curve, Point3, Surface, Vector3};
use catallax_topology::numerical::{NumericalBody, tolerance::EntityKind};
use catallax_topology::{BodyId, Loop, Model, Sense};
use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

type Skin = Arc<dyn Carrier>;

impl Carrier for Skin {
    fn ways(&self) -> [Way; 2] {
        (**self).ways()
    }
    fn jet(&self, uv: Uv) -> Jet {
        (**self).jet(uv)
    }
    fn foot(&self, p: V, near: Option<Uv>) -> Uv {
        (**self).foot(p, near)
    }
    fn nearest(&self, p: V, near: Uv) -> Uv {
        (**self).nearest(p, near)
    }
}

fn number(value: &Real, dec: &Decider) -> Result<f64, Refusal> {
    match value.rational_ref() {
        Some(value) => Ok(value.to_f64_nearest()),
        None => Ok(dec.enclose_at(value, 128)?.mid().to_f64_nearest()),
    }
}

fn point(p: &Point3, dec: &Decider) -> Result<V, Refusal> {
    Ok([number(&p.x, dec)?, number(&p.y, dec)?, number(&p.z, dec)?])
}

fn vector(p: &Vector3, dec: &Decider) -> Result<V, Refusal> {
    Ok([number(&p.x, dec)?, number(&p.y, dec)?, number(&p.z, dec)?])
}

fn unread(detail: &str) -> Refusal {
    refuse("measure.unsupported-surface", detail)
}

fn frame(o: &Point3, z: &Vector3, x: &Vector3, dec: &Decider) -> Result<Frame, Refusal> {
    let none = || unread("a surface or curve has no direction");
    let z = unit(vector(z, dec)?).ok_or_else(none)?;
    let y = unit(cross(z, vector(x, dec)?)).ok_or_else(none)?;
    Ok(Frame {
        o: point(o, dec)?,
        x: cross(y, z),
        y,
        z,
    })
}

/// A surface, and how far it may be from the one it was made for.
fn skin(surface: &Surface, dec: &mut Decider) -> Result<(Skin, f64), Refusal> {
    let root = |value: &Real, dec: &Decider| number(value, dec).map(f64::sqrt);
    let (frame, round) = match surface {
        Surface::Plane(s) => (frame(&s.origin, &s.normal, &s.ref_dir, dec)?, Round::Plane),
        Surface::Cylinder(s) => (
            frame(&s.origin, &s.axis, &s.ref_dir, dec)?,
            Round::Cylinder(root(&s.radius_sq, dec)?),
        ),
        Surface::EllipticCylinder(s) => (
            frame(&s.origin, &s.axis, &s.major_dir, dec)?,
            Round::EllipticCylinder([root(&s.major_sq, dec)?, root(&s.minor_sq, dec)?]),
        ),
        Surface::Cone(s) => (
            frame(&s.apex, &s.axis, &s.ref_dir, dec)?,
            Round::Cone {
                r: 0.0,
                slope: number(&s.slope, dec)?,
            },
        ),
        Surface::Sphere(s) => (
            frame(&s.center, &s.axis, &s.ref_dir, dec)?,
            Round::Sphere(number(&s.radius, dec)?),
        ),
        Surface::Torus(s) => (
            frame(&s.center, &s.axis, &s.ref_dir, dec)?,
            Round::Torus {
                major: number(&s.major, dec)?,
                minor: number(&s.minor, dec)?,
                tube: Tube::Outer,
            },
        ),
        Surface::TorusSheet(s) => (
            frame(&s.center, &s.axis, &s.ref_dir, dec)?,
            Round::Torus {
                major: number(&s.major, dec)?,
                minor: number(&s.minor, dec)?,
                tube: Tube::Outer,
            },
        ),
        Surface::BSpline(s) => {
            let off = s.fitted().map_or(0.0, |bound| bound.upper.to_f64_nearest());
            let net = Net::read(s.carrier(), dec)?;
            return Ok((Arc::new(NetSkin::new(Arc::new(net))), off));
        }
        _ => return Err(unread("a face has a surface that is not weighed yet")),
    };
    Ok((Arc::new(RoundSkin { frame, round }), 0.0))
}

/// What is known of an edge beside its curve.
struct Known {
    /// Where it starts and ends, or nothing for one that goes round with no vertex.
    ends: Option<[V; 2]>,
    /// Whether both ends are one vertex.
    round: bool,
    /// Whether it runs the way its curve does.
    same: bool,
    tolerance: f64,
}

/// An edge, and whether its parameter grows from its start to its end.
type Made = (Edge<'static>, bool);

fn made(
    path: impl Path + 'static,
    range: [f64; 2],
    breaks: Vec<f64>,
    known: &Known,
) -> Edge<'static> {
    Edge {
        path: Box::new(path),
        range,
        breaks,
        tolerance: known.tolerance,
    }
}

/// A part of a circle or an ellipse.
fn bent(frame: Frame, conic: Conic, known: &Known) -> Made {
    let range = match known.ends {
        Some(ends) => {
            let [from, to] = ends.map(|p| {
                let [x, y, _] = frame.local(p);
                conic.parameter([x, y])
            });
            if known.round {
                [from, from + TAU]
            } else {
                let [from, to] = if known.same { [from, to] } else { [to, from] };
                let long = (to - from).rem_euclid(TAU);
                [from, from + if long > 0.0 { long } else { TAU }]
            }
        }
        None => [0.0, TAU],
    };
    let quarters = ((range[1] - range[0]) / FRAC_PI_2).ceil().max(1.0) as i32;
    let step = (range[1] - range[0]) / f64::from(quarters);
    let breaks = (1..quarters)
        .map(|k| range[0] + step * f64::from(k))
        .collect();
    (made(Bent(frame, conic), range, breaks, known), known.same)
}

/// A part of a spline, or all of it.
fn threaded(strand: Strand, known: &Known) -> Result<Made, Refusal> {
    let [low, high] = strand.domain();
    let turn = high - low;
    let closes = length(sub(strand.point(low), strand.point(high))) <= 1e-9 * (1.0 + strand.size());
    let range = match known.ends {
        None => [low, high],
        Some(ends) => {
            let mut at = [0.0; 2];
            for (t, p) in at.iter_mut().zip(ends) {
                *t = strand
                    .nearest(p, None, closes, || true)
                    .map_or(low, |found| found.at.uv[0]);
            }
            let [mut from, mut to] = if known.same { at } else { [at[1], at[0]] };
            if closes {
                // The place where it closes has two parameters.
                if high - from <= 1e-9 * turn {
                    from = low;
                }
                if known.round {
                    to = from + turn;
                } else if to - from <= 1e-12 * turn {
                    to += turn;
                }
            }
            if to <= from {
                return Err(refuse(
                    "measure.edge-range",
                    "an edge runs against the curve it is on",
                ));
            }
            [from, to]
        }
    };
    let mut breaks = strand.breaks();
    if range[1] > high {
        let again: Vec<f64> = breaks.iter().map(|t| t + turn).collect();
        breaks.push(high);
        breaks.extend(again);
    }
    breaks.retain(|t| *t > range[0] && *t < range[1]);
    Ok((made(Threaded(strand), range, breaks, known), known.same))
}

/// The curve where two surfaces meet, `side` telling which way it runs along the first
/// normal cross the second.
fn meeting(
    skins: [Skin; 2],
    witness: V,
    side: f64,
    reach: f64,
    known: &Known,
    dec: &mut Decider,
) -> Result<Made, Refusal> {
    let ends = known.ends.unwrap_or([witness; 2]);
    let side = if known.same { side } else { -side };
    let round = known.round || known.ends.is_none();
    let path = Meeting::new(skins, ends, witness, round, side, reach, dec)?.ok_or_else(|| {
        refuse(
            "measure.edge-lost",
            "an edge where two faces meet could not be followed",
        )
    })?;
    let last = path.last();
    let breaks = (1..last as i32).map(f64::from).collect();
    Ok((made(path, [0.0, last], breaks, known), true))
}

/// How well the numbers of an edge have to say where it runs.
const FOLLOWED: f64 = 1e-9;

/// A part of a circle or an ellipse whose centre and axes are too large to
/// follow it from there. `None` for every other edge.
fn far(
    curve: &Curve,
    ends: [&Point3; 2],
    known: &Known,
    dec: &mut Decider,
) -> Result<Option<Made>, Refusal> {
    let Some(arc) = ConicArc::beyond_binary64(curve, ends, FOLLOWED, dec)? else {
        return Ok(None);
    };
    let w = number(&arc.weight(), dec)?;
    let [a, corner, b] = [
        point(ends[0], dec)?,
        point(&arc.corner(), dec)?,
        point(ends[1], dec)?,
    ];
    let strand = Strand::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![
            [a[0], a[1], a[2], 1.0],
            [corner[0] * w, corner[1] * w, corner[2] * w, w],
            [b[0], b[1], b[2], 1.0],
        ],
    )
    .ok_or_else(|| unread("a part of a conic has no curve of its own"))?;
    Ok(Some((
        made(Threaded(strand), [0.0, 1.0], Vec::new(), known),
        known.same,
    )))
}

/// An edge on a curve with a form of its own. `None` for one where surfaces meet.
fn plain(curve: &Curve, known: &Known, dec: &mut Decider) -> Result<Option<Made>, Refusal> {
    Ok(Some(match curve {
        Curve::Line(_) | Curve::Ray(_) => {
            let [from, to] = known
                .ends
                .ok_or_else(|| unread("a straight edge has no ends"))?;
            (
                made(Straight(from, to), [0.0, 1.0], Vec::new(), known),
                true,
            )
        }
        Curve::Circle(c) => {
            let radius = number(&c.radius_sq, dec)?.sqrt();
            bent(
                frame(&c.center, &c.normal, &c.ref_dir, dec)?,
                Conic::Ellipse([radius; 2]),
                known,
            )
        }
        Curve::Ellipse(c) => bent(
            frame(&c.center, &c.normal, &c.major_dir, dec)?,
            Conic::Ellipse([
                number(&c.major_sq, dec)?.sqrt(),
                number(&c.minor_sq, dec)?.sqrt(),
            ]),
            known,
        ),
        Curve::BSpline(c) => threaded(Strand::read(c, dec)?, known)?,
        _ => return Ok(None),
    }))
}

pub(super) fn model(
    model: &Model,
    body: BodyId,
    dec: &mut Decider,
) -> Result<Boundary<'static>, Refusal> {
    let geometry = model.geom();
    let mut skins: BTreeMap<_, (Skin, f64)> = BTreeMap::new();
    let mut out = Boundary::default();
    let faces = model.faces_of_body(body);
    for id in &faces {
        dec.charge_work(4)?;
        let own = model.face(*id).surface;
        if let std::collections::btree_map::Entry::Vacant(slot) = skins.entry(own) {
            slot.insert(skin(geometry.surface(own), dec)?);
        }
    }
    let mut vertices = BTreeMap::new();
    let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    let mut take = |p: V| {
        for i in 0..3 {
            ends[0][i] = ends[0][i].min(p[i]);
            ends[1][i] = ends[1][i].max(p[i]);
        }
    };
    for id in model.vertices_of_body(body) {
        let p = point(&geometry.position(model.vertex(id).point), dec)?;
        vertices.insert(id, p);
        take(p);
    }
    let ids: Vec<_> = model.edges_of_body(body);
    let mut known = Vec::with_capacity(ids.len());
    for id in &ids {
        dec.charge_work(4)?;
        let edge = model.edge(*id);
        known.push(Known {
            ends: match [edge.start, edge.end] {
                [Some(a), Some(b)] => Some([vertices[&a], vertices[&b]]),
                _ => None,
            },
            round: edge.start == edge.end,
            same: edge.sense == Sense::Same,
            tolerance: edge
                .tolerance
                .as_ref()
                .map_or(0.0, |t| t.mm().to_f64_nearest()),
        });
    }
    // A step along a curve that is followed is a part of the solid's size. So the edges
    // with a form of their own are read first, and all of them count, with the points
    // that are known of the others. An edge that goes round has no vertex to count.
    let mut read: Vec<Option<Made>> = Vec::with_capacity(ids.len());
    for (id, known) in ids.iter().zip(&known) {
        let edge = model.edge(*id);
        let formed = form(model, edge.curve, dec)?;
        let curve = formed
            .as_ref()
            .unwrap_or_else(|| geometry.curve(edge.curve));
        let own = match (edge.start, edge.end) {
            (Some(a), Some(b)) if a != b => {
                let [a, b] = [a, b].map(|v| geometry.position(model.vertex(v).point));
                let ends = if known.same { [&a, &b] } else { [&b, &a] };
                far(curve, ends, known, dec)?
            }
            _ => None,
        };
        let own = match own {
            Some(own) => Some(own),
            None => plain(curve, known, dec)?,
        };
        if let Some((edge, _)) = &own {
            let [from, to] = edge.range;
            for k in 0..=8 {
                take(edge.path.at(from + (to - from) * f64::from(k) / 8.0)[0]);
            }
        }
        read.push(own);
    }
    for id in &ids {
        match geometry.curve(model.edge(*id).curve) {
            Curve::Intersection(c) => take(point(&geometry.position(c.witness), dec)?),
            Curve::PatchSection(c) => {
                for p in c.witnesses() {
                    take(point(&p, dec)?);
                }
            }
            Curve::PatchPair(c) => {
                for p in c.witnesses() {
                    take(point(&p, dec)?);
                }
            }
            _ => {}
        }
    }
    let size = |ends: &[V; 2]| length(sub(ends[1], ends[0]));
    let reach = size(&ends);
    let mut places = BTreeMap::new();
    for ((id, known), own) in ids.iter().zip(&known).zip(read) {
        let own = match own {
            Some(own) => own,
            None => met(model, model.edge(*id).curve, known, &skins, reach, dec)?,
        };
        places.insert(*id, (out.edges.len(), own.1));
        out.edges.push(own.0);
    }
    for id in &faces {
        let face = model.face(*id);
        let (surface, off) = &skins[&face.surface];
        let mut loops = Vec::with_capacity(face.loops.len());
        for row in &face.loops {
            let Loop::Coedges(row) = model.loop_(*row) else {
                continue;
            };
            loops.push(
                row.iter()
                    .map(|id| {
                        let coedge = model.coedge(*id);
                        let (edge, along) = places[&coedge.edge];
                        Use {
                            edge,
                            forward: (coedge.sense == Sense::Same) == along,
                        }
                    })
                    .collect(),
            );
        }
        let stored = face
            .tolerance
            .as_ref()
            .map_or(0.0, |t| t.mm().to_f64_nearest());
        out.faces.push(Face {
            surface: Box::new(Arc::clone(surface)),
            same: face.sense == Sense::Same,
            loops_tell: matches!(geometry.surface(face.surface), Surface::BSpline(_)),
            loops,
            tolerance: off.max(stored),
        });
    }
    Ok(out)
}

/// The line or conic that two surfaces meet in, where they say so.
fn form(
    model: &Model,
    curve: catallax_shapes::CurveId,
    dec: &mut Decider,
) -> Result<Option<Curve>, Refusal> {
    let geometry = model.geom();
    if !matches!(geometry.curve(curve), Curve::Intersection(_)) {
        return Ok(None);
    }
    Ok(match curve_form(geometry, curve, dec)? {
        CurveForm::Line { origin, dir } => Some(Curve::Line(catallax_shapes::Line { origin, dir })),
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ref_dir,
        } => Some(Curve::Circle(catallax_shapes::Circle {
            center,
            normal,
            radius_sq,
            ref_dir,
        })),
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        } => Some(Curve::Ellipse(catallax_shapes::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        })),
        _ => None,
    })
}

/// An edge where two surfaces meet in a curve that has no form of its own.
fn met(
    model: &Model,
    curve: catallax_shapes::CurveId,
    known: &Known,
    skins: &BTreeMap<catallax_shapes::SurfaceId, (Skin, f64)>,
    reach: f64,
    dec: &mut Decider,
) -> Result<Made, Refusal> {
    let geometry = model.geom();
    match geometry.curve(curve) {
        Curve::Intersection(c) => {
            let witness = point(&geometry.position(c.witness), dec)?;
            let mut pair = Vec::with_capacity(2);
            for id in c.surfaces {
                pair.push(match skins.get(&id) {
                    Some((own, _)) => Arc::clone(own),
                    None => skin(geometry.surface(id), dec)?.0,
                });
            }
            let [a, b] = <[Skin; 2]>::try_from(pair).unwrap_or_else(|_| unreachable!());
            meeting([a, b], witness, 1.0, reach, known, dec)
        }
        Curve::PatchSection(c) => {
            let cutting = skin(&c.surface().surface(), dec)?.0;
            let [chart] = c.charts() else {
                return Err(unread("an edge runs over more than one spline patch"));
            };
            let net = Net::read(chart.carrier(), dec)?;
            let patch: Skin = Arc::new(NetSkin::new(Arc::new(net)));
            let side = if c.follows_surface_first(dec)? {
                1.0
            } else {
                -1.0
            };
            let witness = point(&c.endpoints()[0], dec)?;
            meeting([cutting, patch], witness, side, reach, known, dec)
        }
        Curve::PatchPair(c) => {
            let mut pair: Vec<Skin> = Vec::with_capacity(2);
            for carrier in c.carriers() {
                pair.push(Arc::new(NetSkin::new(Arc::new(Net::read(carrier, dec)?))));
            }
            let [a, b] = <[Skin; 2]>::try_from(pair).unwrap_or_else(|_| unreachable!());
            let side = if c.runs_against_normals() { -1.0 } else { 1.0 };
            let witness = point(&c.endpoints()[0], dec)?;
            meeting([a, b], witness, side, reach, known, dec)
        }
        _ => Err(unread("an edge has a curve that is not weighed yet")),
    }
}

pub(super) fn numerical(
    body: &NumericalBody,
    dec: &mut Decider,
) -> Result<Boundary<'static>, Refusal> {
    let own = body.definition();
    let place = |p: &[Rational; 3]| -> V { p.each_ref().map(Rational::to_f64_nearest) };
    let mut out = Boundary::default();
    let mut along = Vec::with_capacity(own.edges.len());
    for edge in &own.edges {
        dec.charge_work(4)?;
        let [from, to] = edge.vertices;
        let known = Known {
            ends: Some([from, to].map(|v| place(&own.vertices[v].position))),
            round: from == to,
            same: edge.parameters[0] < edge.parameters[1],
            tolerance: body
                .stored_tolerance(EntityKind::Edge, &edge.key)
                .map_or(0.0, |t| t.mm().to_f64_nearest()),
        };
        let (made, with) = plain(&edge.curve, &known, dec)?
            .ok_or_else(|| unread("an edge has a curve that is not weighed yet"))?;
        out.edges.push(made);
        along.push(with);
    }
    for face in &own.faces {
        dec.charge_work(4)?;
        let (surface, off) = skin(&face.surface, dec)?;
        out.faces.push(Face {
            surface: Box::new(surface),
            same: face.sense == Sense::Same,
            loops_tell: matches!(face.surface, Surface::BSpline(_)),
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
            tolerance: off,
        });
    }
    Ok(out)
}
