//! The working solid of an edit, taken from a body of the one model.
//!
//! The model never changes, and an edit moves corners, parts edges and turns
//! faces over many times before it is done. So a command works on tables of its
//! own ([`Solid`]) and this fills them. Whether the body came from a file, a fit
//! or a recipe makes no difference: every curve and surface is read from its one
//! binary64 form.
//!
//! A line, a conic, a spline, a round surface and what they sweep keep their own
//! kind. So does an offset of what is swept, whose profile is fitted once with
//! cubics. Any other offset is fitted as a surface. The edges of both are measured
//! again.

use std::cell::LazyCell;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_recipe::Origin;
use catallax_shapes as shapes;
use catallax_shapes::binary64::{self, CurveForm, Round, SurfaceForm, Tube};
use catallax_topology::{
    BodyId, BodyKind, CoedgeId, EdgeId, FaceId, Loop, Model, Sense, Tolerance, ToleranceBasis,
    VertexId,
};

use super::geom::{
    Bounds, Curve, Frame, Patch, Profile, Spline, Surface, V, add, along as beside, cross, dist,
    dot, mul, norm, on_axis, sub, unit,
};
use super::roots::bisect;
use super::solid::{Edge, Face, Name, Solid, Use, Vertex, refuse};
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

/// How well the numbers of an edge have to say where it runs.
const FOLLOWED: f64 = 1e-9;

/// The part of a circle or an ellipse that an exact edge runs over, where its
/// centre and axes are too large to follow it from there: a line where it is
/// one, and else the rational curve of the second degree it is. The ends of an
/// edge with a tolerance need not lie on its curve, so it has none.
fn far_part(model: &Model, edge: EdgeId, dec: &mut Decider) -> Result<Option<Curve>, Refusal> {
    let geometry = model.geom();
    let edge = model.edge(edge);
    let (Some(start), Some(end)) = (edge.start, edge.end) else {
        return Ok(None);
    };
    let stored = [start, end].map(|v| model.vertex(v).tolerance.is_some());
    if start == end || edge.tolerance.is_some() || stored != [false; 2] {
        return Ok(None);
    }
    let [mut a, mut b] = [start, end].map(|v| geometry.position(model.vertex(v).point));
    if edge.sense != Sense::Same {
        std::mem::swap(&mut a, &mut b);
    }
    let curve = geometry.curve(edge.curve);
    let Some(arc) = shapes::ConicArc::beyond_binary64(curve, [&a, &b], FOLLOWED, dec)? else {
        return Ok(None);
    };
    let number = |x: &Real, dec: &mut Decider| -> Result<f64, Refusal> {
        Ok(dec.enclose_at(x, 128)?.mid().to_f64_nearest())
    };
    if number(&arc.bend_sq(), dec)?.sqrt() <= FOLLOWED {
        let (o, along) = (position(&a, dec)?, b.minus(&a));
        let d = [
            number(&along.x, dec)?,
            number(&along.y, dec)?,
            number(&along.z, dec)?,
        ];
        let d = unit(d).ok_or_else(|| unread("an edge has no length"))?;
        return Ok(Some(Curve::Line { o, d }));
    }
    let spline = Spline {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        controls: vec![
            position(&a, dec)?,
            position(&arc.corner(), dec)?,
            position(&b, dec)?,
        ],
        weights: Some(vec![1.0, number(&arc.weight(), dec)?, 1.0]),
        kept: Default::default(),
    };
    Ok(Some(Curve::Spline(spline.ended())))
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

/// The part of a closed profile that a face is on, up to where the profile meets
/// the axis it is turned about on either side: one that goes on past the axis draws
/// every point twice, once with each side out. All of it where it keeps clear of
/// the axis, its joint then where the face is not.
///
/// A profile that only touches the axis is on it for a way, and an edge of the
/// face can end anywhere there. The part then ends where the edge does.
///
/// An axis of few digits passes the profile by. Where the face has a corner beside the
/// axis, within `limit`, the profile was meant to meet it there.
fn one_side(
    model: &Model,
    face: FaceId,
    form: &SurfaceForm,
    turn: f64,
    corner: bool,
    limit: f64,
    dec: &mut Decider,
) -> Result<[f64; 2], Refusal> {
    let beside = |v: f64, to: f64| v + ((to - v) / turn).round() * turn;
    // Each edge from its middle outwards, so that no end is on another turn.
    let mut edges: Vec<[f64; 5]> = along_edges(model, face, [0.0, 0.21, 0.5, 0.83, 1.0], dec)?
        .into_iter()
        .map(|places| {
            let [a, b, c, d, e] = places.map(|[_, v]| v);
            let (b, d) = (beside(b, c), beside(d, c));
            [beside(a, b), b, c, d, beside(e, d)]
        })
        .collect();
    let [_, mut poles] = form.poles(1e-7);
    if poles.is_empty() && corner {
        // A ring where the profile meets the axis is a circle about it, at most twice
        // as wide as the profile is far from it. `poles` allows that width, not the
        // distance, so it is given twice the limit.
        [_, poles] = form.poles(2.0 * limit);
    }
    let first = edges.first().map_or(0.62 * turn, |edge| edge[2]);
    if on_both_sides(form, &edges, first) {
        return Err(unread(
            "a turned face goes over its axis, where its surface passes through itself",
        ));
    }
    let next = |up: bool| binary64::next_pole(&poles, Some(turn), first, up);
    let whole = |[low, high]: [f64; 2]| {
        let middle = 0.5 * (low + high);
        [middle - 0.5 * turn, middle + 0.5 * turn]
    };
    let (Some(low), Some(high)) = (next(false), next(true)) else {
        let (mut held, mut last) = ([first; 2], first);
        for edge in edges {
            let by = beside(edge[2], last) - edge[2];
            for v in edge {
                last = v + by;
                held = [held[0].min(last), held[1].max(last)];
            }
        }
        return Ok(whole(held));
    };
    for edge in &mut edges {
        let by = ((edge[2] - low.at) / turn).floor() * turn;
        *edge = edge.map(|v| v - by);
    }
    let ends = || edges.iter().flat_map(|edge| [edge[0], edge[4]]);
    let part = [
        ends()
            .filter(|v| low.holds(*v))
            .reduce(f64::min)
            .unwrap_or(low.at),
        ends()
            .filter(|v| high.holds(*v))
            .reduce(f64::max)
            .unwrap_or(high.at),
    ];
    // One that touches the axis once is on it for a way at either end of its turn. A trim
    // longer than the turn reads as what it is longer by.
    Ok(if part[1] - part[0] > turn {
        whole(part)
    } else {
        part
    })
}

/// Whether the edges of a face run on both sides of the axis that its profile is turned
/// about. The two parts of a profile that is no mirror image of itself meet at the axis
/// alone. A face on both goes through itself there, and is the boundary of no solid.
fn on_both_sides(form: &SurfaceForm, edges: &[[f64; 5]], first: f64) -> bool {
    let SurfaceForm::Revolved(_, axis, _) = form else {
        return false;
    };
    let places = edges.iter().flatten().map(|v| {
        let [x, y, _] = axis.local(form.point([0.0, *v]));
        [x, y]
    });
    let places: Vec<[f64; 2]> = places.collect();
    let far = |[x, y]: [f64; 2]| x.hypot(y);
    let Some(out) = (places.iter().copied()).max_by(|a, b| far(*a).total_cmp(&far(*b))) else {
        return false;
    };
    let widest = far(out);
    // What an edge misses its face by, and the last digits of a file, are far less.
    let clear = 1e-2 * widest;
    let level = (places.iter()).all(|p| (out[0] * p[1] - out[1] * p[0]).abs() <= clear * widest);
    let over = (places.iter()).any(|p| out[0] * p[0] + out[1] * p[1] < -clear * widest);
    level && over && form.half(clear, first).is_none()
}

/// Where a face lies on a closed profile that is turned about an axis.
#[derive(Clone, Copy)]
struct Side {
    /// The part of the profile that it is on.
    range: [f64; 2],
    /// Whether it reaches the axis.
    tip: bool,
}

/// Whether a face has a corner beside an axis, within a limit.
fn has_corner_beside(
    model: &Model,
    face: FaceId,
    axis: &binary64::Frame,
    limit: f64,
    at: impl Fn(VertexId) -> V,
) -> bool {
    let boundaries = model.face(face).loops.iter();
    let rows = boundaries.filter_map(|boundary| match model.loop_(*boundary) {
        Loop::Vertex(_) => None,
        Loop::Coedges(row) => Some(row),
    });
    let edges = rows.flatten().map(|c| model.edge(model.coedge(*c).edge));
    edges
        .flat_map(|e| [e.start, e.end])
        .flatten()
        .any(|v| norm(cross(sub(at(v), axis.o), axis.z)) <= limit)
}

/// Whether a face has a corner on an axis, or all of its surface.
fn reaches(
    model: &Model,
    face: FaceId,
    axis: &binary64::Frame,
    at: impl Fn(VertexId) -> Vertex,
) -> bool {
    let mut whole = true;
    for boundary in &model.face(face).loops {
        let corners: Vec<VertexId> = match model.loop_(*boundary) {
            Loop::Vertex(v) => vec![*v],
            Loop::Coedges(row) => {
                whole = false;
                let edges = row.iter().map(|c| model.edge(model.coedge(*c).edge));
                edges.flat_map(|e| [e.start, e.end]).flatten().collect()
            }
        };
        if corners.into_iter().map(&at).any(|v| {
            let off = sub(v.p, axis.o);
            norm(cross(off, axis.z)) <= 1e-6 + v.tol
        }) {
            return true;
        }
    }
    whole
}

/// Three points of an edge that a surface has on one side only, and how far it may be off.
#[derive(Clone, Copy)]
struct Rim {
    points: [V; 3],
    tol: f64,
}

impl Rim {
    fn of(edge: &Edge) -> Self {
        let [from, to] = edge.range;
        Self {
            points: [0.25, 0.5, 0.75].map(|part| edge.curve.point(from + part * (to - from))),
            tol: edge.tol,
        }
    }
    /// Whether the edge runs along one of the two borders of a patch in a direction.
    fn runs_along(&self, patch: &Surface, i: usize, ends: [f64; 2]) -> bool {
        ends.into_iter().any(|end| {
            self.points.iter().all(|p| {
                let uv = patch.foot(*p, None).uv;
                let mut border = uv;
                border[i] = end;
                let off = dist(patch.point(uv), patch.point(border));
                off <= self.tol + binary64::CLOSES_MM
            })
        })
    }
}

/// A surface from its form, wide enough for a place. Its normal may be either
/// way. `side` is where a face lies on a closed profile. `None` where it cannot be
/// followed closely enough. `rims` are the edges that faces on it use once: where one runs
/// along a border of a patch, that border and the one across from it are two.
///
/// Of one that has to be fitted it is only what `loops` go round, where they are given.
/// An offset of a surface that comes to a point is torn there, and no cubic keeps to it. A
/// face may well end before that.
fn surface_of(
    form: &SurfaceForm,
    place: &Bounds,
    side: Option<Side>,
    loops: Option<&[Vec<V>]>,
    rims: &[Rim],
) -> Option<Taken<Surface>> {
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
                Round::EllipticCylinder([a, b]) => {
                    let profile = Curve::Ellipse { f, a, b };
                    swept::along(&profile, f.z, [0.0, TAU], place)?
                }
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
            let patch = patch.sound()?.ended();
            // Sides that are one for the model are the same numbers here. Its edges are
            // measured against that. A slit has an edge along each side and stays one.
            let apart = |i: usize| {
                let own = Surface::Patch(patch.clone());
                rims.iter()
                    .any(|rim| rim.runs_along(&own, i, patch.domain()[i]))
            };
            match patch.closed_within(binary64::CLOSES_MM, apart) {
                Some(whole) => {
                    return Some(Taken {
                        shape: Surface::Patch(whole),
                        fitted: true,
                    });
                }
                None => Surface::Patch(patch),
            }
        }
        SurfaceForm::Extruded(curve, way) => return extruded(curve_of(curve)?, *way, place),
        SurfaceForm::Revolved(curve, about, _) => {
            return revolved(curve_of(curve)?, about, side, place);
        }
        SurfaceForm::Offset(basis, distance) => {
            let inside = surface_of(basis, &place.grown(distance.abs()), side, None, rims)?;
            if let Some(shape) = alike(basis, &inside.shape, *distance) {
                return Some(Taken {
                    shape,
                    fitted: inside.fitted,
                });
            }
            let mut cells = cells(form, place)?;
            if let Some(loops) = loops {
                cells = round(form, loops, cells)?;
            }
            // What is swept has an offset swept the same way, from the offset of its
            // profile. That is one curve to follow, and not a surface: over a wide face a
            // patch would need more pieces than it may have.
            let beside = |cells: Vec<f64>, axis: usize| {
                let shape = fitted::curve(cells, &mut |t| {
                    let mut uv = [0.0; 2];
                    uv[axis] = t;
                    let jet = form.jet(uv);
                    [jet.p, jet.d[axis]]
                })?;
                Some(Taken {
                    shape: Curve::Spline(shape),
                    fitted: true,
                })
            };
            let [us, vs] = cells.clone();
            let swept = match &**basis {
                SurfaceForm::Extruded(_, way) => {
                    beside(us, 0).and_then(|profile| extruded(profile, *way, place))
                }
                SurfaceForm::Revolved(_, about, _) => {
                    beside(vs, 1).and_then(|profile| revolved(profile, about, side, place))
                }
                _ => None,
            };
            if swept.is_some() {
                return swept;
            }
            let shape = fitted::surface(cells, &mut |uv| form.point(uv))?;
            return Some(Taken {
                shape: Surface::Patch(shape),
                fitted: true,
            });
        }
    }))
}

/// A profile swept along a direction.
fn extruded(profile: Taken<Curve>, way: V, place: &Bounds) -> Option<Taken<Surface>> {
    let run = reach(&profile.shape, place);
    Some(Taken {
        shape: swept::along(&profile.shape, unit(way)?, run, place)?,
        fitted: profile.fitted,
    })
}

/// A profile turned about an axis, or the part of it that a face is on.
fn revolved(
    mut profile: Taken<Curve>,
    about: &binary64::Frame,
    side: Option<Side>,
    place: &Bounds,
) -> Option<Taken<Surface>> {
    let f = Frame::new(about.o, about.z, None)?;
    if let (Curve::Spline(s), Some(side)) = (&mut profile.shape, side) {
        // A part that goes over the joint of its spline has the joint moved.
        let ([low, high], own) = (side.range, s.domain());
        if low < own[0] || high > own[1] {
            *s = s.rolled(low);
        }
    }
    let line = match &profile.shape {
        Curve::Line { o, d } => swept::turned_line(&f, *o, *d),
        curve => swept::turned_circle(&f, curve, side.is_some_and(|side| side.tip)),
    };
    Some(Taken {
        fitted: profile.fitted,
        shape: line.unwrap_or_else(|| {
            let range = match (&profile.shape, side) {
                (Curve::Ellipse { .. } | Curve::Spline(_), Some(side)) => side.range,
                (curve, _) => reach(curve, place),
            };
            Surface::Revolution {
                range,
                curve: Profile::from(profile.shape),
                f,
            }
        }),
    })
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

/// The parameters of the nearest point. That of an offset is on one normal with that of
/// the surface it is offset from, which is far easier to find.
fn foot_of(form: &SurfaceForm, p: V) -> Option<[f64; 2]> {
    match form {
        SurfaceForm::Offset(basis, _) => foot_of(basis, p),
        _ => Some(form.nearest(form.limited(), p, None, || true)?.at.uv),
    }
}

/// What of the cells some loops bound, and a little more. `None` where that leaves
/// nothing out, or where they do not bound the face on every side.
fn round(form: &SurfaceForm, loops: &[Vec<V>], cells: [Vec<f64>; 2]) -> Option<[Vec<f64>; 2]> {
    let ends = cells.each_ref().map(|own| [own[0], own[own.len() - 1]]);
    let long = |[low, high]: [f64; 2]| high - low;
    // Whether the two sides at the ends of a parameter are one line.
    let closes = [0, 1].map(|i| {
        let j = 1 - i;
        [0.2, 0.5, 0.8].iter().all(|s| {
            let at = |end: usize| {
                let mut uv = [0.0; 2];
                (uv[i], uv[j]) = (ends[i][end], ends[j][0] + s * long(ends[j]));
                form.point(uv)
            };
            dist(at(0), at(1)) < 1e-6
        })
    });
    let mut wide = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    let mut wound = [0.0; 2];
    for row in loops {
        let mut last: Option<[f64; 2]> = None;
        for p in row.iter().chain(row.first()) {
            let uv = form.nearest(form.limited(), *p, last, || true)?.at.uv;
            for i in 0..2 {
                wide[i] = [wide[i][0].min(uv[i]), wide[i][1].max(uv[i])];
                let turns = last.map_or(0.0, |last| (uv[i] - last[i]) / long(ends[i]));
                wound[i] += turns - turns.round();
            }
            last = Some(uv);
        }
    }
    // A face between two loops that go round is between them. With one of them alone it
    // goes on.
    if (0..2).any(|i| closes[i] && wound[i].abs() > 0.5) {
        return None;
    }
    if wide.iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    let mut less = false;
    let out = [0, 1].map(|i| {
        let more = 1e-3 * long(wide[i]);
        let [low, high] = [
            (wide[i][0] - more).max(ends[i][0]),
            (wide[i][1] + more).min(ends[i][1]),
        ];
        less |= high - low < (1.0 - 1e-6) * long(ends[i]);
        let inner = cells[i].iter().copied().filter(|x| *x > low && *x < high);
        std::iter::once(low).chain(inner).chain([high]).collect()
    });
    less.then_some(out)
}

/// Where a surface may change its law in each parameter, over what it has or a
/// place needs.
fn cells(form: &SurfaceForm, place: &Bounds) -> Option<[Vec<f64>; 2]> {
    let (limits, periods) = (form.limits(), form.periods());
    // The corners are far from the surface, and one search from there costs as much as
    // the rest of the reading. Only a surface without ends asks for them.
    let near = LazyCell::new(|| -> Vec<[f64; 2]> {
        let corners = place.corners().into_iter();
        corners.filter_map(|c| foot_of(form, c)).collect()
    });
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

/// The curves of a wire of the model, each with the stretch its edge runs over.
pub(super) fn wire(
    model: &Model,
    body: BodyId,
    dec: &mut Decider,
) -> Result<Vec<(Curve, [f64; 2])>, Refusal> {
    let geometry = model.geom();
    let mut out = Vec::new();
    for id in model.edges_of_body(body) {
        dec.charge_work(4)?;
        let e = model.edge(id);
        let mut vertices = Vec::new();
        for v in [e.start, e.end].into_iter().flatten() {
            let p = position(&geometry.position(model.vertex(v).point), dec)?;
            vertices.push(Vertex { p, tol: 0.0 });
        }
        let form = geometry
            .curve_form(e.curve, dec)?
            .ok_or_else(|| unread("a path's curve has no form"))?;
        let curve = curve_of(form)
            .ok_or_else(|| unread("a path's curve could not be followed closely enough"))?
            .shape;
        if vertices.len() < 2 {
            // A full turn without a vertex.
            let turn = match &curve {
                Curve::Spline(s) => s.domain(),
                _ => [0.0, curve.period().unwrap_or(0.0)],
            };
            out.push((curve, turn));
            continue;
        }
        let closed = e.start == e.end;
        let ends = [0, usize::from(!closed)];
        let (edge, _) = edge_between(curve, ends, e.sense == Sense::Same, &vertices, 0.0)?;
        out.push((Arc::unwrap_or_clone(edge.curve), edge.range));
    }
    Ok(out)
}

/// Takes a body of the model. `origin` names a face.
pub(crate) fn taken(
    model: &Model,
    body: BodyId,
    origin: &dyn Fn(FaceId) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    taken_named(model, body, false, origin, dec).map(|(solid, _)| solid)
}

/// [`taken`], and which edge of the model each edge of the solid is, or is a part of. A
/// body taken as a `sheet` need not close.
pub(super) fn taken_named(
    model: &Model,
    body: BodyId,
    sheet: bool,
    origin: &dyn Fn(FaceId) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<(Solid, Vec<EdgeId>), Refusal> {
    let mut read = as_marked(model, body, origin, dec)?;
    if !sheet {
        let (mut solid, sources) = read.closed(dec)?;
        told(&mut solid, model, body);
        return Ok((solid, sources));
    }
    read.solid.sheet = true;
    read.measure(dec)?;
    told(&mut read.solid, model, body);
    Ok((read.solid, read.sources))
}

/// Takes a body that was admitted within a limit of its own, `most` millimetres. The
/// room that a measured tolerance gets ends there: the body states no more than it
/// was admitted within, unless an edge is found farther off than that.
pub(super) fn taken_within(
    model: &Model,
    body: BodyId,
    origin: &dyn Fn(FaceId) -> Vec<Origin>,
    most: f64,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let mut read = as_marked(model, body, origin, dec)?;
    let solid = &mut read.solid;
    let corners = solid.vertices.iter_mut().map(|v| &mut v.tol);
    for tol in corners.chain(solid.edges.iter_mut().map(|e| &mut e.tol)) {
        *tol = tol.min(most);
    }
    let mut solid = read.closed(dec)?.0;
    told(&mut solid, model, body);
    Ok(solid)
}

/// A body as it was stored: nothing is measured again.
pub(super) fn loaded(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Solid, Refusal> {
    let origin = |face| model.face_origins(face).to_vec();
    let mut read = as_marked(model, body, &origin, dec)?;
    if model.body(body).kind != BodyKind::Surface {
        read.solid
            .check_closed()
            .map_err(|why| unread(format!("the stored body is not closed: {why}")))?;
    }
    told(&mut read.solid, model, body);
    read.solid.sheet = model.body(body).kind == BodyKind::Surface;
    kept_splines(&mut read.solid, &read.sources, model, dec)?;
    Ok(read.solid)
}

/// The spline edges of a stored body over the parameters they were stored with. A reader
/// of a model takes a closed one from the foot of its corner, which may be a hair from
/// there, and a kept body is not to move.
fn kept_splines(
    solid: &mut Solid,
    sources: &[EdgeId],
    model: &Model,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let geometry = model.geom();
    for (edge, id) in solid.edges.iter_mut().zip(sources) {
        let Some(range) = model.edge_range(*id) else {
            continue;
        };
        let Some(form) = geometry.curve_form(model.edge(*id).curve, dec)? else {
            continue;
        };
        if let Some(own) = curve_of(form)
            && matches!(own.shape, Curve::Spline(_))
        {
            edge.curve = Arc::new(own.shape);
            edge.range = [0, 1].map(|i| range[i].to_f64_nearest());
        }
    }
    Ok(())
}

/// Takes what the model tells of a body beside its shape.
fn told(solid: &mut Solid, model: &Model, body: BodyId) {
    let Some(facts) = model.body_facts(body) else {
        return;
    };
    for p in &facts.touches {
        let p = [0, 1, 2].map(|i| p[i].to_f64_nearest());
        if !solid.touches.contains(&p) {
            solid.touches.push(p);
        }
    }
    solid.unsure.clone_from(&facts.unsure);
    solid.name = Name {
        solid: facts.solid_name.clone(),
        product: facts.product_name.clone(),
    };
}

/// Takes the faces of a body that need not close, such as a sheet that a path sweeps.
pub(super) fn sheet(
    model: &Model,
    body: BodyId,
    origin: &dyn Fn(FaceId) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let mut read = as_marked(model, body, origin, dec)?;
    read.measure(dec)?;
    Ok(read.solid)
}

/// Takes a body whose marks are not to be trusted yet, for [`super::sides::settle`].
/// It need not be closed.
pub(super) fn unsided(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Solid, Refusal> {
    sheet(model, body, &|_| Vec::new(), dec)
}

/// A body as it is marked.
struct AsMarked {
    solid: Solid,
    /// The edges that lie on a fitted curve or surface.
    fitted: BTreeSet<usize>,
    /// Which edge of the model each edge of the solid is, or is a part of.
    sources: Vec<EdgeId>,
}

impl AsMarked {
    /// The body measured, where it is closed, and which edge of the model each of its
    /// edges is.
    fn closed(mut self, dec: &mut Decider) -> Result<(Solid, Vec<EdgeId>), Refusal> {
        self.solid
            .check_closed()
            .map_err(|why| unread(format!("the opened body is not closed: {why}")))?;
        self.measure(dec)?;
        Ok((self.solid, self.sources))
    }

    /// Measures the edges, and puts the borders of the patches where few edges cross
    /// them.
    fn measure(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        // A fitted surface is off the model's own by the error of its fit.
        self.solid
            .measure(&|edge| self.fitted.contains(&edge), dec)?;
        for whole in seams(&mut self.solid, dec)? {
            self.sources.push(self.sources[whole]);
        }
        Ok(())
    }
}

/// How far a spline of the model may be from the surface that it was fitted to.
fn off(surface: &shapes::Surface) -> f64 {
    match surface {
        shapes::Surface::BSpline(spline) => spline
            .fitted()
            .map_or(0.0, |bound| bound.upper.to_f64_nearest()),
        _ => 0.0,
    }
}

fn as_marked(
    model: &Model,
    body: BodyId,
    origin: &dyn Fn(FaceId) -> Vec<Origin>,
    dec: &mut Decider,
) -> Result<AsMarked, Refusal> {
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
        if let Some(part) = far_part(model, *id, dec)? {
            made[k] = Some(finish(&mut solid, k, part, e.sense == Sense::Same)?);
            continue;
        }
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
    // The edges that the faces on a surface use once between them all. An edge used twice
    // is a seam, or lies between two faces on one surface.
    let mut used: BTreeMap<shapes::SurfaceId, BTreeMap<EdgeId, usize>> = BTreeMap::new();
    for id in model.faces_of_body(body) {
        let face = model.face(id);
        let used = used.entry(face.surface).or_default();
        for boundary in &face.loops {
            if let Loop::Coedges(row) = model.loop_(*boundary) {
                dec.charge_work(row.len() as u64)?;
                for coedge in row {
                    catallax_numbers::tick();
                    *used.entry(model.coedge(*coedge).edge).or_default() += 1;
                }
            }
        }
    }
    let read: BTreeMap<EdgeId, Rim> = (ids.iter().zip(&made))
        .filter_map(|(id, edge)| Some((*id, Rim::of(&edge.as_ref()?.0))))
        .collect();
    let rims: BTreeMap<shapes::SurfaceId, Vec<Rim>> = (used.into_iter())
        .map(|(surface, edges)| {
            let once = edges.into_iter().filter(|(_, times)| *times == 1);
            (
                surface,
                once.filter_map(|(id, _)| read.get(&id).copied()).collect(),
            )
        })
        .collect();
    let rims = |surface| rims.get(&surface).map_or(&[][..], Vec::as_slice);
    // The surfaces, each once for every side of it that a face is on.
    type Key = (shapes::SurfaceId, Option<([u64; 2], bool)>);
    let mut known: BTreeMap<Key, Option<(Arc<Surface>, bool)>> = BTreeMap::new();
    let mut surfaces: BTreeMap<FaceId, (Arc<Surface>, bool)> = BTreeMap::new();
    for id in model.faces_of_body(body) {
        dec.charge_work(4)?;
        let stored = model.face(id).surface;
        let form = geometry.surface_form(stored, dec)?;
        let range = match (form, form.periods()[1]) {
            // The surface itself says which part of its profile it has.
            (SurfaceForm::Revolved(_, _, Some(part)), _) => Some(*part),
            (SurfaceForm::Revolved(CurveForm::Conic(..), axis, _), Some(turn)) => {
                let limit = BESIDE_AXIS * place.size();
                let at = |v| solid.vertices[vertices[&v]].p;
                let corner = has_corner_beside(model, id, axis, limit, at);
                Some(one_side(model, id, form, turn, corner, limit, dec)?)
            }
            _ => None,
        };
        let side = match (form, range) {
            (SurfaceForm::Revolved(_, axis, _), Some(range)) => Some(Side {
                range,
                tip: reaches(model, id, axis, |v| solid.vertices[vertices[&v]]),
            }),
            _ => None,
        };
        let key = (
            stored,
            side.map(|side| (side.range.map(f64::to_bits), side.tip)),
        );
        if let std::collections::btree_map::Entry::Vacant(slot) = known.entry(key) {
            let surface = surface_of(form, &wide, side, None, rims(stored));
            slot.insert(surface.map(|own| (Arc::new(own.shape), own.fitted)));
        }
        let surface = match &known[&key] {
            Some(surface) => surface.clone(),
            // What lies round this face alone may still be followed.
            None => outline(model, id, &ids, &made)
                .and_then(|loops| surface_of(form, &wide, side, Some(&loops), rims(stored)))
                .map(|own| (Arc::new(own.shape), own.fitted))
                .ok_or_else(|| unread("a surface could not be followed closely enough to edit"))?,
        };
        surfaces.insert(id, surface);
    }
    // An edge that is no line, conic or spline but the meeting of two surfaces is
    // followed from its start to its end.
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
            let surface = surface_of(form, &wide, None, None, rims(surface))
                .ok_or_else(|| unread("a surface could not be followed closely enough to edit"))?;
            pair.push(surface.shape);
        }
        let own = position(&geometry.position(cut.witness), dec)?;
        let (known, ends, _) = &slots[k];
        let known = match known[..] {
            [s, e] => [s, e].map(|v| Some(solid.vertices[v].p)),
            _ => [None; 2],
        };
        let ends = *ends;
        let with = e.sense == Sense::Same;
        let read = super::section::edge(&pair[0], &pair[1], known, own, with, dec)?;
        made[k] = Some(match read.range {
            // A walked edge is all of its curve.
            Some(range) => {
                if known[0].is_none() {
                    solid.vertices[ends[0]].p = read.curve.point(range[0]);
                }
                let ends = if read.along { ends } else { [ends[1], ends[0]] };
                let edge = Edge {
                    curve: Arc::new(read.curve),
                    range,
                    ends,
                    tol: mm(e.tolerance.as_ref()),
                };
                (edge, read.along)
            }
            None => finish(&mut solid, k, read.curve, read.along)?,
        });
    }
    let mut edges: BTreeMap<EdgeId, (usize, bool)> = BTreeMap::new();
    for (id, read) in ids.iter().zip(made) {
        let (edge, along) = read.expect("every edge is read in one of the two rounds");
        edges.insert(*id, (solid.edges.len(), along));
        solid.edges.push(edge);
    }
    for lump in &model.body(body).lumps {
        for shell in &model.lump(*lump).shells {
            for id in &model.shell(*shell).faces {
                dec.charge_work(4)?;
                let (surface, fit) = &surfaces[id];
                let face = model.face(*id);
                let mut loops = Vec::new();
                let mut points = Vec::new();
                for boundary in &face.loops {
                    catallax_numbers::tick();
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
                // of them: a cut can leave the part with either. The poles of a ball
                // are no such points, since they can stand anywhere on it.
                let ball = matches!(**surface, Surface::Sphere { .. });
                if loops.is_empty() && points.is_empty() && !ball {
                    let form = geometry.surface_form(face.surface, dec)?;
                    for uv in poles(form) {
                        catallax_numbers::tick();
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
                    tol: mm(face.tolerance.as_ref()).max(off(geometry.surface(face.surface)))
                        + if *fit { fitted::FIT } else { 0.0 },
                    moved: model.face_moved(*id).map_or(0.0, Rational::to_f64_nearest),
                    body: model.face_part(*id) as usize,
                });
            }
        }
    }
    own_halves(&mut solid);
    onto_axes(&mut solid, &mut fitted);
    own_tips(&mut solid);
    Ok(AsMarked {
        solid,
        fitted,
        sources: ids,
    })
}

/// Points along each loop of a face, the way the face goes round it. `None` where an edge
/// of it is not read yet.
fn outline(
    model: &Model,
    face: FaceId,
    ids: &[EdgeId],
    made: &[Option<(Edge, bool)>],
) -> Option<Vec<Vec<V>>> {
    let mut out = Vec::new();
    for boundary in &model.face(face).loops {
        let Loop::Coedges(row) = model.loop_(*boundary) else {
            continue;
        };
        let mut points = Vec::new();
        for coedge in row {
            let coedge = model.coedge(*coedge);
            let (edge, along) = made[ids.binary_search(&coedge.edge).ok()?].as_ref()?;
            let mut at = edge.curve.samples(edge.range);
            if (coedge.sense == Sense::Same) != *along {
                at.reverse();
            }
            points.extend(at.into_iter().map(|t| edge.curve.point(t)));
        }
        out.push(points);
    }
    Some(out)
}

/// How far beside its axis a turned line can end and still be meant to end on it, in
/// shares of the size of the solid.
const BESIDE_AXIS: f64 = 1e-3;
/// How many times further than that an edge of the face goes, if it does not run round
/// the end.
const ROUND_END: f64 = 4.0;

/// Ends each turned line on its axis where it misses that by a hair, the face goes there
/// and no edge of it runs round the end.
///
/// A file of five digits turns a line about an axis that the line ends a little beside.
/// The surface then has a small ring there and the face no boundary round it, so no
/// line across the face would meet one. The face takes on what the end was moved by as
/// tolerance, and its edges are measured again.
fn onto_axes(solid: &mut Solid, fitted: &mut BTreeSet<usize>) {
    let (solid_edges, solid_vertices) = (&solid.edges, &solid.vertices);
    for face in &mut solid.faces {
        let Surface::Revolution { curve, f, range } = &*face.surface else {
            continue;
        };
        let (mut low, mut high, mut radius) = (f64::INFINITY, f64::NEG_INFINITY, 0.0f64);
        let mut take = |t: f64| {
            let p = f.local(curve.point(t));
            low = low.min(p[2]);
            high = high.max(p[2]);
            radius = radius.max(p[0].hypot(p[1]));
        };
        take(range[0]);
        take(range[1]);
        for t in curve.samples(*range) {
            take(t);
        }
        let allowed = BESIDE_AXIS * (high - low).hypot(radius);
        let mut line = match &**curve {
            Curve::Spline(line) => Some(line.clone()),
            _ => None,
        };
        let mut moved = 0.0f64;
        // Where an arc is meant to end on the axis. It keeps its form, and the axis goes there.
        let mut meant: [Option<V>; 2] = [None; 2];
        let uses = || {
            face.loops
                .iter()
                .flatten()
                .map(|used| &solid_edges[used.edge])
        };
        for end in 0..2 {
            let tip = curve.point(range[end]);
            let up = dot(sub(tip, f.o), f.z);
            let foot = beside(f.o, f.z, up);
            let off = dist(tip, foot);
            if on_axis(curve, f, range[end]) {
                meant[end] = Some(tip);
                continue;
            }
            let at = |line: &Spline<3>| if end == 0 { 0 } else { line.controls.len() - 1 };
            let ends_there = line.as_ref().is_none_or(|line| {
                (range[end] - line.domain()[end]).abs() <= 0.0
                    && dist(line.controls[at(line)], tip) <= off
            });
            if !ends_there || off.is_nan() || off > allowed {
                continue;
            }
            let round = |edge: &Edge| {
                let mut points = edge.curve.samples(edge.range).into_iter();
                points.all(|t| dist(edge.curve.point(t), foot) <= ROUND_END * off)
            };
            // A flat or a ring anywhere on the solid round the foot says the face
            // ends on it, even where this face only covers part of the profile.
            // On a spline surface with no such edge the end is still meant to be
            // on the axis.
            let round_somewhere =
                uses().any(round) || (line.is_some() && solid_edges.iter().any(round));
            if round_somewhere
                || (line.is_none() && !goes_to(face, solid_edges, solid_vertices, (end, foot, off)))
            {
                continue;
            }
            if let Some(line) = &mut line {
                let at = at(line);
                line.controls[at] = foot;
            }
            meant[end] = Some(tip);
            moved = moved.max(off);
        }
        if moved > 0.0 {
            let (curve, f) = match line {
                Some(mut line) => {
                    line.kept = Default::default();
                    (Profile::from(Curve::Spline(line)), *f)
                }
                None => (curve.clone(), through(f, meant)),
            };
            let surface = Surface::Revolution {
                curve,
                f,
                range: *range,
            };
            fitted.extend(face.loops.iter().flatten().map(|used| used.edge));
            face.surface = Arc::new(surface);
            face.tol += moved;
        }
    }
}

/// A frame with its axis through the places that are meant to be on it.
fn through(f: &Frame, meant: [Option<V>; 2]) -> Frame {
    let (place, z) = match meant {
        [Some(low), Some(high)] => {
            let way = sub(high, low);
            let back = dot(way, f.z) < 0.0;
            (low, if back { mul(way, -1.0) } else { way })
        }
        [Some(place), None] | [None, Some(place)] => (place, f.z),
        [None, None] => return *f,
    };
    let Some(z) = unit(z) else {
        return *f;
    };
    let foot = beside(place, z, dot(sub(f.o, place), z));
    Frame::new(foot, z, Some(f.x)).unwrap_or(*f)
}

/// Whether a face of a turned line goes to an end of it, `off` beside the place `foot` of
/// the axis: it has a corner there, or its boundaries go round the axis with the face on
/// this side of them. What a cut leaves below a tip has a boundary round either side. A
/// boundary that does not go round the axis and runs the other way leaves the rest of the
/// surface, with both its ends.
fn goes_to(
    face: &Face,
    edges: &[Edge],
    vertices: &[Vertex],
    (end, foot, off): (usize, V, f64),
) -> bool {
    let Surface::Revolution { curve, f, range } = &*face.surface else {
        return false;
    };
    let uses = || face.loops.iter().flatten();
    let mut corners = uses()
        .flat_map(|used| edges[used.edge].ends)
        .chain(face.points.iter().copied());
    if corners.any(|v| dist(vertices[v].p, foot) <= 2.0 * off + vertices[v].tol) {
        return true;
    }
    let turned: f64 = uses()
        .map(|used| {
            let turned = turned(&edges[used.edge], f);
            if used.forward { turned } else { -turned }
        })
        .sum();
    let rest = || {
        // The area inside, over the angle and the height along the axis.
        let inside: f64 = uses()
            .map(|used| {
                let inside = under(&edges[used.edge], f);
                if used.forward { inside } else { -inside }
            })
            .sum();
        let [low, high] = range.map(|v| f.local(curve.point(v))[2]);
        ((high > low) == face.same) == (inside > 0.0)
    };
    face.loops.is_empty()
        || (turned.abs() < 1e-3 && rest())
        || (turned.abs() > 0.5 * TAU && ((turned > 0.0) == face.same) == (end == 1))
}

/// How far an edge goes round the axis of a frame.
fn turned(edge: &Edge, f: &Frame) -> f64 {
    const STEPS: u8 = 64;
    let [from, to] = edge.range;
    let angle = |k: u8| {
        let part = f64::from(k) / f64::from(STEPS);
        let l = f.local(edge.curve.point(from + (to - from) * part));
        libm::atan2(l[1], l[0])
    };
    (0..STEPS)
        .map(|k| libm::remainder(angle(k + 1) - angle(k), TAU))
        .sum()
}

/// The integral of the height along the axis of a frame over the angle round it, along an
/// edge.
fn under(edge: &Edge, f: &Frame) -> f64 {
    const STEPS: u16 = 256;
    let [from, to] = edge.range;
    let at = |k: u16| {
        f.local(
            edge.curve
                .point(from + (to - from) * f64::from(k) / f64::from(STEPS)),
        )
    };
    (0..STEPS)
        .map(|k| {
            let [a, b] = [at(k), at(k + 1)];
            let went = libm::atan2(b[1], b[0]) - libm::atan2(a[1], a[0]);
            0.5 * (a[2] + b[2]) * libm::remainder(went, TAU)
        })
        .sum()
}

/// The places where a surface is one point.
fn poles(form: &SurfaceForm) -> Vec<[f64; 2]> {
    let at = form.limited().map(|[low, _]| low);
    let mut out = Vec::new();
    for (axis, poles) in form.poles(1e-7).into_iter().enumerate() {
        for pole in poles {
            let mut uv = at;
            uv[axis] = pole.at;
            out.push(uv);
        }
    }
    out
}

/// The edges of a face as it goes along them.
fn round_face(model: &Model, face: FaceId) -> impl Iterator<Item = CoedgeId> + '_ {
    let rows = model.face(face).loops.iter();
    rows.filter_map(|boundary| match model.loop_(*boundary) {
        Loop::Coedges(row) => Some(row.iter().copied()),
        Loop::Vertex(_) => None,
    })
    .flatten()
}

/// The place in the parameters of a face's surface at a share of the way along one of
/// its edges. `None` for an edge without ends of its own.
fn on_edge(
    model: &Model,
    form: &SurfaceForm,
    coedge: CoedgeId,
    share: f64,
    dec: &mut Decider,
) -> Result<Option<[f64; 2]>, Refusal> {
    let edge = model.coedge(coedge).edge;
    let (Some(range), Some(curve)) = (
        model.edge_range(edge),
        model.geom().curve_form(model.edge(edge).curve, dec)?,
    ) else {
        return Ok(None);
    };
    let [low, high] = range.each_ref().map(Rational::to_f64_nearest);
    let t = low + share * (high - low);
    if let Some(trace) = model.trace(coedge) {
        return trace.place([low, high], t, dec).map(Some);
    }
    let near = form.nearest(form.limited(), curve.point(t), None, || true);
    Ok(near.map(|near| near.at.uv))
}

/// The places at these shares of the way along each edge of a face.
fn along_edges<const N: usize>(
    model: &Model,
    face: FaceId,
    shares: [f64; N],
    dec: &mut Decider,
) -> Result<Vec<[[f64; 2]; N]>, Refusal> {
    let form = model.geom().surface_form(model.face(face).surface, dec)?;
    let mut out = Vec::new();
    'edges: for coedge in round_face(model, face) {
        let mut places = [[0.0; 2]; N];
        for (place, share) in places.iter_mut().zip(shares) {
            match on_edge(model, form, coedge, share, dec)? {
                Some(uv) => *place = uv,
                None => continue 'edges,
            }
        }
        out.push(places);
    }
    Ok(out)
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
    let mut clear = |uv: [f64; 2]| {
        let normal = form.normal(uv);
        let lean = normal.map(|own| dot(surface.foot(form.point(uv), None).normal, own));
        if let Some(lean) = lean.filter(|lean| lean.abs() > best.abs()) {
            best = lean;
        }
        best.abs() > 0.99
    };
    // The first clear place says it, and each one costs a search.
    let mut found = false;
    'edges: for coedge in round_face(model, face) {
        for share in [0.5, 0.21, 0.83] {
            if let Some(uv) = on_edge(model, form, coedge, share, dec)?
                && clear(uv)
            {
                found = true;
                break 'edges;
            }
        }
    }
    if !found {
        // One of the surface alone, for a face without edges.
        clear(form.limited().map(|[low, high]| low + 0.62 * (high - low)));
    }
    Ok((best.abs() > 0.5).then_some(best > 0.0))
}

/// Moves the borders of closed patches off their faces. A file may let a face
/// run across them, but a path on a patch stops at its borders.
///
/// A border stands on the seam of a face that has one. Otherwise it may stand where
/// no edge crosses it: in a gap between the edges, or at a corner that edges start
/// from, where a loop goes all the way round.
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
                let mut skipped = 0;
                for t in at {
                    catallax_numbers::tick();
                    let p = e.curve.point(t);
                    // At a pole the angle has no value, and what is read there would
                    // take an edge along the border for one across it. It is that of
                    // the place beside it.
                    if patch.poles().iter().any(|pole| dist(*pole, p) < 1e-6) {
                        match path.last() {
                            Some(last) => path.push(*last),
                            None => skipped += 1,
                        }
                        continue;
                    }
                    let x = face.surface.foot(p, None).uv[i];
                    path.push(match path.last() {
                        Some(last) => x + ((last - x) / turn).round() * turn,
                        None => x,
                    });
                }
                let first = path.first().copied().unwrap_or(from);
                path.splice(0..0, std::iter::repeat_n(first, skipped));
                paths.push(path);
            }
            // How many edges cross a border at `cut`, and how far the nearest
            // edge stays from it.
            let slack = 1e-6 * turn;
            let ends = |path: &[f64]| {
                [
                    path.iter().copied().fold(f64::INFINITY, f64::min),
                    path.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                ]
            };
            let across = |path: &[f64], cut: f64, slack: f64| {
                let [low, high] = ends(path);
                let first = cut + ((low - cut) / turn).ceil() * turn;
                (0..)
                    .map(|k| first + f64::from(k) * turn)
                    .take_while(|at| *at <= high)
                    .any(|at| at > low + slack && at < high - slack)
            };
            let read = |cut: f64| -> (usize, f64) {
                let mut crossed = 0;
                let mut clear = f64::INFINITY;
                for path in &paths {
                    catallax_numbers::tick();
                    crossed += usize::from(across(path, cut, slack));
                    clear = path
                        .iter()
                        .map(|x| ((x - cut) / turn - ((x - cut) / turn).round()).abs() * turn)
                        .fold(clear, f64::min);
                }
                (crossed, clear)
            };
            let into = |x: f64| from + (x - from).rem_euclid(turn);
            // A face that is cut open already has its seam at one value of this
            // parameter, as near as the file's tolerance lets it. The border goes
            // there: from anywhere else it would cut the face. Where a corner is loose,
            // an edge that ends at the seam may run past it by as much. It ends at the
            // border, or its path stops there. Only where another edge runs farther past
            // a seam that is beside the border does that go well clear of the seam, and
            // the edge is cut there.
            let near = 1e-3 * turn;
            let loose = |edge: usize| {
                let e = &edges[edge];
                let ends = e.range.into_iter().zip(e.ends);
                ends.map(|(t, v)| {
                    let p = e.curve.point(t);
                    let off = 2.0 * e.tol.max(dist(p, solid.vertices[v].p));
                    let (_, du, dv) = face.surface.at(face.surface.foot(p, None).uv);
                    off / norm(if i == 0 { du } else { dv }).max(f64::MIN_POSITIVE)
                })
                .fold(slack, f64::max)
                .min(near)
            };
            let seam = uses.iter().zip(&paths).find_map(|(edge, path)| {
                let [low, high] = ends(path);
                let twice = uses.iter().filter(|other| *other == edge).count() == 2;
                (twice && high - low <= near).then(|| (*edge, into(0.5 * (low + high)), high - low))
            });
            let apart = |a: f64, b: f64| ((a - b) / turn - ((a - b) / turn).round()).abs() * turn;
            let mut place = None;
            if let Some((edge, at, wide)) = seam {
                // Each of the two that meet at a corner may be loose there.
                let room = |other: usize| (loose(other) + loose(edge) + wide).min(near);
                let clear = |cut: f64| {
                    (uses.iter().zip(&paths))
                        .all(|(other, path)| *other == edge || !across(path, cut, room(*other)))
                };
                let crossed = |cut: f64| {
                    (uses.iter().zip(&paths))
                        .filter(|(other, path)| **other != edge && across(path, cut, slack))
                        .count()
                };
                // A file of few digits puts the seam beside the surface's own border.
                if apart(at, from) <= near && clear(from) {
                    if crossed(from) == 0 {
                        continue;
                    }
                    place = Some((edge, from, crossed(from)));
                } else if clear(at) {
                    place = Some((edge, at, crossed(at)));
                }
            } else if read(from).0 == 0 {
                continue;
            }
            // An edge that the face has on both sides of its border holds the border there:
            // from any other, one of the two sides would be past it.
            let aside = |x: &f64| (x - from) / turn - ((x - from) / turn).round();
            let along = |k: usize| paths[k].iter().all(|x| aside(x).abs() * turn <= slack);
            let held = (0..uses.len()).any(|k| uses[..k].contains(&uses[k]) && along(k));
            let mut all: Vec<f64> = paths.iter().flatten().map(|x| into(*x)).collect();
            all.sort_by(f64::total_cmp);
            let gaps = all.windows(2).map(|w| 0.5 * (w[0] + w[1]));
            let corners = paths.iter().map(|path| into(path[0]));
            let best = gaps
                .chain(corners)
                .filter(|cut| !held && seam.is_none_or(|(_, at, _)| apart(*cut, at) > near))
                .chain(held.then_some(from))
                .map(|cut| (read(cut), cut))
                .min_by(|a, b| a.0.0.cmp(&b.0.0).then(b.0.1.total_cmp(&a.0.1)))
                .map(|((crossed, _), cut)| (crossed, cut));
            let on_seam = place.map(|(edge, ..)| edge);
            let Some((crossed, cut)) = place.map(|(_, cut, crossed)| (crossed, cut)).or(best)
            else {
                continue;
            };
            let mut cuts: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
            let mut ended: Vec<(usize, usize, f64)> = Vec::new();
            if crossed > 0 {
                for (edge, path) in uses.iter().zip(&paths) {
                    if on_seam == Some(*edge) {
                        continue;
                    }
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
                        let ends = e.ends.map(|v| &solid.vertices[v]);
                        if ends.iter().any(|v| dist(v.p, p) <= ONE_PLACE) {
                            continue;
                        }
                        // What is past the border and all within the corner is no piece
                        // of its own, and may not stay past it either: no path in the
                        // parameters of the face goes over the border. The edge ends there.
                        let within = |k: usize| {
                            let loose = ONE_PLACE + ends[k].tol.max(e.tol);
                            let rest = [t.min(e.range[k]), t.max(e.range[k])];
                            let mut rest = e.curve.samples(rest).into_iter();
                            rest.all(|t| dist(e.curve.point(t), ends[k].p) <= loose)
                        };
                        match [0, 1].into_iter().find(|k| within(*k)) {
                            Some(end) => ended.push((*edge, end, t)),
                            // The path of the edge stops at the border.
                            None if on_seam.is_some() => {}
                            None => cuts.entry(*edge).or_default().push(t),
                        }
                    }
                }
            }
            if cut > from && cut < to {
                solid.faces[f].surface = Arc::new(Surface::Patch(patch.rolled(i, cut)));
            }
            for (edge, end, t) in ended {
                catallax_numbers::tick();
                end_at(&mut solid.edges[edge], end, t);
            }
            for (edge, places) in cuts {
                catallax_numbers::tick();
                let before = solid.edges.len();
                split(solid, edge, places);
                parents.extend((before..solid.edges.len()).map(|_| edge));
            }
        }
    }
    Ok(parents)
}

/// How near two places are one, in millimetres.
const ONE_PLACE: f64 = 1e-6;

/// Moves one end of an edge to another parameter. One that is a whole turn of a closed
/// curve starts where it ends, so both of its ends move, and a spline is stated from there.
fn end_at(edge: &mut Edge, end: usize, t: f64) {
    let by = t - edge.range[end];
    let long = edge.range[1] - edge.range[0];
    edge.range[end] = t;
    if edge.ends[0] != edge.ends[1] {
        return;
    }
    let same = |a: f64, b: f64| dist(edge.curve.point(a), edge.curve.point(b)) <= ONE_PLACE;
    let Curve::Spline(curve) = &*edge.curve else {
        if same(t, edge.range[1 - end] + by) {
            edge.range[1 - end] += by;
        }
        return;
    };
    let [low, high] = curve.domain();
    let turn = high - low;
    if !same(low, high) || (long - turn).abs() > rules::ONE_POINT * turn {
        return;
    }
    let start = low + (t - low).rem_euclid(turn);
    // Beside a knot it is that knot, so that no piece is too short to be one.
    let knots = curve.knots.iter().copied();
    let start = knots
        .filter(|knot| (knot - start).abs() <= 1e-3 * turn)
        .find(|knot| same(*knot, start))
        .unwrap_or(start);
    let curve = curve.rolled(start);
    edge.range = curve.domain();
    edge.curve = Arc::new(Curve::Spline(curve));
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

/// States every cone at the widest place of its face, by the half that the face is
/// on: the radius is above zero there. A cone has two halves, and a reader of its
/// form may start from either. One that opens slowly has its tip far away, and
/// places measured from there would lose their last digits. The normal is away from
/// the axis in every statement.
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
            .flat_map(|u| {
                let e = &edges[u.edge];
                [e.range[0], e.middle(), e.range[1]].map(|t| f.local(e.curve.point(t))[2])
            })
            .collect();
        let wide = |height: f64| r + slope * height;
        let Some(height) = heights
            .iter()
            .copied()
            .max_by(|a, b| wide(*a).abs().total_cmp(&wide(*b).abs()))
        else {
            continue;
        };
        let sign = if wide(height) < 0.0 { -1.0 } else { 1.0 };
        face.surface = Arc::new(Surface::Cone {
            f: Frame {
                o: beside(f.o, f.z, height),
                ..*f
            },
            r: sign * wide(height),
            slope: sign * slope,
        });
    }
}

/// Gives every cone's face that holds the tip a corner there. A body may leave it out:
/// the boundary goes round the axis once and nothing else says that the face goes on to
/// the tip. What moves the face has to know that it has one.
fn own_tips(solid: &mut Solid) {
    let Solid {
        vertices,
        edges,
        faces,
        ..
    } = solid;
    for face in faces {
        let Surface::Cone { f, r, slope } = &*face.surface else {
            continue;
        };
        let tip = beside(f.o, f.z, -r / slope);
        let mut round = 0.0;
        let mut at_tip = !face.points.is_empty();
        for u in face.loops.iter().flatten() {
            let e = &edges[u.edge];
            at_tip |=
                (e.ends.iter()).any(|v| norm(sub(vertices[*v].p, tip)) <= 1e-6 + vertices[*v].tol);
            let turned = turned(e, f);
            round += if u.forward { turned } else { -turned };
        }
        if !at_tip && round.abs() > 0.5 * TAU {
            vertices.push(Vertex { p: tip, tol: 0.0 });
            face.points.push(vertices.len() - 1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An offset of what is swept is swept from the offset of its profile, however wide:
    /// as a surface this one, from public part 00000997, took too many pieces.
    #[test]
    fn an_offset_of_a_swept_spline_is_swept() {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.6, 1.0, 1.0, 1.0, 1.0];
        let profile = [
            [300.0, 0.0, 0.0],
            [297.0, 0.0, 9.0],
            [306.0, 0.0, 21.0],
            [291.0, 0.0, 34.0],
            [303.0, 0.0, 48.0],
            [299.0, 0.0, 60.0],
        ];
        let strand =
            binary64::Strand::new(3, knots, profile.map(|[x, y, z]| [x, y, z, 1.0]).into());
        let curve = CurveForm::Spline(strand.unwrap(), None);
        let about = binary64::Frame {
            o: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            z: [0.0, 0.0, 1.0],
        };
        let mut place = Bounds::EMPTY;
        place.take([-310.0, -310.0, -5.0]);
        place.take([310.0, 310.0, 65.0]);
        let turned = SurfaceForm::Revolved(curve.clone(), about, None);
        let pushed = SurfaceForm::Extruded(curve, [0.0, 1.0, 0.0]);
        for (basis, revolved) in [(turned, true), (pushed, false)] {
            for by in [2.5, -2.5] {
                let form = SurfaceForm::Offset(Box::new(basis.clone()), by);
                let taken = surface_of(&form, &place, None, None, &[]).expect("a surface");
                assert!(taken.fitted);
                assert_eq!(
                    matches!(taken.shape, Surface::Revolution { .. }),
                    revolved,
                    "{by}"
                );
                for uv in [[0.02, 0.01], [0.41, 0.37], [0.77, 0.6], [0.93, 0.98]] {
                    let p = form.point(uv);
                    let off = taken.shape.foot(p, None).signed;
                    assert!(off.abs() < fitted::FIT, "{by} {uv:?}: {off:e}");
                }
            }
        }
    }
}
