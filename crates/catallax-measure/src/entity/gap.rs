//! Exact minimum distance between two trimmed entities by strata.
//!
//! A closed face is the union of its open interior, its open boundary edges
//! and its vertices; an edge is its open interior and its vertices. The
//! minimum over two entities is attained on some pair of strata, at a pair of
//! points where the distance restricted to those strata is stationary. Each
//! stratum lies on an analytic carrier at a constant offset from a core (see
//! [`super::critical`]), so every stationary pair is a core stationary pair
//! moved by the offsets along a common normal. Every such pair admitted by
//! both closed trims is a witness; the least admitted value over all strata is
//! the minimum.
//!
//! Strata pairs whose box separation cannot beat the best witness are skipped.
//! When the best witness attains the carriers' own lower bound
//! `max(0, core distance - offsets)`, every other stratum is skipped. A stratum
//! pair without a closed form that cannot be skipped refuses
//! `measure.distance-uncovered`.
//!
//! One-parameter sets of stationary pairs share one value and are probed at
//! exact dyadic positions. A missed admitted member is harmless: the admitted
//! part of such a set is closed and, unless it is the whole set, ends on a
//! lower stratum, where the same value is stationary again.
//!
//! Between two whole solids the search in space ([`super::nearest`]) bounds the
//! distance and names the strata that may attain it. The closed forms then
//! only turn that range into an exact number (see [`solids`]).

use super::critical::Core;
use super::critical::{CorePair, Critical, Dirs, Family, critical};
use super::nearest::{self, Depth, Nearest, What};
use super::{EdgeCurve, PairEntity, edge_curve, enclose, face_surface, root, sign, unit, zero};
use crate::{Accuracy, Enclosure, Fit, distance::PreparedFace};
use catallax_boolean::Containment;
use catallax_numbers::{
    Answer, Answered, Ball, Decider, Interval, MarkLog, Outcome, Rational, Real, Refusal, Sign,
};
use catallax_shapes::{Point3, Surface, Vector3, distance::Finite};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense, VertexId};
use std::collections::{BTreeMap, btree_map::Entry};

/// Dyadic probe levels along a slid family: at most 31 positions.
const SLIDE_LEVELS: u32 = 4;
/// Dyadic probe levels per quadrant of a turned family: at most 32 positions.
const TURN_LEVELS: u32 = 3;
/// Levels of each factor when a family both slides and turns.
const PRODUCT_LEVELS: u32 = 2;
const BOX_BITS: u32 = 64;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Face(FaceId),
    Edge(EdgeId),
    Vertex(VertexId),
}

/// Exact membership of a carrier point in a closed stratum.
enum Member {
    /// A closed surface face, a full circle edge or a vertex.
    Whole,
    Finite(Finite),
    Trim(FaceId),
    Segment(Point3, Point3),
    /// The counter-clockwise arc about `normal` from `from` to `to`.
    Arc {
        centre: Point3,
        normal: Vector3,
        from: Point3,
        to: Point3,
    },
}

struct Stratum {
    kind: Kind,
    /// `None` when the curve has no closed form here.
    core: Option<Core>,
    offset: Option<Real>,
    member: Member,
    extent: Option<[Ball; 3]>,
}

struct Scratch<'a> {
    model: &'a Model,
    copy: Option<Model>,
}

impl Scratch<'_> {
    fn contains(&mut self, face: FaceId, p: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        let model = self.copy.get_or_insert_with(|| self.model.clone());
        catallax_boolean::face_contains(model, face, p, dec)
    }
}

/// Half-plane class of `v` relative to the arc start `a`: 0 at angle zero,
/// 1 on the counter-clockwise side, 2 opposite, 3 on the clockwise side.
fn class(a: &Vector3, v: &Vector3, normal: &Vector3, dec: &mut Decider) -> Result<u8, Refusal> {
    Ok(match sign(&normal.dot(&a.cross(v)), dec)? {
        Sign::Positive => 1,
        Sign::Negative => 3,
        Sign::Zero => {
            if sign(&a.dot(v), dec)? == Sign::Positive {
                0
            } else {
                2
            }
        }
    })
}

impl Member {
    fn contains(
        &self,
        p: &Point3,
        scratch: &mut Scratch,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        match self {
            Member::Whole => Ok(true),
            Member::Finite(finite) => finite.contains_carrier_point(p, dec),
            Member::Trim(face) => scratch.contains(*face, p, dec),
            Member::Segment(a, b) => {
                let d = b.minus(a);
                let t = p.minus(a).dot(&d);
                Ok(sign(&t, dec)? != Sign::Negative
                    && sign(&(&t - &d.norm_squared()), dec)? != Sign::Positive)
            }
            Member::Arc {
                centre,
                normal,
                from,
                to,
            } => {
                let a = from.minus(centre);
                let x = p.minus(centre);
                let b = to.minus(centre);
                let (cx, cb) = (class(&a, &x, normal, dec)?, class(&a, &b, normal, dec)?);
                Ok(match cx.cmp(&cb) {
                    std::cmp::Ordering::Less => true,
                    std::cmp::Ordering::Greater => false,
                    std::cmp::Ordering::Equal => {
                        cx % 2 == 0 || sign(&normal.dot(&x.cross(&b)), dec)? != Sign::Negative
                    }
                })
            }
        }
    }
}

fn point_extent(p: &Point3, dec: &mut Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_budgeted_at(&p.x, BOX_BITS)?,
        dec.enclose_budgeted_at(&p.y, BOX_BITS)?,
        dec.enclose_budgeted_at(&p.z, BOX_BITS)?,
    ])
}

fn face_stratum(model: &Model, face: FaceId, dec: &mut Decider) -> Result<Stratum, Refusal> {
    let (core, offset) = match face_surface(model, face)? {
        Surface::Plane(s) => (
            Core::Plane {
                origin: s.origin.clone(),
                normal: unit(&s.normal),
            },
            None,
        ),
        Surface::Cylinder(s) => (
            Core::Line {
                origin: s.origin.clone(),
                dir: unit(&s.axis),
            },
            Some(root(&s.radius_sq)),
        ),
        Surface::Cone(s) => (
            Core::Cone {
                apex: s.apex.clone(),
                axis: unit(&s.axis),
                slope: s.slope.clone(),
            },
            None,
        ),
        Surface::Sphere(s) => (Core::Point(s.center.clone()), Some(s.radius.clone())),
        Surface::Torus(s) => (
            Core::Circle {
                centre: s.center.clone(),
                normal: unit(&s.axis),
                radius: s.major.clone(),
                reference: unit(&s.ref_dir),
            },
            Some(s.minor.clone()),
        ),
        _ => unreachable!("face_surface admits only analytic carriers"),
    };
    let member = if model.face(face).loops.is_empty() {
        Member::Whole
    } else if let Some(finite) = PreparedFace::recognize(model, face, dec)? {
        Member::Finite(finite)
    } else {
        Member::Trim(face)
    };
    let bounds = crate::face_bounding_box(
        model,
        face,
        &Accuracy {
            relative: Rational::zero(),
            absolute: Rational::from_ratio(1, 1_000_000).unwrap(),
        },
        dec,
    )?;
    let extent = bounds.marks.is_empty().then(|| {
        std::array::from_fn(|i| {
            Ball::from_rational(&bounds.value.min[i], BOX_BITS)
                .hull(&Ball::from_rational(&bounds.value.max[i], BOX_BITS))
        })
    });
    Ok(Stratum {
        kind: Kind::Face(face),
        core: Some(core),
        offset,
        member,
        extent,
    })
}

/// `within` is the proven box of a face whose closure holds the edge. An edge
/// without a line or circle form, such as the ellipse where two fillet
/// cylinders meet in a mitre, keeps that box, so a pair far from the minimum
/// is set aside and a near one keeps a positive lower bound.
fn edge_stratum(
    model: &Model,
    edge: EdgeId,
    within: Option<&[Ball; 3]>,
    dec: &mut Decider,
) -> Result<Stratum, Refusal> {
    let unknown = Stratum {
        kind: Kind::Edge(edge),
        core: None,
        offset: None,
        member: Member::Whole,
        extent: within.cloned(),
    };
    let Ok(curve) = edge_curve(model, edge, dec) else {
        return Ok(unknown);
    };
    Ok(match curve {
        EdgeCurve::Segment(a, b) => {
            let (ea, eb) = (point_extent(&a, dec)?, point_extent(&b, dec)?);
            Stratum {
                kind: Kind::Edge(edge),
                core: Some(Core::Line {
                    origin: a.clone(),
                    dir: unit(&b.minus(&a)),
                }),
                offset: None,
                member: Member::Segment(a, b),
                extent: Some(std::array::from_fn(|i| ea[i].hull(&eb[i]))),
            }
        }
        EdgeCurve::Circle {
            center,
            normal,
            radius_sq,
            ref_dir,
        } => {
            let normal = unit(&normal);
            let radius = root(&radius_sq);
            let e = model.edge(edge);
            let member = match (e.start, e.end) {
                (Some(s), Some(t)) if s != t => {
                    let at = |v: VertexId| model.geom().position(model.vertex(v).point);
                    let (from, to) = if e.sense == Sense::Same {
                        (at(s), at(t))
                    } else {
                        (at(t), at(s))
                    };
                    Member::Arc {
                        centre: center.clone(),
                        normal: normal.clone(),
                        from,
                        to,
                    }
                }
                _ => Member::Whole,
            };
            let centre = point_extent(&center, dec)?;
            let n = [&normal.x, &normal.y, &normal.z];
            let mut extent = centre;
            for i in 0..3 {
                let half = &radius * &(Real::one() - n[i].square()).sqrt();
                let half = dec.enclose_budgeted_at(&half, BOX_BITS)?;
                extent[i] = (&extent[i] - &half).hull(&(&extent[i] + &half));
            }
            Stratum {
                kind: Kind::Edge(edge),
                core: Some(Core::Circle {
                    centre: center.clone(),
                    normal,
                    radius,
                    reference: unit(&ref_dir),
                }),
                offset: None,
                member,
                extent: Some(extent),
            }
        }
    })
}

fn vertex_stratum(model: &Model, vertex: VertexId, dec: &mut Decider) -> Result<Stratum, Refusal> {
    let p = model.geom().position(model.vertex(vertex).point);
    Ok(Stratum {
        kind: Kind::Vertex(vertex),
        extent: Some(point_extent(&p, dec)?),
        core: Some(Core::Point(p)),
        offset: None,
        member: Member::Whole,
    })
}

/// The entity's own stratum first, then its edges and vertices.
fn strata(model: &Model, entity: PairEntity, dec: &mut Decider) -> Result<Vec<Stratum>, Refusal> {
    let mut out = Vec::new();
    let mut edges = Vec::new();
    let mut vertices = Vec::new();
    let add_edge = |e: EdgeId, edges: &mut Vec<EdgeId>, vertices: &mut Vec<VertexId>| {
        if !edges.contains(&e) {
            edges.push(e);
        }
        for v in [model.edge(e).start, model.edge(e).end]
            .into_iter()
            .flatten()
        {
            if !vertices.contains(&v) {
                vertices.push(v);
            }
        }
    };
    match entity {
        PairEntity::Face(face) => {
            out.push(face_stratum(model, face, dec)?);
            for lp in &model.face(face).loops {
                match model.loop_(*lp) {
                    Loop::Vertex(v) => {
                        if !vertices.contains(v) {
                            vertices.push(*v);
                        }
                    }
                    Loop::Coedges(cs) => {
                        for c in cs {
                            add_edge(model.coedge(*c).edge, &mut edges, &mut vertices);
                        }
                    }
                }
            }
        }
        PairEntity::Edge(edge) => {
            edge_curve(model, edge, dec)?;
            add_edge(edge, &mut edges, &mut vertices);
        }
    }
    // A face's edges lie in its closure, so its box holds each of them.
    let within = match entity {
        PairEntity::Face(_) => out[0].extent.clone(),
        PairEntity::Edge(_) => None,
    };
    for e in edges {
        out.push(edge_stratum(model, e, within.as_ref(), dec)?);
    }
    for v in vertices {
        out.push(vertex_stratum(model, v, dec)?);
    }
    Ok(out)
}

fn uncovered(detail: String) -> Refusal {
    Refusal::new("measure.distance-uncovered", detail)
}

/// A lower bound on the distance between two boxes.
fn separation(a: &[Ball; 3], b: &[Ball; 3]) -> Rational {
    let mut sum = Rational::zero();
    for i in 0..3 {
        let gap = (a[i].lo() - b[i].hi())
            .max(b[i].lo() - a[i].hi())
            .max(Rational::zero());
        sum = sum + &gap * &gap;
    }
    Ball::from_rational(&sum, BOX_BITS)
        .sqrt()
        .map_or(Rational::zero(), |r| r.lo().max(Rational::zero()))
}

/// One way to offset a core pair onto both carriers.
#[derive(Clone)]
struct Combo {
    /// Explicit unit direction for meeting cores; `None` derives it from the pair.
    u: Option<Vector3>,
    sx: i64,
    sy: i64,
    value: Real,
    lo: Rational,
}

struct Best {
    value: Real,
    hi: Rational,
    lo: Rational,
}

struct Search<'s, 'a> {
    scratch: &'s mut Scratch<'a>,
    best: Option<Best>,
    /// An upper bound already attained by another pair of entities. A pair
    /// that cannot come below it cannot lower the minimum.
    cutoff: Option<Rational>,
}

fn signs(offset: &Option<Real>) -> &'static [i64] {
    if offset.is_some() { &[1, -1] } else { &[0] }
}

fn scaled_offset(offset: &Option<Real>, s: i64) -> Real {
    offset
        .as_ref()
        .map_or_else(Real::zero, |r| r * &Real::from_i64(s))
}

/// Rotates `v` by the exact angle `(c, s)` about the unit `axis`.
fn rotate(v: &Vector3, axis: &Vector3, c: &Rational, s: &Rational) -> Vector3 {
    let (c, s) = (Real::from(c.clone()), Real::from(s.clone()));
    let along = axis.scaled(&(&axis.dot(v) * &(Real::one() - c.clone())));
    v.scaled(&c).plus(&axis.cross(v).scaled(&s)).plus(&along)
}

/// Exact rational points of the unit circle, coarsest first, all quadrants.
fn turns(levels: u32) -> Vec<(Rational, Rational)> {
    let mut ts = vec![Rational::zero()];
    for level in 1..=levels {
        let count = 1i64 << level;
        for k in (1..count).step_by(2) {
            ts.push(Rational::from_ratio(k, count).unwrap());
        }
    }
    let mut out = Vec::new();
    for t in ts {
        let d = Rational::one() + &t * &t;
        let c = &(Rational::one() - &t * &t) / &d;
        let s = &(&t * &Rational::from_i64(2)) / &d;
        out.push((c.clone(), s.clone()));
        out.push((-&s, c.clone()));
        out.push((-&c, -&s));
        out.push((s, -c));
    }
    out
}

/// Dyadic midpoints of `[lo, hi]`, coarsest first.
fn slides(lo: &Rational, hi: &Rational, levels: u32) -> Vec<Rational> {
    let mut out = Vec::new();
    for level in 0..=levels {
        let count = 1i64 << level;
        for m in 0..count {
            out.push(lo + &(&(hi - lo) * &Rational::from_ratio(2 * m + 1, 2 * count).unwrap()));
        }
    }
    out
}

/// Parameters `t` with `p + t d` possibly inside `extent`, conservatively.
fn slide_range(
    p: &Point3,
    d: &Vector3,
    extent: &[Ball; 3],
    dec: &mut Decider,
) -> Result<Option<(Rational, Rational)>, Refusal> {
    let p = point_extent(p, dec)?;
    let d = [
        dec.enclose_budgeted_at(&d.x, BOX_BITS)?,
        dec.enclose_budgeted_at(&d.y, BOX_BITS)?,
        dec.enclose_budgeted_at(&d.z, BOX_BITS)?,
    ];
    let mut range: Option<(Rational, Rational)> = None;
    for i in 0..3 {
        if d[i].contains_zero() {
            continue;
        }
        let a = (&Ball::from_rational(&extent[i].lo(), BOX_BITS) - &p[i]).checked_div(&d[i]);
        let b = (&Ball::from_rational(&extent[i].hi(), BOX_BITS) - &p[i]).checked_div(&d[i]);
        let (Some(a), Some(b)) = (a, b) else { continue };
        let lo = a.lo().min(b.lo());
        let hi = a.hi().max(b.hi());
        range = Some(match range {
            None => (lo, hi),
            Some((l, h)) => (l.max(lo), h.min(hi)),
        });
    }
    Ok(range.filter(|(lo, hi)| lo <= hi))
}

impl Search<'_, '_> {
    /// The least upper bound attained so far, here or by another entity pair.
    fn bound(&self) -> Option<&Rational> {
        match (self.best.as_ref().map(|b| &b.hi), self.cutoff.as_ref()) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        }
    }

    /// Visits every pair of strata and returns the index pairs without a
    /// closed form.
    fn visit(
        &mut self,
        sa: &[Stratum],
        sb: &[Stratum],
        dec: &mut Decider,
    ) -> Result<Vec<(usize, usize)>, Refusal> {
        let mut deferred = Vec::new();
        'strata: for (i, x) in sa.iter().enumerate() {
            for (j, y) in sb.iter().enumerate() {
                dec.check_deadline()?;
                let top = i == 0 && j == 0;
                if !top && skip(self, x, y) {
                    continue;
                }
                let found = match (&x.core, &y.core) {
                    (Some(cx), Some(cy)) => critical(cx, cy, dec)?,
                    _ => None,
                };
                let Some(found) = found else {
                    if !parallel_faces(x, y, dec)? {
                        deferred.push((i, j));
                    }
                    continue;
                };
                if !self.strata_pair(x, y, &found, dec)? {
                    deferred.push((i, j));
                    continue;
                }
                // Every stratum lies on the carriers, so attaining their lower
                // bound ends the search.
                if top
                    && let Some(best) = &self.best
                    && zero(&(&best.value - &floor(x, y, &found, dec)?), dec)?
                {
                    break 'strata;
                }
            }
        }
        Ok(deferred)
    }

    /// The ways to offset `pair` onto both carriers, or `None` when the common
    /// normals form a two-dimensional set.
    fn combos(
        &self,
        x: &Stratum,
        y: &Stratum,
        pair: &CorePair,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Combo>>, Refusal> {
        let make = |u, sx, sy, dec: &mut Decider| -> Result<Combo, Refusal> {
            let v = &(&pair.dist - &scaled_offset(&x.offset, sx)) - &scaled_offset(&y.offset, sy);
            let value = if sign(&v, dec)? == Sign::Negative {
                -v
            } else {
                v
            };
            let lo = dec.enclose_budgeted_at(&value, BOX_BITS)?.lo();
            Ok(Combo {
                u,
                sx,
                sy,
                value,
                lo,
            })
        };
        if x.offset.is_none() && y.offset.is_none() {
            return Ok(Some(vec![make(None, 0, 0, dec)?]));
        }
        let us: Vec<Option<Vector3>> = match &pair.dirs {
            Dirs::Along => vec![None],
            Dirs::Fixed(list) => list.iter().cloned().map(Some).collect(),
            Dirs::All => return Ok(None),
        };
        let mut out = Vec::new();
        for u in us {
            for &sx in signs(&x.offset) {
                for &sy in signs(&y.offset) {
                    out.push(make(u.clone(), sx, sy, dec)?);
                }
            }
        }
        out.sort_by(|a, b| a.lo.cmp(&b.lo));
        Ok(Some(out))
    }

    fn may_improve(&self, combo: &Combo) -> bool {
        self.bound().is_none_or(|b| combo.lo < *b)
    }

    /// Offers the offset points of `pair`; true when both trims admit them.
    fn offer(
        &mut self,
        x: &Stratum,
        y: &Stratum,
        pair: &CorePair,
        combo: &Combo,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let u = match &combo.u {
            Some(u) => u.clone(),
            None if x.offset.is_none() && y.offset.is_none() => Vector3::zero(),
            None => pair
                .b
                .minus(&pair.a)
                .scaled(&(Real::one() / pair.dist.clone())),
        };
        let p = pair.a.plus(&u.scaled(&scaled_offset(&x.offset, combo.sx)));
        let q = pair.b.plus(&u.scaled(&scaled_offset(&y.offset, -combo.sy)));
        if !x.member.contains(&p, self.scratch, dec)?
            || !y.member.contains(&q, self.scratch, dec)?
        {
            return Ok(false);
        }
        self.consider(&combo.value, dec)?;
        Ok(true)
    }

    fn consider(&mut self, value: &Real, dec: &mut Decider) -> Result<(), Refusal> {
        let ball = dec.enclose_budgeted_at(value, 128)?;
        let better = match &self.best {
            None => true,
            Some(best) if ball.hi() < best.lo => true,
            Some(best) if ball.lo() > best.hi => false,
            Some(best) => sign(&(value - &best.value), dec)? == Sign::Negative,
        };
        if better {
            self.best = Some(Best {
                value: value.clone(),
                lo: ball.lo(),
                hi: ball.hi(),
            });
        }
        Ok(())
    }

    /// Offers every stationary pair of two strata. False when no closed form exists.
    fn strata_pair(
        &mut self,
        x: &Stratum,
        y: &Stratum,
        critical_pairs: &Critical,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        for pair in &critical_pairs.pairs {
            let Some(combos) = self.combos(x, y, pair, dec)? else {
                return Ok(false);
            };
            for combo in combos {
                if self.may_improve(&combo) {
                    self.offer(x, y, pair, &combo, dec)?;
                }
            }
        }
        for family in &critical_pairs.families {
            if !self.probe(x, y, family, dec)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn probe(
        &mut self,
        x: &Stratum,
        y: &Stratum,
        family: &Family,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Some(mut combos) = self.combos(x, y, &family.pair, dec)? else {
            return Ok(false);
        };
        combos.retain(|c| self.may_improve(c));
        if combos.is_empty() {
            return Ok(true);
        }
        let levels = |own| {
            if family.slide.is_some() && family.turn.is_some() {
                PRODUCT_LEVELS
            } else {
                own
            }
        };
        let offsets = match &family.slide {
            None => vec![None],
            Some(d) => {
                let (Some(ex), Some(ey)) = (&x.extent, &y.extent) else {
                    return Ok(true);
                };
                let (Some(rx), Some(ry)) = (
                    slide_range(&family.pair.a, d, ex, dec)?,
                    slide_range(&family.pair.b, d, ey, dec)?,
                ) else {
                    return Ok(true);
                };
                let (lo, hi) = (rx.0.max(ry.0), rx.1.min(ry.1));
                if lo > hi {
                    return Ok(true);
                }
                slides(&lo, &hi, levels(SLIDE_LEVELS))
                    .into_iter()
                    .map(Some)
                    .collect()
            }
        };
        let angles = match &family.turn {
            None => vec![None],
            Some(_) => turns(levels(TURN_LEVELS)).into_iter().map(Some).collect(),
        };
        for t in &offsets {
            for angle in &angles {
                dec.check_deadline()?;
                let mut pair = family.pair.clone();
                let mut combos_here = combos.clone();
                if let (Some(t), Some(d)) = (t, &family.slide) {
                    let shift = d.scaled(&Real::from(t.clone()));
                    pair.a = pair.a.plus(&shift);
                    pair.b = pair.b.plus(&shift);
                }
                if let (Some((c, s)), Some((centre, axis))) = (angle, &family.turn) {
                    let turn = |p: &Point3| centre.plus(&rotate(&p.minus(centre), axis, c, s));
                    pair.a = turn(&pair.a);
                    pair.b = turn(&pair.b);
                    for combo in &mut combos_here {
                        if let Some(u) = &combo.u {
                            combo.u = Some(rotate(u, axis, c, s));
                        }
                    }
                }
                let mut admitted = Vec::new();
                for (i, combo) in combos_here.iter().enumerate() {
                    if self.may_improve(combo) && self.offer(x, y, &pair, combo, dec)? {
                        admitted.push(i);
                    }
                }
                let mut i = 0;
                combos.retain(|_| {
                    let keep = !admitted.contains(&i);
                    i += 1;
                    keep
                });
                combos.retain(|c| self.may_improve(c));
                if combos.is_empty() {
                    return Ok(true);
                }
            }
        }
        Ok(true)
    }
}

/// The carriers' lower bound `max(0, least core distance - offsets)`, or zero
/// when either core is a cone.
fn floor(
    x: &Stratum,
    y: &Stratum,
    critical_pairs: &Critical,
    dec: &mut Decider,
) -> Result<Real, Refusal> {
    let (Some(cx), Some(cy)) = (&x.core, &y.core) else {
        return Ok(Real::zero());
    };
    if cx.is_cone() || cy.is_cone() {
        return Ok(Real::zero());
    }
    let dists = critical_pairs
        .pairs
        .iter()
        .chain(critical_pairs.families.iter().map(|f| &f.pair))
        .map(|p| p.dist.clone());
    let mut least: Option<(Real, Rational)> = None;
    for d in dists {
        let lo = dec.enclose_budgeted_at(&d, BOX_BITS)?.lo();
        least = Some(match least {
            None => (d, lo),
            Some((m, mlo)) => {
                if sign(&(&d - &m), dec)? == Sign::Negative {
                    (d, lo)
                } else {
                    (m, mlo)
                }
            }
        });
    }
    let Some((least, _)) = least else {
        return Ok(Real::zero());
    };
    let value = &(&least - &scaled_offset(&x.offset, 1)) - &scaled_offset(&y.offset, 1);
    Ok(if sign(&value, dec)? == Sign::Positive {
        value
    } else {
        Real::zero()
    })
}

/// Parallel planar faces keep the planar witness search. Faces without exact
/// rational frames, or without a witness, are left to the strata search, where
/// their edges and vertices attain the same minimum (see [`parallel_faces`]).
/// With `general`, a witness search that finds nothing first falls back to the
/// general trimmed search, as single entity pairs always have.
fn parallel_planes(
    model: &Model,
    a: FaceId,
    b: FaceId,
    general: bool,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Option<Answered<Enclosure>>, Refusal> {
    let (Surface::Plane(p), Surface::Plane(q)) = (face_surface(model, a)?, face_surface(model, b)?)
    else {
        return Ok(None);
    };
    if !zero(&p.normal.cross(&q.normal).norm_squared(), dec)? {
        return Ok(None);
    }
    if [&p.origin, &q.origin]
        .iter()
        .any(|o| o.as_rational().is_none())
        || [&p.normal, &q.normal]
            .iter()
            .any(|n| n.as_rational().is_none())
    {
        return Ok(None);
    }
    let width = if accuracy.absolute.sign() == Sign::Positive {
        accuracy.absolute.clone()
    } else {
        Rational::parse("1e-30").unwrap()
    };
    let options = catallax_shapes::distance::Options {
        width,
        ..Default::default()
    };
    let mut copy = model.clone();
    let pa = PreparedFace::new(&copy, a, dec)?;
    let pb = PreparedFace::new(&copy, b, dec)?;
    let bounds = if general {
        pa.parallel_face_to_face(&pb, &mut copy, &options, dec)?
    } else {
        match pa.parallel_witness(&pb, &mut copy, &options, dec)? {
            Some(bounds) => bounds,
            None => return Ok(None),
        }
    };
    let Some(upper) = bounds.upper else {
        return Ok(None);
    };
    let enclosure = Enclosure {
        lo: bounds.lower,
        hi: upper,
    };
    let mut marks = MarkLog::new();
    accuracy.mark(&mut marks, &[&enclosure], "minimum distance");
    Ok(Some(Ok(Answer::with_marks(enclosure, marks))))
}

pub(super) fn minimum(
    model: &Model,
    a: PairEntity,
    b: PairEntity,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    let sa = strata(model, a, dec)?;
    let sb = strata(model, b, dec)?;
    // Entities sharing an edge or vertex touch there.
    if sa.iter().any(|x| sb.iter().any(|y| x.kind == y.kind)) {
        return Ok(Answer::exact(Enclosure::exact(Rational::zero())));
    }
    if let (PairEntity::Face(fa), PairEntity::Face(fb)) = (a, b)
        && let Some(answer) = parallel_planes(model, fa, fb, true, accuracy, dec)?
    {
        return answer;
    }
    let mut scratch = Scratch { model, copy: None };
    let mut search = Search {
        scratch: &mut scratch,
        best: None,
        cutoff: None,
    };
    let deferred = search.visit(&sa, &sb, dec)?;
    if let Some((x, y)) = deferred
        .into_iter()
        .map(|(i, j)| (&sa[i], &sb[j]))
        .find(|(x, y)| !skip(&search, x, y))
    {
        return Err(uncovered(format!(
            "no closed form between {:?} and {:?} on {a:?} and {b:?}",
            x.kind, y.kind
        )));
    }
    let Some(best) = search.best else {
        return Err(uncovered(format!(
            "no stationary pair of {a:?} and {b:?} lies on both"
        )));
    };
    enclose(&best.value, accuracy, "minimum distance", dec)
}

/// Whether the strata's boxes are at least as far apart as the best witness.
fn skip(search: &Search, x: &Stratum, y: &Stratum) -> bool {
    let (Some(bound), Some(ex), Some(ey)) = (search.bound(), &x.extent, &y.extent) else {
        return false;
    };
    separation(ex, ey) >= *bound
}

/// Whether `x` and `y` are two parallel planar faces. Their stationary pairs
/// form a two-parameter family with no closed form, but none is needed: the
/// pairs at the plane gap form a closed region of the overlap of the two
/// projected faces, and a boundary point of that region lies on an edge or a
/// vertex of one face. The same minimum is then stationary on that lower
/// stratum, which the search visits with the faces' own edges and vertices.
fn parallel_faces(x: &Stratum, y: &Stratum, dec: &mut Decider) -> Result<bool, Refusal> {
    match (x.kind, y.kind, &x.core, &y.core) {
        (
            Kind::Face(_),
            Kind::Face(_),
            Some(Core::Plane { normal: n1, .. }),
            Some(Core::Plane { normal: n2, .. }),
        ) => zero(&n1.cross(n2).norm_squared(), dec),
        _ => Ok(false),
    }
}

/// A face or an edge without a core, in the proven box of a face that holds it.
fn boxed(model: &Model, kind: Kind, within: FaceId, dec: &mut Decider) -> Stratum {
    let accuracy = Accuracy {
        relative: Rational::zero(),
        absolute: Rational::from_ratio(1, 1_000_000).expect("nonzero"),
    };
    let bounds = crate::face_bounding_box(model, within, &accuracy, dec);
    let extent = bounds.ok().filter(|b| b.marks.is_empty()).map(|b| {
        std::array::from_fn(|i| {
            Ball::from_rational(&b.value.min[i], BOX_BITS)
                .hull(&Ball::from_rational(&b.value.max[i], BOX_BITS))
        })
    });
    Stratum {
        kind,
        core: None,
        offset: None,
        member: Member::Whole,
        extent,
    }
}

/// The strata of one thing the search in space names: an edge has its ends. A
/// carrier or a curve without a closed form keeps a box alone.
fn strata_at(model: &Model, what: What, dec: &mut Decider) -> Result<Vec<Stratum>, Refusal> {
    match what {
        What::Face(face) => match face_stratum(model, face, dec) {
            Err(refusal) if refusal.code == "measure.unsupported-surface" => {
                Ok(vec![boxed(model, Kind::Face(face), face, dec)])
            }
            stratum => Ok(vec![stratum?]),
        },
        What::Vertex(vertex) => Ok(vec![vertex_stratum(model, vertex, dec)?]),
        What::Edge(edge) => {
            let mut own = edge_stratum(model, edge, None, dec)?;
            if own.core.is_none()
                && let Some(&coedge) = model.coedges_of_edge(edge).first()
                && let Some((_, face)) = model.owner_of_coedge(coedge)
            {
                own = boxed(model, own.kind, face, dec);
            }
            let mut out = vec![own];
            let ends = [model.edge(edge).start, model.edge(edge).end];
            for vertex in ends.into_iter().flatten() {
                if !out.iter().any(|s| s.kind == Kind::Vertex(vertex)) {
                    out.push(vertex_stratum(model, vertex, dec)?);
                }
            }
            Ok(out)
        }
    }
}

/// The exact least distance where the closed forms cover every pair of strata
/// that may attain it, and otherwise the least exact distance they find.
fn closed_forms(
    model: &Model,
    found: &Nearest,
    tight: bool,
    dec: &mut Decider,
) -> Result<Option<(Real, bool)>, Refusal> {
    let Some(open) = &found.open else {
        return Ok(None);
    };
    // Two faces give the value that their edges often share with them.
    let face = |what: &What| usize::from(!matches!(what, What::Face(_)));
    let first = found.at.iter().map(|(what, _)| *what);
    let mut pairs: Vec<[What; 2]> = first.chain(open.iter().copied()).collect();
    pairs.sort_by_key(|[a, b]| face(a) + face(b));
    let mut plain = false;
    let mut scratch = Scratch { model, copy: None };
    let mut search = Search {
        scratch: &mut scratch,
        best: None,
        // A little more than the upper end, which an exact value may equal.
        cutoff: Rational::from_f64_exact(found.hi.next_up()),
    };
    let mut known: BTreeMap<What, Vec<Stratum>> = BTreeMap::new();
    let mut covered = true;
    let mut left: Vec<([What; 2], [usize; 2])> = Vec::new();
    for [a, b] in pairs {
        dec.check_deadline()?;
        for what in [a, b] {
            if let Entry::Vacant(slot) = known.entry(what) {
                // A carrier without a closed form has no strata here.
                slot.insert(strata_at(model, what, dec).unwrap_or_default());
                dec.check_deadline()?;
            }
        }
        covered &= !known[&a].is_empty() && !known[&b].is_empty();
        for (i, x) in known[&a].iter().enumerate() {
            for (j, y) in known[&b].iter().enumerate() {
                if skip(&search, x, y) {
                    continue;
                }
                let found = match (&x.core, &y.core) {
                    (Some(cx), Some(cy)) => critical(cx, cy, dec)?,
                    _ => None,
                };
                let settled = match found {
                    Some(found) => search.strata_pair(x, y, &found, dec)?,
                    None => parallel_faces(x, y, dec)?,
                };
                if !settled {
                    left.push(([a, b], [i, j]));
                }
            }
        }
        let Some(best) = &search.best else { continue };
        if zero(&best.value, dec)? {
            return Ok(Some((Real::zero(), true)));
        }
        // Telling two equal numbers with roots in them from each other can take
        // minutes. It gains nothing where the range is already as asked.
        if tight && !plain {
            if best.value.rational_ref().is_none() && dec.rational_value(&best.value)?.is_none() {
                return Ok(None);
            }
            plain = true;
        }
    }
    // A pair without a closed form is no nearer than its boxes.
    covered &= left
        .iter()
        .all(|([a, b], [i, j])| skip(&search, &known[a][*i], &known[b][*j]));
    Ok(search.best.map(|best| (best.value, covered)))
}

/// Whether every shell of two solids whose boundaries are apart is outside the
/// other solid. One place of a shell tells, since the shell crosses nothing. A
/// place beyond the other solid's box needs no exact question. Any other is
/// asked where that solid was made, in its plainest numbers.
fn separate(model: &Model, bodies: [BodyId; 2], found: &Nearest, dec: &mut Decider) -> bool {
    let mut scratch: Option<Model> = None;
    for (own, other, bounds) in [
        (bodies[0], bodies[1], &found.boxes[1]),
        (bodies[1], bodies[0], &found.boxes[0]),
    ] {
        let beyond = |p: &Point3| {
            [&p.x, &p.y, &p.z].iter().zip(bounds).any(|(x, [lo, hi])| {
                let x = x.approx();
                x.hi() < *lo || *hi < x.lo()
            })
        };
        let lumps = &model.body(own).lumps;
        for &shell in lumps.iter().flat_map(|&lump| &model.lump(lump).shells) {
            let faces = &model.shell(shell).faces;
            let corners: Vec<Point3> = faces
                .iter()
                .flat_map(|&face| &model.face(face).loops)
                .flat_map(|&lp| match model.loop_(lp) {
                    Loop::Vertex(vertex) => vec![*vertex],
                    Loop::Coedges(coedges) => {
                        let start = |c: &_| model.edge(model.coedge(*c).edge).start;
                        coedges.iter().filter_map(start).collect()
                    }
                })
                .map(|vertex| model.geom().position(model.vertex(vertex).point))
                .collect();
            if corners.iter().any(beyond) {
                continue;
            }
            let scratch = scratch.get_or_insert_with(|| model.clone());
            let place = corners.into_iter().next().or_else(|| {
                let face = *faces.first()?;
                Some(catallax_boolean::face_point(scratch, face, dec).ok()?.value)
            });
            let Some(place) = place else {
                return false;
            };
            if beyond(&place) {
                continue;
            }
            let (source, map) = catallax_topology::made_from(model, other);
            let place = map.inverse().apply_point(&place);
            let found = catallax_boolean::classify_point(scratch, source, &place, dec);
            if !matches!(found, Outcome::Proven(Containment::Outside)) {
                return false;
            }
        }
    }
    true
}

/// Minimum distance between the closed boundaries of two bodies.
///
/// The search in space gives both ends for any two solids. Where the pairs it
/// leaves open have closed forms, their least value is the exact answer. The
/// closed forms run as an attempt: a refusal returns their work, and the range
/// of the search stands.
///
/// The closed forms measure a crossing by less than rounding as a distance too.
/// So only the search proves boundaries apart. With `clear` nothing is known yet,
/// and there is an answer only where the search proves that, and every shell of
/// either solid is outside the other one.
pub(super) fn solids(
    model: &Model,
    bodies: [BodyId; 2],
    clear: bool,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Option<Enclosure>> {
    let found = nearest::bodies(model, bodies, accuracy, dec)?;
    if clear && (found.lo <= 0.0 || !separate(model, bodies, &found, dec)) {
        dec.check_deadline()?;
        return Ok(Answer::exact(None));
    }
    let gap = measured(model, bodies, &found, accuracy, dec)?;
    Ok(Answer::with_marks(Some(gap.value), gap.marks))
}

/// The distance that the search in space bounds, made exact where the closed
/// forms cover it.
fn measured(
    model: &Model,
    bodies: [BodyId; 2],
    found: &Nearest,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    let ends = [found.lo, found.hi].map(Rational::from_f64_exact);
    let [Some(lo), Some(hi)] = ends else {
        return Err(uncovered(format!(
            "no place of both {:?} and {:?} bounds their distance",
            bodies[0], bodies[1]
        )));
    };
    let mut enclosure = Enclosure { lo, hi };
    let property = "minimum distance";
    if enclosure.lo < enclosure.hi {
        let exact = catallax_numbers::refund_on_refusal(|| {
            let tight = accuracy.reached(&enclosure);
            let Some((value, covered)) = closed_forms(model, found, tight, dec)? else {
                return Ok::<_, Refusal>(None);
            };
            Ok(Some((enclose(&value, accuracy, property, dec)?, covered)))
        });
        dec.check_deadline()?;
        if let Ok(Some((exact, covered))) = exact {
            if covered {
                return Ok(exact);
            }
            if exact.value.hi < enclosure.hi && exact.value.hi >= enclosure.lo {
                enclosure.hi = exact.value.hi;
            }
        }
    }
    let mut marks = MarkLog::new();
    accuracy.mark(&mut marks, &[&enclosure], property);
    Ok(Answer::with_marks(enclosure, marks))
}

/// How two solids lie to each other, for parts that are made to fit
/// ([`crate::fit`]).
pub(super) fn fit(
    model: &Model,
    bodies: [BodyId; 2],
    limit: &Rational,
    loose: &dyn Fn(FaceId) -> Rational,
    meet: &mut dyn FnMut(&mut Decider) -> bool,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Fit> {
    let limit = Interval::from_rational(limit).lo().max(0.0);
    let off = |face: FaceId| Interval::from_rational(&loose(face)).hi();
    let (found, fit) = nearest::fit(model, bodies, limit, &off, meet, accuracy, dec)?;
    let most = bodies.map(|body| {
        let faces = model.faces_of_body(body);
        faces.iter().map(|face| off(*face)).fold(0.0, f64::max)
    });
    let Some(fit) = fit else {
        let far = Interval::from_rational(&(&(&plain(most[0]) + &plain(most[1])) + &plain(limit)));
        if found.lo > far.hi() && separate(model, bodies, &found, dec) {
            let gap = measured(model, bodies, &found, accuracy, dec)?;
            return Ok(Answer::with_marks(Fit::Apart(gap.value), gap.marks));
        }
        dec.check_deadline()?;
        let gap = [found.lo, found.hi].map(Rational::from_f64_exact);
        return Ok(Answer::exact(Fit::Open {
            gap: match gap {
                [Some(lo), Some(hi)] => Some(Enclosure { lo, hi }),
                _ => None,
            },
        }));
    };
    Ok(Answer::exact(match fit.depth {
        Depth::Exact => Fit::Touching {
            within: Rational::zero(),
            near: Rational::zero(),
        },
        Depth::Within(depth) => Fit::Touching {
            within: &plain(depth.max(found.hi)) + &plain(fit.loose),
            near: plain(found.hi),
        },
        Depth::Deeper(at, room) => Fit::Deep {
            at: at.map(plain),
            room: plain(room),
        },
        Depth::Open => Fit::Open {
            gap: Rational::from_f64_exact(found.hi).map(|hi| Enclosure {
                lo: Rational::zero(),
                hi,
            }),
        },
    }))
}

/// A finite machine number as it is.
fn plain(x: f64) -> Rational {
    Rational::from_f64_exact(x).unwrap_or_else(Rational::zero)
}
