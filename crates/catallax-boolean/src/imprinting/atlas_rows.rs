//! Cells of a face whose walks run along the lines of its chart, found in the
//! chart's own two coordinates.
//!
//! A wall over a polynomial profile reads its coordinates off a point: the
//! place along the profile's chord and the height. Its rails and generators
//! are the chart's lines (see [`BezierExtrusionWall`]).
//!
//! Every chart of one atlas restricts the same source surface, so the charts
//! share its parameters. A curve that records rows of those charts maps each
//! of its pieces onto a segment along one parameter axis, so every walk is a
//! closed polyline of axis-parallel segments in the source domain. A cell's
//! winding signature, and whether it lies in the original face, are crossing
//! counts there from a rational witness beside the walk. No point of the
//! surface is placed or solved.

use crate::region::Location;
use catallax_numbers::{Decider, Outcome, Rational, Real, Refusal, Sign, StrictSign, ZeroProof};
use catallax_shapes::{
    BezierExtrusion, Curve, PatchRow, Point3, RationalAtlas, SplineSupport, Surface,
};
use catallax_topology::{BezierExtrusionWall, FaceId, Loop, LoopId, Model, Sense, VertexId};

fn refusal(detail: &str) -> Refusal {
    Refusal::new("boolean.atlas-row-cells", detail)
}

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    if let Some(value) = value.rational_ref() {
        return Ok(value.sign());
    }
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => {
            Ok(Sign::Zero)
        }
        Outcome::ProvenCoincident(_) => Err(refusal("a row cell needs exact incidence")),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

/// The sign of `a - b`.
fn compare(a: &Real, b: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    sign(&(a - b), dec)
}

/// A rational strictly between `low` and `high`, which the caller has
/// proved to be in that order.
fn between(low: &Real, high: &Real, dec: &mut Decider) -> Result<Rational, Refusal> {
    if let (Some(low), Some(high)) = (low.rational_ref(), high.rational_ref()) {
        return Ok((low + high).mul_pow2(-1));
    }
    let limit = dec.policy().max_precision_bits.max(64);
    let mut bits = 64;
    loop {
        let low = dec.enclose_at(low, bits)?;
        let high = dec.enclose_at(high, bits)?;
        if low.hi() < high.lo() {
            return Ok((&low.hi() + &high.lo()).mul_pow2(-1));
        }
        if bits >= limit {
            return Err(refusal("two walk coordinates are too close to separate"));
        }
        bits = (bits * 2).min(limit);
    }
}

/// Whether the cell left of a walk lies in the face, and its winding number
/// about every walk.
type Cell = (bool, Vec<i64>);

/// One axis-parallel piece of a walk in the source domain: the parameter on
/// `along` runs from `from` to `to` while the other stays at `fixed`.
struct Segment {
    along: usize,
    fixed: Real,
    from: Real,
    to: Real,
}

/// A surface whose chart has lines a face's edges can run along.
enum Chart<'a> {
    Atlas(&'a RationalAtlas),
    Wall(&'a BezierExtrusion),
}

impl<'a> Chart<'a> {
    /// The chart of a face, with an axis that has no period: the counting ray
    /// and every witness step run along it. `None` for the axis says neither
    /// has one. `None` in all says the surface has no such chart.
    fn of_face(model: &'a Model, face: FaceId) -> Option<(Self, Option<usize>)> {
        match model.geom().surface(model.face(face).surface) {
            Surface::BSpline(SplineSupport::RationalAtlas(atlas)) => {
                let open = match (atlas.has_periodic_join(0), atlas.has_periodic_join(1)) {
                    (false, false) => None,
                    (true, false) => Some(1),
                    (false, true) => Some(0),
                    (true, true) => return None,
                };
                Some((Self::Atlas(atlas), open))
            }
            Surface::BSpline(SplineSupport::BezierExtrusion(wall)) => {
                Some((Self::Wall(wall), None))
            }
            _ => None,
        }
    }

    /// The walks of some loops in the chart. `None` when an edge leaves the
    /// chart's lines.
    fn walks(
        &self,
        model: &Model,
        loops: &[LoopId],
        dec: &mut Decider,
    ) -> Result<Option<Vec<Vec<Segment>>>, Refusal> {
        let atlas = match self {
            Self::Atlas(atlas) => atlas,
            Self::Wall(wall) => {
                let walks = BezierExtrusionWall::steps(model, wall, loops, dec)?;
                return Ok(walks.map(|walks| {
                    walks
                        .into_iter()
                        .map(|walk| walk.into_iter().map(Segment::from).collect())
                        .collect()
                }));
            }
        };
        let mut walks = Vec::with_capacity(loops.len());
        for &lp in loops {
            let Some(walk) = walk(model, atlas, lp, dec)? else {
                return Ok(None);
            };
            walks.push(walk);
        }
        Ok(Some(walks))
    }
}

impl From<catallax_topology::WallStep> for Segment {
    fn from(step: catallax_topology::WallStep) -> Self {
        Self {
            along: step.along,
            fixed: step.fixed,
            from: step.from,
            to: step.to,
        }
    }
}

/// The parameter of a vertex on an edge's curve, when it has a unique one.
fn parameter(
    model: &Model,
    curve: &catallax_shapes::BSplineCurve,
    vertex: VertexId,
    dec: &mut Decider,
) -> Result<Option<Real>, Refusal> {
    let point = model.geom().position(model.vertex(vertex).point);
    Ok(curve
        .parameter_on(&point, dec)?
        .map(|parameter| parameter.value().clone()))
}

/// The segments of curve parameters `[from, to]`, low to high, along the
/// rows that cover them. `None` when no row covers some part.
fn run(
    rows: &[&PatchRow],
    [from, to]: [Real; 2],
    segments: &mut Vec<Segment>,
    dec: &mut Decider,
) -> Result<Option<()>, Refusal> {
    let mut at = from;
    while compare(&at, &to, dec)? == Sign::Negative {
        let mut next = None;
        for row in rows {
            let [lo, hi] = row
                .interval()
                .each_ref()
                .map(|b| Real::from_rational(b.clone()));
            if compare(&at, &lo, dec)? != Sign::Negative
                && compare(&at, &hi, dec)? == Sign::Negative
            {
                next = Some((*row, hi));
                break;
            }
        }
        let Some((row, hi)) = next else {
            return Ok(None);
        };
        let end = if compare(&hi, &to, dec)? == Sign::Negative {
            hi
        } else {
            to.clone()
        };
        segments.push(Segment {
            along: row.along(),
            fixed: row.at().clone(),
            from: row.along_at(&at),
            to: row.along_at(&end),
        });
        at = end;
    }
    Ok(Some(()))
}

/// The walk of loop `lp` in the source domain of `atlas`. `None` when an
/// edge is no spline along rows of this atlas or leaves them.
fn walk(
    model: &Model,
    atlas: &RationalAtlas,
    lp: LoopId,
    dec: &mut Decider,
) -> Result<Option<Vec<Segment>>, Refusal> {
    let Loop::Coedges(coedges) = model.loop_(lp) else {
        return Ok(None);
    };
    let mut segments = Vec::new();
    for &coedge in coedges {
        let coedge = model.coedge(coedge);
        let edge = model.edge(coedge.edge);
        let Curve::BSpline(curve) = model.geom().curve(edge.curve) else {
            return Ok(None);
        };
        let rows: Vec<&PatchRow> = curve
            .rows()
            .iter()
            .filter(|row| {
                atlas
                    .charts()
                    .iter()
                    .any(|chart| chart.patch().shares_definition_nodes(row.patch()))
            })
            .collect();
        if rows.is_empty() {
            return Ok(None);
        }
        let [lo, hi] = curve
            .domain()
            .map(|bound| Real::from_rational(bound.clone()));
        // The edge's curve parameters, low to high.
        let range = match (edge.start, edge.end) {
            (None, None) => [lo, hi],
            (Some(start), Some(end)) if start != end => {
                let (Some(start), Some(end)) = (
                    parameter(model, curve, start, dec)?,
                    parameter(model, curve, end, dec)?,
                ) else {
                    return Ok(None);
                };
                let range = if edge.sense == Sense::Same {
                    [start, end]
                } else {
                    [end, start]
                };
                if compare(&range[0], &range[1], dec)? != Sign::Negative {
                    return Ok(None);
                }
                range
            }
            _ => return Ok(None),
        };
        let first = segments.len();
        if run(&rows, range, &mut segments, dec)?.is_none() {
            return Ok(None);
        }
        if (edge.sense == Sense::Same) != (coedge.sense == Sense::Same) {
            segments[first..].reverse();
            for segment in &mut segments[first..] {
                std::mem::swap(&mut segment.from, &mut segment.to);
            }
        }
    }
    Ok(Some(segments))
}

/// The winding number of `walk` about `at`, counterclockwise positive:
/// crossings of the ray from `at` toward increasing parameter `ray` with the
/// walk's segments along the other axis, each counted on its half-open span.
/// Where the other axis is periodic the ray runs along the open one, and a
/// walk round the period counts as one crossing too.
fn winding(
    walk: &[Segment],
    at: &[Real; 2],
    ray: usize,
    dec: &mut Decider,
) -> Result<i64, Refusal> {
    let across = 1 - ray;
    // A ray along the first axis meets upward steps counterclockwise; a ray
    // along the second meets them going toward lower first parameter.
    let turn = if ray == 0 { 1 } else { -1 };
    let mut count = 0;
    for segment in walk {
        if segment.along != across || compare(&segment.fixed, &at[ray], dec)? != Sign::Positive {
            continue;
        }
        let (low, high, step) = match compare(&segment.to, &segment.from, dec)? {
            Sign::Positive => (&segment.from, &segment.to, turn),
            Sign::Negative => (&segment.to, &segment.from, -turn),
            Sign::Zero => continue,
        };
        if compare(&at[across], low, dec)? != Sign::Negative
            && compare(&at[across], high, dec)? == Sign::Negative
        {
            count += step;
        }
    }
    Ok(count)
}

/// A rational point strictly inside the cell left of walk `index`, where
/// `left` is 1 when the face's left is the domain's own and -1 otherwise.
/// The step across a segment runs along `open`, an axis that is not
/// periodic, so it only leaves from segments along the other axis.
fn witness(
    walks: &[Vec<Segment>],
    index: usize,
    left: i64,
    open: Option<usize>,
    dec: &mut Decider,
) -> Result<[Real; 2], Refusal> {
    let every: Vec<&Segment> = walks.iter().flatten().collect();
    for segment in &walks[index] {
        if open.is_some_and(|open| segment.along == open) {
            continue;
        }
        let direction = compare(&segment.to, &segment.from, dec)?;
        let (low, high) = match direction {
            Sign::Positive => (&segment.from, &segment.to),
            Sign::Negative => (&segment.to, &segment.from),
            Sign::Zero => continue,
        };
        // A place along the segment off every line a walk turns on, so the
        // step across meets no segment end and no crossing segment.
        let mut ends: Vec<&Real> = Vec::new();
        for other in &every {
            if other.along == segment.along {
                ends.push(&other.from);
                ends.push(&other.to);
            } else {
                ends.push(&other.fixed);
            }
        }
        let mut upper = high.clone();
        let mut along = None;
        for _ in 0..64 {
            let candidate = Real::from_rational(between(low, &upper, dec)?);
            let mut clear = true;
            for end in &ends {
                if compare(&candidate, end, dec)? == Sign::Zero {
                    clear = false;
                    break;
                }
            }
            if clear {
                along = Some(candidate);
                break;
            }
            upper = candidate;
        }
        let Some(along) = along else {
            return Err(refusal(
                "no place along a walk segment avoids the other walks",
            ));
        };
        // The standard left of a step along the first axis lies toward the
        // second axis, and of a step along the second toward minus the first.
        let forward = if direction == Sign::Positive { 1 } else { -1 };
        let side = left
            * if segment.along == 0 {
                forward
            } else {
                -forward
            };
        let mut nearest: Option<&Real> = None;
        for other in &every {
            if other.along != segment.along {
                continue;
            }
            let offset = compare(&other.fixed, &segment.fixed, dec)?;
            if offset == Sign::Zero || (offset == Sign::Positive) != (side > 0) {
                continue;
            }
            let (low, high) = match compare(&other.to, &other.from, dec)? {
                Sign::Positive => (&other.from, &other.to),
                Sign::Negative => (&other.to, &other.from),
                Sign::Zero => continue,
            };
            if compare(&along, low, dec)? != Sign::Positive
                || compare(&along, high, dec)? != Sign::Negative
            {
                continue;
            }
            let closer = match nearest {
                None => true,
                Some(old) => {
                    let toward = compare(&other.fixed, old, dec)?;
                    (toward == Sign::Negative) == (side > 0)
                }
            };
            if closer {
                nearest = Some(&other.fixed);
            }
        }
        let Some(nearest) = nearest else {
            return Err(refusal("a walk's cell is not bounded in the domain"));
        };
        let across = if side > 0 {
            between(&segment.fixed, nearest, dec)?
        } else {
            between(nearest, &segment.fixed, dec)?
        };
        let mut at = [along.clone(), along];
        at[1 - segment.along] = Real::from_rational(across);
        return Ok(at);
    }
    Err(refusal("a walk has no segment of positive length"))
}

/// A point strictly inside `face`, when every loop of the face runs along the
/// lines of its chart. The face's own walks prove it inside.
pub(crate) fn interior(
    model: &Model,
    face: FaceId,
    dec: &mut Decider,
) -> Result<Option<Point3>, Refusal> {
    let f = model.face(face);
    let Some((chart, open)) = Chart::of_face(model, face) else {
        return Ok(None);
    };
    let ray = open.unwrap_or(0);
    let Some(walks) = chart.walks(model, &f.loops, dec)? else {
        return Ok(None);
    };
    let left = if f.sense == Sense::Same { 1 } else { -1 };
    for index in 0..walks.len() {
        let at = witness(&walks, index, left, open, dec)?;
        let mut total = 0;
        for walk in &walks {
            total += winding(walk, &at, ray, dec)?;
        }
        if total == 0 {
            continue;
        }
        let atlas = match chart {
            Chart::Atlas(atlas) => atlas,
            Chart::Wall(wall) => return wall_point(wall, &walks, at, dec).map(Some),
        };
        // Every chart restricts the same source, so each chart whose closed
        // domain holds the witness has the same point there.
        let mut holding = atlas.charts().iter().filter(|chart| {
            at.iter()
                .zip(chart.patch().domain())
                .all(|(value, [lo, hi])| {
                    let value = value.rational_ref().expect("a rational witness");
                    lo <= value && value <= hi
                })
        });
        if let Some(first) = holding.next() {
            let position = first.patch().point_placed(&at, dec)?;
            for chart in holding {
                chart.patch().keep_place(&position, at.clone(), dec);
            }
            return Ok(Some(position));
        }
    }
    Ok(None)
}

/// A point of a wall at a rational parameter of its profile, in the cell that
/// holds the chart place `at`: at its height, and between the generators on
/// either side of it.
fn wall_point(
    wall: &BezierExtrusion,
    walks: &[Vec<Segment>],
    [along, height]: [Real; 2],
    dec: &mut Decider,
) -> Result<Point3, Refusal> {
    let generators = || walks.iter().flatten().filter(|step| step.along == 1);
    let place = along.rational_ref().expect("a rational witness").clone();
    let (mut lo, mut hi) = (Rational::zero(), Rational::one());
    loop {
        let middle = (&lo + &hi).mul_pow2(-1);
        let share = wall.chord_share(&middle);
        // The profile advances along its chord, so the halves close in on the
        // place itself, which lies on no generator.
        let [low, high] = if share < place {
            [share.clone(), place.clone()]
        } else {
            [place.clone(), share.clone()]
        }
        .map(Real::from_rational);
        let mut parted = false;
        for step in generators() {
            if compare(&step.fixed, &low, dec)? != Sign::Negative
                && compare(&step.fixed, &high, dec)? != Sign::Positive
            {
                parted = true;
                break;
            }
        }
        if !parted {
            return wall.point_at_parameters(&[middle.into(), height], dec);
        }
        if share < place {
            lo = middle;
        } else {
            hi = middle;
        }
    }
}

/// Where a point of a wall's surface lies in `face`. `None` when the surface
/// is no wall over a polynomial profile, or an edge leaves its chart's lines.
pub(crate) fn wall_location(
    model: &Model,
    face: FaceId,
    point: &Point3,
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    let Some(wall) = BezierExtrusionWall::of_face(model, face, dec)? else {
        return Ok(None);
    };
    let at = BezierExtrusionWall::place(wall.support(), point);
    let mut total = 0;
    for steps in wall.loops() {
        for step in steps {
            if compare(&at[1 - step.along], &step.fixed, dec)? != Sign::Zero {
                continue;
            }
            let along = &at[step.along];
            let from = compare(along, &step.from, dec)?;
            if from == Sign::Zero || from != compare(along, &step.to, dec)? {
                return Ok(Some(Location::Boundary));
            }
        }
        let walk: Vec<_> = steps.iter().cloned().map(Segment::from).collect();
        total += winding(&walk, &at, 0, dec)?;
    }
    Ok(Some(if total == 0 {
        Location::Outside
    } else {
        Location::Inside
    }))
}

/// For each of `loops`, the arrangement walks of `face`: whether the cell
/// left of it lies in the face, and its winding signature against every walk,
/// found in the face's chart. `None` when the surface has no such chart open
/// in at least one parameter, or a walk or a loop of the face leaves its
/// lines.
pub(super) fn cells(
    model: &Model,
    face: FaceId,
    loops: &[LoopId],
    dec: &mut Decider,
) -> Result<Option<Vec<Cell>>, Refusal> {
    let f = model.face(face);
    let Some((chart, open)) = Chart::of_face(model, face) else {
        return Ok(None);
    };
    let ray = open.unwrap_or(0);
    let every: Vec<_> = loops.iter().chain(&f.loops).copied().collect();
    let Some(mut walks) = chart.walks(model, &every, dec)? else {
        return Ok(None);
    };
    let boundary = walks.split_off(loops.len());
    // The surface normal is the cross product of its first and second
    // chart tangents. A face that takes it has the domain's own left.
    let left = if f.sense == Sense::Same { 1 } else { -1 };
    let mut found = Vec::with_capacity(walks.len());
    for index in 0..walks.len() {
        let at = witness(&walks, index, left, open, dec)?;
        let mut total = 0;
        for walk in &boundary {
            total += winding(walk, &at, ray, dec)?;
        }
        let mut signature = Vec::with_capacity(walks.len());
        for walk in &walks {
            signature.push(winding(walk, &at, ray, dec)?);
        }
        found.push((total != 0, signature));
    }
    Ok(Some(found))
}
