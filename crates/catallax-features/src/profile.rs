//! Exact Jordan-loop checks and odd-nesting regions in sketch coordinates.

use catallax_numbers::{Ball, Decider, Outcome, Rational, Real, Refusal, Sign, StrictSign};
use catallax_recipe::{ElementId, Loop, Point2, Segment, Turn};
use catallax_shapes::{Pose, RPoint3, RVector3, Rotation};

type P = [Rational; 2];
type X = [Real; 2];

mod bezier;
pub(crate) mod ellipse;

/// A validated sketch with exact curved boundaries and odd-nesting material.
#[derive(Clone, Debug)]
pub struct Profile {
    pub(crate) pose: Pose,
    pub(crate) loops: Vec<Boundary>,
    pub(crate) ellipse_frame: Option<ellipse::Frame>,
}

#[derive(Clone, Debug)]
pub(crate) struct Boundary {
    pub segments: Vec<Arc>,
    pub depth: usize,
    pub parent: Option<usize>,
}

#[derive(Clone, Debug)]
pub(crate) struct Arc {
    pub ids: Vec<ElementId>,
    pub start: P,
    pub end: P,
    pub circle: Option<(P, Rational, Turn)>,
    pub bezier: Option<Vec<P>>,
    pub full: bool,
}

pub(crate) fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(_) => Ok(Sign::Zero),
        Outcome::NotExact(n) => Err(Refusal::new(
            "features.precision",
            "an exact geometric decision exhausted its budget",
        )
        .keeping(n)),
        Outcome::Refused(e) => Err(e),
    }
}

fn bad(code: &'static str, detail: &str) -> Refusal {
    Refusal::new(code, detail)
}

pub(crate) fn point(p: &Point2) -> P {
    [p.0[0].value().clone(), p.0[1].value().clone()]
}

fn sub(a: &P, b: &P) -> P {
    [&a[0] - &b[0], &a[1] - &b[1]]
}
fn cross(a: &P, b: &P) -> Rational {
    &a[0] * &b[1] - &a[1] * &b[0]
}
fn dot(a: &P, b: &P) -> Rational {
    &a[0] * &b[0] + &a[1] * &b[1]
}
fn real(p: &P) -> X {
    p.clone().map(Real::from)
}
fn xsub(a: &X, b: &X) -> X {
    [&a[0] - &b[0], &a[1] - &b[1]]
}
fn xcross(a: &X, b: &X) -> Real {
    &a[0] * &b[1] - &a[1] * &b[0]
}
fn xdot(a: &X, b: &X) -> Real {
    &a[0] * &b[0] + &a[1] * &b[1]
}
fn same(a: &X, b: &P, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(
        sign(&(&a[0] - &Real::from(b[0].clone())), dec)? == Sign::Zero
            && sign(&(&a[1] - &Real::from(b[1].clone())), dec)? == Sign::Zero,
    )
}

/// A linear form of a point `v` taken from a segment's origin.
enum Side {
    /// `a × v`.
    Across(P),
    /// `v · a` less an offset.
    Along(P, Rational),
}

impl Side {
    fn of(&self, v: &P) -> Rational {
        match self {
            Self::Across(a) => cross(a, v),
            Self::Along(a, offset) => dot(v, a) - offset.clone(),
        }
    }

    fn of_real(&self, v: &X) -> Real {
        match self {
            Self::Across(a) => xcross(&real(a), v),
            Self::Along(a, offset) if offset.is_zero() => xdot(v, &real(a)),
            Self::Along(a, offset) => xdot(v, &real(a)) - Real::from(offset.clone()),
        }
    }
}

impl Arc {
    fn reversed(&mut self) {
        std::mem::swap(&mut self.start, &mut self.end);
        if let Some(controls) = &mut self.bezier {
            controls.reverse();
        }
        if let Some((_, _, turn)) = &mut self.circle {
            *turn = match turn {
                Turn::Ccw => Turn::Cw,
                Turn::Cw => Turn::Ccw,
            };
        }
    }

    pub(crate) fn contains(&self, p: &X, dec: &mut Decider) -> Result<bool, Refusal> {
        if let Some(controls) = &self.bezier {
            return bezier::contains(controls, p, dec);
        }
        if let Some((c, _, _)) = &self.circle {
            if self.full {
                return Ok(true);
            }
            let v = xsub(p, &real(c));
            self.trims(|side| sign(&side.of_real(&v), dec))
        } else {
            let d = sub(&self.end, &self.start);
            let v = xsub(p, &real(&self.start));
            if sign(&xcross(&real(&d), &v), dec)? != Sign::Zero {
                return Ok(false);
            }
            self.trims(|side| sign(&side.of_real(&v), dec))
        }
    }

    /// Where the linear forms of [`Self::trims`] are taken from: a line's
    /// start or an arc's centre.
    fn origin(&self) -> &P {
        self.circle.as_ref().map_or(&self.start, |(c, _, _)| c)
    }

    /// Whether a point of a line's or a circle's whole carrier lies on this
    /// closed segment, by the signs of linear forms in its offset from
    /// [`Self::origin`]. Each caller supplies the signs in its own numbers.
    fn trims(&self, mut sign: impl FnMut(&Side) -> Result<Sign, Refusal>) -> Result<bool, Refusal> {
        if self.full {
            return Ok(true);
        }
        if let Some((c, _, turn)) = &self.circle {
            let (start, end) = if *turn == Turn::Ccw {
                (&self.start, &self.end)
            } else {
                (&self.end, &self.start)
            };
            let a = sub(start, c);
            let b = sub(end, c);
            let turn = cross(&a, &b).sign();
            let after = sign(&Side::Across(a))? != Sign::Negative;
            let before = sign(&Side::Across(b))? != Sign::Positive;
            Ok(match turn {
                Sign::Positive => after && before,
                Sign::Negative => after || before,
                Sign::Zero => after,
            })
        } else {
            let d = sub(&self.end, &self.start);
            let length_sq = dot(&d, &d);
            Ok(
                sign(&Side::Along(d.clone(), Rational::zero()))? != Sign::Negative
                    && sign(&Side::Along(d, length_sq))? != Sign::Positive,
            )
        }
    }

    /// A rational box round the segment: tight for a line, the controls' box
    /// for a spline span, and within a radius bound for an arc.
    pub(crate) fn bounds(&self) -> Box2 {
        let mut points = self
            .bezier
            .clone()
            .unwrap_or_else(|| vec![self.start.clone(), self.end.clone()]);
        if let Some((c, radius_sq, _)) = &self.circle {
            let radius = Ball::from_rational(radius_sq, 64)
                .sqrt()
                .expect("positive profile radius")
                .hi();
            for (x, y) in [(1, 0), (0, 1), (-1, 0), (0, -1)] {
                let out = [x, y].map(Rational::from_i64);
                if self
                    .trims(|side| Ok(side.of(&out).sign()))
                    .expect("rational signs always decide")
                {
                    points.push(std::array::from_fn(|i| &c[i] + &(&out[i] * &radius)));
                }
            }
        }
        std::array::from_fn(|axis| {
            let values = || points.iter().map(|p| &p[axis]);
            [
                values().min().expect("segment ends").clone(),
                values().max().expect("segment ends").clone(),
            ]
        })
    }

    pub(crate) fn midpoint(&self) -> X {
        if let Some(controls) = &self.bezier {
            return real(&bezier::midpoint(controls));
        }
        if let Some((c, radius_sq, turn)) = &self.circle {
            let a = sub(&self.start, c);
            if self.full {
                return real(&self.start);
            }
            let b = sub(&self.end, c);
            let mut v = [&a[0] + &b[0], &a[1] + &b[1]];
            if v.iter().all(Rational::is_zero) {
                v = [-&a[1], a[0].clone()];
                if *turn == Turn::Cw {
                    v = v.map(|x| -x);
                }
            } else {
                let major = match cross(&a, &b).sign() {
                    Sign::Positive => *turn == Turn::Cw,
                    Sign::Negative => *turn == Turn::Ccw,
                    Sign::Zero => false,
                };
                if major {
                    v = v.map(|x| -x);
                }
            }
            let scale = (Real::from(radius_sq.clone()) / Real::from(dot(&v, &v))).sqrt();
            std::array::from_fn(|i| Real::from(c[i].clone()) + &Real::from(v[i].clone()) * &scale)
        } else {
            std::array::from_fn(|i| {
                Real::from((&self.start[i] + &self.end[i]) / Rational::from_i64(2))
            })
        }
    }
}

fn line_circle(a: &P, d: &P, c: &P, radius_sq: &Rational) -> Vec<X> {
    let v = sub(a, c);
    let aa = dot(d, d);
    let b = dot(&v, d);
    let discriminant = &b * &b - &aa * &(dot(&v, &v) - radius_sq.clone());
    if discriminant.sign() == Sign::Negative {
        return vec![];
    }
    let root = Real::from(discriminant.clone()).sqrt();
    let mut points = vec![];
    for flip in if discriminant.is_zero() {
        &[1][..]
    } else {
        &[-1, 1][..]
    } {
        let t = (Real::from(-&b) + &Real::from_i64(*flip) * &root) / Real::from(aa.clone());
        points.push(std::array::from_fn(|i| {
            Real::from(a[i].clone()) + &Real::from(d[i].clone()) * &t
        }));
    }
    points
}

fn intersections(a: &Arc, b: &Arc) -> Vec<X> {
    match (&a.circle, &b.circle) {
        (None, None) => {
            let d = sub(&a.end, &a.start);
            let e = sub(&b.end, &b.start);
            let delta = sub(&b.start, &a.start);
            let det = cross(&d, &e);
            if det.is_zero() {
                if cross(&delta, &d).is_zero() {
                    vec![
                        real(&a.start),
                        real(&a.end),
                        real(&b.start),
                        real(&b.end),
                        a.midpoint(),
                        b.midpoint(),
                    ]
                } else {
                    vec![]
                }
            } else {
                let t = cross(&delta, &e) / det;
                vec![std::array::from_fn(|i| {
                    Real::from(&a.start[i] + &(&d[i] * &t))
                })]
            }
        }
        (None, Some((c, r, _))) => line_circle(&a.start, &sub(&a.end, &a.start), c, r),
        (Some((c, r, _)), None) => line_circle(&b.start, &sub(&b.end, &b.start), c, r),
        (Some((c, r, _)), Some((q, s, _))) => {
            let d = sub(q, c);
            let n = dot(&d, &d);
            if n.is_zero() {
                if r == s {
                    vec![
                        real(&a.start),
                        real(&a.end),
                        real(&b.start),
                        real(&b.end),
                        a.midpoint(),
                        b.midpoint(),
                    ]
                } else {
                    vec![]
                }
            } else {
                let t = ((r - s) + n.clone()) / (Rational::from_i64(2) * n);
                let base = std::array::from_fn(|i| &c[i] + &(&d[i] * &t));
                let v = [-&d[1], d[0].clone()];
                line_circle(&base, &v, c, r)
            }
        }
    }
}

/// Whether two segments have a point in common other than a vertex they share
/// as neighbours in their loop.
fn meet(first: &Arc, second: &Arc, adjacent: bool, dec: &mut Decider) -> Result<bool, Refusal> {
    if first.bezier.is_some() || second.bezier.is_some() {
        let shared: Vec<P> = [&first.start, &first.end]
            .into_iter()
            .filter(|p| adjacent && (*p == &second.start || *p == &second.end))
            .cloned()
            .collect();
        return bezier::meet(first, second, &shared, dec);
    }
    for p in intersections(first, second) {
        if !first.contains(&p, dec)? || !second.contains(&p, dec)? {
            continue;
        }
        let endpoint = adjacent
            && (same(&p, &first.start, dec)? || same(&p, &first.end, dec)?)
            && (same(&p, &second.start, dec)? || same(&p, &second.end, dec)?);
        if !endpoint {
            return Ok(true);
        }
    }
    Ok(false)
}

fn enclosed(segments: &[Arc], p: &P, dec: &mut Decider) -> Result<bool, Refusal> {
    // A rational ray avoids every vertex and every circle tangency exactly.
    let mut slope = 0_i64;
    let direction = loop {
        catallax_numbers::tick();
        let d = [Rational::one(), Rational::from_i64(slope)];
        let good = segments.iter().all(|s| {
            if !s.full
                && [&s.start, &s.end]
                    .iter()
                    .any(|v| cross(&sub(v, p), &d).is_zero())
            {
                return false;
            }
            if let Some((c, r, _)) = &s.circle {
                let cp = sub(c, p);
                let det = cross(&cp, &d);
                if &det * &det == r * &dot(&d, &d) {
                    return false;
                }
            }
            true
        });
        if good {
            break d;
        }
        slope += 1;
    };
    let mut crossings = 0;
    for s in segments {
        if let Some(controls) = &s.bezier {
            crossings += bezier::crossings(controls, p, &direction, dec)?;
            continue;
        }
        let points = if let Some((c, r, _)) = &s.circle {
            line_circle(p, &direction, c, r)
        } else {
            let e = sub(&s.end, &s.start);
            let det = cross(&direction, &e);
            if det.is_zero() {
                continue;
            }
            let t = cross(&sub(&s.start, p), &e) / det;
            vec![std::array::from_fn(|i| {
                Real::from(&p[i] + &(&direction[i] * &t))
            })]
        };
        for q in points {
            if sign(&xdot(&xsub(&q, &real(p)), &real(&direction)), dec)? == Sign::Positive
                && s.contains(&q, dec)?
            {
                crossings += 1;
            }
        }
    }
    Ok(crossings % 2 == 1)
}

fn ccw(segments: &[Arc], dec: &Decider) -> Result<bool, Refusal> {
    // A simple Jordan loop has nonzero signed area. Refinement decides its sign
    // without rounding an arc angle or sampling its boundary into chords.
    let mut precision = 64;
    loop {
        dec.check_deadline()?;
        let mut area = Ball::from_rational(&Rational::zero(), precision);
        for s in segments {
            if let Some((c, r, turn)) = &s.circle {
                let a = sub(&s.start, c);
                let b = sub(&s.end, c);
                let determinant = cross(&a, &b);
                let scalar = dot(&a, &b);
                let pi = Ball::pi(precision);
                let period = &pi * &Ball::from_rational(&Rational::from_i64(2), precision);
                let angle = if s.full {
                    period.clone()
                } else if determinant.is_zero() {
                    pi
                } else {
                    let y = Ball::from_rational(&determinant, precision);
                    let x = Ball::from_rational(&scalar, precision);
                    let principal = Ball::atan2(&y, &x).expect("nonzero circle vectors");
                    match (turn, determinant.sign()) {
                        (Turn::Ccw, Sign::Negative) => principal + period,
                        (Turn::Cw, Sign::Positive) => principal - period,
                        _ => principal,
                    }
                };
                let angle = if (s.full || determinant.is_zero()) && *turn == Turn::Cw {
                    -angle
                } else {
                    angle
                };
                area = area
                    + Ball::from_rational(&cross(c, &sub(&s.end, &s.start)), precision)
                    + Ball::from_rational(r, precision) * angle;
            } else if let Some(controls) = &s.bezier {
                area = area + Ball::from_rational(&bezier::twice_area(controls), precision);
            } else {
                area = area + Ball::from_rational(&cross(&s.start, &s.end), precision);
            }
        }
        if let Some(s) = area.sign() {
            return Ok(s == StrictSign::Positive);
        }
        if precision >= dec.policy().max_precision_bits {
            return Err(bad(
                "features.precision",
                "signed profile area could not be separated from zero within the precision budget",
            ));
        }
        precision = precision
            .saturating_mul(2)
            .min(dec.policy().max_precision_bits);
    }
}

pub(crate) fn placement(plane: &catallax_recipe::Pose, dec: &mut Decider) -> Result<Pose, Refusal> {
    let [w, x, y, z] = plane.rotation.each_ref().map(|x| x.value().clone());
    Pose::new(
        Rotation::from_quaternion(w, x, y, z)?,
        RVector3::new(
            plane.translation.0[0].value().clone(),
            plane.translation.0[1].value().clone(),
            plane.translation.0[2].value().clone(),
        )
        .into(),
        dec,
    )
}

impl Profile {
    /// The loops at one nesting depth, each the counterclockwise outer loop
    /// of a region of its own.
    pub(crate) fn loops_at(&self, depth: usize) -> Self {
        let mut part = self.clone();
        part.loops.retain(|boundary| boundary.depth == depth);
        for boundary in &mut part.loops {
            if boundary.depth % 2 == 1 {
                boundary.segments.reverse();
                boundary.segments.iter_mut().for_each(Arc::reversed);
            }
            boundary.depth = 0;
            boundary.parent = None;
        }
        part
    }

    /// Validates a solved sketch. Crossing, tangency and nesting decisions are exact.
    pub fn new(
        plane: &catallax_recipe::Pose,
        loops: &[Loop],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if let Some((frame, normalized)) = ellipse::normalize(loops)? {
            let mut profile = Self::new(plane, &normalized, dec)?;
            profile.ellipse_frame = Some(frame);
            return Ok(profile);
        }
        let pose = placement(plane, dec)?;
        let mut boundaries = Vec::with_capacity(loops.len());
        for lp in loops {
            if lp.0.is_empty() {
                continue;
            }
            let mut segments = Vec::with_capacity(lp.0.len());
            for (i, s) in lp.0.iter().enumerate() {
                let previous = &lp.0[(i + lp.0.len() - 1) % lp.0.len()];
                let end_of = |s: &Segment| match s {
                    Segment::Line { to, .. }
                    | Segment::Arc { to, .. }
                    | Segment::Bezier { to, .. } => Some(point(to)),
                    _ => None,
                };
                let arc = match s {
                    Segment::Ellipse { .. } | Segment::EllipticArc { .. } => {
                        unreachable!("normalized above")
                    }
                    Segment::Circle { id, centre, radius } => {
                        if lp.0.len() != 1 {
                            return Err(bad(
                                "sketch.circle-loop",
                                "a full circle must be alone in its loop",
                            ));
                        }
                        if radius.value().sign() != Sign::Positive {
                            return Err(bad(
                                "sketch.non-positive-radius",
                                "circle radius must be positive",
                            ));
                        }
                        let c = point(centre);
                        let start = [&c[0] + radius.value(), c[1].clone()];
                        Arc {
                            ids: vec![id.clone()],
                            start: start.clone(),
                            end: start,
                            circle: Some((c, radius.value() * radius.value(), Turn::Ccw)),
                            bezier: None,
                            full: true,
                        }
                    }
                    Segment::Line { id, to }
                    | Segment::Arc { id, to, .. }
                    | Segment::Bezier { id, to, .. } => {
                        let start = end_of(previous).ok_or_else(|| {
                            bad("sketch.circle-loop", "a circle cannot join another segment")
                        })?;
                        let end = point(to);
                        if start == end && !matches!(s, Segment::Bezier { .. }) {
                            return Err(bad(
                                "sketch.zero-segment",
                                "segment endpoints must differ",
                            ));
                        }
                        let circle = if let Segment::Arc { centre, turn, .. } = s {
                            let c = point(centre);
                            let a = sub(&start, &c);
                            let b = sub(&end, &c);
                            let r = dot(&a, &a);
                            if r != dot(&b, &b) {
                                return Err(bad(
                                    "sketch.arc-radius",
                                    "arc endpoints have different distances from the centre",
                                ));
                            }
                            Some((c, r, *turn))
                        } else {
                            None
                        };
                        if let Segment::Bezier { controls, .. } = s {
                            let pieces = bezier::spans(&start, controls, &end, dec)?;
                            if !pieces.is_empty() {
                                segments.extend(pieces.into_iter().map(|controls| Arc {
                                    ids: vec![id.clone()],
                                    start: controls[0].clone(),
                                    end: controls[controls.len() - 1].clone(),
                                    circle: None,
                                    bezier: Some(controls),
                                    full: false,
                                }));
                                continue;
                            }
                        }
                        Arc {
                            ids: vec![id.clone()],
                            start,
                            end,
                            circle,
                            bezier: None,
                            full: false,
                        }
                    }
                };
                segments.push(arc);
            }
            boundaries.push(Boundary {
                segments,
                depth: 0,
                parent: None,
            });
        }
        // Segments whose boxes are apart have no common point.
        let segments: Vec<(usize, usize)> = boundaries
            .iter()
            .enumerate()
            .flat_map(|(i, boundary)| (0..boundary.segments.len()).map(move |k| (i, k)))
            .collect();
        let boxes: Vec<Box2> = segments
            .iter()
            .map(|&(i, k)| boundaries[i].segments[k].bounds())
            .collect();
        let mut near = meeting_boxes(&boxes);
        // One loop is searched for a crossing of its own before it meets others.
        near.sort_by_key(|&(a, b)| (segments[a].0, segments[b].0, a, b));
        for (first, second) in near {
            let ((i, k), (j, l)) = (segments[first], segments[second]);
            let count = boundaries[i].segments.len();
            let adjacent = i == j && ((k + 1) % count == l || (l + 1) % count == k);
            if meet(
                &boundaries[i].segments[k],
                &boundaries[j].segments[l],
                adjacent,
                dec,
            )? {
                return Err(bad(
                    if i == j {
                        "sketch.self-intersection"
                    } else {
                        "sketch.loop-intersection"
                    },
                    "sketch loops must neither cross nor touch",
                ));
            }
        }
        // A loop inside another has its box inside the other's.
        let mut whole: Vec<Option<Box2>> = vec![None; boundaries.len()];
        for (&(i, _), bounds) in segments.iter().zip(boxes) {
            let joined = match whole[i].take() {
                None => bounds,
                Some(old) => std::array::from_fn(|axis| {
                    let ([a, b], [c, d]) = (&old[axis], &bounds[axis]);
                    [a.min(c).clone(), b.max(d).clone()]
                }),
            };
            whole[i] = Some(joined);
        }
        let whole: Vec<Box2> = whole
            .into_iter()
            .map(|bounds| bounds.expect("a loop has a segment"))
            .collect();
        let mut enclosing = vec![Vec::new(); boundaries.len()];
        for (first, second) in meeting_boxes(&whole) {
            for (i, j) in [(first, second), (second, first)] {
                let start = &boundaries[i].segments[0].start;
                let within = (0..2).all(|axis| {
                    whole[j][axis][0] <= start[axis] && start[axis] <= whole[j][axis][1]
                });
                if within && enclosed(&boundaries[j].segments, start, dec)? {
                    enclosing[i].push(j);
                }
            }
        }
        for loops in &mut enclosing {
            loops.sort_unstable();
        }
        for i in 0..boundaries.len() {
            boundaries[i].depth = enclosing[i].len();
            boundaries[i].parent = enclosing[i]
                .iter()
                .copied()
                .max_by_key(|j| enclosing[*j].len());
            if ccw(&boundaries[i].segments, dec)? != (boundaries[i].depth % 2 == 0) {
                boundaries[i].segments.reverse();
                for s in &mut boundaries[i].segments {
                    s.reversed();
                }
            }
            merge(&mut boundaries[i].segments);
        }
        Ok(Self {
            pose,
            loops: boundaries,
            ellipse_frame: None,
        })
    }

    /// Whether the profile has no material.
    pub fn is_empty(&self) -> bool {
        self.loops.is_empty()
    }

    pub(crate) fn world(&self, p: &P, offset: &RVector3) -> RPoint3 {
        let mapped;
        let p = if let Some(frame) = &self.ellipse_frame {
            mapped = frame.forward(p);
            &mapped
        } else {
            p
        };
        rational_point(
            &self.pose,
            &RPoint3::new(p[0].clone(), p[1].clone(), Rational::zero()),
        )
        .plus(offset)
    }

    pub(crate) fn has_bezier(&self) -> bool {
        self.loops
            .iter()
            .flat_map(|b| &b.segments)
            .any(|s| s.bezier.is_some())
    }

    pub(crate) fn require_circular(&self, code: &'static str) -> Result<(), Refusal> {
        if self.has_bezier() {
            return Err(bad(
                "features.bezier-profile",
                "this operation does not yet accept Bezier profiles",
            ));
        }
        if self.ellipse_frame.is_some() {
            Err(bad(
                code,
                "this operation does not yet accept ellipse profiles",
            ))
        } else {
            Ok(())
        }
    }
}

// Constructors receive rational recipe poses; transformed runtime geometry does not use these adapters.
pub(crate) fn rational_point(pose: &Pose, p: &RPoint3) -> RPoint3 {
    pose.apply_rational_point(p)
        .expect("profile frames come from rational recipe quaternions")
}
pub(crate) fn rational_vector(pose: &Pose, v: &RVector3) -> RVector3 {
    pose.apply_rational_vector(v)
        .expect("profile frames come from rational recipe quaternions")
}

/// Whether two segments, one after the other, run on along one carrier.
fn runs_on(a: &Arc, b: &Arc) -> bool {
    match (&a.circle, &b.circle) {
        (Some(x), Some(y)) => x == y,
        (None, None) if a.bezier.is_none() && b.bezier.is_none() => {
            let u = sub(&a.end, &a.start);
            let v = sub(&b.end, &b.start);
            cross(&u, &v).is_zero() && dot(&u, &v).sign() == Sign::Positive
        }
        _ => false,
    }
}

/// Joins neighbours that run on along one carrier, each keeping its ids.
fn merge(segments: &mut Vec<Arc>) {
    fn join(a: &mut Arc, b: Arc) {
        a.end = b.end;
        a.ids.extend(b.ids);
        a.full = a.start == a.end;
    }
    let mut kept: Vec<Arc> = Vec::with_capacity(segments.len());
    for segment in segments.drain(..) {
        match kept.last_mut() {
            Some(last) if runs_on(last, &segment) => join(last, segment),
            _ => kept.push(segment),
        }
    }
    // The last runs on into the first, which it then takes in.
    if kept.len() > 1 && runs_on(&kept[kept.len() - 1], &kept[0]) {
        let first = kept.remove(0);
        join(kept.last_mut().expect("another segment"), first);
    }
    *segments = kept;
}

type Box2 = [[Rational; 2]; 2];

/// Every pair of closed boxes with a common point, in the order of a search of
/// all pairs.
fn meeting_boxes(boxes: &[Box2]) -> Vec<(usize, usize)> {
    // Rounded outward: apart there is apart.
    let rounded: Vec<[[f64; 2]; 2]> = boxes
        .iter()
        .map(|bounds| {
            bounds.each_ref().map(|[lo, hi]| {
                [
                    lo.to_f64_nearest().next_down(),
                    hi.to_f64_nearest().next_up(),
                ]
            })
        })
        .collect();
    let mut found = crate::near_pairs::near_pairs(&rounded);
    found.retain(|&(a, b)| {
        (0..2).all(|axis| {
            boxes[a][axis][0] <= boxes[b][axis][1] && boxes[b][axis][0] <= boxes[a][axis][1]
        })
    });
    found
}

/// A starved decision must reach the caller with its code and bound intact,
/// whatever code this wrapper reports. See docs/NOT-EXACT-INVENTORY.md.
#[cfg(test)]
mod undecided_evidence {
    use super::*;
    use catallax_numbers::{BudgetPolicy, Decider, NotExact, Outcome, Real};

    fn starved() -> Decider {
        Decider::new(BudgetPolicy {
            max_precision_bits: 64,
            max_work: 0,
        })
    }

    fn undecided(value: &Real) -> NotExact {
        match starved().sign(value) {
            Outcome::NotExact(decision) => decision,
            other => panic!("an empty allowance must stop undecided: {other:?}"),
        }
    }

    #[test]
    fn feature_sign_keeps_the_decision() {
        let value = Real::from(2).sqrt();
        let decision = undecided(&value);
        let refusal = sign(&value, &mut starved()).unwrap_err();
        assert_eq!(refusal.code, "features.precision");
        assert_eq!(refusal.undecided(), Some(&decision));
    }
}

#[cfg(test)]
mod meeting_boxes_tests {
    use super::*;

    #[test]
    fn a_sweep_finds_the_pairs_that_a_search_of_all_pairs_does() {
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut draw = |below: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            Rational::from_ratio((state % below) as i64, 7).unwrap()
        };
        for (count, spread) in [(0, 9), (1, 9), (60, 40), (90, 900)] {
            // Whole sevenths, so that many boxes only touch.
            let boxes: Vec<Box2> = (0..count)
                .map(|_| {
                    [0, 1].map(|_| {
                        let low = draw(spread);
                        let high = &low + &draw(40);
                        [low, high]
                    })
                })
                .collect();
            let mut expected = Vec::new();
            for a in 0..count {
                for b in a + 1..count {
                    if (0..2).all(|i| {
                        boxes[a][i][0] <= boxes[b][i][1] && boxes[b][i][0] <= boxes[a][i][1]
                    }) {
                        expected.push((a, b));
                    }
                }
            }
            assert_eq!(meeting_boxes(&boxes), expected);
        }
    }
}
