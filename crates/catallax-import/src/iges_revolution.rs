//! IGES surfaces of revolution (type 120).
//!
//! A 120 turns its generatrix about its axis line, counter-clockwise about the
//! line's direction, from its start angle to its terminate angle; the written
//! generatrix is at angle zero. Strict reading reads one only by exact
//! identity, for a generatrix in one half-plane bounded by the axis: a line
//! parallel to the axis is a cylinder, a line perpendicular to it a plane, an
//! arc centred on the axis a sphere and any other arc a ring torus, when their
//! radii are rational. Any other such generatrix, including an oblique line, is
//! the exact rational B-spline revolution of its curve. A generatrix whose own
//! data disagree, such as an arc whose ends are not equidistant from its
//! centre, is refused with the disagreement measured. The swept range is kept:
//! every trim must lie inside it, decided with certified angles. A written
//! angle never states a full turn exactly, since 2 pi is not a decimal.
//!
//! The repair route's reconcile operation moves an inconsistent arc's centre
//! to the one point that keeps both its ends and the specialization it is
//! written for, and extends a sweep to the trims it falls short of. Both are
//! measured against the written source and recorded.

use catallax_numbers::{Ball, Decider, Rational, Sign, StrictSign};
use catallax_shapes::spline_tools::RationalSplineCurve;

use crate::exact::{cross, dot, is_zero, rational_sqrt, sub};
use crate::iges_sew::Piece;
use crate::{Curve, ImportRefusal, Placement, SemiAngle, StepSplineCurve, Surface, Vec3};

/// Working precision of the angle enclosures, in bits.
const BITS: u32 = 256;

/// A support surface as read, with how it relates to the IGES definition.
#[derive(Clone, Debug)]
pub(crate) struct ReadSurface {
    /// The exact surface.
    pub surface: Surface,
    /// Whether the surface's normal is the IGES surface normal. A
    /// specialized surface of revolution may run against it.
    pub agrees: bool,
    /// A surface of revolution's swept range and generatrix.
    pub sweep: Option<Sweep>,
}

impl ReadSurface {
    /// A surface read as written, with nothing to keep beside it.
    pub fn plain(surface: Surface) -> Self {
        Self {
            surface,
            agrees: true,
            sweep: None,
        }
    }
}

/// One trim piece as a sweep sees it: its name, curve and ends.
pub(crate) type Trim<'a> = (&'a str, &'a Curve, &'a Vec3, &'a Vec3);

/// The curve a 120 turns, in model space.
#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)] // One per surface of revolution, never collected in bulk.
pub(crate) enum Generatrix {
    /// A line segment (110, or a two-point degree-one 126 of equal weights).
    Line {
        entity: usize,
        start: Vec3,
        end: Vec3,
    },
    /// A circular arc (100), counter-clockwise about its unit normal from its
    /// start to its end. Its data are as written: its ends need not be
    /// equidistant from its centre.
    Arc {
        entity: usize,
        centre: Vec3,
        start: Vec3,
        end: Vec3,
        normal: Vec3,
    },
    /// A rational B-spline curve (126).
    Spline {
        entity: usize,
        curve: StepSplineCurve,
    },
}

impl Generatrix {
    /// The generatrix as an exact rational B-spline curve.
    pub(crate) fn profile(&self, dec: &Decider) -> Result<StepSplineCurve, ImportRefusal> {
        match self {
            Self::Line { start, end, .. } => line_spline(start, end, dec),
            Self::Arc {
                centre,
                start,
                end,
                normal,
                ..
            } => {
                let r2 = dot(&sub(start, centre), &sub(start, centre));
                arc_spline(centre, start, end, normal, &r2, dec)
            }
            Self::Spline { curve, .. } => Ok(curve.clone()),
        }
    }

    pub fn entity(&self) -> usize {
        match self {
            Self::Line { entity, .. } | Self::Arc { entity, .. } | Self::Spline { entity, .. } => {
                *entity
            }
        }
    }
}

/// A 120 as written, in model space.
#[derive(Clone, Debug)]
pub(crate) struct RawRevolution {
    pub entity: usize,
    pub form: u32,
    /// The axis line's start, and its direction to its end.
    pub origin: Vec3,
    pub axis: Vec3,
    pub generatrix: Generatrix,
    /// Start and terminate angles, in radians as written.
    pub start: Rational,
    pub terminate: Rational,
}

/// The swept range and generatrix of a surface of revolution: its parameter
/// domain, (generatrix parameter, angle).
#[derive(Clone, Debug)]
pub(crate) struct Sweep {
    /// The 120 directory entry and form.
    pub entity: usize,
    pub form: u32,
    /// A point of the axis and its direction.
    pub origin: Vec3,
    pub axis: Vec3,
    /// The direction from the axis towards the generatrix, at angle zero.
    pub reference: Vec3,
    /// Start and terminate angles, in radians.
    pub start: Rational,
    pub terminate: Rational,
    /// Whether the sweep is a full turn, from the start angle round to it.
    pub full: bool,
    /// The generatrix, at angle zero.
    pub generatrix: Generatrix,
    /// An upper bound on any surface point's distance from the axis, in mm.
    pub reach: Rational,
    /// The length tolerance the file states, in millimetres.
    pub tolerance: Rational,
}

/// The half-plane bounded by the axis that holds the generatrix.
struct Frame {
    origin: Vec3,
    axis: Vec3,
    /// Towards the generatrix, perpendicular to the axis.
    reference: Vec3,
}

impl Frame {
    /// The part of `p - origin` perpendicular to the axis.
    fn radial(&self, p: &Vec3) -> Vec3 {
        reject(&sub(p, &self.origin), &self.axis)
    }
}

fn reject(v: &Vec3, axis: &Vec3) -> Vec3 {
    let along = &dot(v, axis) / &dot(axis, axis);
    std::array::from_fn(|i| &v[i] - &(&along * &axis[i]))
}

fn scale(v: &Vec3, k: &Rational) -> Vec3 {
    std::array::from_fn(|i| &v[i] * k)
}

fn add(a: &Vec3, b: &Vec3) -> Vec3 {
    std::array::from_fn(|i| &a[i] + &b[i])
}

fn ball(q: &Rational) -> Ball {
    Ball::from_rational(q, BITS)
}

fn root(q: &Rational) -> Ball {
    ball(q).sqrt().expect("nonnegative square")
}

/// Whether `|sqrt(q) - r| <= tolerance`, proved with a ball.
pub(crate) fn root_within(q: &Rational, r: &Rational, tolerance: &Rational) -> bool {
    if tolerance.sign() != Sign::Positive {
        return rational_sqrt(q).is_some_and(|exact| exact == *r);
    }
    let d = root(q) - ball(r);
    d.hi() <= *tolerance && d.lo() >= -tolerance.clone()
}

/// The simplest rational square root of `q` within `tolerance`, when there is
/// one.
pub(crate) fn radius_within(q: &Rational, tolerance: &Rational) -> Option<Rational> {
    if let Some(exact) = rational_sqrt(q) {
        return Some(exact);
    }
    if tolerance.sign() != Sign::Positive {
        return None;
    }
    let near = Rational::from_f64_exact(q.to_f64_nearest().sqrt())?;
    let slack = &near * &Rational::from_ratio(1, 1_000_000_000_000_000)?;
    let candidate = Rational::simplest_between(&(&near - &slack), &(&near + &slack))?;
    root_within(q, &candidate, tolerance).then_some(candidate)
}

/// Whether `p` is within `tolerance` of the plane through `origin` with normal `normal`.
fn plane_within(p: &Vec3, origin: &Vec3, normal: &Vec3, tolerance: &Rational) -> bool {
    let d = dot(&sub(p, origin), normal);
    if tolerance.sign() != Sign::Positive {
        d.is_zero()
    } else {
        &d * &d <= tolerance * tolerance * dot(normal, normal)
    }
}

/// Whether `p` lies in the closed half-space `(p - origin) . direction >= 0`
/// or within `tolerance` outside it.
fn side_within(p: &Vec3, origin: &Vec3, direction: &Vec3, tolerance: &Rational) -> bool {
    let d = dot(&sub(p, origin), direction);
    if d.sign() != Sign::Negative || tolerance.sign() != Sign::Positive {
        return d.sign() != Sign::Negative;
    }
    &d * &d <= tolerance * tolerance * dot(direction, direction)
}

/// A short decimal rational for the angle of a rational slope.
fn angle_of_slope(slope: &Rational) -> Rational {
    let angle = ball(slope).atan();
    Rational::parse(&angle.mid().to_decimal_bounds(15).0).unwrap_or_else(|_| Rational::zero())
}

fn positive(b: &Ball) -> bool {
    b.sign() == Some(StrictSign::Positive)
}

fn negative(b: &Ball) -> bool {
    b.sign() == Some(StrictSign::Negative)
}

/// Whether the counter-clockwise arc about `normal` from direction `s` to
/// direction `e` passes direction `w`; all three lie in the arc's plane. A
/// full circle (equal directions) passes every direction.
fn arc_passes(normal: &Vec3, s: &Vec3, e: &Vec3, w: &Vec3) -> bool {
    let turn = |a: &Vec3, b: &Vec3| dot(normal, &cross(a, b)).sign();
    let same = |a: &Vec3, b: &Vec3| is_zero(&cross(a, b)) && dot(a, b).sign() == Sign::Positive;
    if same(s, e) || same(w, s) || same(w, e) {
        return true;
    }
    match turn(s, e) {
        Sign::Positive => turn(s, w) == Sign::Positive && turn(w, e) == Sign::Positive,
        Sign::Negative => !(turn(e, w) == Sign::Positive && turn(w, s) == Sign::Positive),
        // A half turn passes the side its normal turns towards.
        Sign::Zero => turn(s, w) == Sign::Positive,
    }
}

/// Whether an arc of centre `c` and squared radius `r2` stays where
/// `(p - origin) . f >= 0`, for `f` in the arc's plane.
fn arc_on_side(
    origin: &Vec3,
    f: &Vec3,
    c: &Vec3,
    s: &Vec3,
    e: &Vec3,
    n: &Vec3,
    r2: &Rational,
) -> bool {
    let beta = |p: &Vec3| dot(&sub(p, origin), f);
    if beta(s).sign() == Sign::Negative || beta(e).sign() == Sign::Negative {
        return false;
    }
    let centre = beta(c);
    // The whole circle is on the side when its lowest point is.
    if centre.sign() != Sign::Negative && &centre * &centre >= r2 * &dot(f, f) {
        return true;
    }
    // Otherwise the arc must not pass its lowest point, in direction -f.
    let away: Vec3 = f.each_ref().map(|x| -x.clone());
    !arc_passes(n, &sub(s, c), &sub(e, c), &away)
}

fn within(a: &Vec3, b: &Vec3, tolerance: &Rational) -> bool {
    if tolerance.sign() != Sign::Positive {
        return a == b;
    }
    let d = sub(a, b);
    dot(&d, &d) <= tolerance * tolerance
}

fn parallel_dirs(a: &Vec3, b: &Vec3, tolerance: &Rational) -> bool {
    let cr = cross(a, b);
    if tolerance.sign() != Sign::Positive {
        return is_zero(&cr);
    }
    let limit = tolerance * tolerance;
    dot(&cr, &cr) <= limit * (dot(a, a) * dot(b, b))
}

fn perpendicular_dirs(a: &Vec3, b: &Vec3, tolerance: &Rational) -> bool {
    let d = dot(a, b);
    if tolerance.sign() != Sign::Positive {
        return d.is_zero();
    }
    let limit = tolerance * tolerance;
    &d * &d <= limit * (dot(a, a) * dot(b, b))
}

#[allow(clippy::too_many_arguments)]
fn arc_on_side_within(
    origin: &Vec3,
    f: &Vec3,
    c: &Vec3,
    s: &Vec3,
    e: &Vec3,
    n: &Vec3,
    radius: &Rational,
    tolerance: &Rational,
) -> bool {
    let beta = |p: &Vec3| dot(&sub(p, origin), f);
    let f2 = dot(f, f);
    let relaxed = |v: &Rational| {
        if v.sign() != Sign::Negative {
            return true;
        }
        if tolerance.sign() != Sign::Positive {
            return false;
        }
        let limit = tolerance * tolerance;
        (v * v) <= (&limit * &f2)
    };
    if !relaxed(&beta(s)) || !relaxed(&beta(e)) {
        return false;
    }
    let centre = beta(c);
    if centre.sign() != Sign::Negative {
        let margin = if tolerance.sign() == Sign::Positive {
            radius - tolerance
        } else {
            radius.clone()
        };
        if margin.sign() != Sign::Positive || &centre * &centre >= &(&margin * &margin) * &f2 {
            return true;
        }
    }
    let away: Vec3 = f.each_ref().map(|x| -x.clone());
    !arc_passes(n, &sub(s, c), &sub(e, c), &away)
}

/// The rational quadratic B-spline of an arc of centre `c` and squared radius
/// `r2`, counter-clockwise about the unit normal `n` from `s` to `e`. It
/// breaks at quarter turns from `s`, which are rational points because `n` is a
/// unit vector, and each piece of at most a quarter turn has the rational
/// weights 1, 1 and 2 / (1 + cos) of its own angle.
fn arc_spline(
    c: &Vec3,
    s: &Vec3,
    e: &Vec3,
    n: &Vec3,
    r2: &Rational,
    dec: &Decider,
) -> Result<StepSplineCurve, ImportRefusal> {
    let a = sub(s, c);
    let quarter = |v: &Vec3| cross(n, v);
    let turns = [
        a.clone(),
        quarter(&a),
        a.each_ref().map(|x| -x.clone()),
        quarter(&a).each_ref().map(|x| -x.clone()),
    ];
    let b = sub(e, c);
    let full = is_zero(&sub(&a, &b));
    // The quarter turns strictly inside the arc, in order.
    let mut breaks: Vec<Vec3> = Vec::new();
    for turn in turns.iter().skip(1) {
        if full || (arc_passes(n, &a, &b, turn) && !is_zero(&sub(turn, &b))) {
            breaks.push(turn.clone());
        } else {
            break;
        }
    }
    let mut ends: Vec<Vec3> = vec![a];
    ends.extend(breaks);
    ends.push(b);
    let mut controls: Vec<Vec3> = vec![s.clone()];
    let mut weights = vec![Rational::one()];
    let mut knots = vec![Rational::zero(); 3];
    let mut carried = Rational::one();
    for (i, pair) in ends.windows(2).enumerate() {
        let (p, q) = (&pair[0], &pair[1]);
        let cosine_r2 = dot(p, q);
        let denominator = r2 + &cosine_r2;
        if denominator.sign() != Sign::Positive {
            return Err(ImportRefusal::Malformed {
                detail: "an arc piece reaches a half turn".into(),
            });
        }
        // Tangent intersection, and the end weight 2 r2 / (r2 + p.q).
        let tangent = add(c, &scale(&add(p, q), &(r2 / &denominator)));
        let end_weight = &(&Rational::from_i64(2) * r2) / &denominator;
        controls.push(tangent);
        weights.push(carried.clone());
        controls.push(add(c, q));
        carried = &carried * &end_weight;
        weights.push(carried.clone());
        let knot = Rational::from_i64(i as i64 + 1);
        knots.push(knot.clone());
        knots.push(knot);
    }
    let last = knots.pop().expect("one piece");
    knots.push(last.clone());
    knots.push(last);
    let geometry = RationalSplineCurve::new(2, knots, controls, weights, dec)
        .map_err(crate::recognize::source_error)?;
    Ok(StepSplineCurve {
        geometry,
        closed: Some(full),
        self_intersect: None,
    })
}

/// A two-point degree-one B-spline.
fn line_spline(a: &Vec3, b: &Vec3, dec: &Decider) -> Result<StepSplineCurve, ImportRefusal> {
    let knots = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
    let geometry = RationalSplineCurve::new(
        1,
        knots,
        vec![a.clone(), b.clone()],
        vec![Rational::one(), Rational::one()],
        dec,
    )
    .map_err(crate::recognize::source_error)?;
    Ok(StepSplineCurve {
        geometry,
        closed: Some(false),
        self_intersect: None,
    })
}

/// A certified decimal enclosure of `|sqrt(a) - sqrt(b)|`.
fn root_difference(a: &Rational, b: &Rational) -> (Rational, Rational) {
    let difference = (a - b).abs();
    if difference.is_zero() {
        return (Rational::zero(), Rational::zero());
    }
    let sum = &root(a) + &root(b);
    let value = ball(&difference)
        .checked_div(&sum)
        .expect("a positive sum of roots");
    (value.lo().max(Rational::zero()), value.hi())
}

impl RawRevolution {
    fn refused(&self, why: impl std::fmt::Display) -> ImportRefusal {
        ImportRefusal::Unsupported {
            entity: format!("D{}", self.entity),
            type_name: format!("IGES 120 form {} (SURFACE OF REVOLUTION {why})", self.form),
            refusal: None,
        }
    }

    /// Strict reading: the written data must agree exactly.
    #[cfg(test)]
    pub fn strict(&self, dec: &Decider) -> Result<ReadSurface, ImportRefusal> {
        self.strict_within(dec, &Rational::zero())
    }

    /// Strict reading with a length tolerance from the file.
    pub fn strict_within(
        &self,
        dec: &Decider,
        tolerance: &Rational,
    ) -> Result<ReadSurface, ImportRefusal> {
        if self.terminate <= self.start {
            return Err(self.refused("whose terminate angle is not above its start angle"));
        }
        if let Some(why) = self.disagreement(tolerance) {
            return Err(self.refused(why));
        }
        self.surface_within(dec, tolerance)
    }

    /// How a generatrix arc's own data disagree, if they do beyond the file's
    /// resolution.
    fn disagreement(&self, tolerance: &Rational) -> Option<String> {
        let Generatrix::Arc {
            entity,
            centre,
            start,
            end,
            ..
        } = &self.generatrix
        else {
            return None;
        };
        let (rs, re) = (
            dot(&sub(start, centre), &sub(start, centre)),
            dot(&sub(end, centre), &sub(end, centre)),
        );
        if rs == re {
            return None;
        }
        let (lo, hi) = root_difference(&rs, &re);
        // A tangential rounding of coordinates changes the squared radius only
        // by about the square of a coordinate's last place; a radial one is
        // larger and the arc still disagrees.
        let tangent_rounding = Rational::from_ratio(1, 1_000_000_000_000_000_000).unwrap();
        if tolerance.sign() == Sign::Positive && hi <= tangent_rounding {
            return None;
        }
        Some(format!(
            "whose generatrix D{entity} is a circular arc whose ends are not equidistant from its centre: their distances differ by {} to {} mm",
            lo.to_decimal_bounds(3).0,
            hi.to_decimal_bounds(3).1
        ))
    }

    /// The half-plane bounded by the axis that holds the generatrix, refused
    /// when the generatrix leaves it.
    fn frame_within(&self, tolerance: &Rational) -> Result<Frame, ImportRefusal> {
        if is_zero(&self.axis) {
            return Err(ImportRefusal::Malformed {
                detail: format!("D{} has an axis line of zero length", self.entity),
            });
        }
        let mut frame = Frame {
            origin: self.origin.clone(),
            axis: self.axis.clone(),
            reference: [Rational::zero(), Rational::zero(), Rational::zero()],
        };
        let points: Vec<Vec3> = match &self.generatrix {
            Generatrix::Line { start, end, .. } => vec![start.clone(), end.clone()],
            Generatrix::Arc {
                centre,
                start,
                end,
                normal,
                ..
            } => {
                let radial2 = |p: &Vec3| {
                    let radial = frame.radial(p);
                    dot(&radial, &radial)
                };
                let limit = tolerance * tolerance;
                if radial2(start) > limit || radial2(end) > limit {
                    vec![start.clone(), end.clone()]
                } else {
                    vec![
                        start.clone(),
                        end.clone(),
                        add(centre, &cross(normal, &sub(start, centre))),
                        centre.clone(),
                    ]
                }
            }
            Generatrix::Spline { curve, .. } => curve.geometry.controls().to_vec(),
        };
        let mut reference: Option<Vec3> = None;
        let mut widest = Rational::zero();
        for point in &points {
            let radial = frame.radial(point);
            let squared = dot(&radial, &radial);
            if squared > widest {
                widest = squared;
                reference = Some(radial);
            }
        }
        let Some(reference) = reference else {
            return Err(self.refused("whose generatrix lies on its axis"));
        };
        frame.reference = reference;
        let plane = cross(&frame.axis, &frame.reference);
        let in_plane = |p: &Vec3| plane_within(p, &frame.origin, &plane, tolerance);
        let on_side = |p: &Vec3| side_within(p, &frame.origin, &frame.reference, tolerance);
        let inside = match &self.generatrix {
            Generatrix::Line { start, end, .. } => {
                in_plane(start) && in_plane(end) && on_side(start) && on_side(end)
            }
            Generatrix::Arc {
                centre,
                start,
                end,
                normal,
                ..
            } => {
                let r2 = dot(&sub(start, centre), &sub(start, centre));
                is_zero(&cross(normal, &plane))
                    && in_plane(centre)
                    && arc_on_side(
                        &frame.origin,
                        &frame.reference,
                        centre,
                        start,
                        end,
                        normal,
                        &r2,
                    )
            }
            Generatrix::Spline { curve, .. } => curve
                .geometry
                .controls()
                .iter()
                .all(|p| in_plane(p) && on_side(p)),
        };
        if !inside {
            return Err(self.refused(format!(
                "whose generatrix D{} is not in one half-plane bounded by its axis",
                self.generatrix.entity()
            )));
        }
        Ok(frame)
    }

    /// The exact surface of a generatrix whose data agree.
    pub fn surface(&self, dec: &Decider) -> Result<ReadSurface, ImportRefusal> {
        self.surface_within(dec, &Rational::zero())
    }

    fn surface_within(
        &self,
        dec: &Decider,
        tolerance: &Rational,
    ) -> Result<ReadSurface, ImportRefusal> {
        let frame = self.frame_within(tolerance)?;
        let (surface, agrees) = self.specialized_within(&frame, dec, tolerance)?;
        Ok(ReadSurface {
            surface,
            agrees,
            sweep: self.sweep_within(&frame, tolerance)?,
        })
    }

    /// The IGES normal at a generatrix point `p` off the axis, where the
    /// generatrix runs along `tangent`: the generatrix tangent crossed with the
    /// direction the turn moves `p`.
    fn iges_normal(&self, p: &Vec3, tangent: &Vec3) -> Vec3 {
        cross(tangent, &cross(&self.axis, &sub(p, &self.origin)))
    }

    fn specialized_within(
        &self,
        frame: &Frame,
        dec: &Decider,
        tolerance: &Rational,
    ) -> Result<(Surface, bool), ImportRefusal> {
        let place = |origin: Vec3| Placement {
            origin,
            axis: self.axis.clone(),
            ref_dir: frame.reference.clone(),
        };
        let foot = |p: &Vec3| {
            let along = &dot(&sub(p, &self.origin), &self.axis) / &dot(&self.axis, &self.axis);
            add(&self.origin, &scale(&self.axis, &along))
        };
        let radial2 = |p: &Vec3| {
            let r = frame.radial(p);
            dot(&r, &r)
        };
        match &self.generatrix {
            Generatrix::Line { start, end, .. } => {
                let tangent = sub(end, start);
                let p = if radial2(start) >= radial2(end) {
                    start
                } else {
                    end
                };
                let axis = &self.axis;
                let axis2 = dot(axis, axis);
                let tangent2 = dot(&tangent, &tangent);
                let axial = dot(&tangent, axis);
                let axial_sq = &(&axial * &axial) / &axis2;
                let perp_sq = &tangent2 - &axial_sq;
                let (axial_small, perp_small) = if tolerance.sign() == Sign::Positive {
                    let limit = tolerance * tolerance;
                    (axial_sq <= limit, perp_sq <= limit)
                } else {
                    (axial.is_zero(), perp_sq.is_zero())
                };
                if axial_small && !perp_small {
                    let normal = self.iges_normal(start, &tangent);
                    let agrees = dot(&normal, axis).sign() == Sign::Positive;
                    return Ok((Surface::Plane(place(foot(start))), agrees));
                }
                if perp_small
                    && !axial_small
                    && let Some(radius) = radius_within(&radial2(start), tolerance)
                    && root_within(&radial2(start), &radius, tolerance)
                    && root_within(&radial2(end), &radius, tolerance)
                {
                    let normal = self.iges_normal(p, &tangent);
                    let agrees = dot(&normal, &frame.radial(p)).sign() == Sign::Positive;
                    return Ok((
                        Surface::Cylinder(place(self.origin.clone()), radius),
                        agrees,
                    ));
                }
                if let (Some(r_start), Some(r_end)) = (
                    radius_within(&radial2(start), tolerance),
                    radius_within(&radial2(end), tolerance),
                ) {
                    let t = |q: &Vec3| &dot(&sub(q, &self.origin), axis) / &axis2;
                    let (t_start, t_end) = (t(start), t(end));
                    let dt = &t_end - &t_start;
                    let dr = &r_end - &r_start;
                    if dt.sign() != Sign::Zero && dr.sign() != Sign::Zero {
                        let length = rational_sqrt(&axis2);
                        let slope = match &length {
                            Some(len) => &dr / &(&dt * len),
                            None => &dr / &dt,
                        };
                        let (axis_dir, positive_slope) = if slope.sign() == Sign::Negative {
                            (
                                std::array::from_fn(|i| -axis[i].clone()),
                                Rational::zero() - slope,
                            )
                        } else {
                            (axis.clone(), slope)
                        };
                        let mut placed = place(foot(start));
                        placed.axis = axis_dir;
                        let normal = self.iges_normal(start, &tangent);
                        let agrees = dot(&normal, &frame.radial(start)).sign() == Sign::Positive;
                        return Ok((
                            Surface::Cone(
                                placed,
                                r_start,
                                SemiAngle {
                                    value: angle_of_slope(&positive_slope),
                                    degrees: false,
                                    slope: Some(positive_slope),
                                },
                            ),
                            agrees,
                        ));
                    }
                }
            }
            Generatrix::Arc {
                centre,
                start,
                end,
                normal,
                ..
            } => {
                let r2 = dot(&sub(start, centre), &sub(start, centre));
                let r2_end = dot(&sub(end, centre), &sub(end, centre));
                let radius = if let Some(exact) = rational_sqrt(&r2) {
                    Some(exact)
                } else if tolerance.sign() == Sign::Positive {
                    radius_within(&r2, tolerance)
                } else {
                    None
                };
                if let Some(radius) = radius
                    && root_within(&r2, &radius, tolerance)
                    && root_within(&r2_end, &radius, tolerance)
                {
                    // A regular point of the turn and the arc's tangent there.
                    let p = [
                        start.clone(),
                        end.clone(),
                        add(centre, &cross(normal, &sub(start, centre))),
                    ]
                    .into_iter()
                    .find(|p| !radial2(p).is_zero())
                    .expect("a generatrix point off the axis");
                    let iges = self.iges_normal(&p, &cross(normal, &sub(&p, centre)));
                    let agrees = dot(&iges, &sub(&p, centre)).sign() == Sign::Positive;
                    let major2 = radial2(centre);
                    let centered = if major2.is_zero() {
                        true
                    } else if tolerance.sign() == Sign::Positive {
                        root(&major2).hi() <= *tolerance
                    } else {
                        false
                    };
                    if centered {
                        return Ok((Surface::Sphere(place(foot(centre)), radius), agrees));
                    }
                    if let Some(major) = radius_within(&major2, tolerance)
                        && major > radius
                    {
                        return Ok((Surface::Torus(place(foot(centre)), major, radius), agrees));
                    }
                }
            }
            Generatrix::Spline { .. } => {}
        }
        // The exact rational B-spline revolution of the generatrix. Its first
        // parameter turns, so its normal runs against the IGES normal.
        let profile = match &self.generatrix {
            Generatrix::Line { start, end, .. } => line_spline(start, end, dec)?,
            Generatrix::Arc {
                centre,
                start,
                end,
                normal,
                ..
            } => {
                let r2 = dot(&sub(start, centre), &sub(start, centre));
                arc_spline(centre, start, end, normal, &r2, dec)?
            }
            Generatrix::Spline { curve, .. } => curve.clone(),
        };
        let surface = crate::recognize::revolved(
            profile,
            &self.origin,
            &self.axis,
            dec,
            crate::SourceFormat::Iges,
        )?;
        Ok((Surface::BSpline(surface), false))
    }

    /// An upper bound on the generatrix's distance from the axis.
    fn reach(&self, frame: &Frame) -> Rational {
        let distance = |p: &Vec3| {
            let r = frame.radial(p);
            root(&dot(&r, &r)).hi()
        };
        match &self.generatrix {
            Generatrix::Line { start, end, .. } => distance(start).max(distance(end)),
            Generatrix::Arc { centre, start, .. } => {
                &distance(centre) + &root(&dot(&sub(start, centre), &sub(start, centre))).hi()
            }
            Generatrix::Spline { curve, .. } => curve
                .geometry
                .controls()
                .iter()
                .map(distance)
                .max()
                .expect("controls"),
        }
    }

    fn sweep_within(
        &self,
        frame: &Frame,
        tolerance: &Rational,
    ) -> Result<Option<Sweep>, ImportRefusal> {
        let width = ball(&(&self.terminate - &self.start));
        let turn = &Ball::pi(BITS) * &ball(&Rational::from_i64(2));
        let short = &turn - &width;
        let full =
            negative(&short) || (tolerance.sign() == Sign::Positive && short.hi() <= *tolerance);
        if !full && !positive(&short) {
            return Err(self.refused("whose sweep could not be compared with a full turn"));
        }
        Ok(Some(Sweep {
            entity: self.entity,
            form: self.form,
            origin: self.origin.clone(),
            axis: self.axis.clone(),
            reference: frame.reference.clone(),
            start: self.start.clone(),
            terminate: self.terminate.clone(),
            full,
            generatrix: self.generatrix.clone(),
            reach: self.reach(frame),
            tolerance: tolerance.clone(),
        }))
    }
}

/// Where a trim piece lies about a sweep's axis.
enum Extent {
    /// On the axis: every angle.
    Axis,
    /// A whole parallel: a full turn.
    Full,
    /// At one angle: a meridian.
    At(Ball),
    /// From an angle, counter-clockwise through a positive span.
    Span(Ball, Ball),
}

/// How far a sweep falls short of the trims, in radians, at each end.
#[derive(Clone, Debug)]
pub(crate) struct Shortfall {
    /// The first trim piece outside the sweep.
    pub piece: String,
    /// Whether only a full turn holds the trims.
    pub full: bool,
    /// Extension needed before the start angle and after the terminate angle.
    pub before: Ball,
    pub after: Ball,
}

impl Sweep {
    /// Strict reading's refusal of a face whose trims leave this sweep.
    pub fn refusal(&self, face: &str, why: &str) -> ImportRefusal {
        ImportRefusal::Unsupported {
            entity: format!("D{}", self.entity),
            type_name: format!(
                "IGES 120 form {} (SURFACE OF REVOLUTION swept from {} to {} rad under face {face}: {why})",
                self.form,
                self.start.to_decimal_bounds(17).0,
                self.terminate.to_decimal_bounds(17).0
            ),
            refusal: None,
        }
    }

    /// Strict reading's check that every trim lies inside the sweep.
    pub fn require(&self, face: &str, pieces: &[Trim<'_>]) -> Result<(), ImportRefusal> {
        if self.full {
            return Ok(());
        }
        match self.shortfall(pieces) {
            Ok(None) => Ok(()),
            Ok(Some(short)) if short.full => Err(self.refusal(
                face,
                &format!(
                    "its trim {} needs a full turn, which the sweep falls short of by {} rad",
                    short.piece,
                    short.after.hi().to_decimal_bounds(3).1
                ),
            )),
            Ok(Some(short)) => Err(self.refusal(
                face,
                &format!(
                    "its trim {} lies outside the sweep by up to {} rad",
                    short.piece,
                    short
                        .before
                        .hi()
                        .max(short.after.hi())
                        .to_decimal_bounds(3)
                        .1
                ),
            )),
            Err(why) => Err(self.refusal(face, &format!("{why}, so the sweep cannot be checked"))),
        }
    }

    fn turn() -> Ball {
        &Ball::pi(BITS) * &ball(&Rational::from_i64(2))
    }

    /// The angle of a point about the axis, or `None` on the axis.
    fn angle(&self, p: &Vec3) -> Option<Ball> {
        let v = sub(p, &self.origin);
        let x = dot(&v, &self.reference);
        let y = dot(&v, &cross(&self.axis, &self.reference));
        match (x.sign(), y.sign()) {
            (Sign::Zero, Sign::Zero) => None,
            (Sign::Positive, Sign::Zero) => Some(ball(&Rational::zero())),
            (Sign::Negative, Sign::Zero) => Some(Ball::pi(BITS)),
            _ => {
                let length = root(&dot(&self.axis, &self.axis));
                let y = ball(&y).checked_div(&length).expect("nonzero axis");
                Ball::atan2(&y, &ball(&x))
            }
        }
    }

    fn on_axis(&self, p: &Vec3) -> bool {
        let offset = cross(&sub(p, &self.origin), &self.axis);
        if self.tolerance.sign() == Sign::Positive {
            let limit = &self.tolerance * &self.tolerance;
            dot(&offset, &offset) <= limit * dot(&self.axis, &self.axis)
        } else {
            is_zero(&offset)
        }
    }

    /// An off-axis point and its angle, for a curve in a plane through the axis.
    fn meridian(&self, points: &[Vec3]) -> Option<Extent> {
        let off: Vec<&Vec3> = points.iter().filter(|p| !self.on_axis(p)).collect();
        let first = off.first()?;
        let normal = cross(&self.axis, &sub(first, &self.origin));
        let side = reject(&sub(first, &self.origin), &self.axis);
        let fits = points.iter().all(|p| {
            plane_within(p, &self.origin, &normal, &self.tolerance)
                && side_within(p, &self.origin, &side, &self.tolerance)
        });
        if !fits {
            return None;
        }
        if self.tolerance.sign() == Sign::Positive {
            let seam = cross(&self.axis, &self.reference);
            let seam2 = dot(&seam, &seam);
            let offset = sub(first, &self.origin);
            let across = dot(&offset, &seam);
            if seam2.sign() == Sign::Positive
                && dot(&offset, &self.reference).sign() != Sign::Negative
                && (&across * &across) <= (&self.tolerance * &self.tolerance) * seam2
            {
                return Some(Extent::At(ball(&Rational::zero())));
            }
        }
        self.angle(first).map(Extent::At)
    }

    fn extent(&self, curve: &Curve, start: &Vec3, end: &Vec3) -> Result<Extent, &'static str> {
        if self.on_axis(start) && self.on_axis(end) && matches!(curve, Curve::Line(..)) {
            return Ok(Extent::Axis);
        }
        match curve {
            Curve::Line(..) => self
                .meridian(&[start.clone(), end.clone()])
                .ok_or("a line that is not a meridian"),
            Curve::Circle(place, radius) => {
                let c = &place.origin;
                let n = &place.axis;
                if self.on_axis(c) && parallel_dirs(n, &self.axis, &self.tolerance) {
                    if within(start, end, &self.tolerance) {
                        return Ok(Extent::Full);
                    }
                    let (a, b) = (
                        self.angle(start).ok_or("a parallel through the axis")?,
                        self.angle(end).ok_or("a parallel through the axis")?,
                    );
                    let (from, to) = if dot(n, &self.axis).sign() == Sign::Positive {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    let mut span = &to - &from;
                    if !positive(&span) {
                        span = &span + &Self::turn();
                    }
                    return Ok(Extent::Span(from, span));
                }
                // A meridian arc lies in a plane through the axis, on one side.
                if perpendicular_dirs(n, &self.axis, &self.tolerance)
                    && plane_within(c, &self.origin, n, &self.tolerance)
                {
                    let a = sub(start, c);
                    let quarter = add(c, &scale(&cross(n, &a), &unit_scale(n)));
                    let candidates = [start.clone(), end.clone(), quarter];
                    let off = candidates
                        .iter()
                        .find(|p| !self.on_axis(p))
                        .ok_or("an arc on the axis")?;
                    let side = reject(&sub(off, &self.origin), &self.axis);
                    if arc_on_side_within(
                        &self.origin,
                        &side,
                        c,
                        start,
                        end,
                        n,
                        radius,
                        &self.tolerance,
                    ) {
                        return self.angle(off).map(Extent::At).ok_or("an arc on the axis");
                    }
                }
                Err("an arc that is neither a parallel nor a meridian")
            }
            Curve::BSpline(spline) => self.meridian(spline.geometry.controls()).ok_or(
                "a spline that is not a meridian, as where a turned face is cut at a \
                     slant, which is not read from IGES yet; a STEP file of the part opens",
            ),
            _ => Err("a curve that is neither a parallel nor a meridian"),
        }
    }

    /// How far this sweep falls short of the given trim pieces; `Ok(None)` when
    /// they all lie inside it. A piece whose position about the axis cannot
    /// be decided is an error naming it.
    pub fn shortfall(&self, pieces: &[Trim<'_>]) -> Result<Option<Shortfall>, String> {
        if self.full {
            return Ok(None);
        }
        let turn = Self::turn();
        let width = ball(&(&self.terminate - &self.start));
        let start = ball(&self.start);
        let zero = ball(&Rational::zero());
        let mut result: Option<Shortfall> = None;
        let mut need = |piece: &str, full: bool, before: Ball, after: Ball| {
            let entry = result.get_or_insert_with(|| Shortfall {
                piece: piece.into(),
                full: false,
                before: zero.clone(),
                after: zero.clone(),
            });
            entry.full |= full;
            if positive(&(&before - &entry.before)) {
                entry.before = before;
            }
            if positive(&(&after - &entry.after)) {
                entry.after = after;
            }
        };
        // An angle relative to the start, brought into [0, 2 pi).
        let relative = |angle: &Ball| -> Result<Ball, String> {
            let mut a = angle - &start;
            for _ in 0..4 {
                if negative(&a) {
                    a = &a + &turn;
                } else if !negative(&(&a - &turn)) {
                    a = &a - &turn;
                } else {
                    return Ok(a);
                }
            }
            Err("an angle could not be placed in the sweep".into())
        };
        for &(name, curve, a, b) in pieces {
            let extent = self
                .extent(curve, a, b)
                .map_err(|why| format!("its trim {name} is {why}"))?;
            let (from, span) = match extent {
                Extent::Axis => continue,
                Extent::Full => {
                    need(name, true, zero.clone(), &turn - &width);
                    continue;
                }
                Extent::At(angle) => (relative(&angle)?, zero.clone()),
                Extent::Span(angle, span) => (relative(&angle)?, span),
            };
            let end = &from + &span;
            let over = &end - &width;
            if !positive(&over) {
                if negative(&over) || over.is_exact_zero() {
                    continue;
                }
                return Err(format!("its trim {name} could not be placed in the sweep"));
            }
            if self.tolerance.sign() == Sign::Positive && over.hi() <= self.tolerance {
                continue;
            }
            // Extend after the terminate angle, or before the start angle when
            // the piece starts just below it and that is shorter.
            let back = &turn - &from;
            let beyond = &(&end - &turn) - &width;
            let after_back = if positive(&beyond) {
                beyond
            } else {
                zero.clone()
            };
            let back_cost = if positive(&(&after_back - &back)) {
                after_back.clone()
            } else {
                back.clone()
            };
            if positive(&(&over - &back_cost)) {
                need(name, false, back, after_back);
            } else {
                need(name, false, zero.clone(), over);
            }
        }
        if let Some(short) = &result
            && self.tolerance.sign() == Sign::Positive
            && short.before.hi() <= self.tolerance
            && short.after.hi() <= self.tolerance
        {
            return Ok(None);
        }
        Ok(result)
    }
}

/// Where a whole parallel lies along the generatrix.
enum Place {
    /// Through the generatrix's start or end, decided exactly.
    Start,
    End,
    /// Strictly between them, at this position.
    Inside(Ball),
}

/// One trim loop in the surface's parameters.
enum Shape {
    /// A loop that does not go round the axis, and whether it runs
    /// counter-clockwise in (generatrix parameter, angle).
    Closed { ccw: bool },
    /// One whole parallel, where it lies and whether it is written running
    /// with the turn.
    Round { place: Place, with_turn: bool },
}

/// One trim piece placed about the axis.
#[allow(clippy::large_enum_variant)] // One per trim piece, for one loop at a time.
enum Placed {
    /// A meridian, at one angle.
    Meridian(Ball),
    /// An arc of a parallel: its circle and its signed angle of travel.
    Parallel {
        centre: Vec3,
        radius: Rational,
        travel: Ball,
    },
}

impl Sweep {
    /// Which loops of a face on this surface run against the directions its
    /// parameters give them: the outer loop counter-clockwise and every other
    /// loop clockwise in (generatrix parameter, angle), where the IGES normal
    /// keeps the face on a loop's left. IGES bounds a trimmed surface by the
    /// interior of its loops in the parameter domain, whatever way they are
    /// written, so their written directions decide nothing. A loop that does
    /// not go round the axis has the sign of its parameter area. On a full
    /// turn, whole parallels cut the surface into bands along the generatrix;
    /// the face takes every other band, the one choice that leaves no band
    /// empty and none open at a generatrix end that is not a pole.
    pub fn sides(
        &self,
        face: &str,
        loops: &[Vec<(Piece, bool)>],
    ) -> Result<Vec<bool>, ImportRefusal> {
        match self.decide_sides(loops) {
            Ok(reversed) => Ok(reversed),
            Err(why) => {
                let ends = self
                    .generatrix_ends()
                    .map_err(|why| self.refusal(face, &why))?;
                if self.full && self.on_axis(&ends.0) && self.on_axis(&ends.1) {
                    // A full turn between two poles is a closed surface with
                    // no band ends; its ordinary closed trims keep the IGES
                    // left-of-loop side.
                    Ok(vec![false; loops.len()])
                } else {
                    Err(self.refusal(face, &why))
                }
            }
        }
    }

    fn decide_sides(&self, loops: &[Vec<(Piece, bool)>]) -> Result<Vec<bool>, String> {
        let shapes = loops
            .iter()
            .map(|ring| self.shape(ring))
            .collect::<Result<Vec<_>, _>>()?;
        let mut rounds: Vec<(usize, &Place, bool)> = shapes
            .iter()
            .enumerate()
            .filter_map(|(i, shape)| match shape {
                Shape::Round { place, with_turn } => Some((i, place, *with_turn)),
                Shape::Closed { .. } => None,
            })
            .collect();
        // Without whole parallels the first loop is the outer one; with them
        // every other loop is a hole.
        let mut reversed: Vec<bool> = shapes
            .iter()
            .enumerate()
            .map(|(i, shape)| match shape {
                Shape::Closed { ccw } => *ccw != (i == 0 && rounds.is_empty()),
                Shape::Round { .. } => false,
            })
            .collect();
        if rounds.is_empty() {
            return Ok(reversed);
        }
        let (a, b) = self.generatrix_ends()?;
        let order = |place: &Place| match place {
            Place::Start => 0,
            Place::Inside(_) => 1,
            Place::End => 2,
        };
        let mut undecided = false;
        rounds.sort_by(|x, y| match (x.1, y.1) {
            (Place::Inside(p), Place::Inside(q)) => {
                let d = q - p;
                if positive(&d) {
                    std::cmp::Ordering::Less
                } else if negative(&d) {
                    std::cmp::Ordering::Greater
                } else {
                    undecided = true;
                    std::cmp::Ordering::Equal
                }
            }
            (p, q) => order(p).cmp(&order(q)),
        });
        let k = rounds.len();
        let repeated = rounds
            .windows(2)
            .any(|w| order(w[0].1) == order(w[1].1) && order(w[0].1) != 1);
        if undecided || repeated {
            return Err(
                "two of its whole parallels could not be told apart along the generatrix".into(),
            );
        }
        // Band j lies between parallels j - 1 and j: band 0 touches the
        // generatrix's start, band k its end.
        let poles = (self.on_axis(&a), self.on_axis(&b));
        let empty_first = matches!(rounds[0].1, Place::Start);
        let empty_last = matches!(rounds[k - 1].1, Place::End);
        let valid = |parity: usize| {
            (0..=k).filter(|j| j % 2 == parity).all(|j| {
                let empty = (j == 0 && empty_first) || (j == k && empty_last);
                let open = (j == 0 && !poles.0) || (j == k && !poles.1);
                !empty && !open
            })
        };
        let parity = match (valid(0), valid(1)) {
            (true, false) => 0,
            (false, true) => 1,
            _ => {
                return Err(
                    "its whole parallels do not decide which bands of the surface the face covers"
                        .into(),
                );
            }
        };
        for (j, (i, _, with_turn)) in rounds.iter().enumerate() {
            // A band above a parallel lies on the left of it running against
            // the turn.
            let above = (j + 1) % 2 == parity;
            reversed[*i] = *with_turn == above;
        }
        Ok(reversed)
    }

    /// The generatrix's start and end points.
    fn generatrix_ends(&self) -> Result<(Vec3, Vec3), String> {
        match &self.generatrix {
            Generatrix::Line { start, end, .. } | Generatrix::Arc { start, end, .. } => {
                Ok((start.clone(), end.clone()))
            }
            Generatrix::Spline { curve, .. } => {
                let g = &curve.geometry;
                let knots = g.knots();
                let d = g.degree();
                let clamped = knots[..=d].iter().all(|u| *u == knots[0])
                    && knots[knots.len() - 1 - d..]
                        .iter()
                        .all(|u| *u == knots[knots.len() - 1]);
                let controls = g.controls();
                let weights = g.weights();
                if !clamped || weights.iter().any(|w| w.sign() != Sign::Positive) {
                    return Err("its generatrix spline is not clamped with positive weights".into());
                }
                Ok((controls[0].clone(), controls[controls.len() - 1].clone()))
            }
        }
    }

    /// The meridian coordinates of a generatrix point, written at angle zero:
    /// its distance from the axis and its height along it.
    fn written(&self, q: &Vec3) -> Option<[Ball; 2]> {
        let w = sub(q, &self.origin);
        Some([
            ball(&dot(&w, &self.reference))
                .checked_div(&root(&dot(&self.reference, &self.reference)))?,
            ball(&dot(&w, &self.axis)).checked_div(&root(&dot(&self.axis, &self.axis)))?,
        ])
    }

    /// A coordinate increasing along the generatrix from its start to its
    /// end, at meridian coordinates \`[r, h]\`: the angle travelled along an arc,
    /// else the height or the distance from the axis, whichever the line or
    /// spline's control polygon is strictly monotone in.
    fn coordinate(&self, rh: &[Ball; 2]) -> Option<Ball> {
        let zero = ball(&Rational::zero());
        match &self.generatrix {
            Generatrix::Arc {
                centre,
                start,
                normal,
                ..
            } => {
                let [cr, ch] = self.written(centre)?;
                let [sr, sh] = self.written(start)?;
                let (ar, ah) = (&sr - &cr, &sh - &ch);
                let (br, bh) = (&rh[0] - &cr, &rh[1] - &ch);
                let mut y = &(&ar * &bh) - &(&ah * &br);
                if dot(normal, &cross(&self.reference, &self.axis)).sign() == Sign::Negative {
                    y = &zero - &y;
                }
                let x = &(&ar * &br) + &(&ah * &bh);
                let t = Ball::atan2(&y, &x)?;
                if negative(&t) {
                    Some(&t + &Self::turn())
                } else {
                    positive(&t).then_some(t)
                }
            }
            Generatrix::Line { start, end, .. } => self.monotone(&[start.clone(), end.clone()], rh),
            Generatrix::Spline { curve, .. } => self.monotone(curve.geometry.controls(), rh),
        }
    }

    fn monotone(&self, points: &[Vec3], rh: &[Ball; 2]) -> Option<Ball> {
        let zero = ball(&Rational::zero());
        let along = |towards: &Vec3| {
            let values: Vec<Rational> = points
                .iter()
                .map(|q| dot(&sub(q, &self.origin), towards))
                .collect();
            let sign = (&values[1] - &values[0]).sign();
            (sign != Sign::Zero && values.windows(2).all(|w| (&w[1] - &w[0]).sign() == sign))
                .then_some(sign)
        };
        let (sign, value) = if let Some(sign) = along(&self.axis) {
            (sign, &rh[1])
        } else {
            (along(&self.reference)?, &rh[0])
        };
        Some(if sign == Sign::Positive {
            value.clone()
        } else {
            &zero - value
        })
    }

    /// The coordinate at the generatrix's start and end.
    fn end_positions(&self) -> Result<(Ball, Ball), String> {
        let missing = || "its generatrix could not be placed along itself".to_string();
        let (a, b) = self.generatrix_ends()?;
        if let Generatrix::Arc { .. } = &self.generatrix {
            let end = if a == b {
                Self::turn()
            } else {
                self.coordinate(&self.written(&b).ok_or_else(missing)?)
                    .ok_or_else(missing)?
            };
            return Ok((ball(&Rational::zero()), end));
        }
        let at = |q: &Vec3| {
            self.written(q)
                .and_then(|rh| self.coordinate(&rh))
                .ok_or_else(missing)
        };
        Ok((at(&a)?, at(&b)?))
    }

    /// Whether the parallel about `centre` passes through `q`.
    fn through(&self, centre: &Vec3, radius: &Rational, q: &Vec3) -> bool {
        let d = sub(q, centre);
        if self.tolerance.sign() == Sign::Positive {
            plane_within(q, centre, &self.axis, &self.tolerance)
                && root_within(&dot(&d, &d), radius, &self.tolerance)
        } else {
            dot(&d, &self.axis).is_zero() && dot(&d, &d) == radius * radius
        }
    }

    /// Whether a meridian of a circular generatrix is run, as the loop goes,
    /// towards the generatrix's end.
    fn runs_forward(&self, piece: &Piece, along: bool) -> Result<bool, String> {
        let open = || format!("its trim {} does not say which way it runs", piece.name);
        let Generatrix::Arc { centre, normal, .. } = &self.generatrix else {
            return Err(open());
        };
        let Curve::Circle(place, _) = &piece.curve else {
            return Err(open());
        };
        // A quarter turn on from the start, the way the circle runs.
        let quarter = add(
            &place.origin,
            &scale(
                &cross(&place.axis, &sub(&piece.start, &place.origin)),
                &unit_scale(&place.axis),
            ),
        );
        let meridian = |q: &Vec3| {
            let v = sub(q, &self.origin);
            let radial = reject(&v, &self.axis);
            let height =
                ball(&dot(&v, &self.axis)).checked_div(&root(&dot(&self.axis, &self.axis)))?;
            Some([root(&dot(&radial, &radial)), height])
        };
        let [cr, ch] = self.written(centre).ok_or_else(open)?;
        let [ar, ah] = meridian(&piece.start).ok_or_else(open)?;
        let [br, bh] = meridian(&quarter).ok_or_else(open)?;
        let y = &(&(&ar - &cr) * &(&bh - &ch)) - &(&(&ah - &ch) * &(&br - &cr));
        let turned = dot(normal, &cross(&self.reference, &self.axis)).sign() == Sign::Negative;
        if positive(&y) {
            Ok(along != turned)
        } else if negative(&y) {
            Ok(along == turned)
        } else {
            Err(open())
        }
    }

    /// Where a parallel through the seam of a closed generatrix lies: at the
    /// end the meridian before it in the loop runs to.
    fn seam_side(
        &self,
        ring: &[(Piece, bool)],
        placed: &[Placed],
        k: usize,
    ) -> Result<Place, String> {
        let before = (1..ring.len())
            .map(|back| (k + ring.len() - back) % ring.len())
            .find(|&j| matches!(placed[j], Placed::Meridian(_)))
            .ok_or("a parallel through both ends of its generatrix")?;
        let (piece, along) = &ring[before];
        Ok(if self.runs_forward(piece, *along)? {
            Place::End
        } else {
            Place::Start
        })
    }

    /// Whether an angle is the seam of a full turn, as near as the file states
    /// its lengths on a circle of this radius.
    fn on_seam(&self, angle: &Ball, radius: &Rational) -> bool {
        let turn = Self::turn();
        let reach = ball(&self.tolerance);
        (-2i64..=2).any(|turns| {
            let off = &(angle - &ball(&self.start)) - &(&turn * &ball(&Rational::from_i64(turns)));
            let arc = &off * &ball(radius);
            off.is_exact_zero()
                || self.tolerance.sign() == Sign::Positive
                    && negative(&(&arc - &reach))
                    && positive(&(&arc + &reach))
        })
    }

    /// Where a parallel through `point` lies along the generatrix.
    fn place(&self, centre: &Vec3, radius: &Rational, point: &Vec3) -> Result<Place, String> {
        let (a, b) = self.generatrix_ends()?;
        match (
            self.through(centre, radius, &a),
            self.through(centre, radius, &b),
        ) {
            (true, false) => Ok(Place::Start),
            (false, true) => Ok(Place::End),
            (true, true) => Err("a parallel through both ends of its generatrix".into()),
            (false, false) => {
                let v = sub(point, &self.origin);
                let radial = reject(&v, &self.axis);
                let rh = [
                    root(&dot(&radial, &radial)),
                    ball(&dot(&v, &self.axis))
                        .checked_div(&root(&dot(&self.axis, &self.axis)))
                        .ok_or("a degenerate axis")?,
                ];
                let x = self
                    .coordinate(&rh)
                    .ok_or("a parallel that could not be placed along the generatrix")?;
                let (lo, hi) = self.end_positions()?;
                if positive(&(&x - &lo)) && positive(&(&hi - &x)) {
                    Ok(Place::Inside(x))
                } else {
                    Err("a parallel not decidedly between the generatrix's ends".into())
                }
            }
        }
    }

    fn position(&self, place: &Place) -> Result<Ball, String> {
        let (lo, hi) = self.end_positions()?;
        Ok(match place {
            Place::Start => lo,
            Place::End => hi,
            Place::Inside(x) => x.clone(),
        })
    }

    fn placed(&self, piece: &Piece, along: bool) -> Result<Placed, String> {
        let name = &piece.name;
        let extent = self
            .extent(&piece.curve, &piece.start, &piece.end)
            .map_err(|why| format!("its trim {name} is {why}"))?;
        let span = match extent {
            Extent::Axis => return Err(format!("its trim {name} runs along the axis")),
            Extent::At(angle) => return Ok(Placed::Meridian(angle)),
            Extent::Full => Self::turn(),
            Extent::Span(_, span) => span,
        };
        let Curve::Circle(place, radius) = &piece.curve else {
            return Err(format!("its trim {name} is not a circle"));
        };
        let with_turn = (dot(&place.axis, &self.axis).sign() == Sign::Positive) == along;
        Ok(Placed::Parallel {
            centre: place.origin.clone(),
            radius: radius.clone(),
            travel: if with_turn {
                span
            } else {
                &ball(&Rational::zero()) - &span
            },
        })
    }

    /// An angle from the start angle, in [0, 2 pi): on a full turn it must
    /// lie decidedly off the seam, where the domain has two copies of it.
    fn unrolled(&self, angle: &Ball) -> Result<Ball, String> {
        let turn = Self::turn();
        let mut a = angle - &ball(&self.start);
        for _ in 0..4 {
            if negative(&a) {
                a = &a + &turn;
            } else if positive(&(&a - &turn)) || (&a - &turn).is_exact_zero() {
                a = &a - &turn;
            } else if self.full && a.is_exact_zero() {
                return Ok(a);
            } else if self.full && !(positive(&a) && negative(&(&a - &turn))) {
                break;
            } else {
                return Ok(a);
            }
        }
        Err(
            "a trim through a pole lies on the seam of a full turn, so its side is not decided"
                .into(),
        )
    }

    fn shape(&self, ring: &[(Piece, bool)]) -> Result<Shape, String> {
        let zero = ball(&Rational::zero());
        let placed = ring
            .iter()
            .map(|(piece, along)| self.placed(piece, *along))
            .collect::<Result<Vec<_>, _>>()?;
        let (a, b) = self.generatrix_ends()?;
        // A full turn round a closed generatrix, or a seam loop through the
        // poles with no parallel, bounds the whole closed surface. Its loop
        // edges are seams, so its written direction decides nothing.
        if self.full
            && (within(&a, &b, &self.tolerance)
                || placed.iter().all(|p| matches!(p, Placed::Meridian(_))))
        {
            return Ok(Shape::Closed { ccw: true });
        }
        let mut total = zero.clone();
        let mut area = zero.clone();
        for (k, ((piece, along), here)) in ring.iter().zip(&placed).enumerate() {
            if let Placed::Parallel {
                centre,
                radius,
                travel,
            } = here
            {
                let seam = matches!(self.generatrix, Generatrix::Arc { .. })
                    && within(&a, &b, &self.tolerance)
                    && self.through(centre, radius, &a);
                let place = if seam {
                    self.seam_side(ring, &placed, k)?
                } else {
                    self.place(centre, radius, &piece.start)?
                };
                let x = self.position(&place)?;
                total = &total + travel;
                area = &area + &(&x * travel);
            }
            // A pass through a pole, a degenerate edge of the domain.
            let end = if *along { &piece.end } else { &piece.start };
            if self.on_axis(end) {
                let (Placed::Meridian(from), Placed::Meridian(to)) =
                    (here, &placed[(k + 1) % ring.len()])
                else {
                    return Err(format!(
                        "its trim {} meets the axis off a meridian",
                        piece.name
                    ));
                };
                let (lo, hi) = self.end_positions()?;
                let x = if within(end, &a, &self.tolerance) {
                    lo
                } else if within(end, &b, &self.tolerance) {
                    hi
                } else {
                    return Err(format!(
                        "its trim {} meets the axis away from the generatrix's ends",
                        piece.name
                    ));
                };
                let jump = &self.unrolled(to)? - &self.unrolled(from)?;
                total = &total + &jump;
                area = &area + &(&x * &jump);
            }
        }
        let turn = Self::turn();
        let pi = Ball::pi(BITS);
        let winding = [-1i64, 0, 1].into_iter().find(|w| {
            let d = &total - &(&turn * &ball(&Rational::from_i64(*w)));
            negative(&(&d - &pi)) && positive(&(&d + &pi))
        });
        match winding {
            Some(0) if positive(&area) => Ok(Shape::Closed { ccw: true }),
            Some(0) if negative(&area) => Ok(Shape::Closed { ccw: false }),
            Some(0) => {
                Err("a trim loop whose side in the surface's parameters is not decided".into())
            }
            Some(w) if self.full => {
                // One whole parallel, possibly in several arcs, with any seam
                // meridians through a pole beside it.
                let mut circles = placed.iter().filter_map(|p| match p {
                    Placed::Parallel { centre, radius, .. } => Some((centre, radius)),
                    Placed::Meridian(_) => None,
                });
                let Some((centre, radius)) = circles.next() else {
                    return Err("a trim loop round the axis that is not one parallel".into());
                };
                if !circles.all(|c| c == (centre, radius)) {
                    return Err("a trim loop round the axis that is not one parallel".into());
                }
                if !placed.iter().all(|p| match p {
                    Placed::Parallel { .. } => true,
                    Placed::Meridian(angle) => self.on_seam(angle, radius),
                }) {
                    return Err("a trim loop round the axis that is not one parallel".into());
                }
                Ok(Shape::Round {
                    place: self.place(centre, radius, &ring[0].0.start)?,
                    with_turn: w > 0,
                })
            }
            _ => Err("a trim loop that does not close in the surface's parameters".into()),
        }
    }
}

/// A value rounded up to two significant decimal digits, strictly above it;
/// zero stays zero.
fn coarse_up(q: &Rational) -> Rational {
    if q.sign() != Sign::Positive {
        return Rational::zero();
    }
    Rational::parse(&q.to_decimal_bounds(2).1)
        .ok()
        .filter(|r| r > q)
        .unwrap_or_else(|| q * &Rational::from_i64(2))
}

/// `1 / |n|` when `|n|` is rational, else one: a quarter-turn helper for
/// circles whose normal need not be a unit vector.
fn unit_scale(n: &Vec3) -> Rational {
    rational_sqrt(&dot(n, n))
        .and_then(|length| length.recip())
        .unwrap_or_else(Rational::one)
}

/// One measured change a repair makes to a surface of revolution, before the
/// repair route holds it to the policy.
pub(crate) struct RevolutionMove {
    /// The source entity that moved: the generatrix or the 120.
    pub entity: usize,
    /// Whether it is the generatrix (a curve) rather than the surface.
    pub curve: bool,
    pub definition: String,
    pub reason: String,
    /// Certified bounds of the movement against the written source, in mm.
    pub lower: Rational,
    pub upper: Rational,
}

/// A 120 made consistent, with what moved.
pub(crate) struct Reconciled {
    pub surface: ReadSurface,
    pub moves: Vec<RevolutionMove>,
}

/// One candidate generating arc.
struct Candidate {
    centre: Vec3,
    start: Vec3,
    end: Vec3,
    /// Upper bound of its distance from the written arc's circles, in mm.
    upper: Rational,
    what: &'static str,
}

impl RawRevolution {
    /// The repair route's reading of this 120 under the trims of one face.
    ///
    /// An arc generatrix whose ends are not equidistant from its centre gets
    /// the centre that keeps both ends: on the axis when the written centre
    /// is on it (so a sphere stays a sphere), else on the ends' bisector
    /// nearest the written centre. Moving an end instead is a candidate only
    /// when it stays rational. The smallest movement wins; two candidates
    /// further apart than `limit` are an ambiguity, not a choice. A sweep
    /// short of the face's trims is extended to them, to a full turn when a
    /// trim is a whole parallel. Every change is bounded against the written
    /// data, never against an earlier repair.
    pub fn reconcile(
        &self,
        face: &str,
        trims: &[Trim<'_>],
        limit: &Rational,
        dec: &Decider,
    ) -> Result<Reconciled, String> {
        if self.terminate <= self.start {
            return Err(format!(
                "D{}: the terminate angle is not above the start angle",
                self.entity
            ));
        }
        let mut repaired = self.clone();
        let mut moves = Vec::new();
        if let Some(why) = self.disagreement(&Rational::zero()) {
            let chosen = self.candidate(limit)?;
            let Generatrix::Arc { entity, normal, .. } = &self.generatrix else {
                unreachable!("only an arc disagrees with itself");
            };
            moves.push(RevolutionMove {
                entity: *entity,
                curve: true,
                definition: format!(
                    "distance from the repaired arc to the written circle through either end ({})",
                    chosen.what
                ),
                reason: format!("D{}: {why}", self.entity),
                lower: Rational::zero(),
                upper: chosen.upper.clone(),
            });
            moves.push(RevolutionMove {
                entity: self.entity,
                curve: false,
                definition: "distance from the repaired surface to the written generatrix turned through the sweep".into(),
                reason: format!("D{}: its generatrix D{entity} was made consistent", self.entity),
                lower: Rational::zero(),
                upper: chosen.upper.clone(),
            });
            repaired.generatrix = Generatrix::Arc {
                entity: *entity,
                centre: chosen.centre,
                start: chosen.start,
                end: chosen.end,
                normal: normal.clone(),
            };
        }
        let mut surface = repaired
            .surface(dec)
            .map_err(|refusal| format!("{refusal:?}"))?;
        if let Some(sweep) = surface.sweep.clone()
            && let Some(short) = sweep
                .shortfall(trims)
                .map_err(|why| format!("D{} under face {face}: {why}", self.entity))?
        {
            // A partial extension is rounded up to two significant digits, so
            // the extended sweep holds the trims decidedly.
            let (before, after) = (coarse_up(&short.before.hi()), coarse_up(&short.after.hi()));
            let angle = if short.full {
                short.after.hi()
            } else {
                before.clone().max(after.clone())
            };
            let upper = &sweep.reach * &angle;
            if short.full {
                surface.sweep = Some(Sweep {
                    full: true,
                    ..sweep.clone()
                });
            } else {
                let mut extended = sweep.clone();
                extended.start = &sweep.start - &before;
                extended.terminate = &sweep.terminate + &after;
                if extended
                    .shortfall(trims)
                    .map_err(|why| why.to_string())?
                    .is_some()
                {
                    return Err(format!(
                        "D{} under face {face}: the extended sweep still misses a trim",
                        self.entity
                    ));
                }
                surface.sweep = Some(extended);
            }
            moves.push(RevolutionMove {
                entity: self.entity,
                curve: false,
                definition: "distance of any point the extended sweep adds from the written sweep, at most the surface's reach from its axis times the added angle".into(),
                reason: format!(
                    "D{} under face {face}: its trim {} {} the written sweep, by up to {} rad",
                    self.entity,
                    short.piece,
                    if short.full { "is a whole parallel, a full turn beyond" } else { "lies outside" },
                    angle.to_decimal_bounds(3).1
                ),
                lower: Rational::zero(),
                upper,
            });
        }
        Ok(Reconciled { surface, moves })
    }

    /// The candidate consistent arc with the least movement.
    fn candidate(&self, limit: &Rational) -> Result<Candidate, String> {
        let Generatrix::Arc {
            entity,
            centre,
            start,
            end,
            normal,
        } = &self.generatrix
        else {
            return Err(format!(
                "D{}: only an arc generatrix is reconciled",
                self.entity
            ));
        };
        let r2 = |p: &Vec3, c: &Vec3| dot(&sub(p, c), &sub(p, c));
        let (rs, re) = (r2(start, centre), r2(end, centre));
        // Movement of an arc through both written ends against the written
        // circles: twice the centre's movement plus the larger radius change.
        let bound = |c: &Vec3, radius2: &Rational| -> Rational {
            let moved = root(&r2(c, centre)).hi();
            let (_, a) = root_difference(radius2, &rs);
            let (_, b) = root_difference(radius2, &re);
            &(&Rational::from_i64(2) * &moved) + &a.max(b)
        };
        let mut candidates = Vec::new();
        let on_axis = is_zero(&cross(&sub(centre, &self.origin), &self.axis));
        if on_axis {
            // The point of the axis equidistant from both ends.
            let across = dot(&self.axis, &sub(end, start));
            if !across.is_zero() {
                let lambda = &(&r2(end, &self.origin) - &r2(start, &self.origin))
                    / &(&Rational::from_i64(2) * &across);
                let c = add(&self.origin, &scale(&self.axis, &lambda));
                let radius2 = r2(start, &c);
                candidates.push(Candidate {
                    upper: bound(&c, &radius2),
                    centre: c,
                    start: start.clone(),
                    end: end.clone(),
                    what: "centre moved along the axis to the point equidistant from both ends",
                });
            }
        } else if start != end {
            // The point of the ends' bisector nearest the written centre.
            let middle = scale(&add(start, end), &Rational::from_ratio(1, 2).expect("half"));
            let along = cross(normal, &sub(end, start));
            let t = &dot(&sub(centre, &middle), &along) / &dot(&along, &along);
            let c = add(&middle, &scale(&along, &t));
            let radius2 = r2(start, &c);
            candidates.push(Candidate {
                upper: bound(&c, &radius2),
                centre: c,
                start: start.clone(),
                end: end.clone(),
                what: "centre moved to the nearest point equidistant from both ends",
            });
        }
        // Moving one end radially onto the other's circle, when the moved end
        // stays rational. Every point keeps its distance to that circle.
        for moves_end in [true, false] {
            let (moving, fixed2, moving2) = if moves_end {
                (end, &rs, &re)
            } else {
                (start, &re, &rs)
            };
            if let Some(ratio) = rational_sqrt(&(fixed2 / moving2)) {
                let moved = add(centre, &scale(&sub(moving, centre), &ratio));
                let upper = root(&r2(&moved, moving)).hi();
                let (s, e, what) = if moves_end {
                    (
                        start.clone(),
                        moved,
                        "end moved onto the circle through the start",
                    )
                } else {
                    (
                        moved,
                        end.clone(),
                        "start moved onto the circle through the end",
                    )
                };
                candidates.push(Candidate {
                    upper,
                    centre: centre.clone(),
                    start: s,
                    end: e,
                    what,
                });
            }
        }
        candidates.sort_by(|a, b| a.upper.cmp(&b.upper));
        let mut candidates = candidates.into_iter();
        let best = candidates.next().ok_or_else(|| {
            format!(
                "D{}: no consistent arc keeps generatrix D{entity}'s ends and its specialization",
                self.entity
            )
        })?;
        for other in candidates {
            let apart = &root(&r2(&other.centre, &best.centre)).hi()
                + &root_difference(
                    &r2(&other.start, &other.centre),
                    &r2(&best.start, &best.centre),
                )
                .1;
            if &apart > limit {
                return Err(format!(
                    "D{}: generatrix D{entity} has two materially different consistent readings: {} and {}",
                    self.entity, best.what, other.what
                ));
            }
        }
        Ok(best)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(text: &str) -> Rational {
        Rational::parse(text).unwrap()
    }

    fn v(c: [&str; 3]) -> Vec3 {
        c.map(q)
    }

    fn arc(centre: [&str; 3], start: [&str; 3], end: [&str; 3], normal: [&str; 3]) -> Generatrix {
        Generatrix::Arc {
            entity: 5,
            centre: v(centre),
            start: v(start),
            end: v(end),
            normal: v(normal),
        }
    }

    fn line(start: [&str; 3], end: [&str; 3]) -> Generatrix {
        Generatrix::Line {
            entity: 5,
            start: v(start),
            end: v(end),
        }
    }

    /// A 120 about the z-axis, swept from zero.
    fn turned(generatrix: Generatrix, terminate: &str) -> RawRevolution {
        RawRevolution {
            entity: 7,
            form: 0,
            origin: v(["0", "0", "0"]),
            axis: v(["0", "0", "1"]),
            generatrix,
            start: Rational::zero(),
            terminate: q(terminate),
        }
    }

    #[test]
    fn arcs_become_exact_rational_quadratics_through_quarter_turns() {
        let dec = Decider::default();
        let (c, n, r2) = (v(["1", "2", "3"]), v(["0", "0", "1"]), q("25"));
        let s = v(["4", "6", "3"]);
        for (end, pieces) in [
            (["-3", "5", "3"], 1),
            (["1", "7", "3"], 1),
            (["-2", "-2", "3"], 2),
            (["5", "-1", "3"], 3),
            (["4", "6", "3"], 4),
        ] {
            let e = v(end);
            let spline = arc_spline(&c, &s, &e, &n, &r2, &dec).unwrap();
            let g = &spline.geometry;
            assert_eq!(g.degree(), 2);
            assert_eq!(g.controls().len(), 2 * pieces + 1, "{end:?}");
            let [lo, hi] = g.domain();
            assert_eq!(g.point_at(lo, &dec).unwrap(), s);
            assert_eq!(g.point_at(hi, &dec).unwrap(), e);
            for k in 0..=12 {
                let t = lo + &(&(hi - lo) * &Rational::from_ratio(k, 12).unwrap());
                let p = g.point_at(&t, &dec).unwrap();
                assert_eq!(dot(&sub(&p, &c), &sub(&p, &c)), r2, "{end:?} at {t}");
                assert_eq!(p[2], q("3"));
            }
        }
    }

    #[test]
    fn generatrices_specialize_by_exact_identity() {
        let dec = Decider::default();
        let sphere = turned(
            arc(
                ["0", "0", "0"],
                ["3", "0", "4"],
                ["0", "0", "5"],
                ["0", "-1", "0"],
            ),
            "1",
        );
        let read = sphere.strict(&dec).unwrap();
        assert!(matches!(&read.surface, Surface::Sphere(_, r) if *r == q("5")));
        // The IGES normal of a meridian running to the pole points inwards.
        assert!(!read.agrees);
        let cylinder = turned(line(["3", "0", "0"], ["3", "0", "5"]), "1")
            .strict(&dec)
            .unwrap();
        assert!(matches!(&cylinder.surface, Surface::Cylinder(_, r) if *r == q("3")));
        assert!(!cylinder.agrees);
        let plane = turned(line(["1", "0", "2"], ["4", "0", "2"]), "1")
            .strict(&dec)
            .unwrap();
        assert!(matches!(&plane.surface, Surface::Plane(p) if p.origin == v(["0", "0", "2"])));
        assert!(plane.agrees);
        let torus = turned(
            arc(
                ["5", "0", "0"],
                ["6", "0", "0"],
                ["4", "0", "0"],
                ["0", "-1", "0"],
            ),
            "1",
        )
        .strict(&dec)
        .unwrap();
        assert!(matches!(&torus.surface, Surface::Torus(_, a, b) if *a == q("5") && *b == q("1")));
        // An irrational radius is the exact rational spline revolution.
        let root = turned(
            arc(
                ["0", "0", "0"],
                ["1", "0", "1"],
                ["1", "0", "-1"],
                ["0", "1", "0"],
            ),
            "1",
        )
        .strict(&dec)
        .unwrap();
        assert!(matches!(
            &root.surface,
            Surface::BSpline(s) if s.closed[0] == Some(true)
                && s.source_format == crate::SourceFormat::Iges
        ));
        // An oblique line is a cone with its exact rational slope.
        let cone = turned(line(["1", "0", "0"], ["2", "0", "3"]), "1")
            .strict(&dec)
            .unwrap();
        assert!(matches!(&cone.surface, Surface::Cone(_, r, _) if *r == q("1")));
    }

    #[test]
    fn a_disagreeing_arc_gets_the_centre_that_keeps_both_ends() {
        let dec = Decider::default();
        let (x, z) = ("24.999999999999996", "43.30127018922194");
        let dome = turned(
            arc(
                ["0", "0", "0"],
                [x, "0", z],
                ["0", "0", "50"],
                ["0", "-1", "0"],
            ),
            "6.283185307179586",
        );
        assert!(matches!(
            dome.strict(&dec),
            Err(ImportRefusal::Unsupported { type_name, .. }) if type_name.contains("not equidistant")
        ));
        let chosen = dome.candidate(&q("0.001")).unwrap();
        let (x, z) = (q(x), q(z));
        let c = &(&(&q("2500") - &(&x * &x)) - &(&z * &z)) / &(&q("100") - &(&q("2") * &z));
        assert_eq!(chosen.centre, [Rational::zero(), Rational::zero(), c]);
        assert!(chosen.upper < q("0.0000000000002"));
    }

    #[test]
    fn a_cone_apex_rounded_off_the_axis_is_placed_by_file_tolerance() {
        let dec = Decider::default();
        let cone = turned(
            line(["-1.776356839E-15", "0", "-20"], ["12", "0", "0"]),
            "6.283185307",
        )
        .strict_within(&dec, &q("1E-07"))
        .expect("the apex is within the file resolution of the axis");
        assert!(matches!(cone.surface, Surface::Cone(..)));
        assert!(cone.sweep.is_some());
    }

    #[test]
    fn a_sweep_shortfall_inside_file_resolution_needs_no_correction() {
        let dec = Decider::default();
        let raw = turned(
            line(["10", "0", "0"], ["10", "0", "10"]),
            "1.5707963267948966",
        );
        let read = raw.strict_within(&dec, &q("1E-07")).unwrap();
        let sweep = read.sweep.expect("a partial turn");
        let meridian = Curve::Line(v(["0", "10", "0"]), v(["0", "10", "10"]));
        assert!(
            sweep
                .shortfall(&[("D9", &meridian, &v(["0", "10", "0"]), &v(["0", "10", "10"]))])
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn a_sweep_short_of_a_parallel_or_a_meridian_is_measured() {
        let dec = Decider::default();
        let quarter = arc(
            ["0", "0", "0"],
            ["10", "0", "0"],
            ["0", "0", "10"],
            ["0", "-1", "0"],
        );
        let below = turned(quarter.clone(), "1.5707963267948966")
            .strict(&dec)
            .unwrap();
        let sweep = below.sweep.expect("a quarter turn");
        let equator = Curve::Circle(
            Placement {
                origin: v(["0", "0", "0"]),
                axis: v(["0", "0", "1"]),
                ref_dir: v(["1", "0", "0"]),
            },
            q("10"),
        );
        let (a, b) = (v(["10", "0", "0"]), v(["0", "10", "0"]));
        let short = sweep
            .shortfall(&[("D9", &equator, &a, &b)])
            .unwrap()
            .expect("past pi/2 rounded down");
        assert!(!short.full);
        // The decimal 1.5707963267948966 is 1.92e-17 below pi/2.
        assert!(short.after.lo() > q("1.92E-17") && short.after.hi() < q("1.93E-17"));
        // Rounded up, the same trim lies inside.
        let above = turned(quarter.clone(), "1.5707963267948967")
            .strict(&dec)
            .unwrap();
        assert!(
            above
                .sweep
                .unwrap()
                .shortfall(&[("D9", &equator, &a, &b)])
                .unwrap()
                .is_none()
        );
        // A whole parallel needs a full turn.
        let ring = sweep
            .shortfall(&[("D9", &equator, &a, &a)])
            .unwrap()
            .unwrap();
        assert!(ring.full);
    }
}
