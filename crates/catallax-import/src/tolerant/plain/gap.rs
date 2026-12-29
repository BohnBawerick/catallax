//! The widest gap between an edge and a surface, over the whole edge.
//!
//! Stations at a fixed spacing do not see what an edge does between them. How
//! often it must be looked at follows from its form. Where a curve piece has
//! degree p and the surface an equation of degree k, the equation along the
//! piece is a polynomial of degree kp, so kp + 1 places settle it. Where the
//! next piece joins with m - 1 fewer derivatives than it could, (k - 1)p + m
//! further places do: the Schoenberg-Whitney count of a spline's own
//! freedoms (de Boor, "A Practical Guide to Splines", chapter XIII). A gap
//! cannot be zero at all of them and be open between. The widest gap found is
//! then climbed to its top, which is what OpenCASCADE's
//! `GeomLib_CheckCurveOnSurface` also reports.
//!
//! A swept or spline surface has no equation of a small degree. It counts as
//! a quadric, and each patch the edge crosses is a piece of its own.

use super::*;

/// How many summits are climbed.
const CLIMBS: usize = 4;
/// Golden-section steps of a climb: each leaves 0.62 of the width.
const CLIMB_STEPS: usize = 12;

/// A parameter of the edge, the surface's nearest point there and how far
/// off it is, with what binary64 loses in both.
#[derive(Clone, Copy, Debug, Default)]
pub(in super::super) struct Place {
    pub t: f64,
    pub uv: [f64; 2],
    pub gap: f64,
}

/// What [`widest`] found beyond the places it was given.
#[derive(Clone, Copy, Debug, Default)]
pub(in super::super) struct Widest {
    pub gap: f64,
    /// The parameter of the edge where it is that wide.
    pub t: f64,
    /// How many places it added.
    pub places: usize,
}

impl Widest {
    /// The widest of the places that were looked at.
    pub(in super::super) fn of(places: &[Place]) -> Self {
        let mut widest = Self {
            t: places.first().map_or(0.0, |place| place.t),
            ..Self::default()
        };
        for place in places {
            widest.take(place);
        }
        widest
    }
    fn take(&mut self, place: &Place) {
        if place.gap > self.gap {
            (self.gap, self.t) = (place.gap, place.t);
        }
    }
}

/// The knots strictly inside a range, each with how often it is repeated.
fn knots_inside(knots: &[f64], low: f64, high: f64) -> Vec<(f64, usize)> {
    let mut inside: Vec<(f64, usize)> = Vec::new();
    for &knot in knots {
        if knot <= low || knot >= high {
            continue;
        }
        match inside.last_mut() {
            Some((last, repeated)) if *last >= knot => *repeated += 1,
            _ => inside.push((knot, 1)),
        }
    }
    inside
}

impl PlainCurve {
    /// The knots strictly inside a range, over the start too where the range
    /// goes past an end of a curve that closes.
    fn joints(&self, low: f64, high: f64) -> Vec<(f64, usize)> {
        let Some([start, end]) = self.limits().filter(|_| self.run.is_none()) else {
            return self.joints_within(low, high);
        };
        let width = end - start;
        if high - end <= rules::ONE_POINT * width {
            return self.joints_within(low, high);
        }
        let mut joints = self.joints_within(low, end);
        // Nothing holds across the start.
        joints.push((end, usize::MAX));
        let over = self.joints_within(start, high - width);
        joints.extend(over.into_iter().map(|(t, repeated)| (t + width, repeated)));
        joints
    }
    /// The ends and the knots of the curve.
    pub(in super::super) fn borders(&self) -> Vec<f64> {
        let mut borders: Vec<f64> = self.limits().into_iter().flatten().collect();
        let inner = self.joints_within(f64::NEG_INFINITY, f64::INFINITY);
        borders.extend(inner.into_iter().map(|(knot, _)| knot));
        borders.sort_by(f64::total_cmp);
        borders.dedup();
        borders
    }
    /// Where the curve can turn a corner: at a knot repeated as often as the
    /// degree, past which only the point itself is held, and where two segments
    /// meet. Whether it does turn there is for the caller to see.
    pub(in super::super) fn corners(&self) -> Vec<f64> {
        match &self.form {
            CurveForm::Spline(strand) => strand.net().axis(0).corners(),
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.corners(),
            CurveForm::Pieces(parts) => {
                let mut corners = Vec::new();
                for (curve, on) in parts {
                    let [from, to] = on.span();
                    // A segment of a closed curve can run on over its start.
                    let width = curve.limits().map(|[start, end]| end - start);
                    let own = curve.corners();
                    let over = own.iter().filter_map(|at| Some(at + width?));
                    let within = own.iter().copied().chain(over);
                    corners.extend(
                        within
                            .filter(|at| from < *at && *at < to)
                            .map(|at| on.whole(at)),
                    );
                    corners.extend(on.whole);
                }
                corners
            }
            CurveForm::Line(..) | CurveForm::Conic(..) => Vec::new(),
        }
    }
    fn joints_within(&self, low: f64, high: f64) -> Vec<(f64, usize)> {
        match &self.form {
            CurveForm::Spline(strand) => knots_inside(strand.net().axis(0).knots(), low, high),
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => {
                curve.joints_within(low, high)
            }
            CurveForm::Pieces(parts) => {
                let mut joints = Vec::new();
                for (curve, on) in parts {
                    let [from, to] = on.span();
                    let mut inner: Vec<(f64, usize)> = curve
                        .joints(from, to)
                        .into_iter()
                        .map(|(own, repeated)| (on.whole(own), repeated))
                        .collect();
                    // Nothing holds across the joint of two segments.
                    inner.push((on.whole[1], usize::MAX));
                    inner.sort_by(|a, b| a.0.total_cmp(&b.0));
                    joints.extend(inner);
                }
                joints.retain(|(t, _)| low < *t && *t < high);
                joints
            }
            _ => Vec::new(),
        }
    }
    /// How far the curve gets, over a range, from where it starts there, or `None`
    /// where that is more than `limit`.
    ///
    /// Each piece between two knots is looked at in 2(p + 1) Chebyshev places,
    /// for its degree p. A polynomial of that degree is nowhere more than the
    /// root of two times what it is at the greatest of them (Ehlich and Zeller,
    /// "Schwankung von Polynomen zwischen Gitterpunkten", 1964).
    pub(in super::super) fn extent(
        &self,
        range: [f64; 2],
        limit: f64,
        meter: &mut Meter,
    ) -> Option<f64> {
        let (first, _) = self.point(range[0], meter);
        let [mut low, end] = [range[0].min(range[1]), range[0].max(range[1])];
        let mut joints = self.joints(low, end);
        joints.push((end, 1));
        let count = 2 * (self.degree() + 1);
        let mut greatest: f64 = 0.0;
        for (high, _) in joints {
            for index in 0..count {
                let turn = std::f64::consts::PI * (index as f64 + 0.5) / count as f64;
                let t = low + 0.5 * (high - low) * (1.0 - libm::cos(turn));
                let (there, lost) = self.point(t, meter);
                let reached = std::f64::consts::SQRT_2 * (norm(sub(there, first)) + 2.0 * lost);
                // A place that was not paid for is no number.
                if reached.is_nan() || reached > limit {
                    return None;
                }
                greatest = greatest.max(reached);
            }
            low = high;
        }
        Some(greatest)
    }
    /// A conic counts by its rational form, or by its turns, which need no
    /// more.
    fn degree(&self) -> usize {
        match &self.form {
            CurveForm::Line(..) => 1,
            CurveForm::Conic(..) => 2,
            CurveForm::Spline(strand) => strand.net().axis(0).degree(),
            CurveForm::Moved(curve, _) => curve.degree(),
            CurveForm::Offset(curve, ..) => 2 * curve.degree(),
            CurveForm::Pieces(parts) => parts
                .iter()
                .map(|(curve, _)| curve.degree())
                .max()
                .unwrap_or(1),
        }
    }
}

impl PlainSurface {
    /// The ends of a parameter and the knots along it.
    pub(in super::super) fn borders(&self, axis: usize) -> Vec<f64> {
        let mut borders: Vec<f64> = self.limits()[axis].into_iter().flatten().collect();
        borders.extend(match &self.form {
            SurfaceForm::Extrusion(curve, _) if axis == 0 => curve.borders(),
            SurfaceForm::Revolution(curve, _) if axis == 1 => curve.borders(),
            SurfaceForm::Spline(net) => net.breaks(axis),
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => {
                surface.borders(axis)
            }
            SurfaceForm::Patches(patches) => patches.iter().map(|p| p.end()[axis]).collect(),
            _ => Vec::new(),
        });
        borders.sort_by(f64::total_cmp);
        borders.dedup();
        borders
    }
    /// Where along a parameter the surface can turn sharply, all the way across:
    /// see [`PlainCurve::corners`].
    pub(in super::super) fn corners(&self, axis: usize) -> Vec<f64> {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) if axis == 0 => curve.corners(),
            SurfaceForm::Revolution(curve, _) if axis == 1 => curve.corners(),
            SurfaceForm::Spline(net) => net.axis(axis).corners(),
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => {
                surface.corners(axis)
            }
            SurfaceForm::Patches(patches) => patches.iter().map(|p| p.end()[axis]).collect(),
            _ => Vec::new(),
        }
    }
    fn degree(&self) -> usize {
        match &self.form {
            SurfaceForm::Round(_, Round::Plane) => 1,
            SurfaceForm::Round(_, Round::Torus { .. }) => 4,
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.degree(),
            _ => 2,
        }
    }
    /// How many knot lines lie between two locations.
    fn crossed(&self, a: [f64; 2], b: [f64; 2]) -> usize {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) => curve.chart(a[0]).abs_diff(curve.chart(b[0])),
            SurfaceForm::Revolution(curve, ..) => curve.chart(a[1]).abs_diff(curve.chart(b[1])),
            SurfaceForm::Spline(net) => {
                let [u, v] = [net.axis(0), net.axis(1)];
                u.place(a[0]).abs_diff(u.place(b[0])) + v.place(a[1]).abs_diff(v.place(b[1]))
            }
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => {
                surface.crossed(a, b)
            }
            SurfaceForm::Patches(_) => usize::from(self.chart(a) != self.chart(b)),
            _ => 0,
        }
    }
}

/// The widest gap between the ends of `places`, which are in order along the
/// edge. Tops no higher than `floor` are not climbed: a tolerance that wide
/// is given in any case.
pub(in super::super) fn widest(
    curve: &PlainCurve,
    surface: &PlainSurface,
    places: &[Place],
    floor: f64,
    meter: &mut Meter,
) -> Widest {
    let mut places = places.to_vec();
    places.sort_by(|a, b| a.t.total_cmp(&b.t));
    let (Some(first), Some(last)) = (places.first(), places.last()) else {
        return Widest::default();
    };
    let given = places.len();
    let mut more: Vec<f64> = Vec::new();
    let (p, k) = (curve.degree(), surface.degree());
    let mut joints = curve.joints(first.t, last.t);
    joints.push((last.t, 1));
    let (mut low, mut freedoms) = (first.t, k * p + 1);
    for (high, repeated) in joints {
        let from = places.partition_point(|place| place.t < low);
        let to = places.partition_point(|place| place.t <= high);
        // Evenly spaced places say less than as many well spaced ones.
        if to - from < freedoms + freedoms / 2 {
            let half = 0.5 * (high - low);
            more.extend((0..freedoms).map(|index| {
                let turn = (index as f64 + 0.5) / freedoms as f64;
                low + half * (1.0 - libm::cos(std::f64::consts::PI * turn))
            }));
        }
        (low, freedoms) = (high, (k - 1) * p + repeated.min(p) + 1);
    }
    for pair in places.windows(2) {
        let crossed = surface.crossed(pair[0].uv, pair[1].uv);
        if crossed > 0 {
            let count = 2 * (crossed + 1);
            more.extend((1..=count).map(|index| {
                pair[0].t + (pair[1].t - pair[0].t) * index as f64 / (count + 1) as f64
            }));
        }
    }
    let look = |t: f64, beside: Place, meter: &mut Meter| {
        let (target, lost) = curve.point(t, meter);
        let found = surface.project(target, Some(beside.uv), meter);
        Place {
            t,
            uv: found.uv,
            gap: norm(sub(found.point, target)) + lost + surface.rounding(found.point),
        }
    };
    more.sort_by(f64::total_cmp);
    for t in more {
        let after = places.partition_point(|place| place.t < t);
        let beside = places[after.saturating_sub(1)];
        let there = look(t, beside, meter);
        places.insert(after, there);
    }
    let mut widest = Widest {
        places: places.len() - given,
        ..Widest::of(&places)
    };
    if widest.gap <= floor {
        return widest;
    }
    let height = |index: usize| places[index].gap;
    let mut tops: Vec<usize> = (0..places.len())
        .filter(|&index| {
            (index == 0 || height(index - 1) <= height(index))
                && (index + 1 == places.len() || height(index + 1) <= height(index))
                && height(index) >= 0.5 * widest.gap
        })
        .collect();
    tops.sort_by(|&a, &b| height(b).total_cmp(&height(a)));
    for &top in tops.iter().take(CLIMBS) {
        let mut low = places[top.saturating_sub(1)].t;
        let mut high = places[(top + 1).min(places.len() - 1)].t;
        let golden = 0.5 * (5f64.sqrt() - 1.0);
        let mut left = look(high - golden * (high - low), places[top], meter);
        let mut right = look(low + golden * (high - low), places[top], meter);
        for _ in 0..CLIMB_STEPS {
            widest.take(&left);
            widest.take(&right);
            if left.gap > right.gap {
                (high, right) = (right.t, left);
                left = look(high - golden * (high - low), right, meter);
            } else {
                (low, left) = (left.t, right);
                right = look(low + golden * (high - low), left, meter);
            }
        }
        widest.take(&left);
        widest.take(&right);
        widest.places += CLIMB_STEPS + 2;
    }
    widest
}
