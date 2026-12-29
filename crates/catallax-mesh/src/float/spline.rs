use std::cmp::Ordering;

use catallax_numbers::Rational;
use catallax_shapes::{
    BSplineCurve, BSplineSurface,
    binary64::{Knot, Net, Strand},
    spline_tools::{RationalSplineCurve, RationalSplineSurface},
};

use super::{DisplaySpline, Xyz, evaluate::*};

pub(super) fn net(s: &BSplineSurface, origin: Xyz) -> Option<DisplaySpline> {
    let [nu, nv] = s.control_count();
    let mut points = Vec::with_capacity(nu * nv);
    let mut weights = Vec::with_capacity(nu * nv);
    for v in 0..nv {
        for u in 0..nu {
            let i = u * nv + v;
            points.push(sub(point(&s.controls()[i])?, origin));
            weights.push(positive(scalar(&s.weights()[i]))?);
        }
    }
    let [u, v] = s.knots();
    Some(DisplaySpline {
        degree: s.degrees(),
        knots: [
            knots(u.iter().map(|k| k.to_f64_nearest()))?,
            knots(v.iter().map(|k| k.to_f64_nearest()))?,
        ],
        size: [nu, nv],
        points,
        weights: (!weights
            .iter()
            .all(|w| w.partial_cmp(&weights[0]) == Some(Ordering::Equal)))
        .then_some(weights),
    })
}

/// A net as a STEP file writes it, in millimetres.
pub(crate) fn step_net(s: &RationalSplineSurface) -> Option<DisplaySpline> {
    let [nu, nv] = s.control_count();
    let from = |i: usize| s.controls()[i].each_ref().map(Rational::to_f64_nearest);
    let order = (0..nv).flat_map(|v| (0..nu).map(move |u| u * nv + v));
    let weights: Vec<f64> = order
        .clone()
        .map(|i| positive(s.weights()[i].to_f64_nearest()))
        .collect::<Option<_>>()?;
    let [u, v] = s.knots();
    Some(DisplaySpline {
        degree: s.degrees(),
        knots: [
            knots(u.iter().map(Rational::to_f64_nearest))?,
            knots(v.iter().map(Rational::to_f64_nearest))?,
        ],
        size: [nu, nv],
        points: order.map(from).collect(),
        weights: Some(weights),
    })
}

fn knots(values: impl Iterator<Item = f64>) -> Option<Vec<f64>> {
    values.map(finite).collect()
}

/// A display spline ready to be evaluated.
pub(super) struct Patch {
    net: Net,
    pub(super) bounds: [[f64; 2]; 2],
    closed: [bool; 2],
}

impl Patch {
    pub(super) fn new(source: &DisplaySpline) -> Option<Self> {
        let [nu, nv] = source.size;
        let controls = (0..nu)
            .flat_map(|u| (0..nv).map(move |v| v * nu + u))
            .map(|i| {
                let w = source.weights.as_ref().map_or(1.0, |weights| weights[i]);
                let [x, y, z] = scale(source.points[i], w);
                [x, y, z, w]
            })
            .collect();
        let net = Net::new(source.degree, source.knots.clone(), controls)?;
        Some(Self {
            bounds: net.domain(),
            closed: [closed(source, 0), closed(source, 1)],
            net,
        })
    }

    /// Whether both borders of a direction are one row of controls.
    pub(super) fn closed(&self, axis: usize) -> bool {
        self.closed[axis]
    }

    /// Where along a direction it can turn a corner.
    pub(super) fn corners(&self, axis: usize) -> Vec<f64> {
        self.net.axis(axis).corners()
    }

    pub(super) fn at(&self, uv: [f64; 2]) -> Xyz {
        self.net.point(uv)
    }

    pub(super) fn jet(&self, uv: [f64; 2]) -> (Xyz, [Xyz; 2]) {
        let jet = self.net.jet(uv, Knot::Starts);
        (jet.p, jet.d)
    }

    pub(super) fn project(
        &self,
        p: Xyz,
        previous: Option<[f64; 2]>,
        periods: [Option<f64>; 2],
    ) -> [f64; 2] {
        let round = periods.map(|period| period.is_some());
        let found = self.net.nearest(p, previous, round, || true);
        // Only a point that is no number has no nearest one.
        found.map_or(self.bounds.map(|[low, _]| low), |found| found.at.uv)
    }
}

fn closed(net: &DisplaySpline, axis: usize) -> bool {
    let n = net.size[axis];
    let degree = net.degree[axis];
    let knots = &net.knots[axis];
    let [lo, hi] = [knots[degree], knots[n]].map(f64::to_bits);
    if !knots[..degree + 1].iter().all(|x| x.to_bits() == lo)
        || !knots[n..].iter().all(|x| x.to_bits() == hi)
    {
        return false;
    }
    let stride = if axis == 0 { 1 } else { net.size[0] };
    let next = if axis == 0 { net.size[0] } else { 1 };
    (0..net.size[1 - axis]).all(|i| {
        let a = i * next;
        let b = a + (n - 1) * stride;
        net.points[a].map(f64::to_bits) == net.points[b].map(f64::to_bits)
            && net
                .weights
                .as_ref()
                .is_none_or(|w| w[a].to_bits() == w[b].to_bits())
    })
}

/// A spline edge ready to be sampled.
pub(crate) struct SplineEdge(Strand);

impl SplineEdge {
    pub(super) fn new(curve: &BSplineCurve, origin: Xyz) -> Option<Self> {
        let controls = curve
            .controls()
            .zip(curve.weights())
            .map(|(p, w)| {
                let w = positive(scalar(w))?;
                let [x, y, z] = scale(sub(point(p)?, origin), w);
                Some([x, y, z, w])
            })
            .collect::<Option<_>>()?;
        let knots = knots(curve.knots().iter().map(|k| k.to_f64_nearest()))?;
        Some(Self(Strand::new(curve.degree(), knots, controls)?))
    }

    /// A curve as a STEP file writes it, in millimetres.
    pub(crate) fn step(curve: &RationalSplineCurve) -> Option<Self> {
        let controls = curve
            .controls()
            .iter()
            .zip(curve.weights())
            .map(|(p, w)| {
                let w = positive(w.to_f64_nearest())?;
                let [x, y, z] = scale(p.each_ref().map(Rational::to_f64_nearest), w);
                Some([x, y, z, w])
            })
            .collect::<Option<_>>()?;
        let knots = knots(curve.knots().iter().map(Rational::to_f64_nearest))?;
        Some(Self(Strand::new(curve.degree(), knots, controls)?))
    }

    pub(crate) fn evaluator(&self) -> impl FnMut(f64) -> Xyz + '_ {
        |t| self.0.point(t)
    }

    /// The parameter of the curve's point nearest to a place.
    pub(crate) fn nearest(&self, place: Xyz) -> Option<f64> {
        Some(self.0.nearest(place, None, false, || true)?.at.uv[0])
    }

    /// The ends of the curve and the distinct knots between them.
    pub(crate) fn breaks(&self) -> Vec<f64> {
        let [low, high] = self.0.domain();
        let mut breaks = self.0.breaks();
        breaks.insert(0, low);
        breaks.push(high);
        breaks
    }

    pub(super) fn samples(
        &self,
        ends: [Option<Xyz>; 2],
        tolerance: f64,
        max: usize,
    ) -> Option<Vec<Xyz>> {
        let mut at = self.evaluator();
        let mut domain = self.0.domain();
        for (i, end) in ends.into_iter().enumerate() {
            if let Some(end) = end
                && norm(sub(end, at(domain[i]))) > tolerance * 0.001
            {
                domain[i] = self.nearest(end)?;
            }
        }
        if domain[1] <= domain[0] {
            return None;
        }
        let first = ends[0].unwrap_or_else(|| at(domain[0]));
        let last = ends[1].unwrap_or_else(|| at(domain[1]));
        let mut result = vec![first];
        let mut a = domain[0];
        let mut start = first;
        for b in self
            .0
            .breaks()
            .into_iter()
            .filter(|&k| k > domain[0] && k < domain[1])
            .chain([domain[1]])
        {
            if b.partial_cmp(&a) == Some(Ordering::Equal) {
                continue;
            }
            let end = if b.partial_cmp(&domain[1]) == Some(Ordering::Equal) {
                last
            } else {
                at(b)
            };
            super::edges::sample_span(&mut at, [a, b], [start, end], tolerance, &mut |_, p| {
                (result.len() < max).then(|| result.push(p))
            })?;
            (a, start) = (b, end);
        }
        Some(result)
    }
}
