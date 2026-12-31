//! Knots that a file writes with too few digits.
//!
//! Knots that lie closer than the last digit written come out as one, which then stands
//! more often than the degree allows. A piece between two of them has no width and draws
//! nothing, and the reader leaves it out. What is left of the curve on either side ends at a control of its own, and
//! the two differ by what the lost pieces ran through.

use super::*;

/// Where a knot inside an axis stands once more than its degree allows: the first of them.
/// No knot stands more often ([`axis`]).
fn joints(degree: usize, knots: &[Rational]) -> Vec<usize> {
    let inside = degree + 1..knots.len() - 2 * degree - 1;
    inside.filter(|k| knots[*k] == knots[k + degree]).collect()
}

/// Which controls stay: one, or the middle of the two that the curve has at a joint.
fn rows(count: usize, joints: &[usize]) -> Vec<[usize; 2]> {
    let mut out: Vec<[usize; 2]> = Vec::with_capacity(count);
    for k in 0..count {
        if joints.contains(&k) {
            out.last_mut().expect("a control before a joint")[1] = k;
        } else {
            out.push([k; 2]);
        }
    }
    out
}

fn without(knots: &[Rational], joints: &[usize]) -> Vec<Rational> {
    let kept = (0..knots.len()).filter(|k| !joints.contains(k));
    kept.map(|k| knots[k].clone()).collect()
}

/// A control with its weight, and how far putting it for another moves the curve.
type Moved = (RationalPoint, Rational, f64);

/// Two controls as the one between them. The curve moves by no more than the control does,
/// and by the share that its weight changes by of the way to the farthest control.
fn middle(points: [&RationalPoint; 2], weights: [&Rational; 2], size: f64) -> Option<Moved> {
    let ([p, q], [v, w]) = (points, weights);
    if p == q && v == w {
        return Some((p.clone(), v.clone(), 0.0));
    }
    let half = Rational::from_i64(2).recip()?;
    let between = |a: &Rational, b: &Rational| &(a + b) * &half;
    let apart = |a: &Rational, b: &Rational| 0.5 * (a - b).to_f64_nearest().abs();
    let weight = between(v, w);
    let shift = [0, 1, 2].map(|i| apart(&p[i], &q[i]));
    let shift = libm::hypot(libm::hypot(shift[0], shift[1]), shift[2]);
    let off = shift + size * apart(v, w) / weight.to_f64_nearest();
    let point = std::array::from_fn(|i| between(&p[i], &q[i]));
    Some((point, weight, off * (1.0 + 1e-12)))
}

/// How far apart any two controls are at most.
fn size(controls: &[RationalPoint]) -> f64 {
    let mut ends = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for point in controls {
        for (end, x) in ends.iter_mut().zip(point) {
            let x = x.to_f64_nearest();
            *end = [end[0].min(x), end[1].max(x)];
        }
    }
    let [x, y, z] = ends.map(|[low, high]| high - low);
    libm::hypot(libm::hypot(x, y), z)
}

impl RationalSplineCurve {
    /// The clamped curve with no knot more often than its degree, and how far it may be
    /// from this one. It stays as it is where its ends at such a knot are more than `most`
    /// apart: it is torn there.
    pub fn healed(self, most: f64, dec: &Decider) -> Result<(Self, f64), Refusal> {
        let joints = joints(self.degree, &self.knots);
        if joints.is_empty() {
            return Ok((self, 0.0));
        }
        let (mut off, size) = (0.0f64, size(&self.controls));
        let (mut controls, mut weights) = (Vec::new(), Vec::new());
        for pair in rows(self.controls.len(), &joints) {
            let found = middle(
                pair.map(|k| &self.controls[k]),
                pair.map(|k| &self.weights[k]),
                size,
            );
            let Some((point, weight, own)) = found.filter(|found| 2.0 * found.2 <= most) else {
                return Ok((self, 0.0));
            };
            off = off.max(own);
            controls.push(point);
            weights.push(weight);
        }
        let knots = without(&self.knots, &joints);
        Ok((Self::new(self.degree, knots, controls, weights, dec)?, off))
    }
}

impl RationalSplineSurface {
    /// The clamped surface with no knot more often than its degree, and how far it may be
    /// from this one. It stays as it is where its sides at such a knot are more than
    /// `most` apart: it is torn there.
    pub fn healed(self, most: f64, dec: &Decider) -> Result<(Self, f64), Refusal> {
        let joints = [0, 1].map(|i| joints(self.degrees[i], &self.knots[i]));
        if joints.iter().all(Vec::is_empty) {
            return Ok((self, 0.0));
        }
        let knots = [0, 1].map(|i| without(&self.knots[i], &joints[i]));
        let rows = [0, 1].map(|i| rows(self.count[i], &joints[i]));
        let (mut off, size) = (0.0f64, size(&self.controls));
        let (mut controls, mut weights) = (Vec::new(), Vec::new());
        for u in &rows[0] {
            for v in &rows[1] {
                dec.check_deadline()?;
                let at = |i: usize, j: usize| u[i] * self.count[1] + v[j];
                let one = |i: usize| {
                    let pair = [at(i, 0), at(i, 1)];
                    middle(
                        pair.map(|k| &self.controls[k]),
                        pair.map(|k| &self.weights[k]),
                        size,
                    )
                };
                let found = one(0).zip(one(1)).and_then(|(a, b)| {
                    let (point, weight, own) = middle([&a.0, &b.0], [&a.1, &b.1], size)?;
                    Some((point, weight, own + a.2.max(b.2)))
                });
                let Some((point, weight, own)) = found.filter(|found| 2.0 * found.2 <= most) else {
                    return Ok((self, 0.0));
                };
                off = off.max(own);
                controls.push(point);
                weights.push(weight);
            }
        }
        let count = [rows[0].len(), rows[1].len()];
        let own = Self::new(self.degrees, knots, count, controls, weights, dec)?;
        Ok((own, off))
    }
}
