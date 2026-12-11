//! Radius laws along a walked guide (RECIPE.md section 4.5.2).
//!
//! A law is linear in the arc length of the selected edge. The walk scales
//! both supports' signed offsets by the law's radius over a reference radius
//! at each station, so every section is still the ball's contact circle in
//! the guide's normal plane. Arc length is a binary64 Gauss-Legendre sum of
//! the guide's speed. Like every value here it proposes stations; the
//! checks of each accepted station carry what authority there is.

use super::*;

/// Eight-point Gauss-Legendre nodes and weights on [-1, 1].
const GAUSS: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_27),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_27),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
];

/// Pieces each knot span of the guide is cut into before summing.
const PIECES: usize = 4;

/// A radius linear in arc length from the guide's start to its end. Past
/// either end it keeps its end slope, as the recipe extends the law while
/// the radius stays positive.
#[derive(Debug)]
pub struct NumericalRadiusLaw {
    guide: BSplineCurve,
    radii: [f64; 2],
    reference: Rational,
    reference64: f64,
    breaks: Vec<f64>,
    lengths: Vec<f64>,
    speeds: [f64; 2],
}

impl NumericalRadiusLaw {
    /// `radii` are the law's values at the guide's start and end, both
    /// positive. The reference radius, the larger of the two, is the size
    /// of the walk's signed offsets.
    pub fn linear(
        guide: &BSplineCurve,
        radii: [&Rational; 2],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if radii.iter().any(|radius| radius.sign() != Sign::Positive) {
            return Err(bad(
                "a fitted radius law needs positive radii at both ends of its edge",
            ));
        }
        let reference = radii[0].max(radii[1]).clone();
        let reference64 = reference.to_f64_nearest();
        let radii64 = radii.map(Rational::to_f64_nearest);
        if !reference64.is_finite() || radii64.iter().any(|r| !r.is_finite() || *r <= 0.0) {
            return Err(bad("radius law is outside binary64 range"));
        }
        let domain = guide.domain().map(Rational::to_f64_nearest);
        let mut knots: Vec<f64> = guide
            .knots()
            .iter()
            .map(Rational::to_f64_nearest)
            .filter(|knot| *knot > domain[0] && *knot < domain[1])
            .collect();
        knots.dedup();
        let mut corners = vec![domain[0]];
        corners.extend(knots);
        corners.push(domain[1]);
        let mut breaks = vec![domain[0]];
        for pair in corners.windows(2) {
            for piece in 1..=PIECES {
                breaks.push(pair[0] + (pair[1] - pair[0]) * piece as f64 / PIECES as f64);
            }
        }
        let mut law = Self {
            guide: guide.clone(),
            radii: radii64,
            reference,
            reference64,
            breaks: Vec::new(),
            lengths: vec![0.0],
            speeds: [0.0; 2],
        };
        for pair in breaks.windows(2) {
            let piece = law.integral(pair[0], pair[1], dec)?;
            law.lengths
                .push(law.lengths.last().expect("a start") + piece);
        }
        law.speeds = [law.speed(domain[0], dec)?, law.speed(domain[1], dec)?];
        law.breaks = breaks;
        let total = *law.lengths.last().expect("an end");
        if !total.is_finite() || total <= 0.0 || law.speeds.iter().any(|s| *s <= 0.0) {
            return Err(bad("the radius law's guide has no positive arc length"));
        }
        Ok(law)
    }

    /// The radius the walk's offsets are scaled from.
    pub fn reference(&self) -> &Rational {
        &self.reference
    }

    fn speed(&self, t: f64, dec: &mut Decider) -> Result<f64, Refusal> {
        dec.charge_work(16)?;
        let at = rational(t)?;
        let [_, tangent] = self
            .guide
            .first_box_reusing([&at, &at], 128, dec, &mut Vec::new())?;
        let speed = norm(tangent.each_ref().map(|v| v.mid().to_f64_nearest()));
        if speed.is_finite() {
            Ok(speed)
        } else {
            Err(bad("radius law guide speed is outside binary64 range"))
        }
    }

    fn integral(&self, from: f64, to: f64, dec: &mut Decider) -> Result<f64, Refusal> {
        let (middle, half) = (0.5 * (from + to), 0.5 * (to - from));
        let mut sum = 0.0;
        for (node, weight) in GAUSS {
            sum += weight * self.speed(middle + half * node, dec)?;
        }
        Ok(sum * half)
    }

    /// The share of the edge's arc length from its start to `t`.
    fn share(&self, t: f64, dec: &mut Decider) -> Result<f64, Refusal> {
        let total = *self.lengths.last().expect("an end");
        let [first, last] = [self.breaks[0], *self.breaks.last().expect("an end")];
        if t <= first {
            return Ok((t - first) * self.speeds[0] / total);
        }
        if t >= last {
            return Ok(1.0 + (t - last) * self.speeds[1] / total);
        }
        let piece = self.breaks.partition_point(|b| *b <= t) - 1;
        let partial = self.integral(self.breaks[piece], t, dec)?;
        Ok((self.lengths[piece] + partial) / total)
    }

    /// The station's radius over the reference radius, in binary64 and as
    /// the exact rational of that binary64 value.
    pub(super) fn scale(
        &self,
        tau: &Rational,
        dec: &mut Decider,
    ) -> Result<(f64, Rational), Refusal> {
        let share = self.share(tau.to_f64_nearest(), dec)?;
        let radius = self.radii[0] + share * (self.radii[1] - self.radii[0]);
        if !radius.is_finite() || radius <= 0.0 {
            return Err(bad(format!(
                "the radius law reaches zero at guide parameter {:.9e}, past the edge's end",
                tau.to_f64_nearest()
            )));
        }
        let scale = radius / self.reference64;
        Ok((scale, rational(scale)?))
    }
}
