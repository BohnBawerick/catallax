//! Radius laws along a walked guide (RECIPE.md section 4.5.2).
//!
//! A law is linear in the arc length of the selected edge, or keeps one
//! radius and says where the strip's section passes into a corner's at
//! one end. The walk scales both supports' signed offsets by the law's
//! radius over a reference radius at each station, so every section still
//! joins the ball's contacts in the guide's normal plane. Arc length is a
//! binary64 Gauss-Legendre sum of the guide's speed. Like every value here
//! it proposes stations; the checks of each accepted station carry what
//! authority there is.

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

/// Where a strip of the ball's arcs passes into a corner's
/// curvature-continuous section at one end of its edge (RECIPE.md section
/// 4.5.3). Distances are arc lengths along the edge from that end.
#[derive(Clone, Debug)]
pub struct NumericalCornerRun {
    /// Where the corner's patch starts.
    pub corner: Rational,
    /// Up to here the section is the corner's.
    pub flat: Rational,
    /// From here on the section is the ball's arc.
    pub setback: Rational,
}

/// A run into a corner in the guide's parameter: where the section stops
/// being the corner's and where it has become the arc.
#[derive(Debug)]
struct Zone {
    corner: Rational,
    flat: Rational,
    setback: Rational,
}

#[derive(Debug)]
enum Shape {
    /// From the first radius at the guide's start to the second at its end.
    Linear([f64; 2]),
    /// One radius, with a run into a corner at either or both ends.
    Constant(Vec<Zone>),
}

/// The sixteenths of a run's zone that are stations: five to each of its
/// three cubic pieces, which meet at the fourth and the twelfth.
const ZONE_STATIONS: [i64; 13] = [0, 1, 2, 3, 4, 6, 8, 10, 12, 13, 14, 15, 16];
const ZONE_BREAKS: [i64; 4] = [0, 4, 12, 16];

/// The step from 0 at 0 to 1 at 1 made of three cubics that meet at 1/4 and
/// 3/4 with their first two derivatives, both of which vanish at 0 and 1.
fn step(x: f64) -> f64 {
    if x <= 0.0 {
        0.0
    } else if x >= 1.0 {
        1.0
    } else if x <= 0.25 {
        16.0 / 3.0 * x * x * x
    } else if x >= 0.75 {
        let y = 1.0 - x;
        1.0 - 16.0 / 3.0 * y * y * y
    } else {
        ((-16.0 / 3.0 * x + 8.0) * x - 2.0) * x + 1.0 / 6.0
    }
}

/// A radius linear in arc length from the guide's start to its end, or one
/// radius whose strip runs into a corner at one end. Past either end a
/// linear law keeps its end slope, as the recipe extends the law while the
/// radius stays positive.
#[derive(Debug)]
pub struct NumericalRadiusLaw {
    guide: BSplineCurve,
    shape: Shape,
    reference: Rational,
    reference64: f64,
    integration_breaks: Vec<Rational>,
    lengths: Vec<f64>,
    speeds: [f64; 2],
    /// The stations of the run into a corner, and those of them where the
    /// sections pass from one cubic piece to the next.
    marks: Vec<Rational>,
    breaks: Vec<Rational>,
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
        let radii64 = radii.map(Rational::to_f64_nearest);
        if radii64.iter().any(|r| !r.is_finite() || *r <= 0.0) {
            return Err(bad("radius law is outside binary64 range"));
        }
        Self::measured(guide, Shape::Linear(radii64), reference, dec)
    }

    /// One radius along the guide, for a strip of the ball's arcs whose
    /// section passes into a corner's at the guide's start (`end` 0) or its
    /// end (`end` 1): the corner's section up to the run's flat length, then
    /// over to the arc at its setback by a step of three cubics, which keeps
    /// the section's first two derivatives along the strip throughout.
    ///
    /// The step runs in the guide's parameter between short binary
    /// fractions: the setback is taken to the nearest such fraction towards
    /// the corner and the flat length to one a whole number of sixteenths
    /// from it. The 13 stations sample the cubic morph. The carrier fit
    /// checks between stations and refines where needed.
    pub fn into_corner(
        guide: &BSplineCurve,
        radius: &Rational,
        end: usize,
        run: &NumericalCornerRun,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut runs = [None, None];
        *runs
            .get_mut(end)
            .ok_or_else(|| bad("a corner run needs guide end 0 or 1"))? = Some(run);
        Self::into_corners(guide, radius, runs, dec)
    }

    /// Place independent transitions at either end of one measured guide.
    pub fn into_corners(
        guide: &BSplineCurve,
        radius: &Rational,
        runs: [Option<&NumericalCornerRun>; 2],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if radius.sign() != Sign::Positive {
            return Err(bad("a fitted radius law needs a positive radius"));
        }
        if runs.iter().all(Option::is_none) {
            return Err(bad("a corner law needs at least one run"));
        }
        let mut law = Self::measured(guide, Shape::Constant(Vec::new()), radius.clone(), dec)?;
        for (end, run) in runs.into_iter().enumerate() {
            if let Some(run) = run {
                law.place(end == 0, run, dec)?;
            }
        }
        Ok(law)
    }

    fn place(
        &mut self,
        from_start: bool,
        run: &NumericalCornerRun,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let total = *self.lengths.last().expect("an end");
        let [corner, flat, setback] =
            [&run.corner, &run.flat, &run.setback].map(Rational::to_f64_nearest);
        if ![corner, flat, setback].iter().all(|v| v.is_finite())
            || run.corner.sign() == Sign::Negative
            || run.flat <= run.corner
            || run.setback <= run.flat
        {
            return Err(bad(
                "a run into a corner needs a flat length past its corner and a setback past that",
            ));
        }
        // Whether the setback fits its edge is the caller's to say, from the
        // edge's own length. The length measured here is a binary64 sum and
        // can fall a rounding short of it, so the run is placed within what
        // was measured.
        let setback = setback.min(total);
        if flat >= setback {
            return Err(bad("a corner's run is too short for the guide"));
        }
        // The parameter grows away from a corner at the guide's start and
        // towards one at its end.
        let away = if from_start { 1.0 } else { -1.0 };
        let at = |from: f64, dec: &mut Decider| {
            self.parameter(if from_start { from } else { total - from }, dec)
        };
        let [at_corner, at_flat, at_setback] =
            [at(corner, dec)?, at(flat, dec)?, at(setback, dec)?];
        let transition = (&at_setback - &at_flat).abs();
        if transition.is_zero() {
            return Err(bad("a corner's run is too short for the guide"));
        }
        let limit = transition.mul_pow2(-5);
        let [start, end] = self.guide.domain();
        let mut spacing = end - start;
        while spacing > limit {
            spacing = spacing.mul_pow2(-1);
        }
        let tick = &(&at_setback - start) / &spacing;
        let tick = if from_start {
            tick.floor()
        } else {
            tick.ceil()
        };
        let outer = start + &(&Rational::from_integer(tick) * &spacing);
        let flat_gap = (&outer - &at_flat).abs();
        let steps = (&flat_gap / &spacing.mul_pow2(4))
            .to_f64_nearest()
            .round()
            .max(1.0);
        let stride = &spacing * &rational(away * steps)?;
        let inner = &outer - &stride.mul_pow2(4);
        if (from_start && inner <= at_corner) || (!from_start && inner >= at_corner) {
            return Err(bad("a corner's run is too short for the guide"));
        }
        let station = |k: i64| &inner + &(&stride * &Rational::from_i64(k));
        let Shape::Constant(zones) = &mut self.shape else {
            unreachable!()
        };
        if zones.first().is_some_and(|zone| zone.setback >= outer) {
            return Err(bad("the corner runs overlap on their shared guide"));
        }
        self.marks.extend(ZONE_STATIONS.into_iter().map(station));
        self.marks.sort();
        self.breaks.extend(ZONE_BREAKS.into_iter().map(station));
        self.breaks.sort();
        zones.push(Zone {
            corner: at_corner,
            flat: inner,
            setback: outer,
        });
        Ok(())
    }

    /// The guide parameter at an arc length from the guide's start: the
    /// share of arc length grows with the parameter.
    fn parameter(&self, length: f64, dec: &mut Decider) -> Result<Rational, Refusal> {
        let total = *self.lengths.last().expect("an end");
        let [start, end] = self.guide.domain();
        if length == 0.0 {
            return Ok(start.clone());
        }
        // Clamping can pass the stored total exactly. Return the exact end.
        #[allow(clippy::float_cmp)]
        if length == total {
            return Ok(end.clone());
        }
        let (mut low, mut high) = (start.clone(), end.clone());
        for _ in 0..64 {
            let middle = (&low + &high).mul_pow2(-1);
            if self.share(&middle, dec)? * total < length {
                low = middle;
            } else {
                high = middle;
            }
        }
        Ok((&low + &high).mul_pow2(-1))
    }

    fn measured(
        guide: &BSplineCurve,
        shape: Shape,
        reference: Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let reference64 = reference.to_f64_nearest();
        if !reference64.is_finite() {
            return Err(bad("radius law is outside binary64 range"));
        }
        let [start, end] = guide.domain();
        let mut corners = vec![start];
        corners.extend(
            guide
                .knots()
                .iter()
                .filter(|knot| *knot > start && *knot < end),
        );
        corners.push(end);
        corners.dedup();
        let mut integration_breaks = vec![start.clone()];
        for pair in corners.windows(2) {
            let width = pair[1] - pair[0];
            for piece in 1..=PIECES {
                let share =
                    Rational::from_ratio(piece as i64, PIECES as i64).expect("positive pieces");
                integration_breaks.push(pair[0] + &(&width * &share));
            }
        }
        let mut law = Self {
            guide: guide.clone(),
            shape,
            reference,
            reference64,
            integration_breaks: Vec::new(),
            lengths: vec![0.0],
            speeds: [0.0; 2],
            marks: Vec::new(),
            breaks: Vec::new(),
        };
        for pair in integration_breaks.windows(2) {
            let piece = law.integral(&pair[0], &pair[1], dec)?;
            law.lengths
                .push(law.lengths.last().expect("a start") + piece);
        }
        law.speeds = [law.speed(start, dec)?, law.speed(end, dec)?];
        law.integration_breaks = integration_breaks;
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

    pub(super) fn accepts_guide(&self, guide: &BSplineCurve) -> bool {
        !self.has_corner() || self.guide.same_definition(guide)
    }

    pub(super) fn has_corner(&self) -> bool {
        matches!(&self.shape, Shape::Constant(_))
    }

    fn speed(&self, at: &Rational, dec: &mut Decider) -> Result<f64, Refusal> {
        dec.charge_work(16)?;
        let [_, tangent] = self
            .guide
            .first_box_reusing([at, at], 128, dec, &mut Vec::new())?;
        let [start, end] = self.guide.domain();
        let width = end - start;
        let speed = norm(
            tangent
                .each_ref()
                .map(|v| (&v.mid() * &width).to_f64_nearest()),
        );
        if speed.is_finite() {
            Ok(speed)
        } else {
            Err(bad("radius law guide speed is outside binary64 range"))
        }
    }

    fn integral(&self, from: &Rational, to: &Rational, dec: &mut Decider) -> Result<f64, Refusal> {
        let width = to - from;
        let mut sum = 0.0;
        for (node, weight) in GAUSS {
            let at = from + &(&width * &rational(0.5 * (1.0 + node))?);
            sum += weight * self.speed(&at, dec)?;
        }
        let [start, end] = self.guide.domain();
        let fraction = &width / &(end - start);
        Ok(sum * fraction.mul_pow2(-1).to_f64_nearest())
    }

    /// The share of the edge's arc length from its start to `t`.
    fn share(&self, t: &Rational, dec: &mut Decider) -> Result<f64, Refusal> {
        let total = *self.lengths.last().expect("an end");
        let [first, last] = [
            &self.integration_breaks[0],
            self.integration_breaks.last().expect("an end"),
        ];
        if t <= first {
            let fraction = &(t - first) / &(last - first);
            return Ok(fraction.to_f64_nearest() * self.speeds[0] / total);
        }
        if t >= last {
            let fraction = &(t - last) / &(last - first);
            return Ok(1.0 + fraction.to_f64_nearest() * self.speeds[1] / total);
        }
        let piece = self.integration_breaks.partition_point(|b| b <= t) - 1;
        let partial = self.integral(&self.integration_breaks[piece], t, dec)?;
        Ok((self.lengths[piece] + partial) / total)
    }

    /// Guide parameters the walk stands on: the stations of the run into a
    /// corner.
    pub(super) fn marks(&self) -> &[Rational] {
        &self.marks
    }

    /// The stations where the sections pass from one cubic piece along the
    /// guide to the next.
    pub(super) fn breaks(&self) -> &[Rational] {
        &self.breaks
    }

    pub(super) fn corner_run_in(&self, lo: &Rational, hi: &Rational) -> bool {
        let Shape::Constant(zones) = &self.shape else {
            return false;
        };
        zones
            .iter()
            .all(|zone| lo <= &zone.corner && &zone.corner <= hi)
            && lo <= &self.marks[0]
            && self.marks.last().expect("corner stations") <= hi
    }

    /// How far a station's section has passed from the ball's arc to the
    /// corner's: one up to a run's flat length, none from its setback on,
    /// and the step between.
    pub(super) fn morph(&self, tau: &Rational) -> f64 {
        let Shape::Constant(zones) = &self.shape else {
            return 0.0;
        };
        zones
            .iter()
            .map(|zone| {
                1.0 - step((&(tau - &zone.flat) / &(&zone.setback - &zone.flat)).to_f64_nearest())
            })
            .fold(0.0, f64::max)
    }

    /// The station's radius over the reference radius, in binary64 and as
    /// the exact rational of that binary64 value.
    pub(super) fn scale(
        &self,
        tau: &Rational,
        dec: &mut Decider,
    ) -> Result<(f64, Rational), Refusal> {
        let radius = match &self.shape {
            Shape::Linear(radii) => {
                let share = self.share(tau, dec)?;
                radii[0] + share * (radii[1] - radii[0])
            }
            Shape::Constant(_) => return Ok((1.0, Rational::one())),
        };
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_setback_as_long_as_its_guide_is_placed_within_the_measured_length() {
        // A straight guide of speed 6: its measured length is a binary64 sum
        // that can fall a rounding short of 6, and the setback is 6.
        let mut dec = Decider::default();
        let q = |n: i64| Real::from_rational(Rational::from_i64(n));
        let guide = BSplineCurve::new(
            1,
            [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
            vec![Point3::new(q(0), q(0), q(0)), Point3::new(q(6), q(0), q(0))],
            vec![Real::one(); 2],
            &mut dec,
        )
        .unwrap();
        let run = NumericalCornerRun {
            corner: Rational::zero(),
            flat: Rational::from_i64(2),
            setback: Rational::from_i64(6),
        };
        let refusal = NumericalRadiusLaw::into_corner(&guide, &Rational::one(), 2, &run, &mut dec)
            .unwrap_err();
        assert_eq!(refusal.detail, "a corner run needs guide end 0 or 1");
        for end in 0..2 {
            let law =
                NumericalRadiusLaw::into_corner(&guide, &Rational::one(), end, &run, &mut dec)
                    .unwrap();
            // The corner's section at the corner's end of the guide, the
            // ball's arc at the other.
            let ends = [Rational::zero(), Rational::one()];
            for station in law.marks().iter().chain(law.breaks()) {
                assert!(
                    station >= &ends[0] && station <= &ends[1],
                    "end {end}: {station}"
                );
            }
            assert!(law.corner_run_in(&ends[0], &ends[1]));
            let setback = if end == 0 {
                law.marks().last()
            } else {
                law.marks().first()
            };
            assert_eq!(setback, Some(&ends[1 - end]));
            assert_eq!(law.morph(&ends[end]), 1.0, "end {end}");
            assert_eq!(law.morph(&ends[1 - end]), 0.0, "end {end}");
        }
    }

    #[test]
    fn radius_laws_measure_guides_at_rational_knots() {
        let one = Rational::one();
        let narrow_start = &one + &one.mul_pow2(-54);
        let narrow_end = &one + &Rational::from_i64(5).mul_pow2(-54);
        for [a, b] in [
            [
                Rational::from_ratio(1, 3).unwrap(),
                Rational::from_ratio(4, 3).unwrap(),
            ],
            [narrow_start, narrow_end],
        ] {
            check_rational_guide(a, b);
        }
    }

    fn check_rational_guide(a: Rational, b: Rational) {
        let mut dec = Decider::default();
        let guide = BSplineCurve::new(
            1,
            vec![a.clone(), a.clone(), b.clone(), b.clone()],
            vec![
                Point3::origin(),
                Point3::new(Real::from_i64(6), Real::zero(), Real::zero()),
            ],
            vec![Real::one(); 2],
            &mut dec,
        )
        .unwrap();
        let one = Rational::one();
        let two = Rational::from_i64(2);
        let linear = NumericalRadiusLaw::linear(&guide, [&one, &two], &mut dec).unwrap();
        assert_eq!(linear.scale(&a, &mut dec).unwrap().1, one.mul_pow2(-1));
        assert_eq!(linear.scale(&b, &mut dec).unwrap().1, one);
        let middle = (&a + &b).mul_pow2(-1);
        assert!((linear.scale(&middle, &mut dec).unwrap().0 - 0.75).abs() < 1e-12);
        let run = NumericalCornerRun {
            corner: Rational::zero(),
            flat: Rational::from_ratio(3, 2).unwrap(),
            setback: Rational::from_i64(6),
        };
        for end in [0, 1] {
            let law = NumericalRadiusLaw::into_corner(&guide, &one, end, &run, &mut dec).unwrap();
            assert!(law.corner_run_in(&a, &b));
            let marks = law.marks();
            assert!(marks.windows(2).all(|pair| pair[0] < pair[1]));
            let ends = [&a, &b];
            let from_corner = |numerator, denominator| {
                let share = Rational::from_ratio(numerator, denominator).unwrap();
                ends[end] + &(&(ends[1 - end] - ends[end]) * &share)
            };
            let flat = if end == 0 {
                &marks[0]
            } else {
                marks.last().unwrap()
            };
            assert_eq!(flat, &from_corner(1, 4), "end {end}");
            assert!(
                (law.morph(&from_corner(5, 8)) - 0.5).abs() < 1e-12,
                "end {end}"
            );
            assert_eq!(law.morph(ends[end]), 1.0);
            assert_eq!(law.morph(ends[1 - end]), 0.0);
        }
    }
}
