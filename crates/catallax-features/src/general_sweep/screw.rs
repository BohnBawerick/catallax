//! Screw sweeps: a section carried by a helix segment's own turn and rise.
//!
//! Every profile control point turns about the axis through stations with
//! rational sines and cosines, so each span of the wall is an exact circular
//! arc and the net's controls are rational. Only the rise strays from the
//! screw surface, by a bound that is enclosed in interval arithmetic and
//! never sampled.
//!
//! The stations repeat every turn. A turn's first half holds the powers of
//! one small rational rotation, its second half their mirror images, and one
//! or two closing spans join them, so the controls stay small however many
//! turns the sweep makes.
//!
//! Each span of each profile piece is one rational patch and one face. A
//! patch shape is proved embedded once; the other spans of that shape carry
//! the proof through an exact rigid motion. The builder records every row on
//! its patches, which tells the Boolean that the wall is embedded as a whole.
//!
//! The span itself, a rational quadratic arc whose rise follows the same
//! quadratic, and the closed form of its rise error adapt solidcore's
//! `solidcore-sweep/src/sweep/screw.rs` (Apache-2.0), a port of the SolidCraft
//! SMLib fork's `capi/src/smlib_sweeps.cpp`; see docs/THIRD-PARTY.md. The
//! rational stations, their pattern, the enclosed bound and the topology are
//! Catallax's own.
//!
//! Span construction adapted from solidcore (tangency-labs/solidcraft at
//! fa961941), Copyright (c) 2026 The solidcore contributors, licensed under
//! the Apache License, Version 2.0. Changed for Catallax: exact rational
//! stations in place of binary64 angles, and an enclosed rise bound in place
//! of a sampled one.

use super::*;
use crate::Profile;
use crate::loft::topology::LoopInfo;
use crate::profile::Boundary;
use catallax_recipe::{ElementId, Operation, Origin, PathSegment, Recipe, Role, Step, Turn};
use catallax_shapes::{Pose, RPoint3, Rotation};
use catallax_topology::{BodyId, Model};

/// Spans per turn the search starts from. Each turns less than an eighth of a turn.
const FIRST_SPANS_PER_TURN: usize = 9;
/// The most spans one sweep may take.
const MAX_SPANS: usize = 4096;
/// Binary digits kept by the outward rounding of the bound's intervals.
const BITS: i64 = 128;
/// Binary digits of an argument handed to the arctangent series.
const ARGUMENT_BITS: i64 = 96;

fn path_refusal(detail: &str) -> Refusal {
    Refusal::new("sweep.screw-path", detail)
}

fn round_down(x: &Rational, bits: i64) -> Rational {
    Rational::from_integer(x.mul_pow2(bits).floor()).mul_pow2(-bits)
}
fn round_up(x: &Rational, bits: i64) -> Rational {
    Rational::from_integer(x.mul_pow2(bits).ceil()).mul_pow2(-bits)
}

/// A closed interval with rational ends, rounded outward after each step.
#[derive(Clone, Debug)]
struct Interval {
    lo: Rational,
    hi: Rational,
}

impl Interval {
    fn exact(x: Rational) -> Self {
        Self {
            lo: x.clone(),
            hi: x,
        }
    }
    fn new(lo: &Rational, hi: &Rational) -> Self {
        Self {
            lo: round_down(lo, BITS),
            hi: round_up(hi, BITS),
        }
    }
    fn plus(&self, other: &Self) -> Self {
        Self::new(&(&self.lo + &other.lo), &(&self.hi + &other.hi))
    }
    fn minus(&self, other: &Self) -> Self {
        Self::new(&(&self.lo - &other.hi), &(&self.hi - &other.lo))
    }
    fn times(&self, other: &Self) -> Self {
        let products = [
            &self.lo * &other.lo,
            &self.lo * &other.hi,
            &self.hi * &other.lo,
            &self.hi * &other.hi,
        ];
        let mut lo = products[0].clone();
        let mut hi = products[0].clone();
        for product in &products[1..] {
            lo = lo.min(product.clone());
            hi = hi.max(product.clone());
        }
        Self::new(&lo, &hi)
    }
    fn scaled(&self, factor: &Rational) -> Self {
        self.times(&Self::exact(factor.clone()))
    }
    /// The quotient by an interval of positive numbers.
    fn over(&self, positive: &Self) -> Self {
        let quotients = [
            &self.lo / &positive.lo,
            &self.lo / &positive.hi,
            &self.hi / &positive.lo,
            &self.hi / &positive.hi,
        ];
        let mut lo = quotients[0].clone();
        let mut hi = quotients[0].clone();
        for quotient in &quotients[1..] {
            lo = lo.min(quotient.clone());
            hi = hi.max(quotient.clone());
        }
        Self::new(&lo, &hi)
    }
    fn magnitude(&self) -> Rational {
        self.lo.abs().max(self.hi.abs())
    }
}

/// Bounds of the arctangent of a rational in [0, 1/2]. The partial sums of
/// its alternating series lie above the value after an added term and below
/// it after a subtracted one.
fn arctangent(x: &Rational) -> [Rational; 2] {
    let square = x * x;
    let mut power = x.clone();
    let mut sum = x.clone();
    let mut upper = sum.clone();
    let floor = Rational::one().mul_pow2(-BITS);
    let mut index = 1_i64;
    loop {
        catallax_numbers::tick();
        power = &power * &square;
        let term = &power / &q(2 * index + 1);
        if index % 2 == 1 {
            sum = &sum - &term;
            if term < floor {
                return [round_down(&sum, BITS), round_up(&upper, BITS)];
            }
        } else {
            sum = &sum + &term;
            upper = sum.clone();
        }
        index += 1;
    }
}

fn arctangent_of(x: &Interval) -> Interval {
    Interval {
        lo: arctangent(&round_down(&x.lo, ARGUMENT_BITS))[0].clone(),
        hi: arctangent(&round_up(&x.hi, ARGUMENT_BITS))[1].clone(),
    }
}

/// Machin's formula: pi = 16 atan(1/5) - 4 atan(1/239).
fn pi() -> Interval {
    let a = arctangent(&Rational::from_ratio(1, 5).expect("nonzero"));
    let b = arctangent(&Rational::from_ratio(1, 239).expect("nonzero"));
    Interval::new(
        &(&(&a[0] * &q(16)) - &(&b[1] * &q(4))),
        &(&(&a[1] * &q(16)) - &(&b[0] * &q(4))),
    )
}

/// An enclosure of the square root of a positive rational: exact when it is
/// rational, else a binary64 seed widened until its squares enclose the value.
fn square_root(x: &Rational) -> Result<Interval, Refusal> {
    if let Some(root) = crate::extrude::sqrt(x) {
        return Ok(Interval::exact(root));
    }
    let seed = libm::sqrt(x.to_f64_nearest());
    let mut slack = seed * f64::EPSILON * 4.0;
    for _ in 0..8 {
        let lo = rational(seed - slack)?;
        let hi = rational(seed + slack)?;
        if lo.sign() == Sign::Positive && &lo * &lo <= *x && *x <= &hi * &hi {
            return Ok(Interval { lo, hi });
        }
        slack *= 16.0;
    }
    Err(bad("a square root has no binary64 enclosure"))
}

/// Half of a station's turn: its cosine, and its sine over the axis length.
/// Both are rational, and so are the turn's own.
#[derive(Clone, Debug)]
struct Half {
    cosine: Rational,
    sine: Rational,
}

/// The screw motion of one helix segment.
struct Screw {
    centre: RPoint3,
    axis: RVector3,
    norm_squared: Rational,
    /// The axis length when it is rational.
    norm: Option<Rational>,
    degrees: Rational,
    rise: Rational,
}

/// One row of the net across the turns: a turn, a rise and a weight.
struct Row {
    /// The arc weight: one at a station, the cosine of half the span between.
    weight: Rational,
    /// The weight times the turn's cosine.
    cosine: Rational,
    /// The weight times the turn's sine, over the axis length.
    sine: Rational,
    /// The rise, in axis vectors.
    lift: Rational,
}

/// A row as the vector the net is linear in: its weight, its weighted cosine
/// and sine, and its weight times its rise.
type Homogeneous<const N: usize> = [Rational; N];

impl Screw {
    fn new(recipe: &Recipe, path: &catallax_recipe::StepId) -> Result<(ElementId, Self), Refusal> {
        let rail = recipe.step(path).ok_or_else(|| bad("missing sweep path"))?;
        let Operation::Path { start, segments } = &rail.op else {
            return Err(bad("a sweep input must be a path"));
        };
        let [
            PathSegment::Helix {
                id,
                centre,
                axis,
                angle,
                rise,
                ..
            },
        ] = segments.as_slice()
        else {
            return Err(path_refusal(
                "a screw sweep needs a path of one helix segment",
            ));
        };
        let point = |p: &RecipePoint| {
            RPoint3::new(
                p.0[0].value().clone(),
                p.0[1].value().clone(),
                p.0[2].value().clone(),
            )
        };
        let centre = point(centre);
        let axis = RVector3::new(
            axis.0[0].value().clone(),
            axis.0[1].value().clone(),
            axis.0[2].value().clone(),
        );
        let radial = point(start).minus(&centre);
        if axis.is_zero()
            || radial.is_zero()
            || angle.value().is_zero()
            || !axis.dot(&radial).is_zero()
        {
            return Err(bad(
                "a helix needs nonzero axis, radius and angle, with its start in the centre plane",
            ));
        }
        let norm_squared = axis.norm_squared();
        Ok((
            id.clone(),
            Self {
                centre,
                norm: crate::extrude::sqrt(&norm_squared),
                norm_squared,
                axis,
                degrees: angle.value().clone(),
                rise: rise.value().clone(),
            },
        ))
    }

    fn then(&self, a: &Half, b: &Half) -> Half {
        Half {
            cosine: &(&a.cosine * &b.cosine) - &(&self.norm_squared * &(&a.sine * &b.sine)),
            sine: &(&a.sine * &b.cosine) + &(&a.cosine * &b.sine),
        }
    }

    /// The half turn of the quaternion (w, x axis).
    fn half(&self, w: &Rational, x: &Rational) -> Half {
        let ww = w * w;
        let xx = &self.norm_squared * &(x * x);
        let sum = &ww + &xx;
        Half {
            cosine: &(&ww - &xx) / &sum,
            sine: &(&(w * x) * &q(2)) / &sum,
        }
    }

    /// The cosine of half the span between two stations.
    fn weight(&self, a: &Half, b: &Half) -> Rational {
        &(&a.cosine * &b.cosine) + &(&self.norm_squared * &(&a.sine * &b.sine))
    }

    /// The sine of half the span between two stations, over the axis length.
    fn chord(a: &Half, b: &Half) -> Rational {
        &(&b.sine * &a.cosine) - &(&b.cosine * &a.sine)
    }

    fn turned(&self, v: &RVector3, cosine: &Rational, sine: &Rational) -> RVector3 {
        let along = self.axis.scaled(&(&v.dot(&self.axis) / &self.norm_squared));
        let across = v.minus(&along);
        along
            .plus(&across.scaled(cosine))
            .plus(&self.axis.cross(&across).scaled(sine))
    }

    /// Where a row carries a point: its part across the axis turned and drawn
    /// out to the arc's middle control, its part along the axis kept, then the rise.
    fn place(&self, row: &Row, point: &RPoint3) -> RPoint3 {
        let v = point.minus(&self.centre);
        let along = self.axis.scaled(&(&v.dot(&self.axis) / &self.norm_squared));
        let across = v.minus(&along);
        // A row's weighted cosine and sine over its weight give the arc's
        // middle control: the turned point drawn out by the arc's secant.
        let turned = across
            .scaled(&row.cosine)
            .plus(&self.axis.cross(&across).scaled(&row.sine))
            .scaled(&(&Rational::one() / &row.weight));
        self.centre
            .plus(&along)
            .plus(&turned)
            .plus(&self.axis.scaled(&row.lift))
    }
}

/// The stations of the whole sweep and the rows of its net.
struct Net {
    halves: Vec<Half>,
    /// Each span's three rows: its stations and the arc's middle control.
    spans: Vec<[Homogeneous<4>; 3]>,
    /// Station rises and span middles, in axis vectors.
    lifts: Vec<Rational>,
    middles: Vec<Rational>,
}

fn nearest_fraction(target: f64, largest: i64) -> Result<Rational, Refusal> {
    let mut best: Option<(f64, Rational)> = None;
    for denominator in 1..=largest {
        let numerator = libm::round(target * denominator as f64).max(1.0);
        let error = libm::fabs(numerator / denominator as f64 - target);
        if best.as_ref().is_none_or(|(least, _)| error < *least) {
            best = Some((
                error,
                Rational::from_ratio(numerator as i64, denominator)
                    .ok_or_else(|| bad("station fraction"))?,
            ));
        }
    }
    best.map(|(_, fraction)| fraction)
        .ok_or_else(|| bad("station fraction"))
}

impl Net {
    fn new(screw: &Screw, per_turn: usize) -> Result<Self, Refusal> {
        let norm = libm::sqrt(screw.norm_squared.to_f64_nearest());
        let spans = if per_turn.is_multiple_of(2) && screw.norm.is_none() {
            per_turn + 1
        } else {
            per_turn
        };
        let step = self::nearest_fraction(
            libm::tan(std::f64::consts::PI / (2.0 * spans as f64)) / norm,
            16 * spans as i64,
        )?;
        let generator = screw.half(&Rational::one(), &step);
        let powers = if spans % 2 == 0 {
            spans / 2 - 1
        } else {
            (spans - 1) / 2
        };
        let mut pattern = vec![Half {
            cosine: Rational::one(),
            sine: Rational::zero(),
        }];
        for _ in 0..powers {
            let next = screw.then(pattern.last().expect("first station"), &generator);
            pattern.push(next);
        }
        if spans % 2 == 0 {
            let norm = screw
                .norm
                .as_ref()
                .expect("even spans need a rational axis");
            pattern.push(Half {
                cosine: Rational::zero(),
                sine: &Rational::one() / norm,
            });
        }
        for index in (0..=powers).rev() {
            let mirrored = Half {
                cosine: -pattern[index].cosine.clone(),
                sine: pattern[index].sine.clone(),
            };
            pattern.push(mirrored);
        }
        debug_assert_eq!(pattern.len(), spans + 1);
        let magnitude = screw.degrees.abs();
        let full = (&magnitude / &q(360))
            .floor()
            .to_i64()
            .and_then(|turns| usize::try_from(turns).ok())
            .ok_or_else(|| bad("the helix angle is too large"))?;
        let rest = &magnitude - &q(360 * full as i64);
        if full.saturating_mul(spans) > MAX_SPANS {
            return Err(Refusal::new(
                "sweep.screw-tolerance",
                "the screw sweep needs more spans than it may take; no tolerance was enlarged",
            ));
        }
        let signed = |half: &Half, turn: usize| {
            if turn.is_multiple_of(2) {
                half.clone()
            } else {
                Half {
                    cosine: -half.cosine.clone(),
                    sine: -half.sine.clone(),
                }
            }
        };
        let mut halves = vec![pattern[0].clone()];
        for turn in 0..full {
            for half in &pattern[1..] {
                halves.push(signed(half, turn));
            }
        }
        let closing = !rest.is_zero();
        if closing {
            let end = if rest == q(180)
                && let Some(norm) = &screw.norm
            {
                Half {
                    cosine: Rational::zero(),
                    sine: &Rational::one() / norm,
                }
            } else {
                let quarter = (rest.to_f64_nearest() / 4.0).to_radians();
                let tangent = libm::tan(quarter);
                if tangent <= 1.0 {
                    screw.half(&Rational::one(), &rational(tangent / norm)?)
                } else {
                    screw.half(&rational(norm / tangent)?, &Rational::one())
                }
            };
            let limit = (rest.to_f64_nearest() / 2.0).to_radians();
            let nominal = std::f64::consts::PI / spans as f64;
            for half in &pattern[1..spans] {
                let angle = libm::atan2(
                    norm * half.sine.to_f64_nearest(),
                    half.cosine.to_f64_nearest(),
                );
                if angle >= limit - nominal / 8.0 {
                    break;
                }
                halves.push(signed(half, full));
            }
            halves.push(signed(&end, full));
        }
        if screw.degrees.sign() == Sign::Negative {
            for half in &mut halves {
                half.sine = -half.sine.clone();
            }
        }
        let direction = if screw.degrees.sign() == Sign::Negative {
            q(-1)
        } else {
            q(1)
        };
        // An eighth of a turn at most: the cosine of each span is at least
        // the square root of one half.
        let half_ratio = Rational::from_ratio(1, 2).expect("nonzero");
        for pair in halves.windows(2) {
            let weight = screw.weight(&pair[0], &pair[1]);
            let cosine = &(&(&weight * &weight) * &q(2)) - &Rational::one();
            let chord = &Screw::chord(&pair[0], &pair[1]) * &direction;
            if weight.sign() != Sign::Positive
                || chord.sign() != Sign::Positive
                || cosine.sign() != Sign::Positive
                || &cosine * &cosine < half_ratio
            {
                return Err(bad("a screw span turns more than an eighth of a turn"));
            }
        }
        // The rise of a span is twice a common slope times the tangent of half
        // its turn, so the rows on either side of a station leave it along one line.
        let mut pattern_sum = Rational::zero();
        for pair in pattern.windows(2) {
            pattern_sum =
                pattern_sum + &Screw::chord(&pair[0], &pair[1]) / &screw.weight(&pair[0], &pair[1]);
        }
        let total = match &screw.norm {
            Some(norm) => &screw.rise / norm,
            None => &screw.rise * &rational(1.0 / norm)?,
        };
        let per_turn_lift = &(&total * &q(360)) / &magnitude;
        let slope = &per_turn_lift / &(&(&pattern_sum * &direction) * &q(2));
        let count = halves.len() - 1;
        let mut lifts = vec![Rational::zero()];
        let mut middles = Vec::with_capacity(count);
        let mut spans = Vec::with_capacity(count);
        let station = |half: &Half, lift: &Rational| -> Homogeneous<4> {
            [
                Rational::one(),
                &(&half.cosine * &half.cosine)
                    - &(&screw.norm_squared * &(&half.sine * &half.sine)),
                &(&half.cosine * &half.sine) * &q(2),
                lift.clone(),
            ]
        };
        for (index, pair) in halves.windows(2).enumerate() {
            let weight = screw.weight(&pair[0], &pair[1]);
            let tangent = &Screw::chord(&pair[0], &pair[1]) / &weight;
            let from = lifts[index].clone();
            let step = &slope * &tangent;
            let to = if closing && index + 1 == count {
                total.clone()
            } else {
                &from + &(&step * &q(2))
            };
            let middle = &from + &step;
            let between = screw.then(&pair[0], &pair[1]);
            spans.push([
                station(&pair[0], &from),
                [
                    weight.clone(),
                    between.cosine,
                    between.sine,
                    &weight * &middle,
                ],
                station(&pair[1], &to),
            ]);
            middles.push(middle);
            lifts.push(to);
        }
        Ok(Self {
            halves,
            spans,
            lifts,
            middles,
        })
    }

    /// A proved bound on how far the net's rise strays from the screw
    /// surface's at the angle each net point is turned to, plus what a
    /// rounded last station moves the end section.
    ///
    /// On a span with half turn d, x = tan(d / 2) s for s in [-1, 1] and
    /// h the rise per radian, the net's arc turns a point by the middle
    /// angle plus 2 atan x and the net's rise is its middle value plus
    /// K x / (1 + x^2). The difference K x / (1 + x^2) - 2 h atan x is odd,
    /// grows to x^2 = (K - 2 h) / (K + 2 h) and falls after it.
    fn bound(
        &self,
        screw: &Screw,
        reach: &Rational,
        dec: &mut Decider,
    ) -> Result<Rational, Refusal> {
        dec.charge_work(64 * self.halves.len() as u64)?;
        let norm = square_root(&screw.norm_squared)?;
        let magnitude = screw.degrees.abs();
        let whole = pi().scaled(&(&magnitude / &q(180)));
        let per_radian = Interval::exact(screw.rise.abs()).over(&whole);
        let upward = if screw.rise.sign() == Sign::Negative {
            q(-1)
        } else {
            q(1)
        };
        let half = Rational::from_ratio(1, 2).expect("nonzero");
        let mut angle = Interval::exact(Rational::zero());
        let mut worst = Rational::zero();
        for (index, pair) in self.halves.windows(2).enumerate() {
            dec.check_deadline()?;
            let weight = screw.weight(&pair[0], &pair[1]);
            let chord = Screw::chord(&pair[0], &pair[1]).abs();
            let quarter = norm.scaled(&(&chord / &(&Rational::one() + &weight)));
            if quarter.lo.sign() != Sign::Positive || quarter.hi > half {
                return Err(bad("a screw span has no enclosed quarter tangent"));
            }
            let turn = arctangent_of(&quarter).scaled(&q(4));
            let from = norm.scaled(&(&self.lifts[index] * &upward));
            let to = norm.scaled(&(&self.lifts[index + 1] * &upward));
            let middle = norm.scaled(&(&self.middles[index] * &upward));
            let mean = from.plus(&to).scaled(&half);
            let centre = mean.minus(&per_radian.times(&angle.plus(&turn.scaled(&half))));
            let one = Interval::exact(Rational::one());
            let gain = to
                .minus(&from)
                .times(&one.plus(&quarter.times(&quarter)))
                .over(&quarter.scaled(&q(2)));
            let mut upper = Rational::zero();
            let twice = &per_radian.lo * &q(2);
            if gain.hi > twice {
                let peak = square_root(&(&(&gain.hi - &twice) / &(&gain.hi + &twice)))?;
                let lo = peak.lo.min(quarter.hi.clone());
                let hi = peak.hi.min(quarter.hi.clone());
                let value = &(&(&gain.hi * &hi) / &(&Rational::one() + &(&hi * &hi)))
                    - &(&twice * &arctangent(&round_down(&lo, ARGUMENT_BITS))[0]);
                upper = upper.max(value);
            }
            let lower = &(&(&gain.lo * &quarter.lo)
                / &(&Rational::one() + &(&quarter.lo * &quarter.lo)))
                - &(&(&per_radian.hi * &q(2))
                    * &arctangent(&round_up(&quarter.hi, ARGUMENT_BITS))[1]);
            let shape = upper.max(-lower);
            let skew = middle.minus(&mean).magnitude();
            let span = &(&centre.magnitude() + &shape)
                + &(&(&skew * &weight) / &(&Rational::one() + &weight));
            worst = worst.max(round_up(&span, BITS));
            angle = angle.plus(&turn);
        }
        let end = &angle.minus(&whole).magnitude() * &(reach + &per_radian.hi);
        Ok(round_up(&(&worst + &end), BITS))
    }
}

/// One closed profile loop as rational Bezier pieces of one degree, in
/// sketch coordinates with their weights, each over its share of the loop's
/// parameter.
struct Section {
    degree: usize,
    pieces: Vec<(Vec<Planar>, [Rational; 2])>,
    ids: Vec<ElementId>,
}

type Planar = Homogeneous<3>;

fn planar(point: &[Rational; 2], weight: &Rational) -> Planar {
    [&point[0] * weight, &point[1] * weight, weight.clone()]
}

fn elevated(piece: &[Planar]) -> Vec<Planar> {
    let degree = piece.len() - 1;
    let mut next = Vec::with_capacity(degree + 2);
    next.push(piece[0].clone());
    for index in 1..=degree {
        let before = Rational::from_ratio(index as i64, (degree + 1) as i64).expect("nonzero");
        let after = &Rational::one() - &before;
        next.push(std::array::from_fn(|axis| {
            &(&before * &piece[index - 1][axis]) + &(&after * &piece[index][axis])
        }));
    }
    next.push(piece[degree].clone());
    next
}

impl Section {
    fn new(boundary: &Boundary) -> Result<Self, Refusal> {
        let slots: usize = boundary.segments.iter().map(|s| s.ids.len()).sum();
        let mut pieces: Vec<(Vec<Planar>, [Rational; 2], bool)> = Vec::new();
        let mut ids = Vec::new();
        let mut offset = 0_usize;
        let one = Rational::one();
        let mut heavy_end = false;
        for segment in &boundary.segments {
            let count = segment.ids.len();
            let bounds = |part: usize, parts: usize| {
                [part, part + 1].map(|at| {
                    Rational::from_ratio(
                        (offset * parts + count * at) as i64,
                        (slots * parts) as i64,
                    )
                    .expect("nonempty loop")
                })
            };
            if let Some(controls) = &segment.bezier {
                pieces.push((
                    controls.iter().map(|p| planar(p, &one)).collect(),
                    bounds(0, 1),
                    false,
                ));
            } else if let Some((centre, _, turn)) = &segment.circle {
                let quarter = |v: &[Rational; 2]| {
                    if *turn == Turn::Ccw {
                        [-v[1].clone(), v[0].clone()]
                    } else {
                        [v[1].clone(), -v[0].clone()]
                    }
                };
                let target: [Rational; 2] =
                    std::array::from_fn(|axis| &segment.end[axis] - &centre[axis]);
                let mut at: [Rational; 2] =
                    std::array::from_fn(|axis| &segment.start[axis] - &centre[axis]);
                let radius = &(&at[0] * &at[0]) + &(&at[1] * &at[1]);
                // Quarter turns keep every control rational. The last piece
                // ends at the authored point.
                let mut arcs = Vec::new();
                for step in 0..4 {
                    let cross = {
                        let cross = &(&at[0] * &target[1]) - &(&at[1] * &target[0]);
                        if *turn == Turn::Ccw { cross } else { -cross }
                    };
                    let dot = &(&at[0] * &target[0]) + &(&at[1] * &target[1]);
                    let last = if segment.full {
                        step == 3
                    } else {
                        cross.sign() != Sign::Negative
                            && dot.sign() != Sign::Negative
                            && !(cross.is_zero() && step == 0)
                    };
                    let (to, cosine) = if last {
                        (target.clone(), &dot / &radius)
                    } else {
                        (quarter(&at), Rational::zero())
                    };
                    arcs.push((at.clone(), to.clone(), cosine));
                    if last {
                        break;
                    }
                    at = to;
                }
                let parts = arcs.len();
                for (part, (from, to, cosine)) in arcs.into_iter().enumerate() {
                    let spread = &one + &cosine;
                    let middle: [Rational; 2] = std::array::from_fn(|axis| {
                        &centre[axis] + &(&(&from[axis] + &to[axis]) / &spread)
                    });
                    let start: [Rational; 2] =
                        std::array::from_fn(|axis| &centre[axis] + &from[axis]);
                    let end: [Rational; 2] = std::array::from_fn(|axis| &centre[axis] + &to[axis]);
                    // The weights (1, 1, 2 / (1 + cos)) and their reverse both give
                    // the arc. Alternating them returns a full circle to its first weight.
                    let heavy = &q(2) / &spread;
                    let weights = if heavy_end {
                        [heavy, one.clone(), one.clone()]
                    } else {
                        [one.clone(), one.clone(), heavy]
                    };
                    heavy_end = !heavy_end;
                    pieces.push((
                        vec![
                            planar(&start, &weights[0]),
                            planar(&middle, &weights[1]),
                            planar(&end, &weights[2]),
                        ],
                        bounds(part, parts),
                        false,
                    ));
                }
            } else {
                for part in 0..count {
                    let ends: [[Rational; 2]; 2] = [part, part + 1].map(|at| {
                        let share = Rational::from_ratio(at as i64, count as i64).expect("nonzero");
                        std::array::from_fn(|axis| {
                            &segment.start[axis]
                                + &(&share * &(&segment.end[axis] - &segment.start[axis]))
                        })
                    });
                    pieces.push((
                        vec![planar(&ends[0], &one), planar(&ends[1], &one)],
                        [
                            Rational::from_ratio((offset + part) as i64, slots as i64)
                                .expect("nonempty loop"),
                            Rational::from_ratio((offset + part + 1) as i64, slots as i64)
                                .expect("nonempty loop"),
                        ],
                        true,
                    ));
                }
            }
            ids.extend(segment.ids.iter().cloned());
            offset += count;
        }
        // Consecutive pieces share a control, so each is scaled to begin at the
        // weight its neighbour ends at. A straight piece may end at any weight,
        // and the first one brings the loop back to the weight it began at.
        let chain = |pieces: &[(Vec<Planar>, [Rational; 2], bool)], closing: Option<&Rational>| {
            let mut scale = Rational::one();
            let mut adjusted = false;
            let mut result = Vec::with_capacity(pieces.len());
            for (controls, _, straight) in pieces {
                let factor = &scale / &controls[0][2];
                let mut scaled: Vec<Planar> = controls
                    .iter()
                    .map(|control| control.each_ref().map(|value| value * &factor))
                    .collect();
                if let Some(ratio) = closing
                    && *straight
                    && !adjusted
                {
                    adjusted = true;
                    let last = scaled.last_mut().expect("piece");
                    *last = last.each_ref().map(|value| value * ratio);
                }
                scale = scaled.last().expect("piece")[2].clone();
                result.push(scaled);
            }
            (result, scale)
        };
        let (mut chained, end) = chain(&pieces, None);
        if end != one && pieces.iter().any(|piece| piece.2) {
            chained = chain(&pieces, Some(&(&one / &end))).0;
        }
        let degree = chained
            .iter()
            .map(|piece| piece.len() - 1)
            .max()
            .ok_or_else(|| bad("empty profile loop"))?;
        let pieces = chained
            .into_iter()
            .zip(&pieces)
            .map(|(mut piece, (_, bounds, _))| {
                while piece.len() - 1 < degree {
                    catallax_numbers::tick();
                    piece = elevated(&piece);
                }
                (piece, bounds.clone())
            })
            .collect();
        Ok(Self {
            degree,
            pieces,
            ids,
        })
    }
}

/// Builds the screw sweep of a recipe step into the model and returns its body,
/// a bound on its coordinates and the proved bound of its walls.
pub(super) fn append(
    model: &mut Model,
    recipe: &Recipe,
    step: &Step,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(BodyId, Rational, SweepChecks), Refusal> {
    let Operation::Sweep {
        profile,
        path,
        guide,
        twist,
        ..
    } = &step.op
    else {
        return Err(bad("the numerical sweep context needs a sweep step"));
    };
    if guide.is_some() || twist.as_ref().is_some_and(|n| !n.value().is_zero()) {
        return Err(path_refusal("a screw sweep takes no guide and no twist"));
    }
    let sketch = recipe
        .step(profile)
        .ok_or_else(|| bad("missing sweep profile"))?;
    let Operation::Sketch { plane, loops } = &sketch.op else {
        return Err(bad("sweep needs a sketch"));
    };
    let profile = Profile::new(plane, loops, dec)?;
    if profile.ellipse_frame.is_some() {
        return Err(Refusal::new(
            "sweep.ellipse-profile",
            "screw sweeps do not yet accept ellipse profiles",
        ));
    }
    let (id, screw) = Screw::new(recipe, path)?;
    let mut checks = SweepChecks {
        sections: 0,
        checked_points: 0,
        max_sample_error_mm: 0.0,
        max_profile_sample_error_mm: 0.0,
        max_motion_endpoint_error_mm: None,
        proved_wall_bound_mm: Some(0.0),
        rail_bounds_mm: Vec::new(),
    };
    if profile.is_empty() {
        return Ok((catallax_topology::empty(model), q(0), checks));
    }
    let sections = profile
        .loops
        .iter()
        .map(Section::new)
        .collect::<Result<Vec<_>, _>>()?;

    // The section sweeps a solid only while every point of it leaves its
    // plane to the same side. The speed across the plane is affine in the
    // point, so the profile's controls decide it.
    let normal = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    let turning = if screw.degrees.sign() == Sign::Negative {
        q(-1)
    } else {
        q(1)
    };
    // A section in a plane through the axis keeps to that plane's turned
    // copies, which makes the wall's own crossings a question about the
    // section and its copies one pitch apart.
    let section_origin = profile.world(&[q(0), q(0)], &RVector3::zero());
    if !normal.dot(&screw.axis).is_zero()
        || !normal.dot(&section_origin.minus(&screw.centre)).is_zero()
    {
        return Err(Refusal::new(
            "sweep.screw-section",
            "a screw sweep needs its section drawn in a plane through the helix axis",
        ));
    }
    let mut side = None;
    let mut height: Option<[Rational; 2]> = None;
    let mut reach = Rational::zero();
    let mut radius = Rational::zero();
    for control in sections
        .iter()
        .flat_map(|section| &section.pieces)
        .flat_map(|(piece, _)| piece)
    {
        let point = profile.world(
            &[&control[0] / &control[2], &control[1] / &control[2]],
            &RVector3::zero(),
        );
        let offset = point.minus(&screw.centre);
        let sign = (&normal.dot(&screw.axis.cross(&offset)) * &turning).sign();
        let along = offset.dot(&screw.axis);
        height = Some(match height {
            Some([low, high]) => [low.min(along.clone()), high.max(along)],
            None => [along.clone(), along],
        });
        if sign == Sign::Zero || side.is_some_and(|side| side != sign) {
            return Err(Refusal::new(
                "sweep.screw-section",
                "the section reaches the helix axis; it must stay on one side of it",
            ));
        }
        side = Some(sign);
        reach = reach.max(offset.x.abs() + offset.y.abs() + offset.z.abs());
        radius = radius.max(point.x.abs() + point.y.abs() + point.z.abs());
    }
    let positive = side == Some(Sign::Positive);
    if screw.degrees.abs() >= q(360) && screw.rise.is_zero() {
        return Err(Refusal::new(
            "sweep.screw-turns-meet",
            "a full turn with no rise returns the section onto itself",
        ));
    }

    let allowance = tolerance / &q(4);
    let mut per_turn = FIRST_SPANS_PER_TURN;
    let (net, bound) = loop {
        catallax_numbers::tick();
        let net = Net::new(&screw, per_turn)?;
        if net.halves.len() - 1 > MAX_SPANS {
            return Err(Refusal::new(
                "sweep.screw-tolerance",
                "the screw sweep needs more spans than it may take; no tolerance was enlarged",
            ));
        }
        let bound = net.bound(&screw, &reach, dec)?;
        if bound <= allowance {
            break (net, bound);
        }
        // The rise strays by the cube of the span.
        let ratio = (&bound / &allowance).to_f64_nearest();
        let estimate = libm::ceil(per_turn as f64 * libm::cbrt(ratio)) as usize;
        per_turn = estimate.max(per_turn + 1);
    };
    // From one turn on the section returns one pitch along the axis. Its
    // controls bound it, and each fitted wall strays from its turn by at most
    // the proved bound, so a section shorter than the pitch less twice that
    // bound clears its copy.
    if screw.degrees.abs() >= q(360) {
        let [low, high] = height.expect("a nonempty profile has controls");
        let pitch = &(&screw.rise.abs() * &q(360)) / &screw.degrees.abs();
        let clearance = &pitch - &(&bound * &q(2));
        // Heights are measured along the axis vector: scale the clearance to match.
        let extent = &high - &low;
        if clearance.sign() != Sign::Positive
            || &extent * &extent >= &(&clearance * &clearance) * &screw.norm_squared
        {
            return Err(Refusal::new(
                "sweep.screw-turns-meet",
                "the section with its proved wall bound is as tall as the pitch, so consecutive turns meet; they are not resolved yet",
            ));
        }
    }
    let spans = net.halves.len() - 1;
    checks.sections = spans;
    checks.proved_wall_bound_mm = Some(sample_error_bound(&(&bound * &bound))?);

    let lift = net.lifts[spans].abs();
    radius = radius
        + reach.clone()
        + lift * (screw.axis.x.abs() + screw.axis.y.abs() + screw.axis.z.abs());
    // Spans of one width are rigid copies of each other: the motion that takes
    // one's first station to another's is a rational rotation about the axis
    // and a rise. One patch of each width is proved, and the proof travels
    // with the others, as an exact rigid transport keeps every inequality.
    let row = |vector: &Homogeneous<4>| Row {
        weight: vector[0].clone(),
        cosine: vector[1].clone(),
        sine: vector[2].clone(),
        lift: &vector[3] / &vector[0],
    };
    let conjugate = |half: &Half| Half {
        cosine: half.cosine.clone(),
        sine: -half.sine.clone(),
    };
    let mut shapes: Vec<([Rational; 4], usize)> = Vec::new();
    let mut origins = Vec::with_capacity(spans);
    for index in 0..spans {
        let step = screw.then(&net.halves[index + 1], &conjugate(&net.halves[index]));
        let key = [
            step.cosine,
            step.sine,
            &net.lifts[index + 1] - &net.lifts[index],
            &net.middles[index] - &net.lifts[index],
        ];
        let first = match shapes.iter().find(|(known, _)| *known == key) {
            Some((_, first)) => *first,
            None => {
                shapes.push((key, index));
                index
            }
        };
        origins.push(first);
    }
    let centre = screw.centre.minus(&RPoint3::origin());
    let motion = |from: usize, to: usize| -> Result<Pose, Refusal> {
        let turn = screw.then(&net.halves[to], &conjugate(&net.halves[from]));
        let rotation = Rotation::from_quaternion(
            turn.cosine.clone(),
            &turn.sine * &screw.axis.x,
            &turn.sine * &screw.axis.y,
            &turn.sine * &screw.axis.z,
        )?;
        let cosine =
            &(&turn.cosine * &turn.cosine) - &(&screw.norm_squared * &(&turn.sine * &turn.sine));
        let sine = &(&turn.cosine * &turn.sine) * &q(2);
        let moved = centre
            .minus(&screw.turned(&centre, &cosine, &sine))
            .plus(&screw.axis.scaled(&(&net.lifts[to] - &net.lifts[from])));
        Ok(Pose::from_rational(rotation, moved))
    };
    let span_knots: Vec<Rational> = [0, 0, 0, 1, 1, 1].map(q).to_vec();
    let mut walls = Vec::with_capacity(sections.len());
    for section in &sections {
        let mut pieces = Vec::with_capacity(section.pieces.len());
        for (piece, bounds) in &section.pieces {
            dec.charge_work((piece.len() * 3 * shapes.len()) as u64)?;
            let mut proved: Vec<(usize, RationalPatch)> = Vec::with_capacity(shapes.len());
            for (_, first) in &shapes {
                let rows = net.spans[*first].each_ref().map(row);
                let mut controls = Vec::with_capacity(piece.len() * 3);
                let mut weights = Vec::with_capacity(piece.len() * 3);
                for control in piece {
                    let point = profile.world(
                        &[&control[0] / &control[2], &control[1] / &control[2]],
                        &RVector3::zero(),
                    );
                    for row in &rows {
                        catallax_numbers::tick();
                        controls.push(screw.place(row, &point).to_real());
                        weights.push(Real::from(&control[2] * &row.weight));
                    }
                }
                let mut knots = vec![bounds[0].clone(); section.degree + 1];
                knots.extend(vec![bounds[1].clone(); section.degree + 1]);
                let carrier = BSplineSurface::new(
                    [section.degree, 2],
                    [knots, span_knots.clone()],
                    [piece.len(), 3],
                    controls,
                    weights,
                    dec,
                )?;
                let span =
                    catallax_numbers::OperationSpan::begin("brep", &step.id, "sweep-patch", dec);
                let patch = RationalPatch::new(carrier, dec);
                span.finish(dec, patch.as_ref().err(), None);
                proved.push((*first, patch?));
            }
            let mut along = Vec::with_capacity(spans);
            for (index, first) in origins.iter().enumerate() {
                dec.charge_work(1)?;
                let patch = &proved
                    .iter()
                    .find(|(origin, _)| origin == first)
                    .expect("every span has a proved shape")
                    .1;
                along.push(if index == *first {
                    patch.clone()
                } else {
                    patch.transformed(&motion(*first, index)?)
                });
            }
            pieces.push(along);
        }
        walls.push(pieces);
    }
    let infos: Vec<_> = sections
        .into_iter()
        .zip(&profile.loops)
        .map(|(section, boundary)| LoopInfo {
            ids: section.ids,
            depth: boundary.depth,
            parent: boundary.parent,
            material_forward: true,
        })
        .collect();
    let mut end = profile.clone();
    end.pose = end.pose.then(&motion(0, spans)?);
    let body = cells(model, walls, &infos, [&profile, &end], positive, &step.id)?;
    model.map_face_origins(body, |origin| Origin {
        step: step.id.clone(),
        role: match &origin.role {
            Role::Side { segment, .. } => Role::Side {
                segment: segment.clone(),
                path: Some(id.clone()),
            },
            role => role.clone(),
        },
    });
    Ok((body, radius, checks))
}

fn plane(profile: &Profile) -> Plane {
    Plane {
        origin: profile.pose.apply_point(&RPoint3::origin().to_real()),
        normal: profile
            .pose
            .rotation
            .apply(&Vector3::new(Real::zero(), Real::zero(), Real::one())),
        ref_dir: profile.pose.rotation.apply(&Vector3::new(
            Real::one(),
            Real::zero(),
            Real::zero(),
        )),
    }
}

/// Sews the walls' patches and the two caps into a solid. `walls` holds, for
/// each profile loop, each profile piece's patches in station order. Every
/// patch is a face; neighbours share the edge of their common row.
fn cells(
    model: &mut Model,
    walls: Vec<Vec<Vec<RationalPatch>>>,
    infos: &[LoopInfo],
    profiles: [&Profile; 2],
    positive: bool,
    step: &catallax_recipe::StepId,
) -> Result<BodyId, Refusal> {
    use catallax_shapes::{PointDef, SplineBoundary};
    use catallax_topology::{Body, BodyKind, Edge, EdgeId, Lump, Shell, Vertex, VertexId};
    let mut vertices: BTreeMap<(usize, usize, usize), VertexId> = BTreeMap::new();
    let mut rows: BTreeMap<(usize, usize, usize, usize), EdgeId> = BTreeMap::new();
    let mut side_faces = vec![Vec::new(); infos.len()];
    let mut cap_rows: Vec<[Vec<(usize, EdgeId, Sense)>; 2]> =
        (0..infos.len()).map(|_| [Vec::new(), Vec::new()]).collect();
    for (loop_index, (pieces, info)) in walls.iter().zip(infos).enumerate() {
        let sense = if info.material_forward == positive {
            Sense::Same
        } else {
            Sense::Reversed
        };
        let count = pieces.len();
        let total: usize = info.ids.len();
        for (piece, along) in pieces.iter().enumerate() {
            let stations = along.len();
            for (station, patch) in along.iter().enumerate() {
                let [nu, nv] = patch.carrier().control_count();
                let controls = patch.carrier().controls();
                let next = (piece + 1) % count;
                let keys = [
                    (loop_index, piece, station),
                    (loop_index, next, station),
                    (loop_index, next, station + 1),
                    (loop_index, piece, station + 1),
                ];
                let indices = [0, (nu - 1) * nv, nu * nv - 1, nv - 1];
                let corners: [VertexId; 4] = std::array::from_fn(|i| {
                    *vertices.entry(keys[i]).or_insert_with(|| {
                        let point = model
                            .geom_mut()
                            .add_point(PointDef::Explicit(controls[indices[i]].clone()));
                        model.add_vertex(Vertex {
                            point,
                            tolerance: None,
                        })
                    })
                });
                let descriptions = [
                    (
                        SplineBoundary::VMin,
                        (loop_index, 0, piece, station),
                        [0, 1],
                        Sense::Same,
                    ),
                    (
                        SplineBoundary::UMax,
                        (loop_index, 1, next, station),
                        [1, 2],
                        Sense::Same,
                    ),
                    (
                        SplineBoundary::VMax,
                        (loop_index, 0, piece, station + 1),
                        [3, 2],
                        Sense::Reversed,
                    ),
                    (
                        SplineBoundary::UMin,
                        (loop_index, 1, piece, station),
                        [0, 3],
                        Sense::Reversed,
                    ),
                ];
                let mut path = Vec::with_capacity(4);
                for (side, key, ends, direction) in descriptions {
                    catallax_numbers::tick();
                    let edge = *rows.entry(key).or_insert_with(|| {
                        let curve = model
                            .geom_mut()
                            .add_curve(Curve::BSpline(patch.boundary(side)));
                        model.add_edge(Edge {
                            curve,
                            sense: Sense::Same,
                            start: Some(corners[ends[0]]),
                            end: Some(corners[ends[1]]),
                            tolerance: None,
                        })
                    });
                    let used = if sense == Sense::Same {
                        direction
                    } else {
                        flip(direction)
                    };
                    if side == SplineBoundary::VMin && station == 0 {
                        cap_rows[loop_index][0].push((piece, edge, flip(used)));
                    }
                    if side == SplineBoundary::VMax && station + 1 == stations {
                        cap_rows[loop_index][1].push((piece, edge, flip(used)));
                    }
                    path.push((edge, used));
                }
                if sense == Sense::Reversed {
                    path.reverse();
                }
                let domain = patch.domain();
                let middle = (&domain[0][0] + &domain[0][1]).mul_pow2(-1);
                let segment = info
                    .ids
                    .iter()
                    .enumerate()
                    .find(|(index, _)| {
                        middle
                            < Rational::from_ratio((index + 1) as i64, total as i64)
                                .expect("authored segment count")
                    })
                    .map(|(_, id)| id)
                    .ok_or_else(|| bad("a profile piece lies outside its authored segments"))?;
                let face = crate::extrude::face(
                    model,
                    Surface::BSpline(patch.clone().into()),
                    sense,
                    vec![path],
                    None,
                    vec![Origin {
                        step: step.clone(),
                        role: Role::Side {
                            segment: segment.clone(),
                            path: None,
                        },
                    }],
                );
                side_faces[loop_index].push(face);
            }
        }
    }
    // The wall is embedded: its section is a simple curve in a plane through
    // the axis, clear of the axis and shorter than the pitch, and each span
    // turns it exactly. So two of its patches meet only along shared rows.
    for (key, edge) in &rows {
        let row = model.edge(*edge).curve;
        let (loop_index, across, piece, station) = *key;
        let pieces = walls[loop_index].len();
        let stations = walls[loop_index][piece].len();
        let patches: Vec<(usize, usize)> = if across == 0 {
            // A station row lies between two spans of one profile piece.
            [
                station.checked_sub(1),
                (station < stations).then_some(station),
            ]
            .into_iter()
            .flatten()
            .map(|station| (piece, station))
            .collect()
        } else {
            // A row along the turns lies between two profile pieces.
            vec![((piece + pieces - 1) % pieces, station), (piece, station)]
        };
        for (piece, station) in patches {
            let face = side_faces[loop_index][piece * stations + station];
            let patch = model.face(face).surface;
            model.geom_mut().record_fact(catallax_numbers::Fact {
                kind: catallax_numbers::FactKind::Incident,
                a: catallax_shapes::GeomKey::Curve(row),
                b: catallax_shapes::GeomKey::Surface(patch),
                // Faces already record their edges as incident. Naming the
                // row as the place keeps this guarantee a fact of its own.
                at: Some(catallax_shapes::GeomKey::Curve(row)),
                origin: catallax_numbers::FactOrigin::Construction(
                    catallax_topology::EMBEDDED_PATCH_ROWS,
                ),
            });
        }
    }
    let planes = [plane(profiles[0]), plane(profiles[1])];
    let mut lumps = Vec::new();
    for (outer, info) in infos
        .iter()
        .enumerate()
        .filter(|(_, info)| info.depth % 2 == 0)
    {
        let indices: Vec<_> = std::iter::once(outer)
            .chain(infos.iter().enumerate().filter_map(|(index, candidate)| {
                (candidate.parent == Some(outer) && candidate.depth == info.depth + 1)
                    .then_some(index)
            }))
            .collect();
        let mut faces = Vec::new();
        for cap in 0..2 {
            let mut paths = Vec::with_capacity(indices.len());
            for index in &indices {
                catallax_numbers::tick();
                let mut loop_rows = std::mem::take(&mut cap_rows[*index][cap]);
                loop_rows.sort_by_key(|row| row.0);
                let direction = loop_rows
                    .first()
                    .ok_or_else(|| bad("a screw sweep cap has no boundary"))?
                    .2;
                if loop_rows.iter().any(|row| row.2 != direction) {
                    return Err(bad("cap boundary orientation changes within a loop"));
                }
                if direction == Sense::Reversed {
                    loop_rows.reverse();
                }
                paths.push(
                    loop_rows
                        .into_iter()
                        .map(|(_, edge, sense)| (edge, sense))
                        .collect(),
                );
            }
            let sense = if (cap == 0) != positive {
                Sense::Same
            } else {
                Sense::Reversed
            };
            faces.push(crate::extrude::face(
                model,
                Surface::Plane(planes[cap].clone()),
                sense,
                paths,
                None,
                vec![Origin {
                    step: step.clone(),
                    role: if cap == 0 { Role::Start } else { Role::End },
                }],
            ));
        }
        for index in indices {
            faces.append(&mut side_faces[index]);
        }
        let shell = model.add_shell(Shell { faces });
        lumps.push(model.add_lump(Lump {
            shells: vec![shell],
        }));
    }
    Ok(model.add_body(Body {
        kind: BodyKind::Solid,
        lumps,
        wires: Vec::new(),
        marks: Default::default(),
    }))
}
