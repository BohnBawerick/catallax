//! Numerical offset-spine continuation across retained atlas charts.
//!
//! Newton solves and adaptive quarter-point checks are numerical. The retained
//! tolerance describes those checks, not a complete branch or Hausdorff proof.

use super::jets::{Jet, Meter, Support, ball};
use crate::{BSplineCurve, Point3, RationalAtlas};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, Sign};
use std::collections::BTreeMap;
use std::sync::Arc;

#[path = "numerical_analytic.rs"]
mod analytic;
#[path = "numerical_corner.rs"]
mod corner;
pub use corner::NumericalFilletCorner;
#[path = "numerical_corner_patch.rs"]
mod corner_patch;
pub use corner_patch::NumericalCornerPatch;
#[path = "numerical_carrier.rs"]
mod carrier;
pub use carrier::{NumericalFilletSection, NumericalSplineFillet};
#[path = "numerical_cut.rs"]
mod cut;
#[path = "numerical_extend.rs"]
mod extend;
#[path = "numerical_law.rs"]
mod law;
pub use law::{NumericalCornerRun, NumericalRadiusLaw};
#[path = "numerical_support.rs"]
mod support;
pub use support::NumericalFilletSupport;
#[path = "numerical_walk.rs"]
mod walk;
pub use cut::NumericalFilletCut;

#[path = "numerical_surface_cut.rs"]
mod surface_cut;
pub use surface_cut::NumericalSurfaceCut;

const MAX_DEPTH: u32 = 24;
const MAX_NODES: usize = 16_385;

fn bad(detail: impl Into<String>) -> Refusal {
    Refusal::new("fillet.numerical-spine", detail)
}
fn rational(value: f64) -> Result<Rational, Refusal> {
    Rational::from_f64_exact(value).ok_or_else(|| bad("non-finite spine coordinate"))
}
fn norm(value: [f64; 3]) -> f64 {
    value.iter().map(|v| v * v).sum::<f64>().sqrt()
}
fn inverse<const N: usize>(mut a: [[f64; N]; N], mut b: [f64; N]) -> Option<[f64; N]> {
    for k in 0..N {
        let pivot = (k..N).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))?;
        if !a[pivot][k].is_finite() || a[pivot][k].abs() < f64::MIN_POSITIVE {
            return None;
        }
        a.swap(k, pivot);
        b.swap(k, pivot);
        let divisor = a[k][k];
        for j in k..N {
            a[k][j] /= divisor;
        }
        b[k] /= divisor;
        for i in 0..N {
            if i == k {
                continue;
            }
            let scale = a[i][k];
            for j in k..N {
                a[i][j] -= scale * a[k][j];
            }
            b[i] -= scale * b[k];
        }
    }
    b.iter().all(|v| v.is_finite()).then_some(b)
}

/// One checked numerical station. Chart indices refer to the input atlases.
#[derive(Clone, Debug)]
pub struct NumericalSpineNode {
    /// Parameter of the first support used to march the spine.
    pub tau: Rational,
    /// Contact parameters on each original support.
    pub parameters: [[Rational; 2]; 2],
    /// Retained chart owning each contact.
    pub charts: [usize; 2],
    /// Centre checked against both signed offsets at this station.
    pub centre: [Rational; 3],
}

/// A C1 cubic centre curve with sampled numerical checks, never exact authority.
#[derive(Clone, Debug)]
pub struct NumericalFilletSpine {
    problem: Arc<Problem>,
    nodes: Vec<NumericalSpineNode>,
    centre_curve: BSplineCurve,
    tolerance_mm: Rational,
    sampled_error_mm: Rational,
    samples: usize,
}

impl NumericalFilletSpine {
    pub(super) fn coordinate_supports(&self) -> Option<(usize, [(&RationalAtlas, &Rational); 2])> {
        let SpineGuide::Coordinate(axis) = self.problem.guide else {
            return None;
        };
        if self.problem.law.is_some()
            || self.problem.flip.is_some()
            || self.problem.touching.is_some()
        {
            return None;
        }
        let [a, b] = &self.problem.supports;
        Some((axis, [(a.atlas()?, &a.distance), (b.atlas()?, &b.distance)]))
    }
}

#[derive(Debug)]
enum SpineGuide {
    Coordinate(usize),
    Curve(BSplineCurve),
}

#[derive(Debug)]
struct Problem {
    supports: [NumericalFilletSupport; 2],
    guide: SpineGuide,
    tolerance: f64,
    /// A radius that changes along the guide; none keeps the supports'
    /// constant offsets.
    law: Option<NumericalRadiusLaw>,
    /// For a coordinate guide marched from the far end of its range: the sum
    /// of the range's ends, so that station `tau` is at `sum - tau` of the
    /// first support's coordinate.
    flip: Option<Rational>,
    /// Set where the first station is the one at which the first support's
    /// line touches the second support ([`Problem::solve_touching`]): the
    /// value of the first support's other coordinate that the spine runs
    /// towards from there.
    touching: Option<Rational>,
    /// Stations already solved for this problem, by station and seed: a
    /// solve is a function of both, and the refinement rounds and the
    /// carrier's fit ask for the same quarter points again. One map for the
    /// request's own thread and one for run-ahead workers, so that a worker's
    /// solve never spares the request its own charges.
    solved: [std::sync::Mutex<BTreeMap<SolveKey, NumericalSpineNode>>; 2],
}

type SolveKey = (Rational, [u64; 4]);
impl Problem {
    /// The station's offsets over the supports' signed distances.
    fn scale(&self, tau: &Rational, dec: &mut Decider) -> Result<Option<(f64, Rational)>, Refusal> {
        self.law.as_ref().map(|law| law.scale(tau, dec)).transpose()
    }

    /// The station's share of the corner's section: none without a law.
    fn morph(&self, tau: &Rational) -> f64 {
        self.law.as_ref().map_or(0.0, |law| law.morph(tau))
    }

    /// The stations where a law's sections pass from one cubic piece along
    /// the guide to the next.
    fn breaks(&self) -> &[Rational] {
        self.law.as_ref().map_or(&[], |law| law.breaks())
    }

    /// The first stations: eighths of the range, halved wherever the guide
    /// turns by more than 45 degrees between neighbours. A section plane
    /// meets the ball's centre line twice about a sharply turning guide,
    /// and a seed from the previous station must lie nearer the right one.
    fn coarse_stations(
        &self,
        range: &[Rational; 2],
        dec: &mut Decider,
    ) -> Result<Vec<Rational>, Refusal> {
        let mut stations: Vec<Rational> = (0..=8)
            .map(|i| &range[0] + &((&range[1] - &range[0]) * Rational::from_ratio(i, 8).unwrap()))
            .collect();
        let SpineGuide::Curve(guide) = &self.guide else {
            return Ok(stations);
        };
        let direction = |tau: &Rational, dec: &mut Decider| walk::guide_direction(guide, tau, dec);
        let mut directions = stations
            .iter()
            .map(|tau| direction(tau, dec))
            .collect::<Result<Vec<_>, _>>()?;
        let mut index = 0;
        while index + 1 < stations.len() {
            let turn: f64 = (0..3)
                .map(|i| directions[index][i] * directions[index + 1][i])
                .sum();
            if turn < std::f64::consts::FRAC_1_SQRT_2 {
                if stations.len() >= MAX_NODES {
                    return Err(bad(
                        "the walk's guide turns too sharply to seed its stations",
                    ));
                }
                let middle = (&stations[index] + &stations[index + 1]).mul_pow2(-1);
                directions.insert(index + 1, direction(&middle, dec)?);
                stations.insert(index + 1, middle);
            } else {
                index += 1;
            }
        }
        // A law that runs into a corner names the stations its strip is
        // fitted through there. A seeded station that close gives way.
        let marks: Vec<&Rational> = match &self.law {
            Some(law) => law
                .marks()
                .iter()
                .filter(|mark| **mark > range[0] && **mark < range[1])
                .collect(),
            None => Vec::new(),
        };
        if marks.is_empty() {
            return Ok(stations);
        }
        let clear = (&range[1] - &range[0]).mul_pow2(-10);
        let last = stations.len() - 1;
        let mut index = 0;
        stations.retain(|station| {
            index += 1;
            index == 1
                || index == last + 1
                || marks.iter().all(|mark| (station - *mark).abs() >= clear)
        });
        for mark in marks {
            let at = stations.partition_point(|station| station < mark);
            if stations.get(at) != Some(mark) {
                stations.insert(at, mark.clone());
            }
        }
        Ok(stations)
    }
    /// The first support's guide coordinate at station `tau`.
    fn across(&self, tau: &Rational) -> Rational {
        match &self.flip {
            None => tau.clone(),
            Some(sum) => sum - tau,
        }
    }
    fn across64(&self, tau: f64) -> f64 {
        match &self.flip {
            None => tau,
            Some(sum) => sum.to_f64_nearest() - tau,
        }
    }
    fn params<T: Clone>(&self, tau: T, x: &[T; 3]) -> [[T; 2]; 2] {
        let SpineGuide::Coordinate(axis) = self.guide else {
            unreachable!("coordinate solver needs a coordinate guide")
        };
        let first = if axis == 0 {
            [tau, x[0].clone()]
        } else {
            [x[0].clone(), tau]
        };
        [first, [x[1].clone(), x[2].clone()]]
    }
    /// The two contact centres' difference at station `tau`, taking each
    /// support's centre from `recent` where it was evaluated at the same
    /// parameters.
    fn residual_recent(
        &self,
        tau: f64,
        x: [f64; 3],
        recent: &mut [Recent; 2],
        dec: &mut Decider,
    ) -> Result<[f64; 3], Refusal> {
        let at = self.params(self.across64(tau), &x);
        let a = recent[0].centre(&self.supports[0], at[0], None, dec)?;
        let b = recent[1].centre(&self.supports[1], at[1], None, dec)?;
        Ok(std::array::from_fn(|i| a[i] - b[i]))
    }
    fn solve(
        &self,
        tau: &Rational,
        seed: [f64; 4],
        dec: &mut Decider,
    ) -> Result<NumericalSpineNode, Refusal> {
        let key = (tau.clone(), seed.map(f64::to_bits));
        let cell = &self.solved[usize::from(!catallax_numbers::shared_caches())];
        if let Some(node) = cell.lock().expect("solved stations").get(&key) {
            return Ok(node.clone());
        }
        let node = self.solve_anew(tau, seed, dec)?;
        cell.lock()
            .expect("solved stations")
            .insert(key, node.clone());
        Ok(node)
    }

    fn solve_anew(
        &self,
        tau: &Rational,
        seed: [f64; 4],
        dec: &mut Decider,
    ) -> Result<NumericalSpineNode, Refusal> {
        match &self.guide {
            SpineGuide::Coordinate(axis) => {
                self.solve_axis(tau, [seed[1 - axis], seed[2], seed[3]], dec)
            }
            SpineGuide::Curve(curve) => self.solve_guided(curve, tau, seed, dec),
        }
    }

    fn solve_axis(
        &self,
        tau: &Rational,
        mut x: [f64; 3],
        dec: &mut Decider,
    ) -> Result<NumericalSpineNode, Refusal> {
        let t = tau.to_f64_nearest();
        // Beside a touching station the two supports are nearly tangent, and
        // a residual under the tolerance leaves the station loose along the
        // intersection. There the iteration runs on until a step no longer
        // helps, so that neighbouring stations agree.
        let polish = self.touching.is_some();
        let mut polished = 0;
        let mut recent = <[Recent; 2]>::default();
        for _ in 0..40 {
            dec.check_deadline()?;
            let residual = self.residual_recent(t, x, &mut recent, dec)?;
            let error = norm(residual);
            let met = error <= self.tolerance / 64.0;
            if met {
                polished += 1;
                if !polish || polished > 4 || error <= 1e-13 {
                    return self.station(tau, x, dec);
                }
            }
            let mut jacobian = [[0.0; 3]; 3];
            for j in 0..3 {
                let h = 1e-6 * x[j].abs().max(1.0);
                let mut up = x;
                let mut down = x;
                up[j] += h;
                down[j] -= h;
                let plus = self.residual_recent(t, up, &mut recent, dec);
                let minus = self.residual_recent(t, down, &mut recent, dec);
                let (difference, width): ([f64; 3], f64) = match (plus, minus) {
                    (Ok(a), Ok(b)) => (std::array::from_fn(|i| a[i] - b[i]), 2.0 * h),
                    (Ok(a), Err(e)) if e.code == "fillet.numerical-spine" => {
                        (std::array::from_fn(|i| a[i] - residual[i]), h)
                    }
                    (Err(e), Ok(b)) if e.code == "fillet.numerical-spine" => {
                        (std::array::from_fn(|i| residual[i] - b[i]), h)
                    }
                    (Err(e), _) | (_, Err(e)) => return Err(e),
                };
                for i in 0..3 {
                    jacobian[i][j] = difference[i] / width;
                }
            }
            dec.charge_work(64)?;
            // Where the first support's line touches the second support the
            // Jacobian is singular and no step reduces the residual: that
            // station has its own equations.
            let Some(step) = inverse(jacobian, residual) else {
                if met {
                    return self.station(tau, x, dec);
                }
                return Err(bad("singular numerical offset-spine Jacobian"));
            };
            let mut accepted = None;
            for power in 0..16 {
                let share = 2.0f64.powi(-power);
                let next = std::array::from_fn(|i| x[i] - share * step[i]);
                match self.residual_recent(t, next, &mut recent, dec) {
                    Ok(value) if norm(value) < error => {
                        accepted = Some(next);
                        break;
                    }
                    Ok(_) => {}
                    Err(e) if e.code == "fillet.numerical-spine" => {}
                    Err(e) => return Err(e),
                }
            }
            let Some(next) = accepted else {
                if met {
                    return self.station(tau, x, dec);
                }
                return Err(bad(
                    "numerical offset-spine Newton step did not reduce the residual",
                ));
            };
            x = next;
        }
        Err(bad("numerical offset-spine Newton iteration limit reached"))
    }

    /// The checked station at the unknowns `x`.
    fn station(
        &self,
        tau: &Rational,
        x: [f64; 3],
        dec: &mut Decider,
    ) -> Result<NumericalSpineNode, Refusal> {
        let unknowns = [rational(x[0])?, rational(x[1])?, rational(x[2])?];
        let parameters = self.params(self.across(tau), &unknowns);
        let (ca, a) = self.supports[0].checked(&parameters[0], dec)?;
        let (cb, b) = self.supports[1].checked(&parameters[1], dec)?;
        let centre = std::array::from_fn(|i| (&a[i].mid() + &b[i].mid()).mul_pow2(-1));
        let upper = offset_error(&centre, [&a, &b]);
        if upper.to_f64_nearest() > self.tolerance / 8.0 {
            return Err(bad(
                "offset residual enclosure exceeds the stated numerical tolerance",
            ));
        }
        Ok(NumericalSpineNode {
            tau: tau.clone(),
            parameters,
            charts: [ca, cb],
            centre,
        })
    }

    /// The station where the first support's parameter line at `tau` touches
    /// the second support instead of crossing it: a strip's rail on a face
    /// that runs tangent into the face cutting the strip.
    ///
    /// The line's direction lies in the second support's tangent plane there,
    /// so the three centre equations have a double root. This solves for the
    /// point of the line nearest the second support in place of them: the gap
    /// between the centres has no part along the second support, and the
    /// line's direction is square to that support's normal. The root is a
    /// station only if the centres also meet there.
    fn solve_touching(
        &self,
        tau: &Rational,
        mut x: [f64; 3],
        dec: &mut Decider,
    ) -> Result<NumericalSpineNode, Refusal> {
        let t = tau.to_f64_nearest();
        let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
        // The equations, the centres' gap and how far the line's direction is
        // from the tangent plane, as a sine.
        let equations = |x: [f64; 3], dec: &mut Decider| -> Result<([f64; 3], f64, f64), Refusal> {
            let centres = |x: [f64; 3], dec: &mut Decider| {
                let at = self.params(self.across64(t), &x);
                Ok::<_, Refusal>([
                    self.supports[0].centre(at[0], dec)?,
                    self.supports[1].centre(at[1], dec)?,
                ])
            };
            let slope = |axis: usize, side: usize, dec: &mut Decider| {
                let h = 1e-6 * x[axis].abs().max(1.0);
                let (mut up, mut down) = (x, x);
                up[axis] += h;
                down[axis] -= h;
                let (a, b) = (centres(up, dec)?[side], centres(down, dec)?[side]);
                Ok::<[f64; 3], Refusal>(std::array::from_fn(|i| (a[i] - b[i]) / (2.0 * h)))
            };
            let [a, b] = centres(x, dec)?;
            let gap: [f64; 3] = std::array::from_fn(|i| a[i] - b[i]);
            let along = slope(0, 0, dec)?;
            let (bu, bv) = (slope(1, 1, dec)?, slope(2, 1, dec)?);
            let (_, normal) =
                self.supports[1].contact_f64(self.params(self.across64(t), &x)[1], dec)?;
            let speed = norm(along);
            if !speed.is_finite() || speed <= 0.0 {
                return Err(bad("a support line has no direction at a touching station"));
            }
            let lean = dot(along, normal) / speed;
            Ok(([dot(gap, bu), dot(gap, bv), lean], norm(gap), lean.abs()))
        };
        for _ in 0..40 {
            dec.check_deadline()?;
            let (value, gap, lean) = equations(x, dec)?;
            if gap <= self.tolerance / 64.0 && lean <= 1e-9 {
                return self.station(tau, x, dec);
            }
            let mut jacobian = [[0.0; 3]; 3];
            for j in 0..3 {
                let h = 1e-5 * x[j].abs().max(1.0);
                let (mut up, mut down) = (x, x);
                up[j] += h;
                down[j] -= h;
                let (plus, minus) = (equations(up, dec)?.0, equations(down, dec)?.0);
                for i in 0..3 {
                    jacobian[i][j] = (plus[i] - minus[i]) / (2.0 * h);
                }
            }
            dec.charge_work(64)?;
            let step = inverse(jacobian, value)
                .ok_or_else(|| bad("singular touching-station Jacobian"))?;
            x = std::array::from_fn(|i| x[i] - step[i]);
        }
        Err(bad("touching-station iteration limit reached"))
    }
    /// [`Self::solve`] for a station in span `span` of a spine whose first
    /// station is `first`. Beside a touching first station the ordinary
    /// solve can refuse for want of a regular seed; that span then takes
    /// [`Self::solve_leaving`].
    fn solve_in_span(
        &self,
        span: usize,
        first: &NumericalSpineNode,
        tau: &Rational,
        seed: [f64; 4],
        dec: &mut Decider,
    ) -> Result<NumericalSpineNode, Refusal> {
        match self.solve(tau, seed, dec) {
            Err(refusal)
                if span == 0
                    && self.touching.is_some()
                    && refusal.code == "fillet.numerical-spine" =>
            {
                self.solve_leaving(tau, first, dec).map_err(|error| {
                    if error.code == "fillet.numerical-spine" {
                        refusal
                    } else {
                        error
                    }
                })
            }
            other => other,
        }
    }

    /// The foot on the second support of the first support's centre at
    /// `x0`, from the seed `uv`, and the gap from the foot to that centre
    /// along the second support's normal: zero where the two meet.
    fn foot_gap(
        &self,
        t: f64,
        x0: f64,
        uv: &mut [f64; 2],
        dec: &mut Decider,
    ) -> Result<f64, Refusal> {
        let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
        let first = self.params(self.across64(t), &[x0, uv[0], uv[1]])[0];
        let a = self.supports[0].centre(first, dec)?;
        for _ in 0..60 {
            dec.check_deadline()?;
            let b = self.supports[1].centre(*uv, dec)?;
            let gap: [f64; 3] = std::array::from_fn(|i| a[i] - b[i]);
            let at = *uv;
            let slope = |axis: usize, dec: &mut Decider| {
                let h = 1e-6 * at[axis].abs().max(1.0);
                let (mut up, mut down) = (at, at);
                up[axis] += h;
                down[axis] -= h;
                let (p, m) = (
                    self.supports[1].centre(up, dec)?,
                    self.supports[1].centre(down, dec)?,
                );
                Ok::<[f64; 3], Refusal>(std::array::from_fn(|i| (p[i] - m[i]) / (2.0 * h)))
            };
            let (bu, bv) = (slope(0, dec)?, slope(1, dec)?);
            dec.charge_work(16)?;
            let (e, f, g) = (dot(bu, bu), dot(bu, bv), dot(bv, bv));
            let (p, q) = (dot(gap, bu), dot(gap, bv));
            let determinant = e * g - f * f;
            if !determinant.is_finite() || determinant <= 0.0 {
                return Err(bad("singular support chart beside a touching station"));
            }
            let step = [(g * p - f * q) / determinant, (e * q - f * p) / determinant];
            uv[0] += step[0];
            uv[1] += step[1];
            if step[0].abs() <= 1e-13 * uv[0].abs().max(1.0)
                && step[1].abs() <= 1e-13 * uv[1].abs().max(1.0)
            {
                let b = self.supports[1].centre(*uv, dec)?;
                let (_, normal) = self.supports[1].contact_f64(*uv, dec)?;
                return Ok(dot(std::array::from_fn(|i| a[i] - b[i]), normal));
            }
        }
        Err(bad("no foot on the support beside a touching station"))
    }

    /// The station at `tau` beside the touching station `from`.
    ///
    /// The first support's line at `tau` passes the second support twice
    /// near the touching point, once on each branch of the intersection, and
    /// the touching station is a singular seed for both. This walks the line
    /// from the touching station's coordinate towards the side the spine runs
    /// to, in doubling steps, until the gap to the second support changes
    /// sign, and bisects there.
    fn solve_leaving(
        &self,
        tau: &Rational,
        from: &NumericalSpineNode,
        dec: &mut Decider,
    ) -> Result<NumericalSpineNode, Refusal> {
        let (SpineGuide::Coordinate(axis), Some(toward)) = (&self.guide, &self.touching) else {
            return Err(bad(
                "a station beside a touching one needs a touching start",
            ));
        };
        let t = tau.to_f64_nearest();
        let start = from.parameters[0][1 - axis].to_f64_nearest();
        let reach = toward.to_f64_nearest() - start;
        if !reach.is_finite() || reach == 0.0 {
            return Err(bad("a touching station leaves the spine no side to run to"));
        }
        let mut uv = from.parameters[1].each_ref().map(Rational::to_f64_nearest);
        let mut low = (start, self.foot_gap(t, start, &mut uv, dec)?, uv);
        if low.1.abs() <= self.tolerance / 256.0 {
            return self.station(tau, [low.0, low.2[0], low.2[1]], dec);
        }
        let mut high = None;
        for power in (0..=40).rev() {
            let x0 = start + reach * 2f64.powi(-power);
            let gap = self.foot_gap(t, x0, &mut uv, dec)?;
            if (gap < 0.0) != (low.1 < 0.0) || gap == 0.0 {
                high = Some((x0, gap, uv));
                break;
            }
            low = (x0, gap, uv);
        }
        let mut high = high
            .ok_or_else(|| bad("the support does not cross the strip beside a touching station"))?;
        for _ in 0..200 {
            dec.check_deadline()?;
            let middle = 0.5 * (low.0 + high.0);
            let mut uv = low.2;
            let gap = self.foot_gap(t, middle, &mut uv, dec)?;
            // The bracket has closed to adjacent binary64 values.
            #[allow(clippy::float_cmp)]
            let closed = middle == low.0 || middle == high.0;
            // The gap changes slowly along the line here: only a closed
            // bracket places the station.
            if gap == 0.0 || closed {
                return self.station(tau, [middle, uv[0], uv[1]], dec);
            }
            if (gap < 0.0) == (low.1 < 0.0) {
                low = (middle, gap, uv);
            } else {
                high = (middle, gap, uv);
            }
        }
        Err(bad("bisection beside a touching station did not close"))
    }
    fn guess(&self, a: &NumericalSpineNode, b: &NumericalSpineNode, share: f64) -> [f64; 4] {
        let extract = |n: &NumericalSpineNode| {
            std::array::from_fn::<_, 4, _>(|i| n.parameters[i / 2][i % 2].to_f64_nearest())
        };
        let (a, b) = (extract(a), extract(b));
        std::array::from_fn(|i| a[i] + share * (b[i] - a[i]))
    }
}
fn offset_error(centre: &[Rational; 3], offsets: [&[Ball; 3]; 2]) -> Rational {
    offsets
        .into_iter()
        .map(|offset| {
            (0..3).fold(Rational::zero(), |sum, i| {
                sum + (&offset[i].lo() - &centre[i])
                    .abs()
                    .max((&offset[i].hi() - &centre[i]).abs())
            })
        })
        .max()
        .expect("two offsets")
}

/// A support's last few binary64 centres, by their parameters' bits: a
/// finite difference in the other support's parameters, or a Newton step
/// back to a point already met, takes the value evaluated before, bit for
/// bit, without evaluating the support again.
#[derive(Default)]
pub(super) struct Recent {
    entries: Vec<([u64; 3], [f64; 3])>,
}

impl Recent {
    const ENTRIES: usize = 8;

    pub(super) fn centre(
        &mut self,
        support: &NumericalFilletSupport,
        at: [f64; 2],
        scale: Option<f64>,
        dec: &mut Decider,
    ) -> Result<[f64; 3], Refusal> {
        let key = [
            at[0].to_bits(),
            at[1].to_bits(),
            scale.map_or(0, f64::to_bits),
        ];
        if let Some((_, value)) = self.entries.iter().find(|(entry, _)| *entry == key) {
            return Ok(*value);
        }
        let value = match scale {
            None => support.centre(at, dec)?,
            Some(scale) => support.centre_scaled(at, scale, dec)?,
        };
        if self.entries.len() == Self::ENTRIES {
            self.entries.remove(0);
        }
        self.entries.push((key, value));
        Ok(value)
    }
}

fn centre_fit(nodes: &[NumericalSpineNode], dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    let (knots, controls) = carrier::hermite(nodes, |i| &nodes[i].centre, &[]);
    let weights = vec![Real::one(); controls.len()];
    let points = controls
        .into_iter()
        .map(|[x, y, z]| {
            Point3::new(
                Real::from_rational(x),
                Real::from_rational(y),
                Real::from_rational(z),
            )
        })
        .collect();
    BSplineCurve::new(3, knots, points, weights, dec)
}

impl NumericalFilletSpine {
    /// Marches one selected branch as a graph over `axis` of the first support.
    /// The same support adapters serve offset walks and zero-offset sharp guides.
    /// The seed supplies its other parameter and both parameters of the second.
    /// Quarter-point position checks adaptively split each span. They do not
    /// establish branch completeness, uniqueness, or deviation between samples.
    pub fn trace(
        supports: [NumericalFilletSupport; 2],
        axis: usize,
        range: [Rational; 2],
        seed: [Rational; 3],
        tolerance_mm: Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if axis > 1 || range[0] >= range[1] || tolerance_mm.sign() != Sign::Positive {
            return Err(bad(
                "spine needs a valid axis, increasing range and positive tolerance",
            ));
        }
        let tolerance = tolerance_mm.to_f64_nearest();
        if !tolerance.is_finite() || tolerance <= 0.0 {
            return Err(bad("spine tolerance is outside binary64 range"));
        }
        let problem = Problem {
            supports,
            guide: SpineGuide::Coordinate(axis),
            tolerance,
            law: None,
            flip: None,
            touching: None,
            solved: Default::default(),
        };
        let parameters = problem.params(range[0].clone(), &seed);
        Self::trace_problem(
            problem,
            range,
            std::array::from_fn(|i| parameters[i / 2][i % 2].to_f64_nearest()),
            tolerance_mm,
            dec,
        )
    }

    /// [`Self::trace`] started where the first support's line at one end of
    /// the range touches the second support instead of crossing it, where the
    /// ordinary first station has no regular solution. With `from_end` that
    /// is the range's end: the spine is marched down the axis, and station
    /// `tau` is at `range[0] + range[1] - tau` of it. The seed is for the
    /// touching station. Two branches of the intersection leave a touching
    /// station; the spine takes the one on which the first support's other
    /// coordinate runs towards `toward`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn trace_touching(
        supports: [NumericalFilletSupport; 2],
        axis: usize,
        range: [Rational; 2],
        seed: [Rational; 3],
        tolerance_mm: Rational,
        from_end: bool,
        toward: Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let tolerance = tolerance_mm.to_f64_nearest();
        if axis > 1
            || range[0] >= range[1]
            || tolerance_mm.sign() != Sign::Positive
            || !tolerance.is_finite()
            || tolerance <= 0.0
        {
            return Err(bad(
                "spine needs a valid axis, increasing range and positive tolerance",
            ));
        }
        let problem = Problem {
            supports,
            guide: SpineGuide::Coordinate(axis),
            tolerance,
            law: None,
            flip: from_end.then(|| &range[0] + &range[1]),
            touching: Some(toward),
            solved: Default::default(),
        };
        let parameters = problem.params(problem.across(&range[0]), &seed);
        Self::trace_problem(
            problem,
            range,
            std::array::from_fn(|i| parameters[i / 2][i % 2].to_f64_nearest()),
            tolerance_mm,
            dec,
        )
    }

    /// The station where a strip walked once round the closed `guide` must
    /// start for its contact on support `side` to start on that support's
    /// seam: the support's atlas closes along one axis, and there the
    /// contact's parameter is the axis's start plus whole periods. The
    /// coarse stations of [`Self::walk`] are solved in order from `seed`
    /// until the contact's parameter passes a seam value; secant steps
    /// between the two stations that bracket it then close in on it. The
    /// station is a numerical proposal like every other station. Returns it
    /// with the supports, for the walk that starts there.
    pub fn seam_station(
        supports: [NumericalFilletSupport; 2],
        guide: BSplineCurve,
        seed: [[Rational; 2]; 2],
        tolerance_mm: Rational,
        side: usize,
        dec: &mut Decider,
    ) -> Result<(NumericalSpineNode, [NumericalFilletSupport; 2]), Refusal> {
        let tolerance = tolerance_mm.to_f64_nearest();
        if side > 1 || tolerance_mm.sign() != Sign::Positive || !tolerance.is_finite() {
            return Err(bad(
                "a seam station needs a support side and a finite positive tolerance",
            ));
        }
        let Some((axis, [lo, hi])) = supports[side].closed_axis() else {
            return Err(bad("a seam station needs a support whose atlas closes"));
        };
        let width = &hi - &lo;
        let range = guide.domain().map(Clone::clone);
        let problem = Problem {
            supports,
            guide: SpineGuide::Curve(guide),
            tolerance,
            law: None,
            flip: None,
            touching: None,
            solved: Default::default(),
        };
        // The period a parameter lies in, counted from the axis's start.
        let turn = |node: &NumericalSpineNode| {
            Rational::from_integer((&(&node.parameters[side][axis] - &lo) / &width).floor())
        };
        let mut previous = problem.solve(
            &range[0],
            std::array::from_fn(|i| seed[i / 2][i % 2].to_f64_nearest()),
            dec,
        )?;
        let mut bracket = None;
        for tau in problem.coarse_stations(&range, dec)?.into_iter().skip(1) {
            let guess = problem.guess(&previous, &previous, 0.0);
            let node = problem.solve(&tau, guess, dec)?;
            if turn(&node) != turn(&previous) {
                bracket = Some((previous, node));
                break;
            }
            previous = node;
        }
        let Some((mut a, mut b)) = bracket else {
            return Err(bad(
                "a closed strip's contact never reaches its support's seam",
            ));
        };
        // The seam value between the bracket's two contacts.
        let seam = &lo + &(&width * &turn(&a).max(turn(&b)));
        let gap =
            |node: &NumericalSpineNode| (&node.parameters[side][axis] - &seam).to_f64_nearest();
        let close = width.to_f64_nearest() * 2f64.powi(-45);
        let (mut fa, mut fb) = (gap(&a), gap(&b));
        for _ in 0..64 {
            dec.charge_work(1)?;
            let (ta, tb) = (a.tau.to_f64_nearest(), b.tau.to_f64_nearest());
            let share = (fa / (fa - fb)).clamp(1.0 / 64.0, 63.0 / 64.0);
            let tau = Rational::from_f64_exact(ta + share * (tb - ta))
                .ok_or_else(|| bad("a seam station's parameter is not finite"))?;
            if tau <= a.tau || tau >= b.tau {
                break;
            }
            let node = problem.solve(&tau, problem.guess(&a, &b, share), dec)?;
            let f = gap(&node);
            if f.abs() <= close {
                let Problem { supports, .. } = problem;
                return Ok((node, supports));
            }
            if (f < 0.0) == (fa < 0.0) {
                a = node;
                fa = f;
            } else {
                b = node;
                fb = f;
            }
        }
        Err(bad("a closed strip's seam station did not converge"))
    }

    /// Walks the intersection of signed offsets in planes normal to `guide`.
    /// Contact, guide-plane and fitted-quarter checks are numerical. A failed
    /// walk returns its cause rather than replacing the selected branch.
    /// Outside the guide's finite interval its endpoint two-jets define the
    /// sections. Those tails select the walk, not an extrapolated support.
    pub fn walk(
        supports: [NumericalFilletSupport; 2],
        guide: BSplineCurve,
        range: [Rational; 2],
        seed: [[Rational; 2]; 2],
        tolerance_mm: Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let tolerance = tolerance_mm.to_f64_nearest();
        if range[0] >= range[1]
            || tolerance_mm.sign() != Sign::Positive
            || !tolerance.is_finite()
            || tolerance <= 0.0
        {
            return Err(bad(
                "walking needs an increasing range and finite positive tolerance",
            ));
        }
        Self::trace_problem(
            Problem {
                supports,
                guide: SpineGuide::Curve(guide),
                tolerance,
                law: None,
                flip: None,
                touching: None,
                solved: Default::default(),
            },
            range,
            std::array::from_fn(|i| seed[i / 2][i % 2].to_f64_nearest()),
            tolerance_mm,
            dec,
        )
    }

    /// [`Self::walk`] with a radius that follows `law` along the guide. Both
    /// supports' signed distances must have the law's reference radius as
    /// their magnitude. A corner run must use the guide it was measured on.
    pub fn walk_with_law(
        supports: [NumericalFilletSupport; 2],
        guide: BSplineCurve,
        range: [Rational; 2],
        seed: [[Rational; 2]; 2],
        tolerance_mm: Rational,
        law: NumericalRadiusLaw,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let tolerance = tolerance_mm.to_f64_nearest();
        if range[0] >= range[1]
            || tolerance_mm.sign() != Sign::Positive
            || !tolerance.is_finite()
            || tolerance <= 0.0
        {
            return Err(bad(
                "walking needs an increasing range and finite positive tolerance",
            ));
        }
        if supports
            .iter()
            .any(|support| &support.distance.abs() != law.reference())
        {
            return Err(bad(
                "a radius law scales offsets of its reference radius only",
            ));
        }
        if !law.accepts_guide(&guide) {
            return Err(bad("a corner run must use the guide it was measured on"));
        }
        Self::trace_problem(
            Problem {
                supports,
                guide: SpineGuide::Curve(guide),
                tolerance,
                law: Some(law),
                flip: None,
                touching: None,
                solved: Default::default(),
            },
            range,
            std::array::from_fn(|i| seed[i / 2][i % 2].to_f64_nearest()),
            tolerance_mm,
            dec,
        )
    }

    fn at_refinement(
        &self,
        mut refusal: Refusal,
        phase: &str,
        round: u32,
        tau: Option<&Rational>,
    ) -> Refusal {
        let shortest = self
            .nodes
            .windows(2)
            .map(|pair| (&pair[0].tau, &pair[1].tau, &pair[1].tau - &pair[0].tau))
            .min_by(|a, b| a.2.cmp(&b.2))
            .expect("a refining spine has station spans");
        refusal.detail.push_str(&format!(
            "; adaptive {phase} round {round}, {} nodes, {} completed samples, minimum station tau span approx [{:.9e},{:.9e}], width {:.9e}",
            self.nodes.len(), self.samples, shortest.0.to_f64_nearest(),
            shortest.1.to_f64_nearest(), shortest.2.to_f64_nearest(),
        ));
        if let Some(tau) = tau {
            refusal.detail.push_str(&format!(
                "; attempted tau approx {:.9e}",
                tau.to_f64_nearest(),
            ));
        }
        refusal
    }

    fn trace_problem(
        problem: Problem,
        range: [Rational; 2],
        seed: [f64; 4],
        tolerance_mm: Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let first = match &problem.guide {
            SpineGuide::Coordinate(axis) if problem.touching.is_some() => {
                problem.solve_touching(&range[0], [seed[1 - axis], seed[2], seed[3]], dec)
            }
            _ => problem.solve(&range[0], seed, dec),
        }
        .map_err(|mut refusal| {
            refusal.detail.push_str(&format!(
                "; initial offset station tau approx {:.9e}, seed {:?}, signed offsets approx [{:.9e},{:.9e}]",
                range[0].to_f64_nearest(), seed,
                problem.supports[0].distance.to_f64_nearest(),
                problem.supports[1].distance.to_f64_nearest(),
            ));
            refusal
        })?;
        let mut nodes = vec![first];
        for tau in problem.coarse_stations(&range, dec)?.into_iter().skip(1) {
            let i = nodes.len();
            let previous = nodes.last().expect("first station");
            let guess = problem.guess(previous, previous, 0.0);
            let solved = if i == 1 && problem.touching.is_some() {
                // The touching station is a singular seed for its neighbour.
                problem.solve_leaving(&tau, previous, dec)
            } else {
                problem.solve(&tau, guess, dec)
            };
            nodes.push(solved.map_err(|mut refusal| {
                refusal.detail.push_str(&format!(
                    "; coarse offset station {i}, tau approx {:.9e}, seed {:?}",
                    tau.to_f64_nearest(),
                    guess,
                ));
                refusal
            })?);
        }
        let centre_curve = centre_fit(&nodes, dec)?;
        let mut spine = Self {
            problem: Arc::new(problem),
            samples: nodes.len(),
            nodes,
            centre_curve,
            tolerance_mm,
            sampled_error_mm: Rational::zero(),
        };
        for round in 0..=MAX_DEPTH {
            let mut inserted = Vec::new();
            let mut upper = Rational::zero();
            for (index, pair) in spine.nodes.windows(2).enumerate() {
                let mut worst = Rational::zero();
                let mut middle = None;
                for i in 1..4 {
                    let share = Rational::from_ratio(i, 4).unwrap();
                    let tau = &pair[0].tau + &(&(&pair[1].tau - &pair[0].tau) * &share);
                    let checked = spine
                        .problem
                        .solve_in_span(
                            index,
                            &spine.nodes[0],
                            &tau,
                            spine.problem.guess(&pair[0], &pair[1], i as f64 / 4.0),
                            dec,
                        )
                        .map_err(|error| {
                            spine.at_refinement(error, "offset station", round, Some(&tau))
                        })?;
                    worst = worst.max(spine.centre_error(&checked, dec).map_err(|error| {
                        spine.at_refinement(error, "centre check", round, Some(&tau))
                    })?);
                    spine.samples += 1;
                    if i == 2 {
                        middle = Some(checked);
                    }
                }
                if worst > spine.tolerance_mm.mul_pow2(-2) {
                    inserted.push((index + 1, middle.expect("checked midpoint")));
                }
                upper = upper.max(worst);
            }
            if inserted.is_empty() {
                spine.sampled_error_mm = upper;
                return Ok(spine);
            }
            if round == MAX_DEPTH || spine.nodes.len() + inserted.len() > MAX_NODES {
                return Err(bad(
                    "numerical cubic spine cannot meet its sampled tolerance within the subdivision limit",
                ));
            }
            for (index, node) in inserted.into_iter().rev() {
                spine.nodes.insert(index, node);
            }
            spine.centre_curve = centre_fit(&spine.nodes, dec).map_err(|error| {
                spine.at_refinement(error, "centre reconstruction", round, None)
            })?;
        }
        unreachable!("trace returns at its subdivision limit")
    }
    /// Ordered stations, including both ends and every accepted span boundary.
    pub fn nodes(&self) -> &[NumericalSpineNode] {
        &self.nodes
    }
    /// Declared numerical tolerance in millimetres, not a global bound.
    pub fn tolerance_mm(&self) -> &Rational {
        &self.tolerance_mm
    }
    /// Largest checked quarter-point error from the cubic centre curve, in L1 mm.
    pub fn sampled_error_mm(&self) -> &Rational {
        &self.sampled_error_mm
    }
    /// Number of Newton stations checked, including rejected coarse spans.
    pub fn samples(&self) -> usize {
        self.samples
    }
    /// The C1 cubic reconstruction checked against the offset-centre stations.
    pub fn centre_curve(&self) -> &BSplineCurve {
        &self.centre_curve
    }

    fn centre_error(
        &self,
        node: &NumericalSpineNode,
        dec: &mut Decider,
    ) -> Result<Rational, Refusal> {
        let fitted = self
            .centre_curve
            .evaluate_box([&node.tau, &node.tau], 128, dec)?;
        Ok((0..3).fold(Rational::zero(), |sum, axis| {
            sum + (&fitted[axis].lo() - &node.centre[axis])
                .abs()
                .max((&fitted[axis].hi() - &node.centre[axis]).abs())
        }))
    }
}
