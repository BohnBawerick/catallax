//! Local rolling certificates on the actual stored cubic rows. A local fit
//! bound alone says nothing about other offset branches or contact clearance.
use super::*;
use jets::{Meter, Solution, ball, magnitude};
use std::collections::BTreeMap;

/// Diagnostic cover. Only leaves counted in `leaves` have a fit and regularity bound.
#[derive(Default)]
pub struct RollingCover {
    /// Number of certified station intervals, each over the entire arc.
    pub leaves: usize,
    /// Number of intervals tried including parents.
    pub attempts: usize,
    /// Largest certified position error in mm over the covered subset.
    pub upper: Rational,
    /// Smallest lower bound on the defining strip's area Jacobian.
    pub margin: Rational,
    /// Intervals that did not prove, with the local obstruction.
    pub gaps: Vec<([Rational; 2], String)>,
}

fn fail(reason: &str) -> Refusal {
    Refusal::new(SPLINE_FILLET_DEVIATION, reason)
}

struct ArcData {
    homogeneous: [[Jet; 4]; 3],
    margin: Rational,
}

fn arc(exact: &Exact, solution: &Solution, dec: &mut Decider) -> Result<ArcData, Refusal> {
    let mut meter = Meter::default();
    let rows = exact.rows(solution, &mut meter)?;
    let order = solution.tau.order();
    let [first, second] = rows.contacts;
    let upper = |v: &[Jet; 3]| {
        v.iter()
            .fold(Rational::zero(), |s, x| s + magnitude(&x.0[1]))
    };
    let minimum = |x: &Ball| x.lo().max(-x.hi()).max(Rational::zero());
    let speed = rows.centre.iter().map(|x| minimum(&x.0[1])).max().unwrap();
    let mut sine = Rational::zero();
    for i in 0..3 {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        let cross = &(&first.unit[j].0[0] * &second.unit[k].0[0])
            - &(&first.unit[k].0[0] * &second.unit[j].0[0]);
        sine = sine.max(minimum(&cross));
    }
    // The centre tangent is normal to the arc plane. Its unit normal
    // turns no faster than (|a'|+|b'|)/|a x b| for contact directions a,b.
    // The sector speed is at least r |a x b| throughout the short arc.
    let margin = &exact.radius
        * &(&speed * &sine - &exact.radius * &(upper(&first.unit) + upper(&second.unit)));
    let one = Jet::constant(ball(&Rational::one()), order);
    let [x, y, z] = first.point;
    let [u, v, w] = second.point;
    let [i, j, k] = rows.middle.each_ref().map(|x| meter.mul(x, &rows.half));
    meter.balls(18, true);
    meter.charge(dec)?;
    Ok(ArcData {
        homogeneous: [[x, y, z, one.clone()], [i, j, k, rows.half], [u, v, w, one]],
        margin,
    })
}

fn enclosed(outer: &Ball, inner: &Ball) -> bool {
    outer.lo() <= inner.lo() && inner.hi() <= outer.hi()
}

struct Trial<'a> {
    exact: &'a Exact,
    stored: &'a BSplineSurface,
    span: usize,
    seed: [f64; 3],
}

impl Trial<'_> {
    fn bound(
        &self,
        interval: [&Rational; 2],
        dec: &mut Decider,
    ) -> Result<(Rational, Rational), Refusal> {
        let solve = |t: &Rational| {
            self.exact
                .newton(t.to_f64_nearest(), self.seed)
                .ok_or_else(|| fail("predictor"))
        };
        let estimates = [solve(interval[0])?, solve(interval[1])?];
        let whole = self.exact.solve(interval, estimates, 4, dec)?;
        let graph = arc(self.exact, &whole, dec)?;
        if graph.margin.sign() != Sign::Positive {
            return Err(fail("area"));
        }
        let mut endpoints = Vec::with_capacity(2);
        for (index, tau) in interval.iter().enumerate() {
            let end = self
                .exact
                .solve([tau, tau], [estimates[index]; 2], 1, dec)?;
            if !whole
                .x
                .iter()
                .zip(&end.x)
                .all(|(out, inside)| enclosed(&out.0[0], &inside.0[0]))
            {
                return Err(fail("endpoint root is outside the uniform box"));
            }
            endpoints.push(end);
        }
        let [a, b] = &self.exact.supports;
        let axis = self.exact.axis;
        let domains = [&a.domain[1 - axis], &b.domain[0], &b.domain[1]];
        if interval[0] < &a.domain[axis][0] || interval[1] > &a.domain[axis][1] {
            return Err(fail("first chart seam"));
        }
        for (j, bounds) in domains.iter().enumerate() {
            let span = &whole.x[j].0;
            let range =
                if span[1].lo().sign() == Sign::Positive || span[1].hi().sign() == Sign::Negative {
                    endpoints[0].x[j].0[0].hull(&endpoints[1].x[j].0[0])
                } else {
                    span[0].clone()
                };
            if range.lo() < bounds[0] || range.hi() > bounds[1] {
                return Err(fail("contact crosses a chart boundary"));
            }
        }
        let ends = [
            arc(self.exact, &endpoints[0], dec)?,
            arc(self.exact, &endpoints[1], dec)?,
        ];
        let net = self.stored.span_bezier_controls_on(
            [self.span, 2],
            [interval, self.stored.domain()[1]],
            dec,
        )?;
        let net = net
            .iter()
            .map(|row| row.each_ref().map(|x| x.as_rational().unwrap()))
            .collect::<Vec<_>>();
        dec.charge_work(1200)?;
        let size = net
            .iter()
            .map(|p| (p[0].abs() + p[1].abs() + p[2].abs()) / p[3].clone())
            .max()
            .unwrap();
        let weight = graph.homogeneous[1][3].0[0].lo().min(Rational::one());
        if weight.sign() != Sign::Positive {
            return Err(fail("sector weight"));
        }
        let h = interval[1] - interval[0];
        let remainder = h.pow(4).unwrap().mul_pow2(-4);
        let handle = &h * &Rational::from_ratio(4, 27).unwrap();
        let scale = &Rational::from_i64(3) / &h;
        let mut worst = Rational::zero();
        for i in 0..3 {
            let mut row = Rational::zero();
            for c in 0..4 {
                let pole = |j: usize| &net[3 * j + i][c];
                let values = [pole(0), pole(3)];
                let slopes = [&scale * &(pole(1) - pole(0)), &scale * &(pole(3) - pole(2))];
                let mut error = &remainder * &magnitude(&graph.homogeneous[i][c].0[4]);
                let mut value = Rational::zero();
                for k in 0..2 {
                    let target = &ends[k].homogeneous[i][c].0;
                    value = value.max(magnitude(&(&ball(values[k]) - &target[0])));
                    error = error + &handle * &magnitude(&(&ball(&slopes[k]) - &target[1]));
                }
                let absolute = error + value;
                row = row + if c == 3 { &size * &absolute } else { absolute };
            }
            worst = worst.max(row);
        }
        Ok((worst / weight, graph.margin))
    }
}

impl NumericalSplineFillet {
    /// Measure the fit on coordinate-guided constant-radius circular strips.
    /// The stored homogeneous Hermite data are read from the carrier itself.
    pub fn rolling_cover(
        &self,
        target: &Rational,
        dec: &mut Decider,
    ) -> Result<RollingCover, Refusal> {
        let (axis, supports) = self
            .spine()
            .coordinate_supports()
            .ok_or_else(|| fail("not a coordinate-guided pair of atlases"))?;
        let stored = self.surface().source();
        if stored.degrees() != [3, 2] || supports[0].1.abs() != supports[1].1.abs() {
            return Err(fail("not a circular strip"));
        }
        let mut pairs = BTreeMap::new();
        let mut cover = RollingCover::default();
        let knots = stored.knots()[0];
        let spans = knots.windows(2).enumerate().filter(|(_, k)| k[0] < k[1]);
        for (index, (span, knot)) in spans.enumerate() {
            if index % 100 == 0 {
                eprintln!(
                    "ROLL station={index} work={} attempts={} leaves={} gaps={}",
                    dec.stats().work,
                    cover.attempts,
                    cover.leaves,
                    cover.gaps.len()
                );
            }
            let nodes = &self.spine().nodes()[index..=index + 1];
            if nodes[0].tau != knot[0] || nodes[1].tau != knot[1] {
                return Err(fail("station correspondence"));
            }
            let mut stack = vec![([knot[0].clone(), knot[1].clone()], 0)];
            while let Some((interval, depth)) = stack.pop() {
                let mid = (&interval[0] + &interval[1]).mul_pow2(-1);
                let fraction = (&(&mid - &knot[0]) / &(&knot[1] - &knot[0])).to_f64_nearest();
                let guess = |side: usize, coord: usize| {
                    (1.0 - fraction) * nodes[0].parameters[side][coord].to_f64_nearest()
                        + fraction * nodes[1].parameters[side][coord].to_f64_nearest()
                };
                let seed = [guess(0, 1 - axis), guess(1, 0), guess(1, 1)];
                let owner =
                    |side: usize| {
                        supports[side]
                            .0
                            .charts()
                            .iter()
                            .position(|chart| {
                                chart.patch().domain().iter().enumerate().all(
                                    |(coord, [lo, hi])| {
                                        let x = guess(side, coord);
                                        lo.to_f64_nearest() <= x && x <= hi.to_f64_nearest()
                                    },
                                )
                            })
                            .ok_or_else(|| fail("no chart seed"))
                    };
                let key = [owner(0)?, owner(1)?];
                let exact = match pairs.entry(key) {
                    std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                    std::collections::btree_map::Entry::Vacant(entry) => {
                        let [a, b] = [0, 1].map(|s| {
                            Support::new(
                                supports[s].0.charts()[key[s]].patch(),
                                supports[s].1.sign(),
                                dec,
                            )
                        });
                        entry.insert(Exact {
                            supports: [a?, b?],
                            radius: supports[0].1.abs(),
                            axis,
                        })
                    }
                };
                let trial = Trial {
                    exact,
                    stored,
                    span,
                    seed,
                };
                cover.attempts += 1;
                let answer = trial.bound(interval.each_ref(), dec);
                let reason = match answer {
                    Ok((error, margin)) if &error <= target => {
                        cover.upper = cover.upper.max(error);
                        cover.margin = if cover.leaves == 0 {
                            margin
                        } else {
                            cover.margin.min(margin)
                        };
                        cover.leaves += 1;
                        continue;
                    }
                    Ok((error, _)) => format!("fit {:.5e}", error.to_f64_nearest()),
                    Err(e)
                        if e.code == SPLINE_FILLET_SPINE || e.code == SPLINE_FILLET_DEVIATION =>
                    {
                        e.detail
                    }
                    Err(e) => return Err(e),
                };
                if depth == 6 {
                    cover.gaps.push((interval, reason));
                } else {
                    let [low, high] = interval;
                    stack.push(([mid.clone(), high], depth + 1));
                    stack.push(([low, mid], depth + 1));
                }
            }
        }
        Ok(cover)
    }
}
