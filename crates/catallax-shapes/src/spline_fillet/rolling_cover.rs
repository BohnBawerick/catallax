//! Constant-radius rolling certificates on the actual stored cubic rows.
//! The global offset search and closest-point checks are independent of the
//! local Krawczyk graph and Hermite remainder proofs.
use super::*;
use jets::{Meter, Solution, ball, magnitude};
use std::cell::{OnceCell, RefCell};
use std::collections::BTreeMap;
use std::rc::Rc;

#[path = "rolling_clearance.rs"]
mod global;
use global::{Cell, Motion};
#[path = "rolling_orientation.rs"]
mod orientation;
#[path = "rolling_section.rs"]
mod section;
pub use section::{RollingPlaneBranch, RollingPlanePiece, RollingPlaneRelation, RollingPlaneRoot};

/// Whole-domain certificate for a fitted rolling strip. Every cell covers
/// both rails and the complete circular sector between them.
#[derive(Debug)]
pub struct RollingCover {
    upper: Rational,
    margin: Rational,
    cells: Vec<Cell>,
}

impl RollingCover {
    /// Two-sided position error in millimetres at corresponding parameters.
    pub fn error_mm(&self) -> &Rational {
        &self.upper
    }

    /// Lower bound on the norm of the defining strip's area Jacobian.
    pub fn regularity_margin(&self) -> &Rational {
        &self.margin
    }

    /// Contiguous station intervals of the certified graph.
    pub fn intervals(&self) -> impl ExactSizeIterator<Item = [&Rational; 2]> {
        self.cells.iter().map(|cell| cell.range.each_ref())
    }
}

fn fail(reason: &str) -> Refusal {
    Refusal::new(SPLINE_FILLET_DEVIATION, reason)
}

struct ArcData {
    homogeneous: [[Jet; 4]; 3],
    margin: Rational,
    motion: Motion,
}

// Use one monotone spatial coordinate z of the centre as a common graph
// parameter. At joins C_z is continuous: it is the cross of the two unit
// normals divided by its z component. If r |C_zz| < 1 then the open ball
// at every other station misses this arc. Indeed, for a point P on it,
// |C(t)-P|²-r² >= (1-r sup|C_zz|) (t-z)² by Taylor and (C-P).C_z=0.
fn graph_clear(
    axis: usize,
    direction: Sign,
    radius: &Rational,
    velocity: &Ball,
    a: &[Jet; 3],
    b: &[Jet; 3],
    meter: &mut Meter,
) -> Result<Rational, Refusal> {
    let speed = if direction == Sign::Positive {
        velocity.lo()
    } else {
        -velocity.hi()
    };
    if speed.sign() != Sign::Positive {
        return Err(fail("centre projection is not monotone"));
    }
    let normal: [Jet; 3] = std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        let first = meter.mul(&a[j].truncated(1), &b[k].truncated(1));
        let second = meter.mul(&a[k].truncated(1), &b[j].truncated(1));
        meter.sub(&first, &second)
    });
    let mut turn = Rational::zero();
    for (i, x) in normal.iter().enumerate() {
        if i != axis {
            let derivative = meter.div(x, &normal[axis])?;
            turn = turn + magnitude(&derivative.0[1]).pow(2).unwrap();
        }
    }
    let ratio_sq = radius * radius * turn / (&speed * &speed);
    if ratio_sq >= Rational::one() {
        return Err(fail("the normal sections may overlap"));
    }
    // 1 - sqrt(q) >= (1 - q)/2.
    Ok((Rational::one() - ratio_sq).mul_pow2(-1))
}

fn arc(
    exact: &Exact,
    solution: &Solution,
    projection: Option<(usize, Sign)>,
    dec: &mut Decider,
) -> Result<ArcData, Refusal> {
    let mut meter = Meter::default();
    let rows = exact.rows(solution, &mut meter)?;
    let order = solution.tau.order();
    let [first, second] = rows.contacts;
    let separation = if let Some((axis, direction)) = projection {
        let clear = graph_clear(
            axis,
            direction,
            &exact.radius,
            &rows.centre[axis].0[1],
            &first.unit,
            &second.unit,
            &mut meter,
        );
        meter.charge(dec)?;
        clear?
    } else {
        Rational::zero()
    };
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
    let angular = upper(&first.unit) + upper(&second.unit);
    let margin = &exact.radius * &(&speed * &sine - &exact.radius * &angular);
    if margin.sign() != Sign::Positive {
        return Err(fail("area"));
    }
    let motion = Motion {
        separation,
        centre: rows.centre.each_ref().map(|c| c.0[0].clone()),
        velocity: rows.centre.each_ref().map(|c| c.0[1].clone()),
    };
    let one = Jet::constant(ball(&Rational::one()), order);
    let [x, y, z] = first.point;
    let [u, v, w] = second.point;
    let [i, j, k] = rows.middle.each_ref().map(|x| meter.mul(x, &rows.half));
    meter.balls(18, true);
    meter.charge(dec)?;
    Ok(ArcData {
        homogeneous: [[x, y, z, one.clone()], [i, j, k, rows.half], [u, v, w, one]],
        margin,
        motion,
    })
}

fn enclosed(outer: &Ball, inner: &Ball) -> bool {
    outer.lo() <= inner.lo() && inner.hi() <= outer.hi()
}

struct Seam {
    index: usize,
    high: bool,
    coordinate: Rational,
    increasing: bool,
    ranges: [Ball; 3],
    boxes: [Ball; 3],
}

struct Bound {
    upper: Rational,
    margin: Rational,
    seam: Option<Seam>,
    cell: Cell,
}

// One isolated station root and its arc, shared by the two cells it ends.
struct End {
    solution: Solution,
    arc: OnceCell<ArcData>,
}

type Ends = RefCell<BTreeMap<([usize; 2], Rational), Rc<End>>>;

struct Trial<'a> {
    ends: &'a Ends,
    exact: &'a Exact,
    key: [usize; 2],
    stored: &'a BSplineSurface,
    span: usize,
    seed: [f64; 3],
    projection: (usize, Sign),
}

impl Trial<'_> {
    fn bound(&self, interval: [&Rational; 2], dec: &mut Decider) -> Result<Bound, Refusal> {
        let solve = |t: &Rational| {
            self.exact
                .newton(t.to_f64_nearest(), self.seed)
                .ok_or_else(|| fail("predictor"))
        };
        let estimates = [solve(interval[0])?, solve(interval[1])?];
        let whole = self.exact.solve(interval, estimates, 4, dec)?;
        let graph = arc(self.exact, &whole, Some(self.projection), dec)?;
        let mut endpoints = Vec::with_capacity(2);
        for (index, tau) in interval.iter().enumerate() {
            let inside = |end: &Solution| {
                whole
                    .x
                    .iter()
                    .zip(&end.x)
                    .all(|(out, inside)| enclosed(&out.0[0], &inside.0[0]))
            };
            // A neighbouring cell's isolation of the same station root is
            // reused when it lies in this cell's uniform box.
            let key = (self.key, (*tau).clone());
            let shared = self
                .ends
                .borrow()
                .get(&key)
                .filter(|end| inside(&end.solution))
                .cloned();
            let end = match shared {
                Some(end) => end,
                None => {
                    let solution = self
                        .exact
                        .solve([tau, tau], [estimates[index]; 2], 1, dec)?;
                    if !inside(&solution) {
                        return Err(fail("endpoint root is outside the uniform box"));
                    }
                    let end = Rc::new(End {
                        solution,
                        arc: OnceCell::new(),
                    });
                    self.ends.borrow_mut().insert(key, Rc::clone(&end));
                    end
                }
            };
            endpoints.push(end);
        }
        let [a, b] = &self.exact.supports;
        let axis = self.exact.axis;
        let domains = [&a.domain[1 - axis], &b.domain[0], &b.domain[1]];
        if interval[0] < &a.domain[axis][0] || interval[1] > &a.domain[axis][1] {
            return Err(fail("first chart seam"));
        }
        let monotone = |j: usize| {
            let velocity = &whole.x[j].0[1];
            velocity.lo().sign() == Sign::Positive || velocity.hi().sign() == Sign::Negative
        };
        let ranges: [Ball; 3] = std::array::from_fn(|j| {
            if monotone(j) {
                endpoints[0].solution.x[j].0[0].hull(&endpoints[1].solution.x[j].0[0])
            } else {
                whole.x[j].0[0].clone()
            }
        });
        let mut seam = None;
        for (j, bounds) in domains.iter().enumerate() {
            let range = &ranges[j];
            let high = range.hi() > bounds[1];
            if range.lo() < bounds[0] || high {
                if !monotone(j) || seam.is_some() || high && range.lo() < bounds[0] {
                    return Err(fail("contact crosses multiple or non-monotone boundaries"));
                }
                let increasing = whole.x[j].0[1].lo().sign() == Sign::Positive;
                let coordinate = bounds[usize::from(high)].clone();
                let low_end = usize::from(!increasing);
                if endpoints[low_end].solution.x[j].0[0].hi() >= coordinate
                    || endpoints[1 - low_end].solution.x[j].0[0].lo() <= coordinate
                {
                    return Err(fail("seam not bracketed"));
                }
                seam = Some(Seam {
                    index: j,
                    high,
                    coordinate,
                    increasing,
                    ranges: ranges.clone(),
                    boxes: whole.x.each_ref().map(|x| x.0[0].clone()),
                });
            }
        }
        for end in &endpoints {
            if end.arc.get().is_none() {
                let data = arc(self.exact, &end.solution, None, dec)?;
                let _ = end.arc.set(data);
            }
        }
        let ends = [&endpoints[0], &endpoints[1]].map(|end| end.arc.get().expect("arc set above"));
        let net = self.stored.span_bezier_controls_on(
            [self.span, 2],
            [interval, self.stored.domain()[1]],
            dec,
        )?;
        let mut poles = Vec::with_capacity(net.len());
        for p in &net {
            let [x, y, z, w] = p.each_ref().map(|value| {
                value
                    .as_rational()
                    .ok_or_else(|| fail("non-rational rolling carrier pole"))
            });
            poles.push([x?, y?, z?, w?]);
        }
        let net = poles;
        dec.charge_work(1200)?;
        // Translate both homogeneous nets by the same pole before taking
        // norms. Otherwise weight error is multiplied by distance to world zero.
        let origin: [Rational; 3] = std::array::from_fn(|i| &net[0][i] / &net[0][3]);
        let size = net
            .iter()
            .map(|p| {
                (0..3).fold(Rational::zero(), |s, i| {
                    s + (&p[i] / &p[3] - origin[i].clone()).abs()
                })
            })
            .max()
            .unwrap();
        let weight = graph.homogeneous[1][3].0[0].lo().min(Rational::one());
        if weight.sign() != Sign::Positive {
            return Err(fail("sector weight"));
        }
        let h = interval[1] - interval[0];
        let remainder = h.pow(4).unwrap().mul_pow2(-4);
        let handle = ball(&(&h / &Rational::from_i64(3)));
        let mut worst = Rational::zero();
        for i in 0..3 {
            let mut position_sq = Rational::zero();
            let mut weight_error = Rational::zero();
            for c in 0..4 {
                let coordinate = |data: &ArcData, k: usize| {
                    let rows = &data.homogeneous[i];
                    let value = &rows[c].0[k];
                    if c == 3 {
                        value.clone()
                    } else {
                        value - &(&ball(&origin[c]) * &rows[3].0[k])
                    }
                };
                let pole = |j: usize| {
                    let row = &net[3 * j + i];
                    if c == 3 {
                        ball(&row[c])
                    } else {
                        ball(&(&row[c] - &(&origin[c] * &row[3])))
                    }
                };
                let absolute = cubic_error(
                    ends.map(|end| [coordinate(end, 0), coordinate(end, 1)]),
                    &handle,
                    &remainder,
                    &coordinate(&graph, 4),
                    pole,
                );
                if c == 3 {
                    weight_error = absolute;
                } else {
                    position_sq = position_sq + &absolute * &absolute;
                }
            }
            worst = worst.max(bound::root_up(&position_sq, dec)? + &size * &weight_error);
        }
        Ok(Bound {
            upper: worst / weight,
            margin: graph.margin,
            seam,
            cell: Cell::new(
                self.key,
                interval,
                &whole,
                [&endpoints[0].solution, &endpoints[1].solution],
                graph.motion,
                &ends[0].motion,
                (
                    orientation::Cone::bound(
                        &net,
                        &h,
                        &origin,
                        &graph.homogeneous,
                        &ends[0].homogeneous,
                        dec,
                    )?,
                    section::Sector::new(&ends[0].homogeneous, &graph.homogeneous),
                ),
            ),
        })
    }
}

// A ball of radius r on both supports touches the first at a point whose
// guided coordinate is the station, and every point of its arc is within 2r
// of that contact. So the band over [t0, t1] lies within 2r of the first
// support restricted to those stations. Its exact Bezier pieces there have
// positive weights, so each lies in the box of its own controls.
fn misses(
    atlas: &crate::RationalAtlas,
    axis: usize,
    interval: [&Rational; 2],
    radius: &Rational,
    region: &[[Rational; 2]; 3],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let source = atlas.source();
    let domain = source.domain();
    if interval[0] < domain[axis][0] || interval[1] > domain[axis][1] {
        return Ok(false);
    }
    let reach = radius.mul_pow2(1);
    let spans = |direction: usize| -> Vec<(usize, [Rational; 2])> {
        let knots = source.knots()[direction];
        knots
            .windows(2)
            .enumerate()
            .filter(|(_, k)| k[0] < k[1])
            .filter_map(|(i, k)| {
                if direction != axis {
                    return Some((i, [k[0].clone(), k[1].clone()]));
                }
                let lo = k[0].clone().max(interval[0].clone());
                let hi = k[1].clone().min(interval[1].clone());
                (lo < hi).then_some((i, [lo, hi]))
            })
            .collect()
    };
    for (i, u) in spans(0) {
        for (j, v) in spans(1) {
            dec.charge_work(64)?;
            let net =
                source.span_bezier_controls_on([i, j], [[&u[0], &u[1]], [&v[0], &v[1]]], dec)?;
            let mut hull: Option<[[Rational; 2]; 3]> = None;
            for p in &net {
                let [Some(x), Some(y), Some(z), Some(w)] = p.each_ref().map(|c| c.as_rational())
                else {
                    return Ok(false);
                };
                let point = [&x / &w, &y / &w, &z / &w];
                hull = Some(match hull {
                    None => point.map(|c| [c.clone(), c]),
                    Some(h) => std::array::from_fn(|k| {
                        [
                            h[k][0].clone().min(point[k].clone()),
                            h[k][1].clone().max(point[k].clone()),
                        ]
                    }),
                });
            }
            let Some(hull) = hull else {
                return Ok(false);
            };
            let apart = (0..3).any(|k| {
                &hull[k][0] - &reach > region[k][1] || &hull[k][1] + &reach < region[k][0]
            });
            if !apart {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

// On the unit interval |s²(s−1)²| <= 1/16. Jet coefficient four
// already includes 1/4!, so the remainder scale is h^4/16.
fn cubic_error(
    ends: [[Ball; 2]; 2],
    handle: &Ball,
    remainder: &Rational,
    fourth: &Ball,
    pole: impl Fn(usize) -> Ball,
) -> Rational {
    let [[start, ds], [end, de]] = ends;
    let left = &start + &(handle * &ds);
    let right = &end - &(handle * &de);
    let residual = [start, left, right, end]
        .iter()
        .enumerate()
        .map(|(j, expected)| magnitude(&(expected - &pole(j))))
        .max()
        .unwrap();
    residual + remainder * &magnitude(fourth)
}

impl NumericalSplineFillet {
    /// Certify the full stored carrier at its construction target. Successful
    /// proofs belong to this immutable fit, not to a face name. An aborted
    /// attempt cannot poison a later request or warm a run-ahead writer.
    pub fn rolling_cover(&self, dec: &mut Decider) -> Result<Arc<RollingCover>, Refusal> {
        dec.charge_work(1)?;
        if !catallax_numbers::shared_caches() {
            return self.prove_rolling_cover(None, dec).map(Arc::new);
        }
        if let Some(proof) = self.cover.get() {
            return Ok(Arc::clone(proof));
        }
        let cover = Arc::new(self.prove_rolling_cover(None, dec)?);
        Ok(Arc::clone(self.cover.get_or_init(|| cover)))
    }

    /// Certify the stations where the band may reach `region`, a closed box
    /// in millimetres, at the same target as the whole cover. Each excluded
    /// station is proved apart from the region, so the cover is complete for
    /// any query inside it and claims nothing outside its window. A band that
    /// misses the region has no cells.
    pub fn rolling_cover_near(
        &self,
        region: &[[Rational; 2]; 3],
        dec: &mut Decider,
    ) -> Result<Arc<RollingCover>, Refusal> {
        dec.charge_work(1)?;
        if catallax_numbers::shared_caches()
            && let Some(proof) = self.cover.get()
        {
            return Ok(Arc::clone(proof));
        }
        self.prove_rolling_cover(Some(region), dec).map(Arc::new)
    }

    fn prove_rolling_cover(
        &self,
        region: Option<&[[Rational; 2]; 3]>,
        dec: &mut Decider,
    ) -> Result<RollingCover, Refusal> {
        let target = self.spine().tolerance_mm();
        let (axis, supports) = self
            .spine()
            .coordinate_supports()
            .ok_or_else(|| fail("not a coordinate-guided pair of atlases"))?;
        let stored = self.surface().source();
        if stored.degrees() != [3, 2] || supports[0].1.abs() != supports[1].1.abs() {
            return Err(fail("not a circular strip"));
        }
        let [(a, da), (b, db)] = supports;
        let knots = stored.knots()[0];
        let spans: Vec<_> = knots
            .windows(2)
            .enumerate()
            .filter(|(_, k)| k[0] < k[1])
            .collect();
        let mut window = 0..spans.len();
        if let Some(region) = region {
            let mut reached = Vec::new();
            for (index, (_, knot)) in spans.iter().enumerate() {
                if !misses(a, axis, [&knot[0], &knot[1]], &da.abs(), region, dec)? {
                    reached.push(index);
                }
            }
            let (Some(&first), Some(&last)) = (reached.first(), reached.last()) else {
                return Ok(RollingCover {
                    upper: Rational::zero(),
                    margin: Rational::zero(),
                    cells: Vec::new(),
                });
            };
            window = first..last + 1;
        }
        let meeting = a.offset_meeting(b, [da, db], dec)?;
        let [branch] = meeting.branches() else {
            return Err(Refusal::new(
                SPLINE_FILLET_SPINE,
                "the finite offsets do not have a unique rolling branch",
            ));
        };
        if branch.is_closed() {
            return Err(Refusal::new(
                SPLINE_FILLET_SPINE,
                "a closed branch cannot select an open coordinate strip",
            ));
        }
        let mut pairs = BTreeMap::new();
        let ends = Ends::default();
        let mut cover = RollingCover {
            upper: Rational::zero(),
            margin: Rational::zero(),
            cells: Vec::new(),
        };
        let nodes = self.spine().nodes();
        let displacement = |i: usize| &nodes[nodes.len() - 1].centre[i] - &nodes[0].centre[i];
        let coordinate = (0..3).max_by_key(|&i| displacement(i).abs()).unwrap();
        let projection = (coordinate, displacement(coordinate).sign());
        // Neighbouring spans need similar leaves. Start each span at the
        // coarsest width the previous span accepted, so few parents are
        // proved only to be split and no span is split finer than that.
        let mut leaf: Option<Rational> = None;
        let mut coarsest: Option<Rational> = None;
        for index in window {
            let (span, knot) = spans[index];
            let nodes = &self.spine().nodes()[index..=index + 1];
            if nodes[0].tau != knot[0] || nodes[1].tau != knot[1] {
                return Err(fail("station correspondence"));
            }
            let width = &knot[1] - &knot[0];
            if coarsest.is_some() {
                leaf = coarsest.take();
            }
            // One level coarser than the prediction: a span two levels
            // easier than its neighbour is never split past its own need.
            let mut start = 0;
            while start < 10
                && leaf
                    .as_ref()
                    .is_some_and(|w| width.mul_pow2(-start - 1) > *w)
            {
                start += 1;
            }
            let piece = width.mul_pow2(-start);
            let mut stack: Vec<_> = (0..1i64 << start)
                .rev()
                .map(|k| {
                    let lo = &knot[0] + &(&piece * &Rational::from_i64(k));
                    let hi = if k + 1 == 1i64 << start {
                        knot[1].clone()
                    } else {
                        &lo + &piece
                    };
                    ([lo, hi], start)
                })
                .collect();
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
                let mut trial = |key: [usize; 2], dec: &mut Decider| -> Result<Bound, Refusal> {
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
                        ends: &ends,
                        exact,
                        key,
                        stored,
                        span,
                        seed,
                        projection,
                    };
                    trial.bound(interval.each_ref(), dec)
                };
                let answer = trial(key, dec).and_then(|first| {
                    let Some(seam) = first.seam else {
                        return Ok((first.upper, first.margin, first.cell));
                    };
                    // The crossing has a unique station by strict monotonicity.
                    // At that station the adjacent G1 row has the same point
                    // and oriented normal. Its uniform uniqueness box must
                    // contain the first solution, not just its Newton seed.
                    let (side, coord) = if seam.index == 0 {
                        (0, 1 - axis)
                    } else {
                        (1, seam.index - 1)
                    };
                    use crate::SplineBoundary::{UMax, UMin, VMax, VMin};
                    let boundary = [[UMin, UMax], [VMin, VMax]][coord][usize::from(seam.high)];
                    let mut next = key;
                    next[side] = supports[side].0.charts()[key[side]]
                        .neighbor(boundary)
                        .ok_or_else(|| fail("physical border"))?;
                    let second = trial(next, dec)?;
                    let other = second
                        .seam
                        .ok_or_else(|| fail("no opposite chart crossing"))?;
                    if seam.index != other.index
                        || seam.increasing != other.increasing
                        || seam.high == other.high
                        || seam.coordinate != other.coordinate
                        || !(0..3).all(|i| enclosed(&other.boxes[i], &seam.ranges[i]))
                    {
                        return Err(fail("unproved seam identity"));
                    }
                    let (left, right) = if seam.increasing == seam.high {
                        (first.cell, second.cell)
                    } else {
                        (second.cell, first.cell)
                    };
                    Ok((
                        first.upper.max(second.upper),
                        first.margin.min(second.margin),
                        left.join(right),
                    ))
                });
                let reason = match answer {
                    Ok((error, margin, cell)) if &error <= target => {
                        let accepted = &interval[1] - &interval[0];
                        if coarsest.as_ref().is_none_or(|w| accepted > *w) {
                            coarsest = Some(accepted);
                        }
                        cover.upper = cover.upper.max(error);
                        cover.margin = if cover.cells.is_empty() {
                            margin
                        } else {
                            cover.margin.min(margin)
                        };
                        cover.cells.push(cell);
                        continue;
                    }
                    Ok((error, _, _)) => format!("fit {:.5e}", error.to_f64_nearest()),
                    Err(e)
                        if e.code == SPLINE_FILLET_SPINE || e.code == SPLINE_FILLET_DEVIATION =>
                    {
                        e.detail
                    }
                    Err(e) => return Err(e),
                };
                if depth == 10 {
                    return Err(fail(&format!(
                        "uncovered rolling interval [{}, {}]: {reason}",
                        interval[0], interval[1]
                    )));
                }
                let [low, high] = interval;
                stack.push(([mid.clone(), high], depth + 1));
                stack.push(([low, mid], depth + 1));
            }
        }
        if cover.cells.is_empty() {
            return Ok(cover);
        }
        orientation::separate(&cover.cells, projection.0, &da.abs(), &cover.upper, dec)?;
        global::check(&cover.cells, axis, supports, dec)?;
        Ok(cover)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_between_node_bulge_cannot_pass_by_matching_the_endpoints_and_midpoint() {
        // 3 t(1-t)(1-2t) vanishes at all three stations and reaches 9/32
        // at t=1/4. The definition is identically zero.
        let zero = || ball(&Rational::zero());
        let bound = cubic_error(
            [[zero(), zero()], [zero(), zero()]],
            &ball(&(Rational::one() / Rational::from_i64(3))),
            &Rational::one().mul_pow2(-4),
            &zero(),
            |j| ball(&Rational::from_i64([0, 1, -1, 0][j])),
        );
        assert!(bound >= Rational::from_i64(9).mul_pow2(-5));
    }
}
