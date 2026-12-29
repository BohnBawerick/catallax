//! A curve as splines, so that what is made of it can be searched.
//!
//! Whatever holds a line, a conic or a spline keeps its shape as a spline: a
//! copy moves the controls, a composite takes a part of each, and an offset
//! stays its own length from the parent. So the nearest point of any curve
//! here, and of the surface one sweeps, is looked for on splines
//! ([`Net::search`]), and the steps to it are taken on the curve or surface
//! itself.

use super::*;
use catallax_shapes::binary64::{Law, SetOff};

/// A part of a curve as a spline, and how its parameter is read.
#[derive(Debug)]
pub(super) struct Run {
    strand: Strand,
    /// The part of the spline there is.
    range: [f64; 2],
    /// How far the curve is set off from the spline.
    off: SetOff,
    /// The conic it is, with what one of the file's parameters is in its own.
    conic: Option<(Conic, f64)>,
    /// The composites that hold it, the innermost first, with the period of
    /// what each took a part of.
    on: Vec<(Stretch, Option<f64>)>,
}

impl Run {
    /// The spline's parameter at one of the curve's, which rises or falls with
    /// it. `None` where the run has no such place.
    fn place(&self, t: f64) -> Option<f64> {
        let [mut low, mut high] = self.range;
        let [from, to] = [low, high].map(|x| self.parameter(x));
        for _ in 0..f64::MANTISSA_DIGITS {
            let middle = 0.5 * (low + high);
            if (self.parameter(middle) < t) == (from < to) {
                low = middle;
            } else {
                high = middle;
            }
        }
        let x = 0.5 * (low + high);
        ((self.parameter(x) - t).abs() <= 1e-9 * (to - from).abs()).then_some(x)
    }
    /// The curve's parameter at one of the spline's.
    fn parameter(&self, x: f64) -> f64 {
        let mut t = x;
        if let Some((conic, rate)) = self.conic {
            let [low, high] = self.strand.domain();
            let inner = self.strand.breaks();
            let after = inner.partition_point(|knot| *knot <= x);
            let from = if after == 0 { low } else { inner[after - 1] };
            let to = inner.get(after).copied().unwrap_or(high);
            t = conic.between([from, to], x) / rate;
        }
        for (on, period) in &self.on {
            t = on.whole(on.on_run(t, *period));
        }
        t
    }
}

/// A length set off by another, whichever way.
fn set_off(off: SetOff, by: f64) -> SetOff {
    let [least, most] = off.by;
    SetOff {
        by: [(least - by).max(by - most).max(0.0), most + by],
        ..off
    }
}

/// A place that is only the nearest one known, where the search stopped with
/// something left that could be as near as `unseen`.
fn sure(mut at: Climb, unseen: f64) -> Climb {
    at.settled &= at.gap - unseen <= SURE_MM;
    at
}

impl PlainCurve {
    /// Whether it has ends or repeats.
    fn is_bounded(&self) -> bool {
        self.run.is_some()
            || match &self.form {
                CurveForm::Line(..) => false,
                CurveForm::Conic(_, conic) => matches!(conic, Conic::Ellipse(_)),
                CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.is_bounded(),
                CurveForm::Spline(_) | CurveForm::Pieces(_) => true,
            }
    }
    /// The curve as splines, between two of its parameters if any are given. One
    /// without ends goes as far as `far` from its point at zero, or farther.
    fn runs(&self, within: Option<[f64; 2]>, far: f64) -> Vec<Run> {
        let within = within.or(self.run);
        let only = |strand: Option<Strand>, conic: Option<(Conic, f64)>| {
            let run = strand.map(|strand| Run {
                range: strand.domain(),
                strand,
                off: SetOff::default(),
                conic,
                on: Vec::new(),
            });
            run.into_iter().collect::<Vec<_>>()
        };
        match &self.form {
            CurveForm::Line(origin, way) => {
                let [low, high] = within.unwrap_or_else(|| {
                    let long = far.max(1.0) / norm(*way);
                    [-long, long]
                });
                let end = |t: f64| {
                    let [x, y, z] = along(*origin, *way, t);
                    [x, y, z, 1.0]
                };
                only(
                    Strand::new(1, vec![low, low, high, high], vec![end(low), end(high)]),
                    None,
                )
            }
            CurveForm::Conic(frame, conic) => {
                let range = match (within, conic) {
                    (Some(within), _) => {
                        // A focal distance below zero counts the other way.
                        let [a, b] = within.map(|t| t * self.rate);
                        [a.min(b), a.max(b)]
                    }
                    (None, Conic::Ellipse(_)) => [0.0, std::f64::consts::TAU],
                    (None, Conic::Hyperbola([a, b])) => {
                        let t = libm::asinh(far / a.abs().min(b.abs())) + 1.0;
                        [-t, t]
                    }
                    (None, Conic::Parabola(focal)) => {
                        let t = (far / focal.abs()).sqrt() + 1.0;
                        [-t, t]
                    }
                };
                only(conic.strand(frame, range), Some((*conic, self.rate)))
            }
            CurveForm::Spline(strand) => {
                let mut runs = only(Some(strand.clone()), None);
                if let (Some(run), Some([low, high])) = (runs.first_mut(), within) {
                    run.range = [run.range[0].max(low), run.range[1].min(high)];
                }
                runs
            }
            CurveForm::Moved(curve, motion) => {
                let size = motion.size.abs();
                let mut runs = curve.runs(within, far / size);
                runs.retain_mut(|run| {
                    run.off = SetOff {
                        by: run.off.by.map(|off| off * size),
                        square: run.off.square.map(|way| motion.frame.vector(way)),
                    };
                    match run.strand.moved(|p| motion.point(p)) {
                        Some(strand) => {
                            run.strand = strand;
                            true
                        }
                        None => false,
                    }
                });
                runs
            }
            CurveForm::Offset(curve, reference, distance) => {
                let by = distance.abs();
                let mut runs = curve.runs(within, far + 2.0 * by);
                for run in &mut runs {
                    run.off = set_off(run.off, by);
                    run.off.square = Some(*reference);
                }
                runs
            }
            CurveForm::Pieces(parts) => parts
                .iter()
                .flat_map(|(curve, on)| {
                    let mut runs = curve.runs(Some(on.span()), far);
                    for run in &mut runs {
                        run.on.push((*on, curve.period()));
                    }
                    runs
                })
                .collect(),
        }
    }
    /// The nearest place of what `law` makes of the curve, or of that set off by
    /// a length. `reach` takes steps on the carrier itself from a parameter of
    /// the curve. `None` once they are not paid for.
    #[allow(clippy::too_many_arguments)] // What is made of the curve, and what is known.
    fn search(
        &self,
        law: &Law,
        off: f64,
        far: f64,
        mut best: Option<Climb>,
        slack: f64,
        meter: &mut Meter,
        mut reach: impl FnMut(f64, &mut Meter) -> Option<Climb>,
    ) -> Option<Climb> {
        let own;
        let runs = if self.is_bounded() {
            self.stretches.get_or_init(|| self.runs(None, 0.0))
        } else {
            own = self.runs(None, far);
            &own
        };
        let price = self.price;
        let mut unseen = f64::INFINITY;
        for run in runs {
            let off = set_off(run.off, off);
            let region = [run.range, [0.0, 1.0]];
            let mut paid = true;
            let found = run.strand.net().search(
                law,
                off,
                region,
                best.map(|best| (best, None)),
                slack,
                |uv, least| {
                    paid = meter.take(price);
                    if !paid {
                        return None;
                    }
                    let gap = law.gap(run.strand.point(uv[0]));
                    let gap = (gap - off.by[1]).max(off.by[0] - gap);
                    if least.is_some_and(|least| gap >= least) {
                        return Some(None);
                    }
                    let found = reach(run.parameter(uv[0]), meter);
                    paid = found.is_some();
                    // The strand of a spline has the curve's own parameters.
                    let place = |t: f64| match (run.conic, &*run.on) {
                        (None, []) => Some(t),
                        _ if off.by[1] > 0.0 => run.place(t),
                        _ => None,
                    };
                    found.map(|found| Some((found, place(found.uv[0]).map(|x| [x, 0.0]))))
                },
            );
            if !paid {
                return None;
            }
            if let Some(found) = found {
                unseen = unseen.min(found.at.gap - found.short);
                best = Some(found.at);
            }
        }
        best.map(|best| sure(best, unseen))
    }
    /// The nearest point of the curve.
    pub(super) fn nearest(&self, target: V3, meter: &mut Meter) -> Option<Climb> {
        // One with ends needs no measure of how far to look.
        let far = if self.is_bounded() {
            0.0
        } else {
            2.0 * norm(sub(self.paid(0.0, meter)?.p, target))
        };
        let stop = rounding(self.size + norm(target));
        let limits = [self.limits(), None];
        self.search(
            &Law::Own(target),
            0.0,
            far,
            None,
            stop.max(SLACK_MM),
            meter,
            |t, meter| {
                climb(
                    |uv| self.paid(uv[0], meter),
                    target,
                    [t, 0.0],
                    limits,
                    [false; 2],
                    stop,
                )
            },
        )
    }
    /// The least share of its length that a curve without ends keeps when it is
    /// looked at along a direction.
    fn seen_along(&self, way: V3) -> f64 {
        match &self.form {
            CurveForm::Line(_, own) => norm(cross(*own, way)) / norm(*own),
            CurveForm::Conic(frame, _) => dot(frame.z, way).abs(),
            CurveForm::Moved(curve, motion) => {
                let before = sub(motion.back(add(motion.frame.o, way)), [0.0; 3]);
                unit(before).map_or(1.0, |way| curve.seen_along(way))
            }
            CurveForm::Offset(curve, ..) => curve.seen_along(way),
            CurveForm::Spline(_) | CurveForm::Pieces(_) => 1.0,
        }
    }
}

/// A point nearer by less than this, in millimetres, is as near.
const SLACK_MM: f64 = 1e-3 * SURE_MM;

impl PlainSurface {
    /// The nearest point of a surface that no formula has it for. `None` once
    /// the work is not paid for.
    pub(super) fn nearest(
        &self,
        target: V3,
        seed: Option<[f64; 2]>,
        meter: &mut Meter,
    ) -> Option<Climb> {
        let mut best = None;
        if let Some(seed) = seed {
            let found = self.climb(target, seed, meter)?;
            // One that ended any distance off may have missed another part. Beside
            // a pole any distance is much: where all of a turn moves the place by
            // no more than about what it is off, the steps have not found the
            // turn, and they end at the pole from a start on the wrong side.
            let turns = |axis: usize| {
                let limits = self.limits()[axis].map(|[low, high]| high - low);
                let wide = limits.or(self.periods()[axis]);
                wide.is_some_and(|wide| norm(found.d[axis]) * wide <= 8.0 * found.gap)
            };
            if found.settled && found.gap <= SURE_MM && !turns(0) && !turns(1) {
                return Some(found);
            }
            best = Some(found);
        }
        let slack = rounding(self.size + norm(target)).max(SLACK_MM);
        let (base, off) = match &self.form {
            SurfaceForm::Offset(inside, distance) => (&**inside, distance.abs()),
            _ => (self, 0.0),
        };
        match &base.form {
            SurfaceForm::Spline(net) => {
                let law = Law::Own(target);
                let price = self.price;
                let own = |found: Climb| (found, Some(found.uv));
                let best = best.map(own);
                let set = set_off(SetOff::default(), off);
                let found = net.search(&law, set, net.domain(), best, slack, |uv, least| {
                    if !meter.take(price) {
                        return None;
                    }
                    let gap = (law.gap(net.point(uv)) - off).abs();
                    if least.is_some_and(|least| gap >= least) {
                        return Some(None);
                    }
                    self.climb(target, uv, meter).map(|found| Some(own(found)))
                });
                found.map(|found| sure(found.at, found.at.gap - found.short))
            }
            SurfaceForm::Extrusion(curve, sweep) => {
                let way = unit(*sweep)?;
                let law = Law::Swept(target, way);
                let first = law.gap(curve.paid(0.0, meter)?.p);
                let far = 2.0 * (first + off) / curve.seen_along(way).max(1e-6);
                curve.search(&law, off, far, best, slack, meter, |t, meter| {
                    let p = curve.paid(t, meter)?.p;
                    let v = dot(sub(target, p), *sweep) / dot(*sweep, *sweep);
                    self.climb(target, [t, v], meter)
                })
            }
            SurfaceForm::Revolution(curve, f) => {
                let there = f.local(target);
                let out = libm::hypot(there[0], there[1]);
                let law = Law::Turned(*f, [out, there[2]]);
                let first = curve.paid(0.0, meter)?.p;
                let far = norm(sub(target, f.o)) + norm(sub(first, f.o)) + law.gap(first) + off;
                curve.search(&law, off, far, best, slack, meter, |t, meter| {
                    let own = f.local(curve.paid(t, meter)?.p);
                    let u = if out.min(libm::hypot(own[0], own[1])) <= AXIS_MM {
                        seed.map_or(0.0, |seed| seed[0])
                    } else {
                        let turn = |l: V3| libm::atan2(l[1], l[0]);
                        (turn(there) - turn(own)) / self.angle
                    };
                    self.climb(target, [u, t], meter)
                })
            }
            // A point of an offset is nearest to the point it was set off from,
            // on this side of the axis or across it.
            SurfaceForm::Round(..) => {
                let foot = base.project(target, seed, meter).uv;
                let across = 0.5 * base.periods()[0].unwrap_or(0.0);
                let mut starts = vec![foot, [foot[0] + across, foot[1]]];
                // A ring set off is a ring with another tube, by the same angles.
                if let (
                    SurfaceForm::Round(f, round @ Round::Torus { major, minor, .. }),
                    SurfaceForm::Offset(_, distance),
                ) = (&base.form, &self.form)
                {
                    let ring = Round::Torus {
                        major: *major,
                        minor: minor + distance,
                        tube: Tube::Whole,
                    };
                    let (units, near) = (base.units(round), seed.map_or(0.0, |seed| seed[0]));
                    let own = ring.foot(f.local(target), AXIS_MM, near * units[0]);
                    starts.push([own[0] / units[0], own[1] / units[1]]);
                }
                for start in starts {
                    let found = self.climb(target, start, meter)?;
                    if best.is_none_or(|best| found.gap < best.gap - slack) {
                        best = Some(found);
                    }
                }
                best
            }
            SurfaceForm::Patches(patches) => {
                let start = pieces::nearest_patch(patches, target, meter);
                let found = self.climb(target, start, meter)?;
                Some(best.filter(|best| best.gap <= found.gap).unwrap_or(found))
            }
            SurfaceForm::Moved(..) | SurfaceForm::Offset(..) => {
                unreachable!("an offset is taken under a motion, and offsets add up")
            }
        }
    }
}
