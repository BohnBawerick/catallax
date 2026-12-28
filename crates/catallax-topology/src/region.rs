//! A face in the parameters of its surface, described once.
//!
//! The loops say what the face is: it lies on their left as seen from outside.
//! On a surface that repeats, or closes at a point, that needs more than the
//! places the loops pass. A loop can be drawn on any turn, it can go round, the
//! face can go on to a pole that has no edge, and on a closed surface it can be
//! everything but what its loops go round. All of it is settled here, and
//! whoever measures the face, boxes it or asks for a place inside reads it from
//! the one [`Region`].

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::vector::{cross, dot, length, sub};
use catallax_shapes::binary64::{CurveForm, SurfaceForm, SurfaceSide, carried_along};

use crate::trace::TraceForm;

type Uv = [f64; 2];

/// Gauss's rule with five points on [-1, 1]: exact to the ninth degree. In the
/// order they lie.
pub(crate) const GAUSS: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.906_179_845_938_664, 0.236_926_885_056_189_08),
];

/// Binary64 steps that are one unit of work, as a display's are.
pub(crate) const STEPS_PER_UNIT: u64 = 64;

/// One use of an edge by a face.
pub(crate) struct Side<'a> {
    pub curve: &'a CurveForm,
    pub range: [f64; 2],
    /// Whether the loop runs along the curve.
    pub forward: bool,
    /// Its copy on the face. A surface with a formula for its feet does without.
    pub trace: Option<TraceForm>,
}

/// A step of a loop: a place, how it moves, and its share.
struct Node {
    uv: Uv,
    d: Uv,
    weight: f64,
}

/// A loop, closed.
struct Walk {
    nodes: Vec<Node>,
    /// The places it passes, for a drawing of it with straight sides.
    outline: Vec<Uv>,
    /// How many turns it makes round each parameter that repeats.
    turns: [i64; 2],
}

impl Walk {
    fn shift(&mut self, axis: usize, by: f64) {
        for node in &mut self.nodes {
            node.uv[axis] += by;
        }
        for uv in &mut self.outline {
            uv[axis] += by;
        }
    }
    fn mean(&self, axis: usize) -> f64 {
        self.outline.iter().map(|uv| uv[axis]).sum::<f64>() / self.outline.len() as f64
    }
    /// What it goes round, with its sign: above zero where that is on its left.
    fn round(&self) -> f64 {
        let first = self.outline[0];
        self.outline
            .windows(2)
            .map(|pair| {
                let [a, b] = [pair[0], pair[1]].map(|p| [p[0] - first[0], p[1] - first[1]]);
                0.5 * (a[0] * b[1] - a[1] * b[0])
            })
            .sum()
    }
}

/// A face in the parameters of its surface.
pub(crate) struct Region<'a> {
    pub surface: &'a SurfaceForm,
    /// Whether the side its parameters give is the one that looks out.
    along: bool,
    walks: Vec<Walk>,
    /// The parameter the loops go round, if they go round one, and the one to
    /// sum over.
    over: usize,
    /// Where the face goes on to beyond its loops: a side that is one point.
    end: Option<f64>,
    /// Whether the face is a closed surface but for what its loops go round.
    outside: bool,
    /// The rectangle it lies in.
    pub rect: [[f64; 2]; 2],
    /// How many equal steps each smooth piece is summed in, each way.
    steps: u32,
}

/// Why a face has no reading.
pub(crate) type Unread = &'static str;

impl<'a> Region<'a> {
    /// Reads a face from its loops. `along` is whether its outward side is the
    /// one the parameters give, and two places nearer than `same` are one.
    pub(crate) fn new(
        surface: &'a SurfaceForm,
        along: bool,
        loops: &[Vec<Side<'_>>],
        same: f64,
        steps: u32,
        dec: &mut Decider,
    ) -> Result<Result<Self, Unread>, Refusal> {
        let mut out = Self {
            surface,
            along,
            walks: Vec::with_capacity(loops.len()),
            over: 0,
            end: None,
            outside: false,
            rect: [[0.0; 2]; 2],
            steps,
        };
        for sides in loops {
            match out.walk(sides, same, dec)? {
                Ok(walk) => out.walks.push(walk),
                Err(why) => return Ok(Err(why)),
            }
        }
        dec.charge_work(1)?;
        Ok(out.settle(same).map(|()| out))
    }

    /// Finds which side of the loops the face is, and puts them on one sheet.
    fn settle(&mut self, same: f64) -> Result<(), Unread> {
        let whole = self.surface.closed(same);
        if self.walks.is_empty() {
            self.rect = whole.ok_or("it has no loop and its surface does not close")?;
            return Ok(());
        }
        self.over = match [0, 1].map(|i| self.walks.iter().any(|walk| walk.turns[i] != 0)) {
            [true, true] => return Err("its loops go round both ways"),
            [false, true] => 1,
            _ => 0,
        };
        let (over, inner) = (self.over, 1 - self.over);
        let (periods, limits) = (self.surface.periods(), self.surface.limits());
        let round = self.walks.iter().any(|walk| walk.turns[over] != 0);
        let net: i64 = self.walks.iter().map(|walk| walk.turns[over]).sum();
        // The loops that say where the face is. The others are holes in it.
        let mut main: Vec<usize> = Vec::new();
        if round {
            main.extend((0..self.walks.len()).filter(|&i| self.walks[i].turns[over] != 0));
            if net != 0 {
                let high = self.above(net);
                let end = limits[inner].map(|ends| ends[usize::from(high)]);
                self.end = Some(
                    end.filter(|end| end.is_finite())
                        .ok_or("it goes on without end")?,
                );
                let open = self.surface.sides(same, self.surface.limited())[inner]
                    [usize::from(high)]
                    == SurfaceSide::Open;
                if open {
                    return Err("its surface ends before its loops close");
                }
            } else if let Some(period) = periods[inner] {
                // A loop with the face below it is the next above one with the
                // face above it.
                let low = main
                    .iter()
                    .find(|&&i| self.above(self.walks[i].turns[over]))
                    .map(|&i| self.walks[i].mean(inner));
                if let Some(low) = low {
                    for &i in &main {
                        if !self.above(self.walks[i].turns[over]) {
                            let turns = ((low - self.walks[i].mean(inner)) / period).ceil();
                            self.walks[i].shift(inner, turns * period);
                        }
                    }
                }
            }
        } else {
            let left = |walk: &Walk| walk.round() * if self.along { 1.0 } else { -1.0 };
            let widest = (0..self.walks.len())
                .max_by(|&a, &b| left(&self.walks[a]).total_cmp(&left(&self.walks[b])))
                .filter(|&i| left(&self.walks[i]) > 0.0);
            match (widest, whole) {
                (Some(widest), _) => main.push(widest),
                (None, Some(whole)) => {
                    self.outside = true;
                    self.rect = whole;
                    return Ok(());
                }
                // Its loops run the wrong way round, which its area says.
                (None, None) => main.extend(0..self.walks.len()),
            }
        }
        for i in 0..2 {
            let mut own = main
                .iter()
                .flat_map(|&k| &self.walks[k].outline)
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], uv| {
                    [low.min(uv[i]), high.max(uv[i])]
                });
            match (periods[i], self.end) {
                (Some(period), _) if round && i == over => own[1] = own[0] + period,
                (_, Some(end)) if i == inner => own = [own[0].min(end), own[1].max(end)],
                _ => {}
            }
            if !(own[0].is_finite() && own[1].is_finite()) {
                return Err("a place on it is no number");
            }
            self.rect[i] = own;
        }
        // A hole is drawn on any turn. It is put where the face is.
        for axis in 0..2 {
            let Some(period) = periods[axis] else {
                continue;
            };
            let middle = 0.5 * (self.rect[axis][0] + self.rect[axis][1]);
            for i in (0..self.walks.len()).filter(|i| !main.contains(i)) {
                let turns = ((middle - self.walks[i].mean(axis)) / period).round();
                self.walks[i].shift(axis, turns * period);
            }
        }
        Ok(())
    }

    /// Whether the face is on the high side of a loop with so many turns.
    fn above(&self, turns: i64) -> bool {
        (turns > 0) == (self.along == (self.over == 0))
    }

    /// Whether a place is in the face: a line from it, across the parameter the
    /// loops go round, meets them an odd number of times.
    pub(crate) fn holds(&self, uv: Uv) -> bool {
        if self.walks.is_empty() {
            return true;
        }
        let inner = 1 - self.over;
        let odd = match self.surface.periods()[inner] {
            None => self.odd(uv),
            Some(period) => {
                // On whichever turn the face is drawn.
                let [low, high] = self.rect[inner];
                let slack = 1e-9 * period;
                let from = ((low - slack - uv[inner]) / period).ceil() as i64;
                let to = ((high + slack - uv[inner]) / period).floor() as i64;
                (from..=to.min(from + 4)).any(|k| {
                    let mut uv = uv;
                    uv[inner] += k as f64 * period;
                    self.odd(uv)
                })
            }
        };
        odd != self.outside
    }

    fn odd(&self, uv: Uv) -> bool {
        let (over, inner) = (self.over, 1 - self.over);
        let period = self.surface.periods()[over];
        let mut odd = false;
        let mut cut = |a: Uv, b: Uv| {
            // One side may pass the place on more than one turn.
            let nearest = period.map_or(0.0, |p| ((a[over] - uv[over]) / p).round() * p);
            let beside = period.unwrap_or(0.0);
            let turns = [nearest, nearest - beside, nearest + beside];
            for turn in &turns[..if period.is_some() { 3 } else { 1 }] {
                let x = uv[over] + turn;
                if (a[over] > x) == (b[over] > x) {
                    continue;
                }
                let share = (x - a[over]) / (b[over] - a[over]);
                if a[inner] + share * (b[inner] - a[inner]) > uv[inner] {
                    odd = !odd;
                }
            }
        };
        for walk in &self.walks {
            for pair in walk.outline.windows(2) {
                cut(pair[0], pair[1]);
            }
        }
        if let Some(end) = self.end {
            let mut ends = [[end; 2]; 2];
            ends[0][over] = self.rect[over][0];
            ends[1][over] = self.rect[over][1];
            cut(ends[0], ends[1]);
        }
        odd
    }

    /// What the face adds to the volume of its shell, seen from `centre`, and
    /// its area, by Green's theorem over the parameters.
    pub(crate) fn measure(&self, centre: [f64; 3], dec: &mut Decider) -> Result<[f64; 2], Refusal> {
        // What a place adds to the volume and to the area.
        self.sum(
            |p, n| [dot(sub(p, centre), n) / 3.0, length(n)],
            [true, false],
            dec,
        )
    }

    /// How often the face winds round a point, in parts of a whole sphere.
    pub(crate) fn winds(&self, about: [f64; 3], dec: &mut Decider) -> Result<f64, Refusal> {
        let share = |p: [f64; 3], n: [f64; 3]| {
            let r = sub(p, about);
            [
                dot(r, n) / (4.0 * std::f64::consts::PI * length(r).powi(3)),
                0.0,
            ]
        };
        Ok(self.sum(share, [true, false], dec)?[0])
    }

    /// Sums what each place of the face adds, given its point and its slopes
    /// crossed. `turns` is whether each sum has the sign of the side that looks
    /// out.
    fn sum(
        &self,
        share: impl Fn([f64; 3], [f64; 3]) -> [f64; 2],
        turns: [bool; 2],
        dec: &mut Decider,
    ) -> Result<[f64; 2], Refusal> {
        let surface = self.surface;
        let way = if self.along { 1.0 } else { -1.0 };
        let share = |uv: Uv| {
            let jet = surface.jet(uv);
            share(jet.p, cross(jet.d[0], jet.d[1]))
        };
        // The parameters give one side, and the face looks out of one.
        let [first, second] = turns.map(|turns| if turns { way } else { 1.0 });
        // The sum along one parameter between two of its values.
        let line = |axis: usize, at: f64, [from, to]: [f64; 2], dec: &mut Decider| {
            let (range, sign) = if from <= to {
                ([from, to], 1.0)
            } else {
                ([to, from], -1.0)
            };
            let mut sum = [0.0; 2];
            if range[0] >= range[1] {
                return Ok(sum);
            }
            let breaks = finer(surface.breaks(axis, range), self.steps);
            dec.charge_work(1 + (breaks.len() * GAUSS.len()) as u64 / STEPS_PER_UNIT)?;
            for part in breaks.windows(2) {
                let (middle, half) = (0.5 * (part[0] + part[1]), 0.5 * (part[1] - part[0]));
                for (x, weight) in GAUSS {
                    let mut uv = [at; 2];
                    uv[axis] = middle + half * x;
                    let own = share(uv);
                    for k in 0..2 {
                        sum[k] += sign * weight * half * own[k];
                    }
                }
            }
            Ok::<_, Refusal>(sum)
        };
        let mut out = [0.0; 2];
        if self.outside || self.walks.is_empty() {
            for part in finer(surface.breaks(0, self.rect[0]), self.steps).windows(2) {
                let (middle, half) = (0.5 * (part[0] + part[1]), 0.5 * (part[1] - part[0]));
                for (x, weight) in GAUSS {
                    let own = line(1, middle + half * x, self.rect[1], dec)?;
                    out[0] += first * weight * half * own[0];
                    out[1] += second * weight * half * own[1];
                }
            }
        }
        let inner = 1 - self.over;
        let turned = if self.over == 0 { -1.0 } else { 1.0 };
        let base = self.end.unwrap_or(self.rect[inner][0]);
        for node in self.walks.iter().flat_map(|walk| &walk.nodes) {
            let part = turned * node.weight * node.d[self.over];
            if part.abs() > 0.0 {
                let own = line(inner, node.uv[self.over], [base, node.uv[inner]], dec)?;
                // The loops have the face on their left as seen from outside,
                // so the sum has the sign of the side that looks out.
                out[0] += way * first * part * own[0];
                out[1] += way * second * part * own[1];
            }
        }
        Ok(out)
    }

    /// A loop in the parameters.
    fn walk(
        &self,
        sides: &[Side<'_>],
        same: f64,
        dec: &mut Decider,
    ) -> Result<Result<Walk, Unread>, Refusal> {
        let periods = self.surface.periods();
        let mut nodes: Vec<Node> = Vec::new();
        let mut outline: Vec<Uv> = Vec::new();
        for side in sides {
            let (first, start) = (nodes.len(), outline.len());
            if !self.run(side, &mut nodes, &mut outline, dec)? {
                return Ok(Err("an edge has no place on it"));
            }
            // Whole turns, so that the side starts where the last one ended.
            let shift = match start.checked_sub(1).map(|last| outline[last]) {
                Some(last) => self.turn_to(last, outline[start], same),
                None => [0.0; 2],
            };
            for node in &mut nodes[first..] {
                node.uv = [node.uv[0] + shift[0], node.uv[1] + shift[1]];
            }
            for uv in &mut outline[start..] {
                *uv = [uv[0] + shift[0], uv[1] + shift[1]];
            }
            // What the last side did not reach: a whole side of the parameters
            // that is one point, or a gap inside the tolerance.
            if start > 0 {
                straight(outline[start - 1], outline[start], &mut nodes);
            }
        }
        let (Some(first), Some(last)) = (outline.first().copied(), outline.last().copied()) else {
            return Ok(Err("a loop is empty"));
        };
        let shift = self.turn_to(last, first, same);
        let end = [first[0] + shift[0], first[1] + shift[1]];
        straight(last, end, &mut nodes);
        outline.push(end);
        let turns = [0, 1]
            .map(|i| periods[i].map_or(0, |period| ((end[i] - first[i]) / period).round() as i64));
        Ok(Ok(Walk {
            nodes,
            outline,
            turns,
        }))
    }

    /// The whole turns that bring `next` to where a loop goes on from `last`.
    ///
    /// Both name one point. Where that point is a whole side of the parameters,
    /// the loop runs along the side with the face on its left, as it does
    /// everywhere: back along the high side and on along the low one.
    fn turn_to(&self, last: Uv, next: Uv, same: f64) -> Uv {
        let (periods, limits) = (self.surface.periods(), self.surface.limits());
        std::array::from_fn(|i| {
            let Some(period) = periods[i] else { return 0.0 };
            let other = 1 - i;
            let side = limits[other]
                .filter(|_| periods[other].is_none())
                .and_then(|ends| {
                    let near = |end: f64| {
                        let mut uv = last;
                        uv[other] = end;
                        let mut across = uv;
                        across[i] += 0.5 * period;
                        let at = self.surface.point(uv);
                        end.is_finite()
                            && length(sub(at, self.surface.point(last))) <= same
                            && length(sub(at, self.surface.point(across))) <= same
                    };
                    [false, true]
                        .into_iter()
                        .find(|high| near(ends[usize::from(*high)]))
                });
            let step = next[i] - last[i];
            match side {
                None => -(step / period).round() * period,
                Some(high) => {
                    // On for the low side of the second parameter, back for its
                    // high one, and the other way for the sides of the first.
                    let on = (high == (i == 1)) == self.along;
                    let slack = 1e-9 * period;
                    let turns = if on {
                        ((slack - step) / period).ceil()
                    } else {
                        ((-slack - step) / period).floor()
                    };
                    turns * period
                }
            }
        })
    }

    /// One side of a loop: its nodes and the places it passes. `false` where a
    /// foot was not found.
    fn run(
        &self,
        side: &Side<'_>,
        nodes: &mut Vec<Node>,
        outline: &mut Vec<Uv>,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let [low, high] = side.range;
        let mut breaks = side.curve.breaks(side.range);
        breaks.extend(side.trace.iter().flat_map(TraceForm::breaks));
        breaks.retain(|t| (low..=high).contains(t));
        breaks.sort_by(f64::total_cmp);
        breaks.dedup();
        let mut breaks = finer(breaks, self.steps);
        dec.charge_work(1 + (breaks.len() * GAUSS.len()) as u64 / STEPS_PER_UNIT)?;
        if !side.forward {
            breaks.reverse();
        }
        let mut seed = None;
        // The place at a parameter, and how it moves with it: the trace's own,
        // or the foot's, whose move is that of the curve along the surface.
        let mut place = |t: f64| -> Option<[Uv; 2]> {
            if let Some(trace) = &side.trace {
                return Some(trace.at(t));
            }
            let [p, d, _] = side.curve.jet(t);
            let found = self.surface.nearest([[0.0; 2]; 2], p, seed, || {
                dec.check_deadline_if_set().is_ok()
            })?;
            let uv = found.at.uv;
            // The first foot has no turn to follow and keeps its own.
            seed = Some(uv);
            // At a pole only the second parameter moves.
            let [_, dv] = found.at.d;
            let up = dot(dv, dv);
            let way = carried_along(found.at.d, d)
                .unwrap_or([0.0, if up > 0.0 { dot(d, dv) / up } else { 0.0 }]);
            Some([uv, way])
        };
        for part in breaks.windows(2) {
            let (middle, half) = (0.5 * (part[0] + part[1]), 0.5 * (part[1] - part[0]));
            let Some([from, _]) = place(part[0]) else {
                return Ok(false);
            };
            outline.push(from);
            for (x, weight) in GAUSS {
                let Some([uv, d]) = place(middle + half * x) else {
                    return Ok(false);
                };
                outline.push(uv);
                nodes.push(Node {
                    uv,
                    d,
                    weight: weight * half,
                });
            }
        }
        let Some([end, _]) = place(breaks[breaks.len() - 1]) else {
            return Ok(false);
        };
        outline.push(end);
        Ok(true)
    }
}

/// The same pieces, each in so many equal steps.
fn finer(breaks: Vec<f64>, steps: u32) -> Vec<f64> {
    let Some(last) = breaks.last().copied().filter(|_| steps > 1) else {
        return breaks;
    };
    let mut out: Vec<f64> = breaks
        .windows(2)
        .flat_map(|part| {
            (0..steps).map(|k| part[0] + (part[1] - part[0]) * f64::from(k) / f64::from(steps))
        })
        .collect();
    out.push(last);
    out
}

/// The nodes of a straight way between two places.
fn straight(from: Uv, to: Uv, nodes: &mut Vec<Node>) {
    let d = [to[0] - from[0], to[1] - from[1]];
    if d[0].hypot(d[1]) <= 1e-12 {
        return;
    }
    // A way along a whole turn is as long as eight pieces of a surface.
    let parts = 8;
    for part in 0..parts {
        for (x, weight) in GAUSS {
            let share = (f64::from(part) + 0.5 * (1.0 + x)) / f64::from(parts);
            nodes.push(Node {
                uv: [from[0] + d[0] * share, from[1] + d[1] * share],
                d,
                weight: 0.5 * weight / f64::from(parts),
            });
        }
    }
}
