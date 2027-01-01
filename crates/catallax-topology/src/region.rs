//! A face in the parameters of its surface, described once.
//!
//! The loops say what the face is: it lies on their left as seen from outside.
//! On a surface that repeats, or closes at a point, that needs more than the
//! places the loops pass. A loop can be drawn on any turn, it can go round, the
//! face can go on to a pole that has no edge, and on a closed surface it can be
//! everything but what its loops go round. All of it is settled here, and
//! whoever measures the face, boxes it or asks for a place inside reads it from
//! the one [`Region`].

use std::borrow::Cow;
use std::cell::OnceCell;

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::vector::{cross, dot, length, sub};
use catallax_shapes::binary64::{CurveForm, Pole, SurfaceForm, carried_along, next_pole};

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

/// A loop drawn with straight sides.
#[derive(Clone, Default)]
struct Outline {
    /// The places it passes.
    places: Vec<Uv>,
    /// How far the loop may leave each side, in each parameter.
    bows: Vec<Uv>,
    /// Which use of an edge each side stands for a part of, and between which of its
    /// parameters. `None` for the straight way over from one edge to the next.
    parts: Vec<Option<(usize, [f64; 2])>>,
    /// The rectangle it lies in.
    rect: [[f64; 2]; 2],
    /// The rectangles of so many sides after each other ([`RUN`]).
    runs: Vec<[[f64; 2]; 2]>,
    /// The most that any side has of a bow.
    bow: Uv,
}

/// Sides that a search passes over together.
const RUN: usize = 16;

impl Outline {
    /// Goes on to a place by one side.
    fn go(&mut self, to: Uv, bow: Uv, part: Option<(usize, [f64; 2])>) {
        self.places.push(to);
        self.bows.push(bow);
        self.parts.push(part);
    }
    /// Reads the rectangle and the most of a bow off the sides.
    fn hold(&mut self) {
        self.rect = held(&self.places);
        let count = self.bows.len();
        let runs = (0..count).step_by(RUN);
        self.runs = runs
            .map(|from| held(&self.places[from..=(from + RUN).min(count)]))
            .collect();
        self.bow = held(&self.bows).map(|[_, most]| most.max(0.0));
    }
    /// Its sides, each with its bow.
    fn sides(&self) -> impl Iterator<Item = (&[Uv], &Uv)> {
        self.places.windows(2).zip(&self.bows)
    }
}

/// A loop, closed.
struct Walk {
    nodes: Vec<Node>,
    outline: Outline,
    /// How many turns it makes round each parameter that repeats.
    turns: [i64; 2],
}

impl Walk {
    fn shift(&mut self, axis: usize, by: f64) {
        for node in &mut self.nodes {
            node.uv[axis] += by;
        }
        for uv in &mut self.outline.places {
            uv[axis] += by;
        }
    }
    fn mean(&self, axis: usize) -> f64 {
        let places = &self.outline.places;
        places.iter().map(|uv| uv[axis]).sum::<f64>() / places.len() as f64
    }
    /// What it goes round, with its sign: above zero where that is on its left.
    fn round(&self) -> f64 {
        let places = &self.outline.places;
        let first = places[0];
        places
            .windows(2)
            .map(|pair| {
                let [a, b] = [pair[0], pair[1]].map(|p| [p[0] - first[0], p[1] - first[1]]);
                0.5 * (a[0] * b[1] - a[1] * b[0])
            })
            .sum()
    }
}

/// Whole turns that a loop can take, as the edges of a long thread do.
const MOST_TURNS: f64 = 4096.0;

/// How many straight sides stand for one that a place is too near to, and how often
/// one can be divided so.
const FINER: u32 = 8;
const FINEST: u32 = 3;

/// Outlines by their place, each with some of its sides.
type Sides = Vec<(usize, Vec<usize>)>;

/// The outlines of all loops as somebody reads them.
type Outlines<'o> = [Cow<'o, Outline>];

/// Which loops say where a face is. The others are holes in it.
enum Main {
    /// None: the face is the closed surface but for its holes.
    Closed,
    /// Those that go round a parameter: the face is between them.
    Round(Vec<usize>),
    /// Those that hold the face inside them.
    Around(Vec<usize>),
}

impl Main {
    fn loops(&self) -> &[usize] {
        match self {
            Self::Closed => &[],
            Self::Round(own) | Self::Around(own) => own,
        }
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
    main: Main,
    /// Where each parameter makes the surface one point.
    poles: [Vec<Pole>; 2],
    /// The rectangle it lies in.
    pub rect: [[f64; 2]; 2],
    /// How many equal steps each smooth piece is summed in, each way.
    steps: u32,
    /// The loops as they were given, for the parts that a place is too near to.
    loops: Vec<Vec<Side<'a>>>,
    /// How near to each loop, in millimetres, nothing is told.
    rooms: Vec<f64>,
    spots: OnceCell<Vec<Uv>>,
}

/// Why a face has no reading.
pub(crate) type Unread = &'static str;

impl<'a> Region<'a> {
    /// Reads a face from its loops. `along` is whether its outward side is the
    /// one the parameters give, and two places nearer than `same` are one. Each
    /// smooth piece is summed in so many `steps`. A place no farther from a loop
    /// than that loop's own of `rooms` is not said to be in the face or out of it.
    pub(crate) fn new(
        surface: &'a SurfaceForm,
        along: bool,
        loops: Vec<Vec<Side<'a>>>,
        rooms: Vec<f64>,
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
            main: Main::Closed,
            poles: surface.poles(same),
            rect: [[0.0; 2]; 2],
            steps,
            loops,
            rooms,
            spots: OnceCell::new(),
        };
        for index in 0..out.loops.len() {
            match out.walk(&out.loops[index], same, dec)? {
                Ok(walk) => out.walks.push(walk),
                Err(why) => return Ok(Err(why)),
            }
        }
        dec.charge_work(1)?;
        Ok(out.settle(same).map(|()| {
            for walk in &mut out.walks {
                walk.outline.hold();
            }
            out
        }))
    }

    /// Finds which side of the loops the face is, and puts them on one sheet.
    fn settle(&mut self, same: f64) -> Result<(), Unread> {
        let by = self.walks.first().map(|walk| [walk.mean(0), walk.mean(1)]);
        let whole = self.surface.closed(same, by);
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
                // On to where the surface closes in one point.
                let from = main
                    .iter()
                    .map(|&i| self.walks[i].mean(inner))
                    .reduce(if high { f64::max } else { f64::min })
                    .expect("a loop that goes round");
                let end = next_pole(&self.poles[inner], periods[inner], from, high);
                self.end = Some(end.map(|pole| pole.at).ok_or(match limits[inner] {
                    Some(ends) if ends[usize::from(high)].is_finite() => {
                        "its surface ends before its loops close"
                    }
                    _ => "it goes on without end",
                })?);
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
                .flat_map(|&k| &self.walks[k].outline.places)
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
        self.main = if round {
            Main::Round(main)
        } else {
            Main::Around(main)
        };
        Ok(())
    }

    /// Whether the face is on the high side of a loop with so many turns.
    fn above(&self, turns: i64) -> bool {
        (turns > 0) == (self.along == (self.over == 0))
    }

    /// The outlines that the face was read by.
    fn drawn(&self) -> Vec<Cow<'_, Outline>> {
        let walks = self.walks.iter();
        walks.map(|walk| Cow::Borrowed(&walk.outline)).collect()
    }

    /// The outline of a loop with each of some of its sides, given in their order,
    /// divided. `None` where a place on it is not found.
    fn closer(&self, index: usize, drawn: &Outline, near: &[usize]) -> Option<Outline> {
        let mut out = Outline {
            places: vec![drawn.places[0]],
            rect: drawn.rect,
            ..Outline::default()
        };
        let mut near = near.iter().copied().peekable();
        for (k, bow) in drawn.bows.iter().enumerate() {
            let end = drawn.places[k + 1];
            let part = drawn.parts[k];
            let (true, Some((side, [low, high]))) = (near.next_if_eq(&k).is_some(), part) else {
                out.go(end, *bow, part);
                continue;
            };
            let own = &self.loops[index][side];
            let start = drawn.places[k];
            // On the turn where the side was put.
            let [foot, _] = self.foot(own, low, Some(start), || true)?;
            let shift = [0, 1].map(|i| start[i] - foot[i]);
            let place = |t: f64, last: Uv| -> Option<Uv> {
                let seed = [0, 1].map(|i| last[i] - shift[i]);
                let [uv, _] = self.foot(own, t, Some(seed), || true)?;
                Some([0, 1].map(|i| uv[i] + shift[i]))
            };
            let at = |share: f64| low + (high - low) * share / f64::from(FINER);
            let (mut last, mut before) = (start, low);
            for step in 0..FINER {
                let middle = place(at(f64::from(step) + 0.5), last)?;
                let (to, uv) = if step + 1 == FINER {
                    (high, end)
                } else {
                    let to = at(f64::from(step + 1));
                    (to, place(to, middle)?)
                };
                out.go(uv, bowed(last, middle, uv), Some((side, [before, to])));
                (last, before) = (uv, to);
            }
        }
        out.hold();
        Some(out)
    }

    /// Whether a place is in the face, drawn on any turn of its surface.
    pub(crate) fn holds(&self, uv: Uv) -> bool {
        self.holds_by(&self.drawn(), uv)
    }

    fn holds_by(&self, drawn: &Outlines<'_>, uv: Uv) -> bool {
        let inner = 1 - self.over;
        let own = match &self.main {
            Main::Closed => true,
            Main::Around(loops) => {
                loops
                    .iter()
                    .filter(|&&i| self.encloses(&drawn[i], uv))
                    .count()
                    % 2
                    == 1
            }
            Main::Round(loops) => match self.surface.periods()[inner] {
                None => self.between(drawn, loops, uv),
                Some(period) => {
                    let [low, high] = self.rect[inner];
                    let slack = 1e-9 * period;
                    let from = ((low - slack - uv[inner]) / period).ceil() as i64;
                    let to = ((high + slack - uv[inner]) / period).floor() as i64;
                    (from..=to.min(from + 4)).any(|k| {
                        let mut uv = uv;
                        uv[inner] += k as f64 * period;
                        self.between(drawn, loops, uv)
                    })
                }
            },
        };
        let main = self.main.loops();
        own && !(0..self.walks.len()).any(|i| !main.contains(&i) && self.encloses(&drawn[i], uv))
    }

    /// The whole turns that bring a place into a rectangle grown by `room`.
    fn turns_into(
        &self,
        uv: Uv,
        rect: &[[f64; 2]; 2],
        room: Uv,
    ) -> [std::ops::RangeInclusive<i64>; 2] {
        let periods = self.surface.periods();
        [0, 1].map(|axis| {
            let [low, high] = [
                rect[axis][0] - room[axis] - uv[axis],
                rect[axis][1] + room[axis] - uv[axis],
            ];
            match periods[axis] {
                Some(period) => {
                    let (from, to) = ((low / period).ceil(), (high / period).floor());
                    // Numbers without sense reach every turn, and one is enough.
                    if to - from > MOST_TURNS || (to - from).is_nan() {
                        return 0..=0;
                    }
                    from as i64..=to as i64
                }
                None if low <= 0.0 && high >= 0.0 => 0..=0,
                // None at all.
                None => std::ops::RangeInclusive::new(1, 0),
            }
        })
    }

    /// The same place after whole turns.
    fn turned(&self, uv: Uv, turns: [i64; 2]) -> Uv {
        let periods = self.surface.periods();
        [0, 1].map(|axis| uv[axis] + turns[axis] as f64 * periods[axis].unwrap_or(0.0))
    }

    /// Whether a loop that goes round no parameter has a place inside it, on any
    /// turn: a line from the place crosses it an odd number of times.
    fn encloses(&self, own: &Outline, uv: Uv) -> bool {
        let [first, second] = self.turns_into(uv, &own.rect, [0.0; 2]);
        first.into_iter().any(|i| {
            second.clone().any(|k| {
                let at = self.turned(uv, [i, k]);
                own.places
                    .windows(2)
                    .filter(|pair| {
                        let (a, b) = (pair[0], pair[1]);
                        (a[0] > at[0]) != (b[0] > at[0])
                            && a[1] + (at[0] - a[0]) / (b[0] - a[0]) * (b[1] - a[1]) > at[1]
                    })
                    .count()
                    % 2
                    == 1
            })
        })
    }

    /// Whether a line from a place, across the parameter the loops go round,
    /// meets them an odd number of times.
    fn between(&self, drawn: &Outlines<'_>, loops: &[usize], uv: Uv) -> bool {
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
        for &walk in loops {
            for pair in drawn[walk].places.windows(2) {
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

    /// Whether a place is in the face, or `None` where it is no farther from a
    /// loop than the room round that loop. Where it is too near to a straight side
    /// that stands for a part of a loop, that part is drawn with finer ones.
    pub(crate) fn place(&self, uv: Uv) -> Option<bool> {
        self.clear(uv, &self.rooms).map(|(holds, _)| holds)
    }

    /// Whether a place is in the face and how far from its loops, by the first
    /// outlines that it is clear of.
    fn clear(&self, uv: Uv, rooms: &[f64]) -> Option<(bool, f64)> {
        let mut drawn = self.drawn();
        for level in 0..=FINEST {
            let (least, near) = self.near(&drawn, uv, rooms)?;
            if near.is_empty() {
                return Some((self.holds_by(&drawn, uv), least));
            }
            if level < FINEST {
                for (index, sides) in near {
                    drawn[index] = Cow::Owned(self.closer(index, &drawn[index], &sides)?);
                }
            }
        }
        None
    }

    /// How far a place is from the loops at least, in millimetres as the surface lies
    /// there, and which sides of which outlines may be within its own of `rooms`: the
    /// straight sides leave a little out. `None` where one surely is.
    fn near(&self, drawn: &Outlines<'_>, uv: Uv, rooms: &[f64]) -> Option<(f64, Sides)> {
        let mut near: Sides = Vec::new();
        let mut best = f64::INFINITY;
        if drawn.is_empty() {
            return Some((best, near));
        }
        let [du, dv] = self.surface.jet(uv).d;
        let (wide, high) = (length(du), length(dv));
        let across = length(cross(du, dv));
        if across.is_nan() || across <= 0.0 {
            return None;
        }
        // Both parameters in millimetres on the plane that touches there.
        let lean = dot(du, dv) / wide;
        let flat = |step: Uv| [wide * step[0] + lean * step[1], across / wide * step[1]];
        // No step this long in one parameter is shorter in space.
        let least = [across / high, across / wide];
        let bowed = |bow: &Uv| wide * bow[0] + high * bow[1];
        for (index, own) in drawn.iter().enumerate() {
            let room = rooms[index];
            let mut sides: Vec<usize> = Vec::new();
            // A side of it farther off than this is neither the nearest nor near.
            let reach = |best: f64| best.max(room) + bowed(&own.bow);
            // The nearest turns, for a search without a bound yet.
            let around = [0, 1].map(|axis| {
                let period = self.surface.periods()[axis];
                let wide = own.rect[axis][1] - own.rect[axis][0];
                (reach(best) / least[axis]).min(period.map_or(f64::INFINITY, |p| 0.5 * p + wide))
            });
            let [first, second] = self.turns_into(uv, &own.rect, around);
            for i in first {
                for k in second.clone() {
                    let at = self.turned(uv, [i, k]);
                    // How far a rectangle is at the least.
                    let away = |rect: &[[f64; 2]; 2]| {
                        let [a, b] = [0, 1].map(|a| {
                            let [low, high] = rect[a];
                            (low - at[a]).max(at[a] - high).max(0.0) * least[a]
                        });
                        a.max(b)
                    };
                    if away(&own.rect) > reach(best) {
                        continue;
                    }
                    // The nearest first, so that most of the others are passed over.
                    let runs = own.runs.iter().enumerate();
                    let first = runs
                        .map(|(run, rect)| (away(rect), run))
                        .min_by(|a, b| a.0.total_cmp(&b.0))
                        .map_or(0, |(_, run)| run);
                    let order = std::iter::once(first)
                        .chain((0..own.runs.len()).filter(|&run| run != first));
                    for run in order {
                        if away(&own.runs[run]) > reach(best) {
                            continue;
                        }
                        for side in run * RUN..((run + 1) * RUN).min(own.bows.len()) {
                            let (pair, bow) = (&own.places[side..side + 2], &own.bows[side]);
                            let [a, b] =
                                [pair[0], pair[1]].map(|p| flat([p[0] - at[0], p[1] - at[1]]));
                            let way = [b[0] - a[0], b[1] - a[1]];
                            let size = way[0] * way[0] + way[1] * way[1];
                            let share = if size > 0.0 {
                                (-(a[0] * way[0] + a[1] * way[1]) / size).clamp(0.0, 1.0)
                            } else {
                                0.0
                            };
                            let off = (a[0] + share * way[0]).hypot(a[1] + share * way[1]);
                            let bow = bowed(bow);
                            if off + bow <= room {
                                return None;
                            }
                            if off - bow <= room {
                                sides.push(side);
                            }
                            best = best.min(off - bow);
                        }
                    }
                }
            }
            if !sides.is_empty() {
                // One side can be near on more than one turn.
                sides.sort_unstable();
                sides.dedup();
                near.push((index, sides));
            }
        }
        Some((best, near))
    }

    /// What keeps the loops from bounding one face: two that cross, or one that
    /// crosses itself, one that runs the wrong way round, a hole that is not in the
    /// face. `None` where they bound it. Loops may touch.
    pub(crate) fn ill_bounded(&self) -> Option<&'static str> {
        if self.crosses() {
            return Some("its boundaries cross");
        }
        let Main::Around(main) = &self.main else {
            return None;
        };
        let way = if self.along { 1.0 } else { -1.0 };
        let holes = || (0..self.walks.len()).filter(|i| !main.contains(i));
        let &[main] = &main[..] else {
            return Some("no boundary has the face on its left");
        };
        if self.walks[main].round() * way <= 0.0
            || holes().any(|i| self.walks[i].round() * way > 0.0)
        {
            return Some("a boundary runs the wrong way round");
        }
        // By most of its places, since it may touch the other.
        let within = |i: usize, other: usize| {
            let places = &self.walks[i].outline.places;
            let held = places.iter();
            let held = held.filter(|uv| self.encloses(&self.walks[other].outline, **uv));
            2 * held.count() > places.len()
        };
        let lost = holes().any(|i| !within(i, main));
        if lost || holes().any(|i| holes().any(|k| k != i && within(i, k))) {
            return Some("a hole is not in the face");
        }
        None
    }

    /// Whether two loops cross, or one crosses itself. Straight sides can where what
    /// they stand for does not, so those that do are drawn finer.
    fn crosses(&self) -> bool {
        let mut drawn = self.drawn();
        for level in 0..=FINEST {
            let sides = crossing(&drawn);
            if sides.is_empty() || level == FINEST {
                return !sides.is_empty();
            }
            for (index, sides) in sides {
                let Some(closer) = self.closer(index, &drawn[index], &sides) else {
                    return false;
                };
                drawn[index] = Cow::Owned(closer);
            }
        }
        false
    }

    /// Places inside the face, those farthest from the loops first.
    pub(crate) fn spots(&self) -> &[Uv] {
        self.spots.get_or_init(|| self.find_spots())
    }

    fn find_spots(&self) -> Vec<Uv> {
        /// Where lines are drawn across the face.
        const CUTS: [f64; 9] = [0.5, 0.31, 0.71, 0.13, 0.87, 0.41, 0.59, 0.03, 0.97];
        /// The widest gaps between loops that are looked at.
        const MOST: usize = 24;
        let periods = self.surface.periods();
        let mut found: Vec<(f64, Uv)> = Vec::new();
        for along in 0..2 {
            let across = 1 - along;
            let [low, high] = self.rect[across];
            for share in CUTS {
                let x = low + share * (high - low);
                // Each with the room round the loop there.
                let mut cuts = self.rect[along].map(|y| (y, 0.0)).to_vec();
                for (own, room) in self.walks.iter().map(|walk| &walk.outline).zip(&self.rooms) {
                    let turns = match periods[across] {
                        Some(p) => {
                            ((own.rect[across][0] - x) / p).ceil() as i64
                                ..=((own.rect[across][1] - x) / p).floor() as i64
                        }
                        None => 0..=0,
                    };
                    for turn in turns.take(MOST_TURNS as usize) {
                        let x = x + turn as f64 * periods[across].unwrap_or(0.0);
                        for pair in own.places.windows(2) {
                            let (a, b) = (pair[0], pair[1]);
                            if (a[across] > x) == (b[across] > x) {
                                continue;
                            }
                            let y = a[along]
                                + (x - a[across]) / (b[across] - a[across]) * (b[along] - a[along]);
                            match periods[along] {
                                Some(p) => {
                                    let [from, to] = self.rect[along];
                                    let first = ((from - y) / p).ceil() as i64;
                                    let last = ((to - y) / p).floor() as i64;
                                    cuts.extend(
                                        (first..=last)
                                            .take(MOST_TURNS as usize)
                                            .map(|k| (y + k as f64 * p, *room)),
                                    );
                                }
                                None => cuts.push((y, *room)),
                            }
                        }
                    }
                }
                cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
                for pair in cuts.windows(2) {
                    let [(from, before), (to, after)] = [pair[0], pair[1]];
                    let mut uv = [x; 2];
                    // Off the middle, where a symmetric surface has its seams.
                    uv[along] = from + 0.48 * (to - from);
                    let slope = length(self.surface.jet(uv).d[along]);
                    let wide = (to - from) * slope;
                    let half = 0.5 * wide;
                    // Between two loops with different rooms the place that is clear
                    // of both is not in the middle.
                    let free = wide - before - after;
                    if free > 0.0 && (0.48 * wide <= before || 0.52 * wide <= after) {
                        uv[along] = from + (before + 0.48 * free) / slope;
                    }
                    if half > 0.0 {
                        found.push((half, uv));
                    }
                }
            }
        }
        found.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut spots: Vec<(Uv, f64)> = found
            .into_iter()
            .map(|(_, uv)| uv)
            .filter_map(|uv| Some((uv, self.clear(uv, &vec![0.0; self.walks.len()])?)))
            .filter(|(_, (holds, _))| *holds)
            .map(|(uv, (_, room))| (uv, room))
            .take(MOST)
            .collect();
        spots.sort_by(|a, b| b.1.total_cmp(&a.1));
        spots.into_iter().map(|(uv, _)| uv).collect()
    }

    /// Whether none of the face is over a rectangle of the parameters.
    pub(crate) fn misses(&self, rect: [[f64; 2]; 2]) -> bool {
        let middle = rect.map(|[low, high]| 0.5 * (low + high));
        let half = rect.map(|[low, high]| 0.5 * (high - low));
        for own in self.walks.iter().map(|walk| &walk.outline) {
            let [first, second] = self.turns_into(middle, &own.rect, half);
            for i in first {
                for k in second.clone() {
                    let at = self.turned(middle, [i, k]);
                    let near = |pair: &[Uv], bow: &Uv| {
                        (0..2).all(|a| {
                            let (low, high) =
                                (pair[0][a].min(pair[1][a]), pair[0][a].max(pair[1][a]));
                            let room = half[a] + bow[a];
                            low <= at[a] + room && high >= at[a] - room
                        })
                    };
                    if own.sides().any(|(p, b)| near(p, b)) {
                        return false;
                    }
                }
            }
        }
        !self.holds(middle)
    }

    /// Whether the side its parameters give is the one that looks out.
    pub(crate) fn looks_along(&self) -> bool {
        self.along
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
        if matches!(self.main, Main::Closed) {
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
        let mut outline = Outline::default();
        for (index, side) in sides.iter().enumerate() {
            let (first, start) = (nodes.len(), outline.places.len());
            if !self.run((index, side), &mut nodes, &mut outline, dec)? {
                return Ok(Err("an edge has no place on it"));
            }
            // Whole turns, so that the side starts where the last one ended.
            let places = &mut outline.places;
            let shift = match start.checked_sub(1).map(|last| places[last]) {
                Some(last) => self.turn_to([places[start - 2], last], places[start], same),
                None => [0.0; 2],
            };
            for node in &mut nodes[first..] {
                node.uv = [node.uv[0] + shift[0], node.uv[1] + shift[1]];
            }
            for uv in &mut places[start..] {
                *uv = [uv[0] + shift[0], uv[1] + shift[1]];
            }
            // What the last side did not reach: a whole side of the parameters
            // that is one point, or a gap inside the tolerance.
            if start > 0 {
                straight(places[start - 1], places[start], &mut nodes);
            }
        }
        let (Some(first), Some(last)) = (
            outline.places.first().copied(),
            outline.places.last().copied(),
        ) else {
            return Ok(Err("a loop is empty"));
        };
        let shift = self.turn_to(
            [outline.places[outline.places.len() - 2], last],
            first,
            same,
        );
        let end = [first[0] + shift[0], first[1] + shift[1]];
        straight(last, end, &mut nodes);
        outline.go(end, [0.0; 2], None);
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
    fn turn_to(&self, [before, last]: [Uv; 2], next: Uv, same: f64) -> Uv {
        let periods = self.surface.periods();
        std::array::from_fn(|i| {
            let Some(period) = periods[i] else { return 0.0 };
            // It came from below to a pole that is a high side.
            let side = self.surface.at_pole(&self.poles, 1 - i, last, before, same);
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

    /// The place at a parameter of an edge, and how it moves with it: the copy's
    /// own, or the foot's, whose move is that of the curve along the surface.
    /// `None` where no foot is found.
    fn foot(
        &self,
        side: &Side<'_>,
        t: f64,
        seed: Option<Uv>,
        pay: impl FnMut() -> bool,
    ) -> Option<[Uv; 2]> {
        if let Some(trace) = &side.trace {
            return Some(trace.at(t));
        }
        let [p, d, _] = side.curve.jet(t);
        let found = self.surface.nearest([[0.0; 2]; 2], p, seed, pay)?;
        // At a pole only the second parameter moves.
        let [_, dv] = found.at.d;
        let up = dot(dv, dv);
        let way = carried_along(found.at.d, d)
            .unwrap_or([0.0, if up > 0.0 { dot(d, dv) / up } else { 0.0 }]);
        Some([found.at.uv, way])
    }

    /// One side of a loop: its nodes and the places it passes. `false` where a
    /// foot was not found.
    fn run(
        &self,
        (index, side): (usize, &Side<'_>),
        nodes: &mut Vec<Node>,
        outline: &mut Outline,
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
        // The first foot has no turn to follow and keeps its own.
        let mut seed = None;
        let mut place = |t: f64| -> Option<[Uv; 2]> {
            let found = self.foot(side, t, seed, || dec.check_deadline_if_set().is_ok())?;
            seed = Some(found[0]);
            Some(found)
        };
        // Each place, with the straight side that leads to it.
        let mut last: Option<(f64, Uv)> = None;
        let mut pass = |t: f64| -> Option<[Uv; 2]> {
            let middle = match last {
                Some((before, _)) => Some(place(before + (t - before) * 0.5)?[0]),
                None => None,
            };
            let [uv, d] = place(t)?;
            match (last, middle) {
                (Some((before, from)), Some(middle)) => {
                    outline.go(uv, bowed(from, middle, uv), Some((index, [before, t])));
                }
                // The straight way over from the side before, if there is one.
                _ if !outline.places.is_empty() => outline.go(uv, [0.0; 2], None),
                _ => outline.places.push(uv),
            }
            last = Some((t, uv));
            Some([uv, d])
        };
        for part in breaks.windows(2) {
            let (middle, half) = (0.5 * (part[0] + part[1]), 0.5 * (part[1] - part[0]));
            if pass(part[0]).is_none() {
                return Ok(false);
            }
            for (x, weight) in GAUSS {
                let Some([uv, d]) = pass(middle + half * x) else {
                    return Ok(false);
                };
                nodes.push(Node {
                    uv,
                    d,
                    weight: weight * half,
                });
            }
        }
        if pass(breaks[breaks.len() - 1]).is_none() {
            return Ok(false);
        }
        Ok(true)
    }
}

/// A straight stretch of an outline and the sides it is made of.
struct Stretch {
    ends: [Uv; 2],
    sides: std::ops::Range<usize>,
}

/// The sides of an outline, with those that go straight on after each other as one:
/// two edges that cross halfway cross where each has a place of its outline.
fn stretches(own: &Outline) -> Vec<Stretch> {
    let mut out: Vec<Stretch> = Vec::new();
    for (k, pair) in own.places.windows(2).enumerate() {
        let way = |[a, b]: [Uv; 2]| [b[0] - a[0], b[1] - a[1]];
        let to = way([pair[0], pair[1]]);
        if let Some(last) = out.last_mut() {
            let from = way(last.ends);
            let size = from[0].hypot(from[1]) * to[0].hypot(to[1]);
            let (turn, on) = (
                from[0] * to[1] - from[1] * to[0],
                from[0] * to[0] + from[1] * to[1],
            );
            if turn.abs() <= 1e-12 * size && on >= 0.0 {
                last.ends[1] = pair[1];
                last.sides.end = k + 1;
                continue;
            }
        }
        out.push(Stretch {
            ends: [pair[0], pair[1]],
            sides: k..k + 1,
        });
    }
    out
}

/// The sides of outlines that cross another side, by outline.
fn crossing(drawn: &Outlines<'_>) -> Sides {
    let turn = |a: Uv, b: Uv, c: Uv| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let cross = |[a, b]: [Uv; 2], [c, d]: [Uv; 2]| {
        turn(a, b, c) * turn(a, b, d) < 0.0 && turn(c, d, a) * turn(c, d, b) < 0.0
    };
    let meet = |a: &[[f64; 2]; 2], b: &[[f64; 2]; 2]| {
        (0..2).all(|i| a[i][0] <= b[i][1] && b[i][0] <= a[i][1])
    };
    let own: Vec<Vec<Stretch>> = drawn.iter().map(|own| stretches(own)).collect();
    // The rectangles of so many stretches after each other.
    let runs: Vec<Vec<[[f64; 2]; 2]>> = own
        .iter()
        .map(|own| {
            let runs = own.chunks(RUN);
            runs.map(|run| held(&run.iter().flat_map(|s| s.ends).collect::<Vec<_>>()))
                .collect()
        })
        .collect();
    let mut found = vec![Vec::new(); drawn.len()];
    for i in 0..drawn.len() {
        for k in i..drawn.len() {
            for (m, a) in runs[i].iter().enumerate() {
                let from = if i == k { m } else { 0 };
                for (n, b) in runs[k].iter().enumerate().skip(from) {
                    if !meet(a, b) {
                        continue;
                    }
                    for (s, one) in own[i].iter().enumerate().skip(m * RUN).take(RUN) {
                        for (t, two) in own[k].iter().enumerate().skip(n * RUN).take(RUN) {
                            if (i != k || t > s) && cross(one.ends, two.ends) {
                                found[i].extend(one.sides.clone());
                                found[k].extend(two.sides.clone());
                            }
                        }
                    }
                }
            }
        }
    }
    let found = found.into_iter().enumerate();
    found
        .filter(|(_, sides)| !sides.is_empty())
        .map(|(index, mut sides)| {
            sides.sort_unstable();
            sides.dedup();
            (index, sides)
        })
        .collect()
}

/// How far a loop may leave the straight side between two places, by where it is half
/// way.
fn bowed(from: Uv, middle: Uv, to: Uv) -> Uv {
    [0, 1].map(|i| 1.5 * (middle[i] - 0.5 * (from[i] + to[i])).abs())
}

/// The rectangle that holds some places.
fn held(places: &[Uv]) -> [[f64; 2]; 2] {
    [0, 1].map(|i| {
        places
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], uv| {
                [low.min(uv[i]), high.max(uv[i])]
            })
    })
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
