//! A face in the parameters of its surface, described once.
//!
//! The loops say what the face is: it lies on their left as seen from outside.
//! On a surface that repeats, or closes at a point, that needs more than the
//! places the loops pass. A loop can be drawn on any turn, it can go round, the
//! face can go on to a pole that has no edge, and on a closed surface it can be
//! everything but what its loops go round. All of it is settled here, and
//! whoever measures the face, boxes it or asks for a place inside reads it from
//! the one [`Region`].

use std::cell::OnceCell;

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::vector::{cross, dot, length, sub};
use catallax_shapes::binary64::{CurveForm, SurfaceForm, carried_along, next_pole};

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
    /// How far the loop may leave each of those sides, in each parameter.
    bows: Vec<Uv>,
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

/// Whole turns that a loop can take, as the edges of a long thread do.
const MOST_TURNS: f64 = 4096.0;

/// How many straight sides stand for the way between two places, where one is not
/// enough.
const FINER: [u32; 3] = [8, 64, 512];

/// The outlines of all loops as somebody reads them.
type Outlines<'a> = (&'a [Walk], &'a [[[f64; 2]; 2]]);

/// The outlines of all loops, and the rectangle each lies in.
struct Drawn {
    walks: Vec<Walk>,
    boxes: Vec<[[f64; 2]; 2]>,
}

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
    /// The rectangle that each loop lies in.
    boxes: Vec<[[f64; 2]; 2]>,
    /// Where each parameter makes the surface one point.
    poles: [Vec<f64>; 2],
    /// The rectangle it lies in.
    pub rect: [[f64; 2]; 2],
    /// How many equal steps each smooth piece is summed in, each way.
    steps: u32,
    /// Two places nearer than this are one.
    same: f64,
    /// The loops as they were given, for finer outlines.
    loops: Vec<Vec<Side<'a>>>,
    /// The outlines with more straight sides, drawn once a place is too near to
    /// the ones before to be judged by them.
    finer: [OnceCell<Option<Drawn>>; FINER.len()],
    spots: OnceCell<Vec<Uv>>,
}

/// Why a face has no reading.
pub(crate) type Unread = &'static str;

impl<'a> Region<'a> {
    /// Reads a face from its loops. `along` is whether its outward side is the
    /// one the parameters give, and two places nearer than `same` are one. Each
    /// smooth piece is summed in so many `steps`.
    pub(crate) fn new(
        surface: &'a SurfaceForm,
        along: bool,
        loops: Vec<Vec<Side<'a>>>,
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
            boxes: Vec::new(),
            poles: surface.poles(same),
            rect: [[0.0; 2]; 2],
            steps,
            same,
            loops,
            finer: Default::default(),
            spots: OnceCell::new(),
        };
        for index in 0..out.loops.len() {
            match out.walk(&out.loops[index], (same, 1), dec)? {
                Ok(walk) => out.walks.push(walk),
                Err(why) => return Ok(Err(why)),
            }
        }
        dec.charge_work(1)?;
        Ok(out.settle(same).map(|()| {
            out.boxes = out.walks.iter().map(|walk| held(&walk.outline)).collect();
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
                self.end = Some(end.ok_or(match limits[inner] {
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

    /// The outlines at a level: those the face was read by, and then finer ones.
    fn drawn(&self, level: usize) -> Option<Outlines<'_>> {
        let Some(before) = level.checked_sub(1) else {
            return Some((&self.walks, &self.boxes));
        };
        let drawn = self.finer.get(before)?.get_or_init(|| {
            let mut dec = Decider::default();
            let mut walks = Vec::with_capacity(self.walks.len());
            for (sides, read) in self.loops.iter().zip(&self.walks) {
                let mut walk = self
                    .walk(sides, (self.same, FINER[before]), &mut dec)
                    .ok()?
                    .ok()?;
                // On the turn where the face was put.
                for axis in 0..2 {
                    walk.shift(axis, read.outline[0][axis] - walk.outline[0][axis]);
                }
                walks.push(walk);
            }
            let boxes = walks.iter().map(|walk| held(&walk.outline)).collect();
            Some(Drawn { walks, boxes })
        });
        let drawn = drawn.as_ref()?;
        Some((&drawn.walks, &drawn.boxes))
    }

    /// Whether a place is in the face, drawn on any turn of its surface.
    pub(crate) fn holds(&self, uv: Uv) -> bool {
        self.holds_by((&self.walks, &self.boxes), uv)
    }

    fn holds_by(&self, drawn: Outlines<'_>, uv: Uv) -> bool {
        let inner = 1 - self.over;
        let own = match &self.main {
            Main::Closed => true,
            Main::Around(loops) => {
                loops
                    .iter()
                    .filter(|&&i| self.encloses(drawn, i, uv))
                    .count()
                    % 2
                    == 1
            }
            Main::Round(loops) => match self.surface.periods()[inner] {
                None => self.between(drawn.0, loops, uv),
                Some(period) => {
                    let [low, high] = self.rect[inner];
                    let slack = 1e-9 * period;
                    let from = ((low - slack - uv[inner]) / period).ceil() as i64;
                    let to = ((high + slack - uv[inner]) / period).floor() as i64;
                    (from..=to.min(from + 4)).any(|k| {
                        let mut uv = uv;
                        uv[inner] += k as f64 * period;
                        self.between(drawn.0, loops, uv)
                    })
                }
            },
        };
        let main = self.main.loops();
        own && !(0..self.walks.len()).any(|i| !main.contains(&i) && self.encloses(drawn, i, uv))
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
    fn encloses(&self, (walks, boxes): Outlines<'_>, walk: usize, uv: Uv) -> bool {
        let [first, second] = self.turns_into(uv, &boxes[walk], [0.0; 2]);
        first.into_iter().any(|i| {
            second.clone().any(|k| {
                let at = self.turned(uv, [i, k]);
                walks[walk]
                    .outline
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
    fn between(&self, walks: &[Walk], loops: &[usize], uv: Uv) -> bool {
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
            for pair in walks[walk].outline.windows(2) {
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
    /// loop than `room` millimetres. A place too near to the straight sides that
    /// stand for a loop is judged by finer ones.
    pub(crate) fn place(&self, uv: Uv, room: f64) -> Option<bool> {
        self.clear(uv, room).map(|(holds, _)| holds)
    }

    /// Whether a place is in the face and how far from its loops, by the first
    /// outlines that it is clear of.
    fn clear(&self, uv: Uv, room: f64) -> Option<(bool, f64)> {
        for level in 0..=FINER.len() {
            let drawn = self.drawn(level)?;
            let [least, most] = self.room(drawn, uv, room);
            if least > room {
                return Some((self.holds_by(drawn, uv), least));
            }
            if most <= room {
                return None;
            }
        }
        None
    }

    /// How far a place is from the loops at the least and at the most, in
    /// millimetres as the surface lies there: the straight sides leave a little
    /// out. Once the most is no more than `enough` the search stops.
    fn room(&self, (walks, boxes): Outlines<'_>, uv: Uv, enough: f64) -> [f64; 2] {
        let [du, dv] = self.surface.jet(uv).d;
        let (wide, high) = (length(du), length(dv));
        let across = length(cross(du, dv));
        if across.is_nan() || across <= 0.0 {
            let room = if walks.is_empty() { f64::INFINITY } else { 0.0 };
            return [room; 2];
        }
        // Both parameters in millimetres on the plane that touches there.
        let lean = dot(du, dv) / wide;
        let flat = |step: Uv| [wide * step[0] + lean * step[1], across / wide * step[1]];
        // No step this long in one parameter is shorter in space.
        let least = [across / high, across / wide];
        let (mut best, mut most) = (f64::INFINITY, f64::INFINITY);
        for (walk, own) in walks.iter().zip(boxes) {
            // The nearest turns, for a search without a bound yet.
            let near = [0, 1].map(|axis| {
                let period = self.surface.periods()[axis];
                let wide = own[axis][1] - own[axis][0];
                (best / least[axis]).min(period.map_or(f64::INFINITY, |p| 0.5 * p + wide))
            });
            let [first, second] = self.turns_into(uv, own, near);
            for i in first {
                for k in second.clone() {
                    let at = self.turned(uv, [i, k]);
                    let away = [0, 1]
                        .map(|a| (own[a][0] - at[a]).max(at[a] - own[a][1]).max(0.0) * least[a]);
                    if away[0].max(away[1]) >= best {
                        continue;
                    }
                    for (pair, bow) in walk.outline.windows(2).zip(&walk.bows) {
                        let [a, b] = [pair[0], pair[1]].map(|p| flat([p[0] - at[0], p[1] - at[1]]));
                        let way = [b[0] - a[0], b[1] - a[1]];
                        let size = way[0] * way[0] + way[1] * way[1];
                        let share = if size > 0.0 {
                            (-(a[0] * way[0] + a[1] * way[1]) / size).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        let off = (a[0] + share * way[0]).hypot(a[1] + share * way[1]);
                        let bow = wide * bow[0] + high * bow[1];
                        (best, most) = (best.min(off - bow), most.min(off + bow));
                        if most <= enough {
                            return [best, most];
                        }
                    }
                }
            }
        }
        [best, most]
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
                let mut cuts = self.rect[along].to_vec();
                for (walk, own) in self.walks.iter().zip(&self.boxes) {
                    let turns = match periods[across] {
                        Some(p) => {
                            ((own[across][0] - x) / p).ceil() as i64
                                ..=((own[across][1] - x) / p).floor() as i64
                        }
                        None => 0..=0,
                    };
                    for turn in turns.take(MOST_TURNS as usize) {
                        let x = x + turn as f64 * periods[across].unwrap_or(0.0);
                        for pair in walk.outline.windows(2) {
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
                                            .map(|k| y + k as f64 * p),
                                    );
                                }
                                None => cuts.push(y),
                            }
                        }
                    }
                }
                cuts.sort_by(f64::total_cmp);
                for pair in cuts.windows(2) {
                    let mut uv = [x; 2];
                    // Off the middle, where a symmetric surface has its seams.
                    uv[along] = pair[0] + 0.48 * (pair[1] - pair[0]);
                    let slope = length(self.surface.jet(uv).d[along]);
                    let half = 0.5 * (pair[1] - pair[0]) * slope;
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
            .filter_map(|uv| Some((uv, self.clear(uv, 0.0)?)))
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
        for (walk, own) in self.walks.iter().zip(&self.boxes) {
            let [first, second] = self.turns_into(middle, own, half);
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
                    if walk
                        .outline
                        .windows(2)
                        .zip(&walk.bows)
                        .any(|(p, b)| near(p, b))
                    {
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
        (same, fine): (f64, u32),
        dec: &mut Decider,
    ) -> Result<Result<Walk, Unread>, Refusal> {
        let periods = self.surface.periods();
        let mut nodes: Vec<Node> = Vec::new();
        let mut outline: Vec<Uv> = Vec::new();
        let mut bows: Vec<Uv> = Vec::new();
        for side in sides {
            let (first, start) = (nodes.len(), outline.len());
            if start > 0 {
                // The straight way over to the next side.
                bows.push([0.0; 2]);
            }
            if !self.run(side, fine, &mut nodes, (&mut outline, &mut bows), dec)? {
                return Ok(Err("an edge has no place on it"));
            }
            // Whole turns, so that the side starts where the last one ended.
            let shift = match start.checked_sub(1).map(|last| outline[last]) {
                Some(last) => self.turn_to([outline[start - 2], last], outline[start], same),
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
        let shift = self.turn_to([outline[outline.len() - 2], last], first, same);
        let end = [first[0] + shift[0], first[1] + shift[1]];
        straight(last, end, &mut nodes);
        outline.push(end);
        bows.push([0.0; 2]);
        let turns = [0, 1]
            .map(|i| periods[i].map_or(0, |period| ((end[i] - first[i]) / period).round() as i64));
        Ok(Ok(Walk {
            nodes,
            outline,
            bows,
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
            let other = 1 - i;
            let side = self.poles[other].iter().find_map(|pole| {
                let turns = periods[other].map_or(0.0, |p| ((last[other] - pole) / p).round() * p);
                let mut uv = last;
                uv[other] = pole + turns;
                let at = self.surface.point(uv);
                // It came from below to a pole that is a high side.
                (length(sub(at, self.surface.point(last))) <= same)
                    .then_some(before[other] < uv[other])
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
        fine: u32,
        nodes: &mut Vec<Node>,
        (outline, bows): (&mut Vec<Uv>, &mut Vec<Uv>),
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
        // Each place, the outline on the way to it, and how far that leaves its
        // straight sides.
        let sides = f64::from(fine);
        let mut last: Option<(f64, Uv)> = None;
        let mut pass = |t: f64| -> Option<[Uv; 2]> {
            let Some((before, _)) = last else {
                let [uv, d] = place(t)?;
                last = Some((t, uv));
                outline.push(uv);
                return Some([uv, d]);
            };
            let mut found = None;
            for k in 0..fine {
                let at = |share: f64| before + (t - before) * share / sides;
                let to = if k + 1 == fine {
                    t
                } else {
                    at(f64::from(k + 1))
                };
                let (_, from) = last?;
                let [middle, _] = place(at(f64::from(k) + 0.5))?;
                let [uv, d] = place(to)?;
                bows.push([0, 1].map(|i| 1.5 * (middle[i] - 0.5 * (from[i] + uv[i])).abs()));
                outline.push(uv);
                last = Some((to, uv));
                found = Some([uv, d]);
            }
            found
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
