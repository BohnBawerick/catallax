//! Whether part of a face's surface lies in the face.
//!
//! The face's edges are laid out in the surface's chart. A part that no edge
//! enters is wholly in the face or wholly out of it, and the edges crossed on
//! the way from one of its places to a place known to be in, or known to be out,
//! tell which.
//!
//! A piece often ends where the face ends, and rounding hides on which side. So
//! the question is asked for the part without a rim that is far thinner than a
//! part is ever made. What lies in the rim of a part that is out has an edge
//! within the rim's width of it, and edges are searched on their own, so the
//! search loses no more than that width ([`Edges::slack`]).

use super::carrier::{Carrier, Range, Shape};
use super::cell::{Cell, work};
use catallax_numbers::{Decider, Interval};
use std::{
    cell::{Cell as Flag, OnceCell},
    f64::consts::TAU,
    rc::Rc,
};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Where {
    In,
    /// In the face, but for a rim too thin to tell from an edge beside it.
    Nearly,
    Out,
    /// An edge may run through the part.
    Across,
}

/// A place whose side is known.
#[derive(Clone, Copy)]
pub(super) enum Known {
    /// Far along the second coordinate everything is out of the face.
    FarOut,
    /// The second coordinate ends at a place in the face.
    EndIn,
    /// This place is in the face.
    In([f64; 2]),
}

pub(super) enum Trim {
    /// The face is the whole surface, but for a rim of at most this width.
    Whole(f64),
    /// Nothing here can place a point on the surface.
    Unknown,
    Edges(Box<Edges>),
}

/// Part of a chart: the box that holds it and, in a flat chart, places whose
/// hull does.
struct Part {
    held: [Range; 2],
    flat: Option<Vec<[Interval; 2]>>,
}

/// Part of an edge with its place in the chart. Its halves are kept, since one
/// question after another goes down the same edges.
struct Piece {
    cell: Cell,
    part: Part,
    halves: OnceCell<Option<[Rc<Piece>; 2]>>,
}

/// Whether a line parts an edge's hull from a part of the chart, where the edge
/// may enter the part by a rim's width. The lines along the steps of either row
/// of places are tried.
///
/// Across its own direction a straight part has no width, so it has no rim there
/// either. An edge that crosses it may be cut in two just at the crossing, and
/// then each half only touches the part.
fn parted(edge: &[[Interval; 2]], part: &[[Interval; 2]], rim: [f64; 2]) -> bool {
    let point = |x: f64| Interval::point(x).unwrap_or_else(Interval::entire);
    let steps = |row: &[[Interval; 2]]| -> Vec<[f64; 2]> {
        (0..row.len())
            .map(|i| {
                let (p, q) = (&row[i], &row[(i + 1) % row.len()]);
                [p[1].mid() - q[1].mid(), q[0].mid() - p[0].mid()]
            })
            .collect()
    };
    steps(edge).into_iter().chain(steps(part)).any(|way| {
        let range = |row: &[[Interval; 2]]| {
            row.iter()
                .map(|p| p[0] * point(way[0]) + p[1] * point(way[1]))
                .fold([f64::INFINITY, f64::NEG_INFINITY], |r, x| {
                    [r[0].min(x.lo()), r[1].max(x.hi())]
                })
        };
        let (x, y) = (range(edge), range(part));
        let lap = rim[0] * way[0].abs() + rim[1] * way[1].abs();
        let lap = if y[1] - y[0] > 4.0 * lap { lap } else { 0.0 };
        (y[0] - x[1]).max(x[0] - y[1]) > -lap
    })
}

pub(super) struct Edges {
    chart: Carrier,
    pieces: Vec<Rc<Piece>>,
    /// Halves kept so far.
    kept: Flag<usize>,
    known: Known,
    /// The rim's width in the chart, and at most in space.
    rim: [f64; 2],
    width: f64,
    /// Whether a part was put out of the face but for its rim.
    trimmed: Flag<bool>,
}

/// Pieces that one question may look at.
const LOOKS: usize = 600;
/// Halves of the edges of one face that are kept.
const KEPT: usize = 40_000;

/// The moves by whole turns that may bring one range onto another.
fn turns(periodic: bool, a: &Range, b: &Range) -> std::ops::RangeInclusive<i64> {
    if !periodic || !(a[0].is_finite() && b[0].is_finite()) {
        return 0..=0;
    }
    (((b[0] - a[1]) / TAU).ceil() as i64)..=(((b[1] - a[0]) / TAU).floor() as i64)
}

fn meets(periodic: bool, a: &Range, b: &Range) -> bool {
    if periodic {
        !turns(true, a, b).is_empty()
    } else {
        a[0] <= b[1] && b[0] <= a[1]
    }
}

impl Part {
    fn of(chart: &Carrier, cell: &Cell) -> Self {
        Self {
            held: chart.cover(cell),
            flat: chart.flat(cell),
        }
    }

    /// A box in the same kind of chart as another part.
    fn like(&self, held: [Range; 2]) -> Self {
        let point = |x: f64| Interval::point(x).unwrap_or_else(Interval::entire);
        let [[a, b], [c, d]] = held.map(|r| r.map(point));
        Self {
            held,
            flat: self
                .flat
                .as_ref()
                .map(|_| vec![[a, c], [b, c], [b, d], [a, d]]),
        }
    }

    /// Some places inside the part.
    fn inner(&self) -> Vec<[f64; 2]> {
        const SHARES: [f64; 5] = [0.5, 0.382, 0.645, 0.271, 0.733];
        if let Some(row) = &self.flat {
            let n = row.len() as f64;
            let sum = row
                .iter()
                .fold([0.0; 2], |s, p| [s[0] + p[0].mid(), s[1] + p[1].mid()]);
            let mid = sum.map(|x| x / n);
            return SHARES
                .iter()
                .enumerate()
                .map(|(i, share)| {
                    let to = &row[i % row.len()];
                    let share = (share - 0.5).abs();
                    [0, 1].map(|k| mid[k] + (to[k].mid() - mid[k]) * share)
                })
                .collect();
        }
        SHARES
            .iter()
            .map(|&share| {
                let at = [share, 1.0 - share];
                [0, 1].map(|k| self.held[k][0] + (self.held[k][1] - self.held[k][0]) * at[k])
            })
            .collect()
    }
}

impl Piece {
    fn of(chart: &Carrier, cell: Cell) -> Self {
        Self {
            part: Part::of(chart, &cell),
            cell,
            halves: OnceCell::new(),
        }
    }
}

impl Edges {
    pub(super) fn new(chart: Carrier, edges: &[Cell], known: Known) -> Self {
        let pieces = edges
            .iter()
            .map(|cell| Rc::new(Piece::of(&chart, cell.clone())))
            .collect();
        let (rim, width) = chart.rim(edges);
        Self {
            chart,
            pieces,
            kept: Flag::new(0),
            known,
            rim,
            width,
            trimmed: Flag::new(false),
        }
    }

    /// How much nearer than the search says a place of the face may be.
    pub(super) fn slack(&self) -> f64 {
        if self.trimmed.get() { self.width } else { 0.0 }
    }
    pub(super) fn width(&self) -> f64 {
        self.width
    }

    /// The range of the second chart coordinate over the boundary.
    pub(super) fn rise(&self) -> Option<Range> {
        self.pieces
            .iter()
            .map(|piece| piece.part.held[1])
            .reduce(|a, b| [a[0].min(b[0]), a[1].max(b[1])])
            .filter(|r| r[0].is_finite() && r[1].is_finite())
    }

    /// Whether the face goes on from its least edge down to the tip of the cone
    /// it lies on. A tip has no edge, so the edges' own range says nothing of it.
    /// Nothing where no way to an edge is clear enough to tell.
    pub(super) fn holds_tip(&self, dec: &Decider) -> Option<bool> {
        let lowest = self.rise()?[0];
        if lowest <= 0.0 {
            return Some(true);
        }
        [0.123, 1.234, 2.345, 3.456, 4.567, 5.678]
            .iter()
            .find_map(|&turn| self.holds([turn, lowest / 2.0], dec))
    }

    fn split(&self, piece: &Piece, dec: &Decider) -> Option<[Rc<Piece>; 2]> {
        let cut = || {
            let halves = piece.cell.halves(0, dec)?;
            Some(halves.map(|cell| Rc::new(Piece::of(&self.chart, cell))))
        };
        if piece.halves.get().is_none() {
            if self.kept.get() >= KEPT {
                return cut();
            }
            self.kept.set(self.kept.get() + 2);
        }
        piece.halves.get_or_init(cut).clone()
    }

    /// Whether no edge enters a part of the chart by more than a rim's width.
    /// False where one runs through it or too close to tell.
    fn free(&self, part: &Part, rim: [f64; 2], dec: &Decider) -> bool {
        let periodic = self.chart.periodic();
        let inner = [0, 1].map(|k| {
            let [lo, hi] = [part.held[k][0] + rim[k], part.held[k][1] - rim[k]];
            if lo < hi { [lo, hi] } else { part.held[k] }
        });
        let enters = |piece: &Piece| {
            (0..2).all(|k| meets(periodic[k], &piece.part.held[k], &inner[k]))
                && match (&piece.part.flat, &part.flat) {
                    (Some(a), Some(b)) => !parted(a, b, rim),
                    _ => true,
                }
        };
        let wide = |r: &[Range; 2]| (r[0][1] - r[0][0]).max(r[1][1] - r[1][0]);
        let small = (wide(&inner) / 16.0).max(1e-14);
        let mut looks = 0;
        let mut open = Vec::new();
        work(self.pieces.len() / 4 + 2);
        for piece in self.pieces.iter().filter(|piece| enters(piece)) {
            let Some(halves) = self.split(piece, dec) else {
                return false;
            };
            open.extend(halves);
        }
        while let Some(piece) = open.pop() {
            if !enters(&piece) {
                continue;
            }
            looks += 1;
            work(4);
            if looks > LOOKS || wide(&piece.part.held) <= small {
                return false;
            }
            let Some(halves) = self.split(&piece, dec) else {
                return false;
            };
            open.extend(halves);
        }
        true
    }

    /// How many edges are crossed from a place along one coordinate, up to a
    /// length or without end. Nothing where an end of an edge lies on the way.
    fn crossed(&self, from: [f64; 2], along: usize, far: f64, dec: &Decider) -> Option<usize> {
        let periodic = self.chart.periodic();
        let across = 1 - along;
        let mut count = 0;
        let mut looks = 0;
        let mut open: Vec<Rc<Piece>> = Vec::new();
        let start = [from[across]; 2];
        let way = [from[along], from[along] + far];
        let mut look = |piece: &Piece, open: &mut Vec<Rc<Piece>>| -> Option<()> {
            if !meets(periodic[across], &piece.part.held[across], &start)
                || !meets(periodic[along], &piece.part.held[along], &way)
            {
                return Some(());
            }
            looks += 1;
            if looks > LOOKS {
                return None;
            }
            let narrow = piece.part.held[across][1] - piece.part.held[across][0] < TAU / 2.0
                || !periodic[across];
            let mut inside = 0;
            let mut whole = narrow;
            for k in turns(periodic[along], &piece.part.held[along], &way) {
                let by = k as f64 * TAU;
                let [lo, hi] = piece.part.held[along].map(|x| x + by);
                if lo > way[0] && hi < way[1] {
                    inside += 1;
                } else {
                    whole = false;
                }
            }
            if whole {
                // The piece passes the way as its ends do.
                let sides = piece.cell.ends().map(|end| {
                    let held = self.chart.cover(&Cell::Net(super::cell::Net::single(end)))[across];
                    let mid = (held[0] + held[1]) / 2.0 - from[across];
                    let turns = if periodic[across] {
                        (mid / TAU).round() * TAU
                    } else {
                        0.0
                    };
                    let (lo, hi) = (
                        held[0] - from[across] - turns,
                        held[1] - from[across] - turns,
                    );
                    if lo > 0.0 {
                        Some(true)
                    } else if hi < 0.0 {
                        Some(false)
                    } else {
                        None
                    }
                });
                let [Some(a), Some(b)] = sides else {
                    return None;
                };
                count += if a == b { 0 } else { inside };
                return Some(());
            }
            open.extend(self.split(piece, dec)?);
            Some(())
        };
        for piece in &self.pieces {
            look(piece, &mut open)?;
        }
        while let Some(piece) = open.pop() {
            look(&piece, &mut open)?;
        }
        Some(count)
    }

    /// Whether a place off every edge is in the face.
    fn holds(&self, at: [f64; 2], dec: &Decider) -> Option<bool> {
        Some(match self.known {
            Known::FarOut => self.crossed(at, 1, f64::INFINITY, dec)? % 2 == 1,
            Known::EndIn => self.crossed(at, 1, f64::INFINITY, dec)? % 2 == 0,
            Known::In(place) => {
                let periodic = self.chart.periodic();
                let step = |k: usize| {
                    let way = place[k] - at[k];
                    if periodic[k] {
                        way.rem_euclid(TAU)
                    } else {
                        way
                    }
                };
                // A straight coordinate may have to be walked backwards.
                let walk = |from: [f64; 2], k: usize| {
                    let far = step(k);
                    if far >= 0.0 {
                        self.crossed(from, k, far, dec)
                    } else {
                        let mut from = from;
                        from[k] += far;
                        self.crossed(from, k, -far, dec)
                    }
                };
                let first = walk(at, 1)?;
                let second = walk([at[0], place[1]], 0)?;
                (first + second) % 2 == 0
            }
        })
    }

    fn locate(&self, part: &Part, dec: &Decider) -> Where {
        const NONE: [f64; 2] = [0.0; 2];
        if part.held.iter().flatten().any(|x| !x.is_finite()) || !self.free(part, self.rim, dec) {
            return Where::Across;
        }
        let sure = self.free(part, NONE, dec);
        // Any place of the part serves that is off every edge. Several are
        // tried, because the way from one may run through a corner of the face.
        let place = |part: &Part, sure: bool| {
            part.inner().into_iter().find_map(|at| {
                let spot = part.like(at.map(|x| [x, x]));
                (sure || self.free(&spot, NONE, dec))
                    .then(|| self.holds(at, dec))
                    .flatten()
            })
        };
        let mut found = place(part, sure);
        // A small part that lines up with a corner is moved within a clear box
        // round it.
        let mut room = 0.125;
        while sure && found.is_none() && room > 1e-9 {
            let wide = part.like(part.held.map(|[lo, hi]| [lo - room, hi + room]));
            if self.free(&wide, NONE, dec) {
                found = place(&wide, true);
            }
            room /= 4.0;
        }
        match found {
            Some(true) if sure => Where::In,
            Some(true) => Where::Nearly,
            Some(false) => {
                if !sure {
                    self.trimmed.set(true);
                }
                Where::Out
            }
            None => Where::Across,
        }
    }
}

impl Trim {
    /// Where a piece of the surface lies, or the nearest places of the surface
    /// to a piece off it.
    pub(super) fn locate(&self, cell: &Cell, dec: &Decider) -> Where {
        match self {
            Self::Whole(_) => Where::In,
            Self::Unknown => Where::Across,
            Self::Edges(edges) => {
                let part = Part::of(&edges.chart, cell);
                // The nearest place of a cone to what lies behind its tip is
                // the tip.
                if matches!(edges.chart.shape, Shape::Cone(..)) && part.held[1][0] < 0.0 {
                    return if part.held[1][1] < 0.0 {
                        Where::Out
                    } else {
                        Where::Across
                    };
                }
                edges.locate(&part, dec)
            }
        }
    }
}
