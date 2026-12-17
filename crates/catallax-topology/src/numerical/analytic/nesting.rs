//! Proved nesting for planar boundaries of lines and finite circular arcs.
//!
//! An eligible boundary is read as a closed curve: each trim's edge between
//! its own ends, evaluated from the edge, joined end to start by short
//! bridges. Declared trim ends are not points of this curve; the sampled
//! polygon, which is checked first, uses them. A hole lies inside the outer
//! loop, or outside another hole, when the two curves are proved apart and
//! a point of the hole is proved on the right side. A point of the hole
//! proved on the wrong side, or a proved crossing, refuses the face as an
//! invalid trim. The pieces of one loop that share no end must also be
//! proved apart. A decision that stays open at the caller's precision cap
//! refuses as `numerical.trim-unresolved`, never as an invalid trim; a
//! spent allowance or a passed deadline keeps its own code. See
//! `docs/evidence/numerical-finite-arc-nesting.md`.

use super::*;
use catallax_numbers::NotExact;
use catallax_shapes::Plane;

mod carrier;
mod cell;
mod hull;

use carrier::{Chart, Clear, Conic, Decided, Pair};
use cell::{Angles, Bounds, Box2, Cell, Controls, Frame, Kind, Part, Piece};

/// The code of a nesting decision that a required proof could not settle
/// within the caller's limits. A proved bad trim keeps
/// `numerical.invalid-trim`.
pub(crate) const UNRESOLVED: &str = "numerical.trim-unresolved";

const INSIDE_MESSAGE: &str = "hole is not strictly inside the outer loop";
const APART_MESSAGE: &str = "interior holes overlap or nest";
const CROSS_MESSAGE: &str = "hole crosses or touches another boundary";
const SIMPLE_MESSAGE: &str = "parameter loop crosses or touches itself";

/// One step of the working-precision ladder. The first step is the 128-bit
/// filter, which charges nothing, as before. Every later step is part of a
/// required proof and is charged to the caller.
#[derive(Clone, Copy, Debug)]
struct Step {
    bits: u32,
    /// Bisections allowed below a top cell.
    depth: u32,
    charged: bool,
    /// Cell-pair tests one obligation may run in this step.
    tests: usize,
}

const FILTER_DEPTH: u32 = 8;
const FILTER_TESTS: usize = 1 << 6;
const STEP_TESTS: usize = 1 << 11;
/// Points of a hole tried as witnesses in one step.
const WITNESSES: usize = 8;

/// The filter, then the same precision deeper, then 256, 512, ... bits up
/// to the caller's cap, which is the last step even when it is not a power
/// of two. Depth grows with precision on its own bound: a cell's hull is
/// about as thick as the square of its span, so bisecting past half the
/// working bits cannot help.
fn ladder(cap: u32) -> Vec<Step> {
    let mut steps = vec![Step {
        bits: BITS,
        depth: FILTER_DEPTH,
        charged: false,
        tests: FILTER_TESTS,
    }];
    // A caller cap below the filter's precision still gets one charged step,
    // at that cap: the exact tests in it respect the caller's policy.
    let mut bits = BITS.min(cap).max(2);
    loop {
        steps.push(Step {
            bits,
            depth: bits / 2,
            charged: true,
            tests: STEP_TESTS,
        });
        if bits >= cap {
            return steps;
        }
        bits = bits.saturating_mul(2).min(cap);
    }
}

/// Runs a step's arithmetic: free in the filter, charged to the caller
/// afterwards.
fn metered<T>(
    step: Step,
    dec: &mut Decider,
    run: impl FnOnce(&Decider) -> Result<T, Refusal>,
) -> Result<T, Refusal> {
    if step.charged {
        dec.charge_counted(run)?
    } else {
        run(dec)
    }
}

/// What a loop, or a pair of loops, must be shown to be.
#[derive(Clone, Copy, Debug)]
enum Goal {
    /// The loop's parts that share no end are apart.
    Simple(usize),
    /// The hole is apart from the outer loop and inside it.
    Inside { hole: usize, outer: usize },
    /// The holes are apart and neither is inside the other.
    Apart { hole: usize, other: usize },
}

/// A required proof's answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Verdict {
    Holds,
    Fails(&'static str),
}

/// The decision a step left open, kept for the refusal.
struct Open {
    what: String,
    bits: u32,
    bound: Option<NotExact>,
}

/// A side of a loop proved for a point of another, or why not.
enum Side {
    Inside,
    Outside,
    /// The point is on the loop.
    Touches,
    Open,
}

struct Task {
    goal: Goal,
    /// Cell pairs not yet shown apart, built by the first step.
    frontier: Option<Vec<(Cell, Cell)>>,
    separated: bool,
    /// For `Inside`, the hole's side of the outer loop. For `Apart`, each
    /// hole's side of the other.
    sides: [Option<bool>; 2],
    /// Part pairs whose exact carrier test already ran.
    tried: BTreeSet<(Part, Part)>,
    verdict: Option<Verdict>,
    open: Option<Open>,
}

impl Task {
    fn new(goal: Goal) -> Self {
        Self {
            goal,
            frontier: None,
            separated: false,
            sides: [None, None],
            tried: BTreeSet::new(),
            verdict: None,
            open: None,
        }
    }
}

/// The finite loops of one planar face and what the polygon sampler
/// enclosed of them.
pub(super) struct FiniteLoops<'a> {
    face: &'a NumericalFace,
    plane: &'a Plane,
    eligible: Vec<bool>,
    /// Pieces by boundary, in loop order.
    loops: BTreeMap<usize, Vec<usize>>,
    pieces: Vec<Piece<'a>>,
    by_trim: BTreeMap<(usize, usize), usize>,
    /// Arc frames from the first polygon sample, at 128 bits.
    arcs: BTreeMap<usize, Frame>,
    /// A line's first and last interior polygon samples, at 128 bits.
    lines: BTreeMap<usize, [Option<Box2>; 2]>,
    /// An arc's interior polygon samples, at 128 bits, which bound its box
    /// without evaluating it again.
    samples: BTreeMap<usize, Vec<Box2>>,
}

impl<'a> FiniteLoops<'a> {
    pub(super) fn for_face(face: &'a NumericalFace, edges: &'a [NumericalEdge]) -> Option<Self> {
        let Surface::Plane(plane) = &face.surface else {
            return None;
        };
        if face.loops.len() < 2 {
            return None;
        }
        let eligible: Vec<_> = face
            .loops
            .iter()
            .map(|trims| {
                complete_circle(trims, edges).is_none()
                    && trims.iter().all(|t| {
                        edges
                            .get(t.edge)
                            .is_some_and(|e| matches!(e.curve, Curve::Line(_) | Curve::Circle(_)))
                    })
            })
            .collect();
        let holes = eligible[1..].iter().filter(|&&yes| yes).count();
        if holes == 0 || !eligible[0] && holes == 1 {
            return None;
        }
        let mut loops = BTreeMap::new();
        let mut pieces = Vec::new();
        let mut by_trim = BTreeMap::new();
        for (boundary, trims) in face.loops.iter().enumerate() {
            if !eligible[boundary] {
                continue;
            }
            let mut order = Vec::new();
            for (trim, use_) in trims.iter().enumerate() {
                let edge = &edges[use_.edge];
                let kind = match &edge.curve {
                    Curve::Circle(circle) => Kind::Arc(circle),
                    _ => Kind::Line,
                };
                let mut span = edge.parameters.clone();
                if use_.sense == Sense::Reversed {
                    span.swap(0, 1);
                }
                by_trim.insert((boundary, trim), pieces.len());
                order.push(pieces.len());
                pieces.push(Piece {
                    boundary,
                    trim,
                    kind,
                    edge,
                    span,
                });
            }
            loops.insert(boundary, order);
        }
        Some(Self {
            face,
            plane,
            eligible,
            loops,
            pieces,
            by_trim,
            arcs: BTreeMap::new(),
            lines: BTreeMap::new(),
            samples: BTreeMap::new(),
        })
    }

    /// Takes an arc's frame from its first polygon sample, and returns that
    /// sample. Enclosing the same frame a second time would charge the
    /// request again.
    pub(super) fn sample(
        &mut self,
        boundary: usize,
        index: usize,
        t: &Rational,
        dec: &Decider,
    ) -> Result<Option<[Rational; 2]>, Refusal> {
        let Some(&piece) = self.by_trim.get(&(boundary, index)) else {
            return Ok(None);
        };
        let Kind::Arc(circle) = self.pieces[piece].kind else {
            return Ok(None);
        };
        let [uv, center, x, y] =
            circle.sample_with_planar_carrier(&Ball::from_rational(t, BITS), self.plane, dec)?;
        self.arcs.insert(piece, Frame::Arc { center, x, y });
        self.samples.entry(piece).or_default().push(uv.clone());
        Ok(Some(uv.each_ref().map(Ball::mid)))
    }

    /// Keeps the enclosures of polygon samples: a line's first and last place
    /// its own ends, and an arc's bound its box, without enclosing anything
    /// again.
    pub(super) fn record(&mut self, boundary: usize, index: usize, sample: i64, at: &Box2) {
        let Some(&piece) = self.by_trim.get(&(boundary, index)) else {
            return;
        };
        if matches!(self.pieces[piece].kind, Kind::Arc(_)) {
            self.samples.entry(piece).or_default().push(at.clone());
            return;
        }
        let slot = if sample == 1 {
            0
        } else if sample == SUBDIVISIONS - 1 {
            1
        } else {
            return;
        };
        self.lines.entry(piece).or_insert([None, None])[slot] = Some(at.clone());
    }

    fn piece(&self, part: Part) -> &Piece<'a> {
        match part {
            Part::Piece(i) | Part::Bridge(i) => &self.pieces[i],
        }
    }

    /// The piece after `piece` in its loop.
    fn next(&self, piece: usize) -> usize {
        let order = &self.loops[&self.pieces[piece].boundary];
        let at = order
            .iter()
            .position(|&p| p == piece)
            .expect("piece in its loop");
        order[(at + 1) % order.len()]
    }

    /// Whether two parts of one loop share an end: a piece and the next
    /// piece, or a piece and a bridge at one of its ends.
    fn adjacent(&self, a: Part, b: Part) -> bool {
        match (a, b) {
            (Part::Piece(i), Part::Piece(j)) => i == j || self.next(i) == j || self.next(j) == i,
            (Part::Piece(i), Part::Bridge(k)) | (Part::Bridge(k), Part::Piece(i)) => {
                i == k || self.next(k) == i
            }
            (Part::Bridge(k), Part::Bridge(m)) => k == m,
        }
    }

    pub(super) fn check(&self, dec: &mut Decider) -> Result<(), Refusal> {
        let mut tasks = Vec::new();
        for &boundary in self.loops.keys() {
            tasks.push(Task::new(Goal::Simple(boundary)));
        }
        for (i, _) in self
            .face
            .loops
            .iter()
            .enumerate()
            .skip(1)
            .filter(|(i, _)| self.eligible[*i])
        {
            for j in (0..i).filter(|&j| self.eligible[j]) {
                tasks.push(Task::new(if j == 0 {
                    Goal::Inside { hole: i, outer: 0 }
                } else {
                    Goal::Apart { hole: i, other: j }
                }));
            }
        }
        for step in ladder(dec.policy().max_precision_bits) {
            let mut stage = Stage::new(step);
            for task in tasks.iter_mut().filter(|task| task.verdict.is_none()) {
                self.advance(task, &mut stage, dec)?;
            }
            if tasks
                .iter()
                .any(|task| matches!(task.verdict, Some(Verdict::Fails(_))))
                || tasks.iter().all(|task| task.verdict.is_some())
            {
                break;
            }
        }
        // An expired request is not a geometric answer.
        dec.check_deadline_if_set()?;
        if let Some(message) = tasks.iter().find_map(|task| match task.verdict {
            Some(Verdict::Fails(message)) => Some(message),
            _ => None,
        }) {
            return Err(bad("trim", message));
        }
        if let Some(task) = tasks.iter().find(|task| task.verdict.is_none()) {
            let (what, bits, bound) = match &task.open {
                Some(open) => (open.what.as_str(), open.bits, open.bound.clone()),
                None => ("the decision", 0, None),
            };
            let refusal = Refusal::new(
                UNRESOLVED,
                format!(
                    "face {}: {} stays undecided at {bits} bits",
                    self.face.key, what
                ),
            );
            return Err(refusal.keeping_any(bound));
        }
        Ok(())
    }

    fn advance(
        &self,
        task: &mut Task,
        stage: &mut Stage,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        if task.frontier.is_none() {
            task.frontier = Some(self.first_pairs(task.goal, stage, dec)?);
        }
        // Cheap proofs first: exact carrier tests, then witnesses. Bisection
        // near a true crossing cannot succeed, so it goes last.
        if stage.step.charged && !task.separated {
            self.exact_pairs(task, stage, dec)?;
            if task.verdict.is_some() {
                return Ok(());
            }
        }
        if task.frontier.as_ref().is_some_and(Vec::is_empty) {
            task.separated = true;
        }
        if !matches!(task.goal, Goal::Simple(_)) {
            self.witnesses(task, stage, dec)?;
            if task.verdict.is_some() {
                return Ok(());
            }
        }
        if !task.separated {
            self.separate(task, stage, dec)?;
            if task.verdict.is_some() {
                return Ok(());
            }
            if task.separated && !matches!(task.goal, Goal::Simple(_)) {
                self.witnesses(task, stage, dec)?;
                if task.verdict.is_some() {
                    return Ok(());
                }
            }
        }
        let sides_known = match task.goal {
            Goal::Simple(_) => true,
            Goal::Inside { .. } => task.sides[0].is_some(),
            Goal::Apart { .. } => task.sides.iter().all(Option::is_some),
        };
        if task.separated && sides_known {
            task.verdict = Some(Verdict::Holds);
        }
        Ok(())
    }

    /// Proves the sides each goal needs. A point of a hole on the wrong side
    /// refuses the face at once; a point on the loop is a touch.
    fn witnesses(
        &self,
        task: &mut Task,
        stage: &mut Stage,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let (directions, inside_ok, failure) = match task.goal {
            Goal::Simple(_) => return Ok(()),
            Goal::Inside { hole, outer } => (vec![(0, hole, outer)], true, INSIDE_MESSAGE),
            Goal::Apart { hole, other } => (
                vec![(0, hole, other), (1, other, hole)],
                false,
                APART_MESSAGE,
            ),
        };
        for (slot, from, against) in directions {
            if task.sides[slot].is_some() && task.separated {
                continue;
            }
            match self.witness(task, from, against, stage, dec)? {
                Side::Inside if !inside_ok => task.verdict = Some(Verdict::Fails(failure)),
                Side::Outside if inside_ok => task.verdict = Some(Verdict::Fails(failure)),
                Side::Inside => task.sides[slot] = Some(true),
                Side::Outside => task.sides[slot] = Some(false),
                Side::Touches => task.verdict = Some(Verdict::Fails(CROSS_MESSAGE)),
                Side::Open => {}
            }
            if task.verdict.is_some() {
                return Ok(());
            }
        }
        Ok(())
    }

    fn first_pairs(
        &self,
        goal: Goal,
        stage: &mut Stage,
        dec: &mut Decider,
    ) -> Result<Vec<(Cell, Cell)>, Refusal> {
        let (a, b, same) = match goal {
            Goal::Simple(boundary) => (boundary, boundary, true),
            Goal::Inside { hole, outer } => (hole, outer, false),
            Goal::Apart { hole, other } => (hole, other, false),
        };
        let (first, second) = (self.parts(a), self.parts(b));
        let mut boxes = Vec::new();
        for &part in first.iter().chain(&second) {
            boxes.push(metered(stage.step, dec, |d| stage.part_box(self, part, d))?);
        }
        let (first_boxes, second_boxes) = boxes.split_at(first.len());
        let mut pairs = Vec::new();
        for (i, &p) in first.iter().enumerate() {
            for (j, &q) in second.iter().enumerate() {
                if same && (j <= i || self.adjacent(p, q))
                    || !first_boxes[i].meets(&second_boxes[j])
                {
                    continue;
                }
                let apart = metered(stage.step, dec, |d| {
                    let (a, b) = (stage.shape(self, p, d)?, stage.shape(self, q, d)?);
                    Ok(hull::carriers_apart(&a, &b))
                })?;
                if apart {
                    continue;
                }
                for a_cell in self.cells_of(p) {
                    for b_cell in self.cells_of(q) {
                        let meets = metered(stage.step, dec, |d| {
                            let ba = stage.controls(self, &a_cell, d)?.bounds.clone();
                            Ok(ba.meets(&stage.controls(self, &b_cell, d)?.bounds))
                        })?;
                        if meets {
                            pairs.push((a_cell.clone(), b_cell));
                        }
                    }
                }
            }
        }
        Ok(pairs)
    }

    /// A loop's parts in order: each piece, then the bridge after it.
    fn parts(&self, boundary: usize) -> Vec<Part> {
        self.loops[&boundary]
            .iter()
            .flat_map(|&piece| [Part::Piece(piece), Part::Bridge(piece)])
            .collect()
    }

    /// A part's top cells.
    fn cells_of(&self, part: Part) -> Vec<Cell> {
        let spans = match part {
            Part::Piece(piece) => self.pieces[piece].top(),
            Part::Bridge(piece) => vec![self.pieces[piece].span.clone()],
        };
        spans
            .into_iter()
            .map(|span| Cell {
                part,
                span,
                depth: 0,
            })
            .collect()
    }

    /// Bisects the open cell pairs until each is apart, one is proved to
    /// cross, or this step's depth or test limit is reached.
    fn separate(
        &self,
        task: &mut Task,
        stage: &mut Stage,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let mut queue = task.frontier.take().unwrap_or_default();
        queue.reverse();
        let mut kept = Vec::new();
        let mut tests = 0;
        let crossing = if matches!(task.goal, Goal::Simple(_)) {
            SIMPLE_MESSAGE
        } else {
            CROSS_MESSAGE
        };
        while let Some((a, b)) = queue.pop() {
            if tests >= stage.step.tests {
                kept.push((a, b));
                continue;
            }
            tests += 1;
            let found = metered(stage.step, dec, |d| {
                let ca = stage.controls(self, &a, d)?.clone();
                let cb = stage.controls(self, &b, d)?.clone();
                let (pa, ba, pb, bb) = (&ca.points, &ca.bounds, &cb.points, &cb.bounds);
                if !ba.meets(bb) {
                    return Ok(None);
                }
                let (sa, sb) = (stage.shape(self, a.part, d)?, stage.shape(self, b.part, d)?);
                Ok(
                    if hull::off_carrier(pa, ca.weight.as_ref(), &sb)
                        || hull::off_carrier(pb, cb.weight.as_ref(), &sa)
                        || hull::apart(pa, pb)
                    {
                        None
                    } else if hull::cross(pa, pb) {
                        Some(None)
                    } else {
                        Some(Some((ba.size(), bb.size())))
                    },
                )
            })?;
            let (size_a, size_b) = match found {
                None => continue,
                Some(None) => {
                    task.verdict = Some(Verdict::Fails(crossing));
                    return Ok(());
                }
                Some(Some(sizes)) => sizes,
            };
            let split =
                |cell: &Cell| matches!(cell.part, Part::Piece(_)) && cell.depth < stage.step.depth;
            let (split_a, split_b) = (split(&a), split(&b));
            if split_a && (!split_b || size_a >= size_b) {
                let halves = metered(stage.step, dec, |d| stage.split(self, &a, d))?;
                for half in halves.into_iter().rev() {
                    queue.push((half, b.clone()));
                }
            } else if split_b {
                let halves = metered(stage.step, dec, |d| stage.split(self, &b, d))?;
                for half in halves.into_iter().rev() {
                    queue.push((a.clone(), half));
                }
            } else {
                kept.push((a, b));
            }
        }
        if kept.is_empty() {
            task.separated = true;
            task.frontier = Some(kept);
        } else {
            let (a, b) = &kept[0];
            task.open = Some(Open {
                what: format!(
                    "separation of {} and {}",
                    self.describe(a),
                    self.describe(b)
                ),
                bits: stage.step.bits,
                bound: None,
            });
            task.frontier = Some(kept);
        }
        Ok(())
    }

    fn describe(&self, cell: &Cell) -> String {
        let piece = self.piece(cell.part);
        let what = match cell.part {
            Part::Piece(_) => "trim",
            Part::Bridge(_) => "the bridge after trim",
        };
        format!(
            "boundary {} {what} {} over parameters [{}, {}]",
            piece.boundary,
            piece.trim,
            cell.span[0].to_f64_nearest(),
            cell.span[1].to_f64_nearest()
        )
    }

    fn exact_pairs(
        &self,
        task: &mut Task,
        stage: &mut Stage,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let Some(frontier) = &task.frontier else {
            return Ok(());
        };
        let pairs: BTreeSet<(Part, Part)> = frontier
            .iter()
            .map(|(a, b)| ordered(a.part, b.part))
            .collect();
        let chart = Chart::new(self.plane);
        let mut apart = BTreeSet::new();
        for pair in pairs {
            // Enclosed first, at this step's precision, then exactly once.
            let (p, q) = pair;
            if metered(stage.step, dec, |d| {
                let (a, b) = (stage.shape(self, p, d)?, stage.shape(self, q, d)?);
                Ok(hull::carriers_apart(&a, &b))
            })? {
                apart.insert(pair);
                continue;
            }
            if !task.tried.insert(pair) {
                continue;
            }
            match self.exact_pair(pair, &chart, dec)? {
                Clear::Apart => {
                    apart.insert(pair);
                }
                Clear::Cross => {
                    task.verdict = Some(Verdict::Fails(if matches!(task.goal, Goal::Simple(_)) {
                        SIMPLE_MESSAGE
                    } else {
                        CROSS_MESSAGE
                    }));
                    return Ok(());
                }
                Clear::Open(bound) => {
                    if let (Some(bound), Some(open)) = (bound, task.open.as_mut()) {
                        open.bound = Some(bound);
                    }
                }
                Clear::Inapplicable => {}
            }
        }
        if let Some(frontier) = task.frontier.as_mut() {
            frontier.retain(|(a, b)| !apart.contains(&ordered(a.part, b.part)));
        }
        Ok(())
    }

    /// A part as an exact shape, where it has one: a line piece or a bridge
    /// between ends with exact forms is a segment, an arc is its circle.
    fn exact_shape(&self, part: Part, chart: &Chart<'_>) -> Option<Exact<'a>> {
        match part {
            Part::Piece(piece) => match self.pieces[piece].kind {
                Kind::Line => self.segment(&self.pieces[piece], chart).map(Exact::Segment),
                Kind::Arc(circle) => Some(Exact::Conic(circle)),
            },
            Part::Bridge(piece) => {
                let (a, b) = (&self.pieces[piece], &self.pieces[self.next(piece)]);
                Some(Exact::Segment([
                    self.exact_point(a, &a.span[1], chart)?,
                    self.exact_point(b, &b.span[0], chart)?,
                ]))
            }
        }
    }

    fn exact_pair(
        &self,
        (p, q): (Part, Part),
        chart: &Chart<'_>,
        dec: &mut Decider,
    ) -> Result<Clear, Refusal> {
        let (Some(a), Some(b)) = (self.exact_shape(p, chart), self.exact_shape(q, chart)) else {
            return Ok(Clear::Inapplicable);
        };
        match (a, b) {
            (Exact::Segment(s), Exact::Segment(t)) => {
                carrier::segments([&s[0], &s[1]], [&t[0], &t[1]], dec)
            }
            (Exact::Segment(s), Exact::Conic(circle))
            | (Exact::Conic(circle), Exact::Segment(s)) => {
                carrier::segment_and_conic(&Conic::new(circle, chart), [&s[0], &s[1]], dec)
            }
            (Exact::Conic(first), Exact::Conic(second)) => {
                for circle in [first, second] {
                    if carrier::level(circle, self.plane, dec)? != Some(true) {
                        return Ok(Clear::Inapplicable);
                    }
                }
                carrier::circles([first, second], chart, dec)
            }
        }
    }

    /// A line piece's own ends as exact chart points.
    fn segment(&self, piece: &Piece<'_>, chart: &Chart<'_>) -> Option<[Pair; 2]> {
        let Curve::Line(line) = &piece.edge.curve else {
            return None;
        };
        Some(piece.span.each_ref().map(|t| {
            chart.point(
                &line
                    .origin
                    .plus(&line.dir.scaled(&catallax_numbers::Real::from(t.clone()))),
            )
        }))
    }

    /// The point of a piece at parameter `t` as an exact chart point, where
    /// it has one: anywhere on a line, and at parameter zero on a circle.
    fn exact_point(&self, piece: &Piece<'_>, t: &Rational, chart: &Chart<'_>) -> Option<Pair> {
        match (&piece.edge.curve, piece.kind) {
            (Curve::Line(line), _) => Some(
                chart.point(
                    &line
                        .origin
                        .plus(&line.dir.scaled(&catallax_numbers::Real::from(t.clone()))),
                ),
            ),
            (_, Kind::Arc(circle)) if t.is_zero() => Some(chart.point(&circle.parameter_origin())),
            _ => None,
        }
    }

    /// Points of `from` to try as witnesses against `against`: once the
    /// loops are apart any point does, so its pieces' starts and middles in
    /// loop order; before that, the ends of its cells still open, which are
    /// its nearest points to the other loop.
    fn candidates(&self, task: &Task, from: usize) -> Vec<(usize, Rational)> {
        let mut points = Vec::new();
        if !task.separated
            && let Some(frontier) = &task.frontier
        {
            for (a, b) in frontier {
                for cell in [a, b] {
                    if let Part::Piece(piece) = cell.part
                        && self.pieces[piece].boundary == from
                    {
                        for t in &cell.span {
                            points.push((piece, t.clone()));
                        }
                    }
                }
            }
        }
        for &piece in &self.loops[&from] {
            let [a, b] = &self.pieces[piece].span;
            points.push((piece, a.clone()));
            points.push((piece, (a + b).mul_pow2(-1)));
        }
        let mut seen = BTreeSet::new();
        points.retain(|point| seen.insert(point.clone()));
        points.truncate(WITNESSES);
        points
    }

    /// A proved side of `against` for a point of `from`. Before the loops
    /// are proved apart only a wrong side or a touch settles anything, so
    /// every candidate is tried; afterwards the first decided one is the
    /// answer for the whole hole.
    fn witness(
        &self,
        task: &mut Task,
        from: usize,
        against: usize,
        stage: &mut Stage,
        dec: &mut Decider,
    ) -> Result<Side, Refusal> {
        let wrong_is_inside = !matches!(task.goal, Goal::Inside { .. });
        let mut decided = Side::Open;
        for (piece, t) in self.candidates(task, from) {
            let side = self.side(piece, &t, against, stage, dec, task)?;
            match side {
                Side::Touches => return Ok(side),
                Side::Inside if wrong_is_inside => return Ok(side),
                Side::Outside if !wrong_is_inside => return Ok(side),
                Side::Inside | Side::Outside => {
                    if task.separated {
                        return Ok(side);
                    }
                    decided = side;
                }
                Side::Open => {}
            }
        }
        Ok(if task.separated { Side::Open } else { decided })
    }

    /// The side of loop `against` that the point of `piece` at `t` lies on.
    ///
    /// Each cell of the loop counts as the chord between its ends, and an
    /// arc cell also as the lens between that chord and the arc: the point
    /// is inside the loop when it is inside the polygon of chords an odd
    /// number of times more than the lenses that hold it. The chords use the
    /// midpoints of their ends' boxes, which is sound while the point is
    /// outside the hull of each chord's end boxes.
    fn side(
        &self,
        piece: usize,
        t: &Rational,
        against: usize,
        stage: &mut Stage,
        dec: &mut Decider,
        task: &mut Task,
    ) -> Result<Side, Refusal> {
        let owner = &self.pieces[piece];
        let point = metered(stage.step, dec, |d| {
            let frame = stage.frame(self, piece, d)?;
            Ok(frame.at(owner, t, stage.step.bits, &mut stage.angles))
        })?;
        let side = self.side_at(&point, Some((piece, t)), against, stage, dec)?;
        if matches!(side, Side::Open) {
            self.note(task, piece, t, against, stage);
        }
        Ok(side)
    }

    fn side_at(
        &self,
        point: &Box2,
        exact: Option<(usize, &Rational)>,
        against: usize,
        stage: &mut Stage,
        dec: &mut Decider,
    ) -> Result<Side, Refusal> {
        let mut polygon = Vec::new();
        let mut lenses = false;
        let mut splits = 0;
        let near = Bounds::of(std::slice::from_ref(point));
        for part in self.parts(against) {
            let bounds = metered(stage.step, dec, |d| stage.part_box(self, part, d))?;
            if !bounds.meets(&near) {
                // The part, its chord and the boxes of its ends all lie in a
                // convex set the point is outside, so the part counts as its
                // chord. Its end is the next part's start.
                let ends = metered(stage.step, dec, |d| {
                    Ok(match part {
                        Part::Piece(piece) => {
                            let owner = &self.pieces[piece];
                            let frame = stage.frame(self, piece, d)?;
                            (
                                frame.at(owner, &owner.span[0], stage.step.bits, &mut stage.angles),
                                None,
                            )
                        }
                        Part::Bridge(_) => {
                            let cell = &self.cells_of(part)[0];
                            let ends = stage.controls(self, cell, d)?.points.clone();
                            (ends[0].clone(), Some(ends[1].clone()))
                        }
                    })
                })?;
                polygon.push(ends.0.each_ref().map(Ball::mid));
                if let Some(last) = ends.1 {
                    polygon.push(last.each_ref().map(Ball::mid));
                }
                continue;
            }
            let mut cells = self.cells_of(part);
            cells.reverse();
            while let Some(cell) = cells.pop() {
                let found = metered(stage.step, dec, |d| {
                    let controls = stage.controls(self, &cell, d)?.points.clone();
                    let chord = [controls[0].clone(), controls[controls.len() - 1].clone()];
                    if !hull::apart(&chord, std::slice::from_ref(point)) {
                        return Ok(Lens::Open);
                    }
                    // Outside the whole hull the point is outside the lens,
                    // even where the arc is seen edge-on and its lens is flat.
                    if controls.len() == 2 || hull::apart(&controls, std::slice::from_ref(point)) {
                        return Ok(Lens::Out(controls));
                    }
                    let arc_side = certain(&hull::orient(&controls[0], &controls[2], &controls[1]));
                    let own = certain(&hull::orient(&controls[0], &controls[2], point));
                    if arc_side == Sign::Zero || own == Sign::Zero {
                        return Ok(Lens::Open);
                    }
                    if own != arc_side {
                        return Ok(Lens::Out(controls));
                    }
                    let Frame::Arc { center, x, y } = stage.frame(self, cell_piece(&cell), d)?
                    else {
                        unreachable!("an arc cell has three controls");
                    };
                    Ok(match certain(&hull::disk(&center, &x, &y, point)) {
                        Sign::Negative => Lens::In(controls),
                        Sign::Positive => Lens::Out(controls),
                        Sign::Zero => Lens::Disk(controls),
                    })
                })?;
                let controls = match found {
                    Lens::Out(controls) => controls,
                    Lens::In(controls) => {
                        lenses = !lenses;
                        controls
                    }
                    Lens::Disk(controls) if stage.step.charged && exact.is_some() => {
                        let (piece, t) = exact.expect("checked");
                        match self.exact_disk(piece, t, &cell, dec)? {
                            Some(Sign::Negative) => {
                                lenses = !lenses;
                                controls
                            }
                            Some(Sign::Positive) => controls,
                            Some(Sign::Zero) => return Ok(Side::Touches),
                            None => return Ok(Side::Open),
                        }
                    }
                    // Bisection cannot place a point against its carrier.
                    Lens::Disk(_) => return Ok(Side::Open),
                    Lens::Open => {
                        if matches!(cell.part, Part::Piece(_))
                            && cell.depth < stage.step.depth
                            && splits < stage.step.tests
                        {
                            splits += 1;
                            let [first, second] =
                                metered(stage.step, dec, |d| stage.split(self, &cell, d))?;
                            cells.push(second);
                            cells.push(first);
                            continue;
                        }
                        if stage.step.charged
                            && let Some((piece, t)) = exact
                            && self.exact_touch(piece, t, &cell, dec)? == Some(true)
                        {
                            return Ok(Side::Touches);
                        }
                        return Ok(Side::Open);
                    }
                };
                polygon.push(controls[0].each_ref().map(Ball::mid));
                if let Part::Bridge(_) = cell.part {
                    polygon.push(controls[1].each_ref().map(Ball::mid));
                }
            }
        }
        polygon.dedup();
        let inside = hull::odd(&polygon, &point.each_ref().map(Ball::mid)) ^ lenses;
        Ok(if inside { Side::Inside } else { Side::Outside })
    }

    /// The side of loop `against` for an exact point, decided by the
    /// 128-bit filter alone: `None` when the filter cannot place it.
    #[cfg(test)]
    pub(super) fn point_side(&self, point: &[Rational; 2], against: usize) -> Option<bool> {
        let mut stage = Stage::new(ladder(BITS)[0]);
        let point = point.each_ref().map(|x| Ball::from_rational(x, BITS));
        match self
            .side_at(&point, None, against, &mut stage, &mut Decider::default())
            .unwrap()
        {
            Side::Inside => Some(true),
            Side::Outside => Some(false),
            Side::Touches | Side::Open => None,
        }
    }

    fn note(&self, task: &mut Task, piece: usize, t: &Rational, against: usize, stage: &Stage) {
        if task.open.is_none() || task.separated {
            let owner = &self.pieces[piece];
            task.open = Some(Open {
                what: format!(
                    "the side of boundary {against} for the point of boundary {} trim {} at parameter {}",
                    owner.boundary,
                    owner.trim,
                    t.to_f64_nearest()
                ),
                bits: stage.step.bits,
                bound: None,
            });
        }
    }

    /// The exact sign of the disk equation of an arc cell's carrier at a
    /// witness that has an exact form.
    fn exact_disk(
        &self,
        piece: usize,
        t: &Rational,
        cell: &Cell,
        dec: &mut Decider,
    ) -> Result<Option<Sign>, Refusal> {
        let Kind::Arc(circle) = self.piece(cell.part).kind else {
            return Ok(None);
        };
        let chart = Chart::new(self.plane);
        let Some(point) = self.exact_point(&self.pieces[piece], t, &chart) else {
            return Ok(None);
        };
        Ok(
            match carrier::decide(&Conic::new(circle, &chart).disk(&point), dec)? {
                Decided::Sign(sign) => Some(sign),
                Decided::Open(_) => None,
            },
        )
    }

    /// Whether a witness with an exact form is proved to lie on a line
    /// piece that its chord test could not clear.
    fn exact_touch(
        &self,
        piece: usize,
        t: &Rational,
        cell: &Cell,
        dec: &mut Decider,
    ) -> Result<Option<bool>, Refusal> {
        let Part::Piece(target) = cell.part else {
            return Ok(None);
        };
        let chart = Chart::new(self.plane);
        let (Some(segment), Some(point)) = (
            self.segment(&self.pieces[target], &chart),
            self.exact_point(&self.pieces[piece], t, &chart),
        ) else {
            return Ok(None);
        };
        carrier::on_segment([&segment[0], &segment[1]], &point, dec)
    }
}

/// A part with an exact definition.
enum Exact<'a> {
    Segment([Pair; 2]),
    Conic(&'a catallax_shapes::Circle),
}

fn ordered(a: Part, b: Part) -> (Part, Part) {
    if a <= b { (a, b) } else { (b, a) }
}

enum Lens {
    Out(Vec<Box2>),
    In(Vec<Box2>),
    /// Beyond the chord, with the disk equation undecided.
    Disk(Vec<Box2>),
    /// Not placed against the chord.
    Open,
}

fn cell_piece(cell: &Cell) -> usize {
    match cell.part {
        Part::Piece(i) | Part::Bridge(i) => i,
    }
}

/// What one step has built: frames and cell controls at its precision.
struct Stage {
    step: Step,
    frames: BTreeMap<usize, Frame>,
    angles: Angles,
    boxes: BTreeMap<Part, Bounds>,
    controls: BTreeMap<Cell, Controls>,
}

impl Stage {
    fn new(step: Step) -> Self {
        Self {
            step,
            frames: BTreeMap::new(),
            angles: Angles::default(),
            boxes: BTreeMap::new(),
            controls: BTreeMap::new(),
        }
    }

    /// A piece's frame at this step's precision: at 128 bits what the polygon
    /// sampler enclosed, above it rebuilt from the exact edge and plane.
    fn frame(
        &mut self,
        loops: &FiniteLoops<'_>,
        piece: usize,
        dec: &Decider,
    ) -> Result<Frame, Refusal> {
        if let Some(frame) = self.frames.get(&piece) {
            return Ok(frame.clone());
        }
        let bits = self.step.bits;
        let owner = &loops.pieces[piece];
        let captured = (bits == BITS)
            .then(|| match owner.kind {
                Kind::Arc(_) => loops.arcs.get(&piece).cloned(),
                Kind::Line => match loops.lines.get(&piece) {
                    Some([Some(first), Some(last)]) => {
                        // The samples sit at 1/8 and 7/8 of the span, so each
                        // own end is a sixth of their difference beyond one.
                        let sixth = Ball::from_rational(&Rational::from_ratio(1, 6).unwrap(), bits);
                        let step: Box2 = std::array::from_fn(|i| &(&last[i] - &first[i]) * &sixth);
                        Some(Frame::Line {
                            start: std::array::from_fn(|i| &first[i] - &step[i]),
                            end: std::array::from_fn(|i| &last[i] + &step[i]),
                        })
                    }
                    _ => None,
                },
            })
            .flatten();
        let frame = match captured {
            Some(frame) => frame,
            None => match owner.kind {
                Kind::Arc(circle) => {
                    let [_, center, x, y] = circle.sample_with_planar_carrier(
                        &Ball::from_rational(&owner.span[0], bits),
                        loops.plane,
                        dec,
                    )?;
                    Frame::Arc { center, x, y }
                }
                Kind::Line => {
                    let end = |t: &Rational| -> Result<Box2, Refusal> {
                        let point = owner
                            .edge
                            .curve
                            .evaluate(&Ball::from_rational(t, bits), dec)?
                            .ok_or_else(|| bad("unsupported", "edge has no parameter evaluator"))?;
                        loops
                            .face
                            .surface
                            .parameters_of(&point, dec)?
                            .ok_or_else(|| bad("trim", "planar curve projection is unresolved"))
                    };
                    Frame::Line {
                        start: end(&owner.span[0])?,
                        end: end(&owner.span[1])?,
                    }
                }
            },
        };
        self.frames.insert(piece, frame.clone());
        Ok(frame)
    }

    /// A box that holds a whole part. For a line or a bridge it is the box of
    /// its ends. For an arc it is the box of its own ends and of points at
    /// each eighth of its span, grown by the most the arc can stray from the
    /// chord between neighbours: the image of a unit circle's
    /// `1 - cos(d/2) <= d^2/8` under `[X Y]`, whose norm is at most the root
    /// of the sum of their squared components. At 128 bits the points are
    /// the polygon sampler's, so nothing is evaluated twice.
    fn part_box(
        &mut self,
        loops: &FiniteLoops<'_>,
        part: Part,
        dec: &Decider,
    ) -> Result<Bounds, Refusal> {
        if let Some(bounds) = self.boxes.get(&part) {
            return Ok(bounds.clone());
        }
        let bits = self.step.bits;
        let bounds = match part {
            Part::Bridge(_) => {
                let cell = Cell {
                    part,
                    span: loops.piece(part).span.clone(),
                    depth: 0,
                };
                self.controls(loops, &cell, dec)?.bounds.clone()
            }
            Part::Piece(piece) => {
                let owner = &loops.pieces[piece];
                let frame = self.frame(loops, piece, dec)?;
                let [a, b] = &owner.span;
                let mut points = vec![
                    frame.at(owner, a, bits, &mut self.angles),
                    frame.at(owner, b, bits, &mut self.angles),
                ];
                let Frame::Arc { x, y, .. } = &frame else {
                    let bounds = Bounds::of(&points);
                    self.boxes.insert(part, bounds.clone());
                    return Ok(bounds);
                };
                let eighth = (b - a).mul_pow2(-3);
                match loops.samples.get(&piece) {
                    Some(samples) if bits == BITS && samples.len() == 7 => {
                        points.extend(samples.iter().cloned());
                    }
                    _ => {
                        for i in 1..8 {
                            let t = a + &(&eighth * &Rational::from_i64(i));
                            points.push(frame.at(owner, &t, bits, &mut self.angles));
                        }
                    }
                }
                let norm = (x[0].square() + x[1].square() + y[0].square() + y[1].square())
                    .sqrt()
                    .expect("a sum of squares")
                    .hi();
                let stray = &norm * &(&eighth * &eighth).mul_pow2(-3);
                let mut bounds = Bounds::of(&points);
                for i in 0..2 {
                    bounds.lo[i] = &bounds.lo[i] - &stray;
                    bounds.hi[i] = &bounds.hi[i] + &stray;
                }
                bounds
            }
        };
        self.boxes.insert(part, bounds.clone());
        Ok(bounds)
    }

    fn controls(
        &mut self,
        loops: &FiniteLoops<'_>,
        cell: &Cell,
        dec: &Decider,
    ) -> Result<&Controls, Refusal> {
        if !self.controls.contains_key(cell) {
            let bits = self.step.bits;
            let controls = match cell.part {
                Part::Piece(piece) => {
                    let frame = self.frame(loops, piece, dec)?;
                    frame.controls(&loops.pieces[piece], &cell.span, bits, &mut self.angles)
                }
                Part::Bridge(piece) => {
                    let next = loops.next(piece);
                    let here = self.frame(loops, piece, dec)?;
                    let there = self.frame(loops, next, dec)?;
                    let (a, b) = (&loops.pieces[piece], &loops.pieces[next]);
                    Controls::segment(vec![
                        here.at(a, &a.span[1], bits, &mut self.angles),
                        there.at(b, &b.span[0], bits, &mut self.angles),
                    ])
                }
            };
            self.controls.insert(cell.clone(), controls);
        }
        Ok(&self.controls[cell])
    }

    /// A part's whole carrier at this step's precision.
    fn shape(
        &mut self,
        loops: &FiniteLoops<'_>,
        part: Part,
        dec: &Decider,
    ) -> Result<hull::Shape, Refusal> {
        Ok(match part {
            Part::Piece(piece) => match self.frame(loops, piece, dec)? {
                Frame::Arc { center, x, y } => hull::Shape::Conic { center, x, y },
                Frame::Line { start, end } => hull::Shape::Segment([start, end]),
            },
            Part::Bridge(_) => {
                let cell = &loops.cells_of(part)[0];
                let ends = &self.controls(loops, cell, dec)?.points;
                hull::Shape::Segment([ends[0].clone(), ends[1].clone()])
            }
        })
    }

    /// Bisects a piece's cell, deriving the halves' controls from its own.
    fn split(
        &mut self,
        loops: &FiniteLoops<'_>,
        cell: &Cell,
        dec: &Decider,
    ) -> Result<[Cell; 2], Refusal> {
        let halves = cell.halves();
        if halves.iter().any(|half| !self.controls.contains_key(half)) {
            let [left, right] = self.controls(loops, cell, dec)?.halves();
            let [first, second] = halves.clone();
            self.controls.insert(first, left);
            self.controls.insert(second, right);
        }
        Ok(halves)
    }
}

#[cfg(test)]
mod ladder_tests {
    use super::*;

    fn charged(cap: u32) -> Vec<u32> {
        let steps = ladder(cap);
        assert!(!steps[0].charged && steps[0].bits == BITS);
        assert!(steps[1..].iter().all(|step| step.charged));
        steps[1..].iter().map(|step| step.bits).collect()
    }

    #[test]
    fn the_ladder_doubles_up_to_the_cap_and_never_past_it() {
        assert_eq!(
            charged(16_384),
            [128, 256, 512, 1024, 2048, 4096, 8192, 16_384]
        );
        assert_eq!(charged(600), [128, 256, 512, 600]);
        assert_eq!(charged(BITS), [BITS]);
        assert_eq!(charged(64), [64]);
    }
}
