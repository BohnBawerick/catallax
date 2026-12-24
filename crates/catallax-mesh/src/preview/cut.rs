//! Opens a face on a surface that closes on itself, so that one outline in the
//! chart holds it.
//!
//! One turn of the chart is triangulated with the face's boundaries as walls and
//! its opposite sides joined, and a walk from triangle to triangle that crosses
//! no wall finds the way to cut. It takes each triangle once, so its cost goes
//! with the length of the boundaries, and it may go round as often as they make
//! it: the turns are counted on the way, not laid out beforehand. A band in one
//! piece always has such a way from rim to rim, and a ring one that closes on
//! itself after going round once. The latter is a path through the tree of the
//! walk and one step more, the standard way to cut a surface into a disc:
//! Erickson and Har-Peled, "Optimally cutting a surface into a disk" (2004).
//! The way is then pulled straight inside the triangles it runs through (Lee and
//! Preparata, 1984).
use std::collections::{BTreeMap, VecDeque};

use catallax_numbers::{Decider, Refusal};
use spade::{
    ConstrainedDelaunayTriangulation, Point2, Triangulation,
    handles::{FixedDirectedEdgeHandle, FixedFaceHandle, FixedVertexHandle, InnerTag},
};

use super::{
    imported::Node,
    region::failure,
    turning::{Frame, area},
};

type Uv = [f64; 2];
type Turns = [i64; 2];

/// Where a band is cut open: from a station of its low rim to one of its high
/// rim, each with the turns it lies on, and the bends in between.
pub(super) struct Cut {
    pub low: (usize, Turns),
    pub high: (usize, Turns),
    pub places: Vec<Uv>,
}

/// A corner of the triangulated turn.
#[derive(Clone, Copy)]
struct Corner(Uv);
impl spade::HasPosition for Corner {
    type Scalar = f64;
    fn position(&self) -> Point2<f64> {
        spade::mitigate_underflow(Point2::new(self.0[0], self.0[1]))
    }
}

/// A piece of a boundary chord inside the turn, with the stations at its ends.
/// It has none where the turn's side cut the chord.
struct Wall {
    trim: usize,
    ends: [FixedVertexHandle; 2],
    stations: [Option<(usize, Turns)>; 2],
}

/// How the walk came into a triangle.
#[derive(Clone, Copy)]
struct Came {
    from: Option<usize>,
    /// The side it came through, on the turn it was on before, right end first.
    gate: [Uv; 2],
    turns: Turns,
    /// The wall it set out from, and the steps since.
    start: usize,
    steps: usize,
}

/// One turn of a chart with its boundaries in it.
struct Sheet {
    cdt: ConstrainedDelaunayTriangulation<Corner>,
    walls: Vec<Wall>,
    /// The triangle across each side of the turn, and the turn it is on.
    joined: BTreeMap<usize, (FixedFaceHandle<InnerTag>, Turns)>,
    origin: Uv,
    height: f64,
}

impl Sheet {
    /// `None` where two boundaries cross. That is for the drawing to find, which
    /// asks for a finer boundary.
    fn new(trims: &[&[Node]], frame: &Frame, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        let rows: Vec<Vec<(Uv, usize)>> = trims
            .iter()
            .map(|trim| {
                trim.iter()
                    .map(|node| (frame.to(node.uv), node.mesh))
                    .collect()
            })
            .collect();
        let count: usize = rows.iter().map(Vec::len).sum();
        dec.charge_traversal(count as u64)?;
        let across = || rows.iter().flatten().map(|(at, _)| at[1]);
        let origin = [
            clear_side(rows.iter().flatten().map(|(at, _)| at[0])),
            if frame.ring {
                clear_side(across())
            } else {
                across().fold(f64::INFINITY, f64::min)
            },
        ];
        let height = if frame.ring {
            1.0
        } else {
            across().fold(f64::NEG_INFINITY, f64::max) - origin[1]
        };
        if !(height > 0.0 && height.is_finite() && origin[0].is_finite()) {
            return Err(failure("a band between two rims has no height"));
        }
        let mut sheet = Self {
            cdt: ConstrainedDelaunayTriangulation::new(),
            walls: Vec::with_capacity(count),
            joined: BTreeMap::new(),
            origin,
            height,
        };
        // The turn's own corners, with room past the rims of an open axis.
        let ends = if frame.ring {
            [0.0, 1.0]
        } else {
            [-0.125, 1.125]
        };
        let mut upright = Vec::new();
        let mut level = Vec::new();
        for v in ends {
            upright.push((v, [sheet.insert([0.0, v])?, sheet.insert([1.0, v])?]));
        }
        for u in [0.0, 1.0] {
            let pair = [sheet.insert([u, ends[0]])?, sheet.insert([u, ends[1]])?];
            level.push((u, pair));
        }
        // One point of the mesh is one corner, whichever boundary it is on: the
        // two rims of a ring cut along one closed edge run along one line.
        let mut known: BTreeMap<usize, Vec<(Uv, FixedVertexHandle)>> = BTreeMap::new();
        // And one chord crosses a side of the turn in one place.
        let mut split: BTreeMap<[usize; 3], Vec<(f64, [FixedVertexHandle; 2])>> = BTreeMap::new();
        let mut chords: Vec<[FixedVertexHandle; 2]> = Vec::new();
        for (trim, row) in rows.iter().enumerate() {
            let stations = row.len() - 1;
            let mut handles = Vec::with_capacity(stations);
            for (at, mesh) in &row[..stations] {
                let (place, turns) = sheet.place(*at, frame);
                let near = known.entry(*mesh).or_default();
                let same = |other: &Uv| (0..2).all(|i| (other[i] - place[i]).abs() <= 1e-7);
                let handle = match near.iter().find(|(other, _)| same(other)) {
                    Some((_, handle)) => *handle,
                    None => {
                        let handle = sheet.insert(place)?;
                        near.push((place, handle));
                        handle
                    }
                };
                handles.push((handle, turns));
            }
            for i in 0..stations {
                let [from, to] = [row[i].0, row[i + 1].0];
                let next = (i + 1) % stations;
                let (start, turns) = handles[i];
                let end = handles[next].0;
                // The last station is the first one again, some turns on.
                let round = if next == 0 {
                    std::array::from_fn(|k| whole(row[stations].0[k] - row[0].0[k], k, frame))
                } else {
                    [0; 2]
                };
                let mut on = turns;
                let mut before = (start, Some((i, turns.map(|turn| -turn))));
                for (along, axis, side) in crossings([from, to], origin, frame) {
                    let up = to[axis] > from[axis];
                    let at: Uv = std::array::from_fn(|k| from[k] + along * (to[k] - from[k]));
                    let beside = sheet.local(at, on)[1 - axis];
                    let [a, b] = [row[i].1, row[i + 1].1];
                    let near = split.entry([a.min(b), a.max(b), axis]).or_default();
                    let same = near.iter().find(|(at, _)| (at - beside).abs() <= 1e-7);
                    // The point on the turn's first side, and on its last.
                    let pair = match same {
                        Some((_, pair)) => *pair,
                        None => {
                            let mut place = [beside; 2];
                            place[axis] = 0.0;
                            let first = sheet.insert(place)?;
                            place[axis] = 1.0;
                            let pair = [first, sheet.insert(place)?];
                            near.push((beside, pair));
                            [&mut upright, &mut level][axis].push((beside, pair));
                            pair
                        }
                    };
                    let [enter, leave] = if up { pair } else { [pair[1], pair[0]] };
                    debug_assert_eq!(side, on[axis] + i64::from(up));
                    sheet.walls.push(Wall {
                        trim,
                        ends: [before.0, leave],
                        stations: [before.1, None],
                    });
                    chords.push([before.0, leave]);
                    on[axis] += if up { 1 } else { -1 };
                    before = (enter, None);
                }
                let last = std::array::from_fn(|k| round[k] - on[k]);
                sheet.walls.push(Wall {
                    trim,
                    ends: [before.0, end],
                    stations: [before.1, Some((next, last))],
                });
                chords.push([before.0, end]);
            }
        }
        for [a, b] in chords {
            if a == b {
                continue;
            }
            if !sheet.cdt.can_add_constraint(a, b) {
                return Ok(None);
            }
            sheet.cdt.add_constraint(a, b);
        }
        sheet.join(&mut upright, [1, 0]);
        if frame.ring {
            sheet.join(&mut level, [0, 1]);
        }
        dec.charge_traversal(sheet.cdt.num_all_faces() as u64)?;
        Ok(Some(sheet))
    }

    fn insert(&mut self, at: Uv) -> Result<FixedVertexHandle, Refusal> {
        self.cdt
            .insert(Corner(at))
            .map_err(|error| failure(format!("turn of a chart: {error}")))
    }

    /// A place of the chart in the turn, and the turns it was on.
    #[expect(clippy::cast_possible_truncation)]
    fn place(&self, at: Uv, frame: &Frame) -> (Uv, Turns) {
        let turns = std::array::from_fn(|axis| {
            if axis == 0 || frame.ring {
                (at[axis] - self.origin[axis]).floor() as i64
            } else {
                0
            }
        });
        (self.local(at, turns), turns)
    }
    #[expect(clippy::cast_precision_loss)]
    fn local(&self, at: Uv, turns: Turns) -> Uv {
        [
            at[0] - self.origin[0] - turns[0] as f64,
            (at[1] - self.origin[1] - turns[1] as f64) / self.height,
        ]
    }
    #[expect(clippy::cast_precision_loss)]
    fn global(&self, at: Uv, turns: Turns) -> Uv {
        [
            at[0] + self.origin[0] + turns[0] as f64,
            at[1] * self.height + self.origin[1] + turns[1] as f64,
        ]
    }

    /// Joins two opposite sides of the turn, given their points in pairs.
    fn join(&mut self, side: &mut [(f64, [FixedVertexHandle; 2])], over: Turns) {
        side.sort_by(|a, b| a.0.total_cmp(&b.0));
        for pair in side.windows(2) {
            let edges = [0, 1].map(|end| {
                let edge = self
                    .cdt
                    .get_edge_from_neighbors(pair[0].1[end], pair[1].1[end])?;
                [edge, edge.rev()]
                    .into_iter()
                    .find_map(|edge| Some((edge.fix(), edge.face().as_inner()?.fix())))
            });
            if let [Some((low, below)), Some((high, above))] = edges {
                let back = over.map(|turn| -turn);
                self.joined.insert(low.index(), (above, back));
                self.joined.insert(high.index(), (below, over));
            }
        }
    }

    /// The triangle beside a wall: on its left as its boundary runs, or on its
    /// right.
    fn beside(&self, wall: &Wall, left: bool) -> Option<FixedFaceHandle<InnerTag>> {
        let [from, to] = wall.ends;
        let edge = self.cdt.get_edge_from_neighbors(from, to)?;
        let edge = if left { edge } else { edge.rev() };
        Some(edge.face().as_inner()?.fix())
    }

    /// The triangles a step away from one: the side between, the triangle, and
    /// the turns the step goes over.
    fn next(
        &self,
        at: FixedFaceHandle<InnerTag>,
    ) -> impl Iterator<Item = (FixedDirectedEdgeHandle, FixedFaceHandle<InnerTag>, Turns)> + '_
    {
        let sides = self.cdt.face(at).adjacent_edges();
        sides.into_iter().filter_map(|side| {
            if side.is_constraint_edge() {
                return None;
            }
            if let Some(next) = side.rev().face().as_inner() {
                return Some((side.fix(), next.fix(), [0; 2]));
            }
            let (next, turns) = self.joined.get(&side.fix().index())?;
            Some((side.fix(), *next, *turns))
        })
    }

    fn gate(&self, side: FixedDirectedEdgeHandle, turns: Turns) -> [Uv; 2] {
        let side = self.cdt.directed_edge(side);
        [side.from(), side.to()].map(|end| self.global(end.data().0, turns))
    }

    /// Walks from some triangles over all that can be reached, or to the first
    /// that is wanted.
    fn walk(
        &self,
        starts: &[(usize, FixedFaceHandle<InnerTag>)],
        wanted: impl Fn(usize) -> bool,
        dec: &mut Decider,
    ) -> Result<(Vec<Option<Came>>, Option<usize>), Refusal> {
        let mut came: Vec<Option<Came>> = vec![None; self.cdt.num_all_faces()];
        let mut queue = VecDeque::new();
        for &(start, face) in starts {
            let first = &mut came[face.index()];
            if first.is_none() {
                *first = Some(Came {
                    from: None,
                    gate: [[0.0; 2]; 2],
                    turns: [0; 2],
                    start,
                    steps: 0,
                });
                queue.push_back(face);
            }
        }
        while let Some(at) = queue.pop_front() {
            dec.charge_traversal(1)?;
            if wanted(at.index()) {
                return Ok((came, Some(at.index())));
            }
            let Some(here) = came[at.index()] else {
                continue;
            };
            for (side, next, over) in self.next(at) {
                if came[next.index()].is_none() {
                    came[next.index()] = Some(Came {
                        from: Some(at.index()),
                        gate: self.gate(side, here.turns),
                        turns: [here.turns[0] + over[0], here.turns[1] + over[1]],
                        start: here.start,
                        steps: here.steps + 1,
                    });
                    queue.push_back(next);
                }
            }
        }
        Ok((came, None))
    }
}

/// The middle of the widest stretch of one turn in which no boundary has a
/// point.
fn clear_side(places: impl Iterator<Item = f64>) -> f64 {
    let mut places: Vec<f64> = places.map(|at| at.rem_euclid(1.0)).collect();
    places.sort_unstable_by(f64::total_cmp);
    let Some((&first, &last)) = places.first().zip(places.last()) else {
        return 0.0;
    };
    let around = (last, first + 1.0);
    let pairs = places.windows(2).map(|pair| (pair[0], pair[1]));
    let widest = pairs
        .chain([around])
        .max_by(|a, b| (a.1 - a.0).total_cmp(&(b.1 - b.0)))
        .unwrap_or(around);
    (widest.0 + widest.1) * 0.5
}

#[expect(clippy::cast_possible_truncation)]
fn whole(run: f64, axis: usize, frame: &Frame) -> i64 {
    if axis == 0 || frame.ring {
        run.round() as i64
    } else {
        0
    }
}

/// Where a chord leaves one turn for the next: how far along it, over which
/// axis, and between which turns.
#[expect(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
fn crossings([from, to]: [Uv; 2], origin: Uv, frame: &Frame) -> Vec<(f64, usize, i64)> {
    let mut found = Vec::new();
    for axis in 0..if frame.ring { 2 } else { 1 } {
        let [a, b] = [from, to].map(|at| (at[axis] - origin[axis]).floor() as i64);
        for side in a.min(b) + 1..=a.max(b) {
            let at = origin[axis] + side as f64;
            found.push(((at - from[axis]) / (to[axis] - from[axis]), axis, side));
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    found
}

fn turn(from: Uv, a: Uv, b: Uv) -> f64 {
    (a[0] - from[0]) * (b[1] - from[1]) - (a[1] - from[1]) * (b[0] - from[0])
}

/// The bends of a short way from one place to another through a row of gates,
/// each given right end first. It keeps to the middle half of each gate, and
/// looks at each once.
fn pull_straight(from: Uv, gates: &[[Uv; 2]], to: Uv) -> Vec<Uv> {
    let on = |[a, b]: [Uv; 2], along: f64| -> Uv {
        std::array::from_fn(|i| a[i] + along * (b[i] - a[i]))
    };
    let mut places = Vec::new();
    let mut eye = from;
    // What the eye sees through the gates so far, right end first.
    let mut view: Option<[Uv; 2]> = None;
    let mut aim = None;
    for gate in gates {
        let clip = |eye: Uv, view: Option<[Uv; 2]>| -> Option<[f64; 2]> {
            let (mut low, mut high) = (0.25, 0.75);
            let [a, b] = *gate;
            if turn(eye, a, b) <= 0.0 {
                return None;
            }
            for (end, right) in view.into_iter().flatten().zip([true, false]) {
                let [at_a, at_b] = [turn(eye, end, a), turn(eye, end, b)];
                let across = at_a / (at_a - at_b);
                if right {
                    if at_b <= 0.0 {
                        return None;
                    }
                    if at_a < 0.0 {
                        low = f64::max(low, across);
                    }
                } else {
                    if at_a >= 0.0 {
                        return None;
                    }
                    if at_b > 0.0 {
                        high = f64::min(high, across);
                    }
                }
            }
            (low < high).then_some([low, high])
        };
        let mut seen = clip(eye, view);
        if seen.is_none()
            && let Some(bend) = aim.take()
        {
            places.push(bend);
            eye = bend;
            seen = clip(eye, None);
        }
        if let Some([low, high]) = seen {
            view = Some([on(*gate, low), on(*gate, high)]);
            aim = Some(on(*gate, (low + high) * 0.5));
        } else {
            // Seen from its own line, a gate is crossed at its middle.
            eye = on(*gate, 0.5);
            places.push(eye);
            view = None;
            aim = None;
        }
    }
    let clear =
        view.is_none_or(|[right, left]| turn(eye, right, to) >= 0.0 && turn(eye, left, to) <= 0.0);
    if !clear {
        places.extend(aim);
    }
    places
}

/// Finds a way between the two rims of a band that meets no boundary, or
/// `None` where the boundaries cross each other.
pub(super) fn way_across(
    [low, high]: [&[Node]; 2],
    holes: &[Vec<Node>],
    frame: &Frame,
    dec: &mut Decider,
) -> Result<Option<Cut>, Refusal> {
    let trims: Vec<&[Node]> = [low, high]
        .into_iter()
        .chain(holes.iter().map(Vec::as_slice))
        .collect();
    let Some(sheet) = Sheet::new(&trims, frame, dec)? else {
        return Ok(None);
    };
    let mut starts = Vec::new();
    let mut goals = BTreeMap::new();
    for (i, wall) in sheet.walls.iter().enumerate() {
        if wall.stations.iter().all(Option::is_none) {
            continue;
        }
        // Rims run forward: the band is left of the low one, right of the high.
        if wall.trim == 0
            && let Some(face) = sheet.beside(wall, true)
        {
            starts.push((i, face));
        } else if wall.trim == 1
            && let Some(face) = sheet.beside(wall, false)
        {
            goals.entry(face.index()).or_insert(i);
        }
    }
    let (came, found) = sheet.walk(&starts, |face| goals.contains_key(&face), dec)?;
    let Some((end, last)) = found.and_then(|end| Some((end, came[end]?))) else {
        return Err(failure("the face's boundaries part it in two"));
    };
    let mut gates = Vec::with_capacity(last.steps);
    let mut step = last;
    while let Some(from) = step.from {
        gates.push(step.gate);
        match came[from] {
            Some(before) => step = before,
            None => break,
        }
    }
    gates.reverse();
    let rows = [low, high];
    // The station of a wall that sees the gate next to it best.
    let station = |wall: &Wall, turns: Turns, gate: Option<&[Uv; 2]>| {
        let ends = wall.stations.iter().flatten().map(|&(station, own)| {
            let own = [own[0] + turns[0], own[1] + turns[1]];
            let uv = rows[wall.trim][station].uv;
            let shift = frame.shift(own);
            let at = frame.to([uv[0] + shift[0], uv[1] + shift[1]]);
            let wide = gate.map_or(0.0, |[a, b]| turn(at, *a, *b).abs());
            (wide, (station, own), at)
        });
        ends.max_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, station, at)| (station, at))
    };
    let from = station(&sheet.walls[last.start], [0; 2], gates.first());
    let to = station(&sheet.walls[goals[&end]], last.turns, gates.last());
    let (Some((low, from)), Some((high, to))) = (from, to) else {
        return Err(failure("a rim has no station"));
    };
    dec.charge_traversal(gates.len() as u64)?;
    Ok(Some(Cut {
        low,
        high,
        places: pull_straight(from, &gates, to),
    }))
}

/// Finds a line round a ring that meets no boundary: its places from a first one
/// up to the same one again, and the turns it makes in between along each axis.
pub(super) fn way_round(
    holes: &[Vec<Node>],
    sense: bool,
    frame: &Frame,
    dec: &mut Decider,
) -> Result<(Vec<Uv>, Turns), Refusal> {
    let crossed = || failure("the holes of a ring cross");
    let trims: Vec<&[Node]> = holes.iter().map(Vec::as_slice).collect();
    let sheet = Sheet::new(&trims, frame, dec)?.ok_or_else(crossed)?;
    debug_assert!(holes.iter().all(|hole| (area(hole) < 0.0) == sense));
    let mut starts = sheet.walls.iter().enumerate();
    let start = starts
        .find_map(|(i, wall)| Some((i, sheet.beside(wall, sense)?)))
        .ok_or_else(crossed)?;
    let (came, _) = sheet.walk(&[start], |_| false, dec)?;
    // The step that closes the shortest way round.
    let mut best: Option<(usize, usize, usize, [Uv; 2], Turns)> = None;
    for face in sheet.cdt.inner_faces() {
        let Some(here) = came[face.index()] else {
            continue;
        };
        for (side, next, over) in sheet.next(face.fix()) {
            let Some(there) = came[next.index()] else {
                continue;
            };
            let round = std::array::from_fn(|i| here.turns[i] + over[i] - there.turns[i]);
            let steps = here.steps + there.steps;
            if round != [0; 2] && best.is_none_or(|(least, ..)| steps < least) {
                let gate = sheet.gate(side, here.turns);
                best = Some((steps, face.index(), next.index(), gate, round));
            }
        }
    }
    let (_, a, b, gate, round) =
        best.ok_or_else(|| failure("the face's boundaries part its ring"))?;
    let back = |mut at: usize| {
        let mut way = vec![at];
        while let Some(from) = came[at].and_then(|came| came.from) {
            at = from;
            way.push(at);
        }
        way
    };
    let (mut out, mut home) = (back(a), back(b));
    // Both lead back to the start. Where they part is where the way begins.
    let mut fork = a;
    while let (Some(x), Some(y)) = (out.last(), home.last())
        && x == y
    {
        fork = *x;
        out.pop();
        home.pop();
    }
    let gate_into = |at: &usize| came[*at].map(|came| came.gate);
    #[expect(clippy::cast_precision_loss)]
    let on = |at: Uv| -> Uv { std::array::from_fn(|i| at[i] + round[i] as f64) };
    let gates: Vec<[Uv; 2]> = out
        .iter()
        .rev()
        .filter_map(gate_into)
        .chain([gate])
        .chain(
            home.iter()
                .filter_map(gate_into)
                .map(|[right, left]| [on(left), on(right)]),
        )
        .collect();
    let turns = came[fork].map_or([0; 2], |came| came.turns);
    let corners = sheet
        .cdt
        .inner_faces()
        .find(|face| face.index() == fork)
        .map(|face| face.vertices().map(|corner| corner.data().0))
        .ok_or_else(crossed)?;
    let middle = std::array::from_fn(|i| corners.iter().map(|at| at[i] / 3.0).sum());
    let from = sheet.global(middle, turns);
    dec.charge_traversal(gates.len() as u64)?;
    let mut places = vec![from];
    places.extend(pull_straight(from, &gates, on(from)));
    places.push(on(from));
    Ok((places, round))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    /// Rims and staggered holes of a band one turn round and `rows` high.
    fn band(rows: u32, around: u32) -> (Vec<Node>, Vec<Node>, Vec<Vec<Node>>) {
        let mut mesh = 0;
        let mut ring = |places: Vec<Uv>, round: f64| {
            let start = mesh;
            let mut nodes: Vec<Node> = places
                .into_iter()
                .map(|uv| {
                    mesh += 1;
                    Node { uv, mesh: mesh - 1 }
                })
                .collect();
            let uv = [nodes[0].uv[0] + round, nodes[0].uv[1]];
            nodes.push(Node { uv, mesh: start });
            nodes
        };
        let mut rim = |height: f64| {
            let places = (0..32).map(|i| [f64::from(i) / 32.0, height]).collect();
            ring(places, 1.0)
        };
        let (low, high) = (rim(-1.0), rim(f64::from(rows)));
        let step = 1.0 / f64::from(around);
        let mut holes = Vec::new();
        for row in 0..rows {
            for i in 0..around {
                let u = step * (f64::from(i) + 0.5 * f64::from(row % 2));
                let places = (0..16)
                    .map(|k| {
                        let (sin, cos) = (std::f64::consts::TAU * f64::from(k) / 16.0).sin_cos();
                        [u + step * 0.3 * cos, f64::from(row) - 0.4 * sin]
                    })
                    .collect();
                holes.push(ring(places, 0.0));
            }
        }
        (low, high, holes)
    }

    fn meets(from: Uv, to: Uv, hole: &[Node]) -> bool {
        hole.windows(2).any(|pair| {
            (-60..=60).any(|turns| {
                let [a, b] = [pair[0].uv, pair[1].uv].map(|uv| [uv[0] + f64::from(turns), uv[1]]);
                turn(from, to, a) * turn(from, to, b) <= 0.0
                    && turn(a, b, from) * turn(a, b, to) <= 0.0
            })
        })
    }

    /// The way meets no hole on any turn, and four times the holes cost four
    /// times the work, however many places the way has.
    #[test]
    fn the_way_between_holes_is_clear_and_costs_what_the_holes_do() {
        let frame = Frame::along([1, 0], [Some(1.0), None]).unwrap();
        let mut costs = Vec::new();
        for (rows, around) in [(5, 8), (20, 8), (80, 8), (320, 8), (320, 2)] {
            let (low, high, holes) = band(rows, around);
            let (cut, work) = with_operation_budget(10_000_000, || {
                way_across([&low, &high], &holes, &frame, &mut Decider::default())
            });
            let cut = cut.unwrap().unwrap();
            costs.push(work.used as f64);
            let end = |rim: &[Node], (station, turns): (usize, Turns)| {
                let by = frame.shift(turns);
                [rim[station].uv[0] + by[0], rim[station].uv[1] + by[1]]
            };
            let mut places = vec![end(&low, cut.low)];
            places.extend(cut.places);
            places.push(end(&high, cut.high));
            for pair in places.windows(2) {
                assert!(
                    !holes.iter().any(|hole| meets(pair[0], pair[1], hole)),
                    "{rows} rows of {around}: {pair:?}"
                );
            }
        }
        for pair in costs[..4].windows(2) {
            assert!(pair[1] < pair[0] * 4.4, "{costs:?}");
        }
    }

    /// Each gate is looked at once, and the pulled way goes through every one.
    #[test]
    fn a_pulled_way_goes_through_its_gates() {
        // Gates up a stair that turns back on itself.
        let gates: Vec<[Uv; 2]> = (1..200)
            .map(|i| {
                let y = f64::from(i);
                let x = 6.0 * (y * 0.35).sin();
                [[x + 1.0, y], [x - 1.0, y]]
            })
            .collect();
        let places = pull_straight([0.0, 0.0], &gates, [0.0, 200.0]);
        assert!(places.len() < 120, "{}", places.len());
        let way: Vec<Uv> = [[0.0, 0.0]]
            .into_iter()
            .chain(places)
            .chain([[0.0, 200.0]])
            .collect();
        for [right, left] in gates {
            let height = right[1];
            let leg = way
                .windows(2)
                .find(|leg| leg[0][1] <= height && leg[1][1] >= height);
            let [a, b] = [leg.unwrap()[0], leg.unwrap()[1]];
            let along = if b[1] > a[1] {
                (height - a[1]) / (b[1] - a[1])
            } else {
                0.0
            };
            let x = a[0] + along * (b[0] - a[0]);
            assert!((left[0]..=right[0]).contains(&x), "{x} at {height}");
        }
    }
}
