//! How deep two solids go into each other.
//!
//! Solids that are made to fit miss each other by rounding, or overlap by it,
//! and either way they touch. One length tells: how deep a place of either
//! boundary lies in the other solid at most.
//!
//! A piece of one boundary is bounded by what is near it. A wall is the whole
//! surface of a face near the piece, with its front out of the other solid
//! ([`Wall`]). Three things may be seen of a piece and the walls, and each bounds
//! the depth by how far the two sides miss the walls:
//!
//! - The piece is in front of the own surface of every face near it. A place in
//!   the other solid is as far behind the surface of the face nearest to it as it
//!   is deep ([`Deep::before_theirs`]).
//! - The piece is in front of all of some walls, and every place of the other
//!   boundary near it is behind one or another of them. A step in front of them
//!   all then leaves the other solid ([`Deep::behind_one`]).
//! - The other boundary is behind all of some walls, and every place of the piece
//!   is in front of one or another of them ([`Deep::before_one`]). What is not
//!   behind them all may be behind one more wall that the piece is in front of.
//!
//! For the last two something must say that the front is out of the other solid.
//! Nothing of its boundary is there, so one place tells ([`Deep::leaves`]).
//!
//! Nothing is said of the kinds of the two faces or of how their edges run. A face
//! on a face, a pin in its bore, a ball on a plate and what stands in a corner
//! need no rule of their own. Where no walls serve, the piece is halved. Most of
//! a face is far from the other solid or needs one wall for all of it, so what is
//! halved is where the two meet, and there the bounds close in as the square of
//! the size.
//!
//! Two solids with the same room inside have no boundary deep in either, so depth
//! alone does not tell a touch. Where the boundaries run together the insides must
//! be on opposite sides, and every piece shows it for itself ([`Deep::opposed`]):
//!
//! Let no boundary be deeper than T in the other solid, and let both solids hold a
//! ball of more than 2T about one place. The part of the first solid that is at
//! least 2T deep has that place in a part that hangs together, and nothing of the
//! second boundary comes there, so all of that part is in the second solid. Its
//! skin lies 2T straight under places of the first boundary. So what lies 2T under
//! the places of one of the two boundaries has to be out of the other solid. Far
//! from the other boundary it is, since the place itself is. Near it a way of less
//! than T from there, along which the first solid is still more than T deep, has to
//! lead to where the other solid is known not to be.
//!
//! Faces that lie flush cannot show it, and need not while they look one way
//! ([`Deep::looks_one_way`]): a skin is closed, so somewhere it lies under a face
//! that looks another way. Nothing is said of lumps or of what joins them. What is
//! not looked for is a skin held there by an edge that points inward, with another
//! part of the first boundary less than 4T across from it.
//!
//! A ball in both solids settles the opposite and is looked for first. Everything
//! else is left open.
//!
//! The proofs run in machine intervals rounded outward. Plain numbers choose what
//! to try, and may refuse, but prove nothing.

use super::cell::{
    Cell, F3, Net, P3, bounds, boxes_apart, cross, dot, fdot, fminus, hulls_apart, length, middle,
    minus, plus, point, take_work, times, work,
};
use super::trim::{Trim, Where};
use super::wall::{Rise, Wall, climb, plane};
use super::{Box3, Side, What, least_of, rings_apart};
use catallax_boolean::{Containment, classify_point};
use catallax_numbers::{Decider, Outcome, Rational, Real, Refusal};
use catallax_shapes::Point3;
use catallax_topology::{BodyId, FaceId, Model, Sense};
use std::{
    cell::{Cell as Count, OnceCell, RefCell},
    collections::{BTreeMap, BTreeSet},
    rc::Rc,
};

/// Pieces one direction may look at.
const STEPS: usize = 4_000;
/// A piece this small is cut no further for a spline to measure it.
const NEAR: f64 = 0.05;
/// Parts of a piece that one height may take.
const LOOKS: usize = 400;
/// Places asked exactly whether they are in the other solid.
const ASKED: usize = 600;
/// Of these, places that seem to be deep in it.
const SUNK: usize = 48;
/// Parts of faces looked at altogether.
const LOOKED: usize = 60_000;
/// What the ways of a wall may change within the reach ([`Wall::rise`]).
const BENT: f64 = 0.005;
/// Cuts to show that what is under a boundary is out of the other solid.
const TURNS: usize = 400;

/// What is known of the depth.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Depth {
    /// The two were proved to touch exactly, so nothing was measured.
    Exact,
    /// No place of either boundary is deeper in the other solid than this.
    Within(f64),
    /// A place of a boundary is deeper in the other solid than asked, or lies that
    /// deep in both. Both solids hold a ball of this radius about this place. A
    /// radius of zero says that none was found.
    Deeper([f64; 3], f64),
    /// Neither is proved.
    Open,
}

/// Part of a face, and the piece of its surface that holds it.
#[derive(Clone)]
struct Piece {
    /// The face's place in its side's list, and the piece's own in the face's.
    at: usize,
    root: usize,
    cell: Cell,
    inside: Where,
    /// A closer hull of a whole flat face: that of its edges.
    held: Option<Rc<Cell>>,
    /// The parts of its sides that are in the face, once they were asked for.
    sides: Rc<OnceCell<Option<Vec<Cell>>>>,
}

impl Piece {
    fn hull(&self) -> &Cell {
        self.held.as_deref().unwrap_or(&self.cell)
    }
    fn reach(&self) -> f64 {
        self.cell.measure(0)[0].max(self.cell.measure(1)[0])
    }
}

/// A piece and every piece of the other boundary near it.
struct Task {
    own: Piece,
    near: Vec<Piece>,
}

/// The pieces that a face starts as, once they were asked for.
type Roots = OnceCell<Option<Rc<Vec<Piece>>>>;
/// Walls, each with how far a piece may be behind it.
type Walls = Vec<(Rc<Wall>, Option<f64>)>;
/// The walls in use, each with how high the other pieces reach over it.
type Group = BTreeMap<usize, f64>;

/// Part of a face while its greatest height is looked for.
enum Bit {
    Face(Cell, Where),
    /// A whole edge that nothing has asked for yet. Some take long to trace.
    Unseen(usize),
    /// An edge, as far as the piece reaches.
    Edge(Cell),
    /// A curve on the face.
    Curve(Cell),
}

enum Step {
    /// The piece is no deeper than this, and whether what is under it was shown to
    /// be out of the other solid.
    Held(f64, bool),
    Halve([usize; 2]),
    /// Nothing narrows the piece further.
    Lost,
}

/// What some walls say of a piece.
#[derive(Clone, Copy)]
enum Try {
    /// It is no deeper than this, and whether they show what is under it to be
    /// out of the other solid.
    Held(f64, bool),
    /// They part it from the rest, but it is too large to say how.
    Wide,
    /// This neighbour is on both sides of them.
    Failed(usize),
}

pub(super) struct Deep<'s, 'a> {
    sides: &'s [Side<'a>; 2],
    bodies: [BodyId; 2],
    own: usize,
    /// The length asked about.
    limit: f64,
    /// How far each edge and face may be from the one it stands for.
    loose: [Vec<f64>; 2],
    /// How far from a piece the other boundary matters.
    reach: f64,
    roots: [Vec<Roots>; 2],
    outlines: [Vec<OnceCell<Option<Outline>>>; 2],
    /// The round and flat walls so far, by side and face.
    walls: RefCell<BTreeMap<[usize; 2], Rc<Wall>>>,
    asked: Count<usize>,
    sunken: Count<usize>,
    /// Places of the piece in hand found too far behind a wall.
    lowest: RefCell<Vec<F3>>,
    /// Places of this boundary that were not found deep.
    tried: RefCell<BTreeSet<[u64; 3]>>,
    /// The heights of the neighbours in hand over the walls in hand.
    ups: RefCell<BTreeMap<(usize, usize), Option<f64>>>,
    /// The place of a neighbour last found too high over a wall.
    highest: Count<Option<F3>>,
    looked: Count<usize>,
    /// The most of these that one direction may take.
    looks: usize,
    /// The most that two faces with a wall between them may be off together.
    beside: Count<f64>,
    /// The most that a boundary may be deep in the other solid ([`Self::opposed`]).
    thick: f64,
    /// Whether the pieces in hand have to show what is under them.
    turning: Count<bool>,
    scratch: RefCell<Option<Model>>,
}

fn low(range: [f64; 2]) -> f64 {
    range[0]
}

impl<'s, 'a> Deep<'s, 'a> {
    pub(super) fn new(
        sides: &'s [Side<'a>; 2],
        bodies: [BodyId; 2],
        limit: f64,
        loose: [Vec<f64>; 2],
    ) -> Self {
        let most = |side: usize| loose[side].iter().fold(0.0_f64, |m, x| m.max(*x));
        let thick = limit + most(0) + most(1);
        // Two ways of twice that much, and once for how deep the first begins.
        let reach = 5.0 * thick;
        Self {
            sides,
            bodies,
            own: 0,
            limit,
            reach,
            roots: [0, 1].map(|side| sides[side].things.iter().map(|_| OnceCell::new()).collect()),
            outlines: [0, 1]
                .map(|side| sides[side].things.iter().map(|_| OnceCell::new()).collect()),
            walls: RefCell::new(BTreeMap::new()),
            asked: Count::new(0),
            sunken: Count::new(0),
            lowest: RefCell::new(Vec::new()),
            tried: RefCell::new(BTreeSet::new()),
            ups: RefCell::new(BTreeMap::new()),
            highest: Count::new(None),
            looked: Count::new(0),
            looks: LOOKED,
            beside: Count::new(0.0),
            thick,
            turning: Count::new(false),
            scratch: RefCell::new(None),
            loose,
        }
    }

    /// A deep place where most solids that overlap have one: amid a face, under it
    /// where the other solid is on the same side, or at a corner. This costs little
    /// and comes before anything is bounded.
    pub(super) fn look(&mut self, dec: &mut Decider) -> Result<Option<Depth>, Refusal> {
        for corners in [false, true] {
            for own in 0..2 {
                self.own = own;
                self.walls.borrow_mut().clear();
                self.sunken.set(0);
                let found = if corners {
                    self.corners(dec)?
                } else {
                    self.middles(dec)?
                };
                if let Some(found) = found {
                    return Ok(Some(self.with_room(found, dec)?));
                }
            }
        }
        Ok(None)
    }

    /// The depth of both boundaries, and how far the faces that meet may be off.
    pub(super) fn run(mut self, dec: &mut Decider) -> Result<(Depth, f64), Refusal> {
        let depth = self.proved(0, dec)?;
        let depth = self.with_room(depth, dec)?;
        Ok((depth, self.beside.get()))
    }

    /// A deep place with a ball in both solids, where one is found.
    fn with_room(&self, found: Depth, dec: &mut Decider) -> Result<Depth, Refusal> {
        let found = match found {
            Depth::Deeper(at, 0.0) => {
                let (at, room) = self.ball(&at, dec).unwrap_or((at, 0.0));
                Depth::Deeper(at, room)
            }
            found => found,
        };
        self.settle(dec)?;
        Ok(found)
    }

    /// Charges what was done since the last time.
    fn settle(&self, dec: &mut Decider) -> Result<(), Refusal> {
        dec.charge_work(take_work())
    }

    /// The depth from bounds of every piece. Of the places that seem deep, as many
    /// as `sunken` says count as looked at already.
    fn proved(&mut self, sunken: usize, dec: &mut Decider) -> Result<Depth, Refusal> {
        let mut most = 0.0_f64;
        let mut left: [Vec<Task>; 2] = [Vec::new(), Vec::new()];
        // One of the boundaries is enough to show what is under it.
        self.turning.set(true);
        for own in 0..2 {
            self.start(own, sunken);
            match self.one(&mut left[own], dec)? {
                Depth::Within(depth) => most = most.max(depth),
                other => return Ok(other),
            }
            if self.turning.get() && self.looks_one_way(&left[own], dec) {
                self.turning.set(false);
            }
        }
        if !self.turning.get() {
            return Ok(Depth::Within(most));
        }
        for (own, left) in left.into_iter().enumerate() {
            self.start(own, sunken);
            match self.turned(left, dec)? {
                Depth::Within(_) => return Ok(Depth::Within(most)),
                Depth::Open => {}
                deeper => return Ok(deeper),
            }
        }
        Ok(Depth::Open)
    }

    fn start(&mut self, own: usize, sunken: usize) {
        self.own = own;
        self.tried.borrow_mut().clear();
        self.walls.borrow_mut().clear();
        self.looked.set(0);
        self.sunken.set(sunken);
    }

    fn other(&self) -> usize {
        1 - self.own
    }
    fn allowed(&self, own: usize, near: usize) -> f64 {
        self.limit + self.loose[self.own][own] + self.loose[self.other()][near]
    }

    /// The pieces that a whole face starts as.
    fn roots(&self, side: usize, at: usize, dec: &mut Decider) -> Option<Rc<Vec<Piece>>> {
        self.roots[side][at]
            .get_or_init(|| {
                let own = &self.sides[side];
                let What::Face(face) = own.things[at].what else {
                    return None;
                };
                let pieces = if own.things[at].flat {
                    vec![self.flat(side, at, face, dec)?]
                } else {
                    let mut cells = own.cells(at, None, dec)?.to_vec();
                    if own.surface(at, dec).is_none() {
                        cells = little_bent(cells, dec)?;
                    }
                    let whole = matches!(own.trim(at, dec), Trim::Whole(_));
                    let inside = if whole { Where::In } else { Where::Across };
                    cells
                        .iter()
                        .enumerate()
                        .map(|(root, cell)| Piece {
                            at,
                            root,
                            cell: cell.clone(),
                            inside,
                            held: None,
                            sides: Rc::default(),
                        })
                        .collect()
                };
                Some(Rc::new(pieces))
            })
            .clone()
    }

    /// A flat face as the rectangle round it, along its longest edge.
    fn flat(&self, side: usize, at: usize, face: FaceId, dec: &mut Decider) -> Option<Piece> {
        let own = &self.sides[side];
        let frame = own.surface(at, dec)?.frame.clone();
        let mut controls: Vec<P3> = Vec::new();
        let mut long = (0.0_f64, [1.0, 0.0]);
        for (edge, _) in own.around(face) {
            for cell in own.cells(edge, None, dec)?.iter() {
                let row: Vec<P3> = cell.hull().iter().map(|p| frame.local(p)).collect();
                if let [a, b] = row.as_slice() {
                    let way = [0, 1].map(|k| b[k].mid() - a[k].mid());
                    let far = way[0].hypot(way[1]);
                    if far > long.0 {
                        long = (far, way.map(|x| x / far));
                    }
                }
                controls.extend(row);
            }
        }
        if controls.is_empty() {
            return None;
        }
        let [c, s] = long.1.map(point);
        let square = c.square() + s.square();
        let turned: Vec<P3> = controls
            .iter()
            .map(|[x, y, _]| {
                [
                    (*x * c + *y * s) / square,
                    (*y * c - *x * s) / square,
                    point(0.0),
                ]
            })
            .collect();
        let [u, v, _] = bounds(&turned);
        let corner = |u: f64, v: f64| {
            let (u, v) = (point(u), point(v));
            frame.world([u * c - v * s, u * s + v * c, point(0.0)])
        };
        let corners = [
            corner(u[0], v[0]),
            corner(u[0], v[1]),
            corner(u[1], v[0]),
            corner(u[1], v[1]),
        ];
        let one = point(1.0);
        let net = Net::new(
            corners
                .iter()
                .map(|p| super::cell::weighted(p, one))
                .collect(),
            [2, 2],
        )?;
        let edges = controls
            .iter()
            .map(|[x, y, _]| super::cell::weighted(&frame.world([*x, *y, point(0.0)]), one))
            .collect::<Vec<_>>();
        let count = edges.len();
        Some(Piece {
            at,
            root: 0,
            cell: Cell::Net(net),
            inside: Where::Across,
            held: Some(Rc::new(Cell::Net(Net::new(edges, [count, 1])?))),
            sides: Rc::default(),
        })
    }

    /// The outline of a flat face in plain numbers.
    fn outline(&self, side: usize, at: usize, dec: &mut Decider) -> Option<&Outline> {
        const STEPS: usize = 32;
        self.outlines[side][at]
            .get_or_init(|| {
                let own = &self.sides[side];
                let What::Face(face) = own.things[at].what else {
                    return None;
                };
                if !own.things[at].flat {
                    return None;
                }
                let frame = &own.surface(at, dec)?.frame;
                let mut outline = Outline {
                    frame: [
                        middle(&frame.at),
                        middle(&frame.axes[0]),
                        middle(&frame.axes[1]),
                    ],
                    edges: Vec::new(),
                    ways: Vec::new(),
                };
                for (edge, _) in own.around(face) {
                    outline
                        .edges
                        .extend(own.cells(edge, None, dec)?.iter().cloned());
                }
                let mut ways = Vec::new();
                for (edge, cell) in outline.edges.iter().enumerate() {
                    let bent = cell.net().is_none_or(|net| net.count[0] > 2);
                    let steps = if bent { STEPS } else { 1 };
                    let share = |i: usize| i as f64 / steps as f64;
                    let seen = |i: usize| outline.seen(&cell.near([share(i), 0.0]));
                    ways.extend((0..steps).map(|i| Way {
                        ends: [seen(i), seen(i + 1)],
                        edge,
                        shares: [share(i), share(i + 1)],
                    }));
                }
                outline.ways = ways;
                Some(outline)
            })
            .as_ref()
    }

    /// Whether a place of a piece seems to be in its face.
    fn seems_in(&self, side: usize, piece: &Piece, p: &F3, dec: &mut Decider) -> bool {
        if piece.inside != Where::Across {
            return true;
        }
        if let Some(outline) = self.outline(side, piece.at, dec) {
            return outline.holds(p);
        }
        let spot = Cell::Net(Net::single(p.map(point)));
        self.sides[side].trim(piece.at, dec).locate(&spot, dec) == Where::In
    }

    /// The sides of a piece as far as they are in its face, with a little more
    /// where they leave it.
    fn sides_in(&self, side: usize, piece: &Piece, dec: &mut Decider) -> Option<Vec<Cell>> {
        let little = self.limit / 256.0;
        let net = piece.cell.net()?;
        let trim = self.sides[side].trim(piece.at, dec);
        let mut out = Vec::new();
        for (axis, last) in [(0, false), (0, true), (1, false), (1, true)] {
            let whole = net.side(axis, last)?;
            if piece.inside != Where::Across {
                out.push(Cell::Net(whole));
                continue;
            }
            // A flat piece has straight sides, which are cut where they seem to
            // pass an edge. What is left between is placed for sure.
            let long = Cell::Net(whole.clone()).measure(0)[0];
            let mut open: Vec<Net> = Vec::new();
            let ends = [whole.near([0.0; 2]), whole.near([1.0, 0.0])];
            let flat = self.outline(side, piece.at, dec);
            // A side along an edge is never told from it, and counts as in.
            if flat.is_some_and(|outline| outline.follows(&ends[0], &ends[1])) {
                out.push(Cell::Net(whole));
                continue;
            }
            // Where a side passes an edge, one half after another is told from it.
            // With both halves open time after time the side runs along the edge, and
            // stays in as well.
            let mut left = if flat.is_some() { [120; 2] } else { [24, 2] };
            let passes = flat.map_or_else(Vec::new, |outline| outline.passes(&ends[0], &ends[1]));
            let step = little / long.max(little);
            let mut cuts = vec![0.0];
            for t in passes {
                cuts.extend([t - step, t + step]);
            }
            cuts.push(1.0);
            let cuts: Vec<f64> = cuts.into_iter().map(|t| t.clamp(0.0, 1.0)).collect();
            for pair in cuts.windows(2) {
                if pair[1] > pair[0] {
                    open.push(whole.between(point(pair[0]), point(pair[1]))?);
                }
            }
            while let Some(part) = open.pop() {
                let ends = [part.near([0.0; 2]), part.near([1.0, 0.0])];
                let cell = Cell::Net(part);
                if flat.is_some_and(|outline| outline.follows(&ends[0], &ends[1])) {
                    out.push(cell);
                    continue;
                }
                let mut parts = vec![cell];
                while let Some(cell) = parts.pop() {
                    match trim.locate(&cell, dec) {
                        Where::Out => {}
                        Where::Across
                            if left.iter().all(|left| *left > 0)
                                && cell.measure(0)[0] > 4.0 * little =>
                        {
                            left[0] -= 1;
                            let halves = cell.halves(0, dec)?;
                            let open = halves
                                .iter()
                                .all(|half| trim.locate(half, dec) == Where::Across);
                            left[1] -= usize::from(open);
                            parts.extend(halves);
                        }
                        _ => out.push(cell),
                    }
                }
            }
        }
        Some(out)
    }

    /// Whether a face's natural normal points out of its solid.
    fn is_out(&self, side: usize, at: usize) -> bool {
        let What::Face(face) = self.sides[side].things[at].what else {
            return true;
        };
        self.sides[side].model.face(face).sense == Sense::Same
    }

    /// The surface of a piece's face as a wall, with the other solid at its back.
    /// A spline is taken as it stands next to a place.
    fn wall(&self, side: usize, piece: &Piece, by: &F3, dec: &mut Decider) -> Option<Rc<Wall>> {
        // The front is out of the other solid, and into this one.
        let front = if self.is_out(side, piece.at) == (side == self.other()) {
            1.0
        } else {
            -1.0
        };
        let Some(carrier) = self.sides[side].surface(piece.at, dec) else {
            let roots = self.roots(side, piece.at, dec)?;
            return Wall::sheet(roots[piece.root].cell.net()?, by, front).map(Rc::new);
        };
        let mut walls = self.walls.borrow_mut();
        let wall = walls
            .entry([side, piece.at])
            .or_insert_with(|| Rc::new(Wall::round(carrier.clone(), front)));
        Some(wall.clone())
    }

    /// The greatest height of a piece of a face over a wall, or under it with a
    /// sign of minus one, a little too large at most. Over several walls the
    /// height is the least of theirs, each with a number of its own added. Nothing
    /// where it is more than the limit or stays unknown.
    ///
    /// The height is greatest on an edge of the face, on a side of the piece, or
    /// where it changes neither way inside. So a piece that reaches beyond the
    /// face is not measured there.
    fn top(
        &self,
        side: usize,
        piece: &Piece,
        (walls, sign): (&[(&Wall, f64)], f64),
        limit: f64,
        dec: &mut Decider,
    ) -> Option<f64> {
        let fine = self.limit / 64.0;
        let floor = -4.0 * self.reach;
        let measured = |(wall, more): &(&Wall, f64), cell: &Cell| {
            let [lo, hi] = wall.heights(cell);
            let [lo, hi] = if sign > 0.0 { [lo, hi] } else { [-hi, -lo] };
            [
                (point(lo) + point(*more)).lo(),
                (point(hi) + point(*more)).hi(),
            ]
        };
        // The bound, and how far below it the piece reaches at most.
        // A spline takes longest to measure, and is left out where another wall is
        // low enough already.
        let high = |cell: &Cell, known: f64| {
            let mut least = [f64::INFINITY; 2];
            for spline in [false, true] {
                if spline && least[1] <= fine.max(known + fine) {
                    return [least[1], f64::INFINITY];
                }
                for wall in walls.iter().filter(|(wall, _)| wall.is_spline() == spline) {
                    let [lo, hi] = measured(wall, cell);
                    least = [least[0].min(lo), least[1].min(hi)];
                }
            }
            [least[1], least[1] - least[0]]
        };
        let near = |p: &F3| {
            walls.iter().fold(f64::INFINITY, |m, (wall, more)| {
                m.min(sign * wall.near(p) + more)
            })
        };
        // The least of the heights has no greatest value inside a piece along
        // which every one that may be the least changes the same way.
        let leans = |cell: &Cell| {
            if let [(wall, _)] = walls {
                return wall.leans(cell);
            }
            let heights: Vec<[f64; 2]> = walls.iter().map(|wall| measured(wall, cell)).collect();
            let least = heights.iter().fold(f64::INFINITY, |m, h| m.min(h[1]));
            let may = walls.iter().zip(&heights).filter(|(_, h)| h[0] <= least);
            let normals: Option<Vec<P3>> = may.map(|((wall, _), _)| wall.normal(cell)).collect();
            normals.is_some_and(|normals| lean_together(cell, &normals))
        };
        let own = &self.sides[side];
        let mut best = (f64::NEG_INFINITY, [0.0; 3]);
        let better = |best: &mut (f64, F3), p: F3| {
            let high = near(&p);
            if high > best.0 {
                *best = (high, p);
            }
        };
        // A place of the piece that is too high ends it at once, and needs no proof.
        for p in self.places(piece) {
            if near(&p) > limit && self.seems_in(side, piece, &p, dec) {
                better(&mut best, p);
                break;
            }
        }
        if best.0 > limit {
            self.note(best.1, sign);
            return None;
        }
        let is_ready = self.is_ready(side, piece.at);
        let held = bounds(piece.cell.hull());
        let mut open: Vec<([f64; 2], Bit)> = Vec::new();
        if piece.held.is_some() {
            let [bound, wide] = high(piece.hull(), best.0);
            if bound <= floor || wide <= fine {
                return Some(bound);
            }
        } else {
            let sides = piece.sides.get_or_init(|| self.sides_in(side, piece, dec));
            for part in sides.as_ref()? {
                open.push((high(part, best.0), Bit::Curve(part.clone())));
            }
        }
        // The sides of a whole flat face's rectangle are none of the face's own.
        if piece.held.is_some() || piece.inside == Where::Across {
            let What::Face(face) = own.things[piece.at].what else {
                return None;
            };
            for (edge, _) in own.around(face) {
                let thing = &own.things[edge];
                if thing.cells.get().is_none() {
                    let whole = boxed(&thing.bounds)?;
                    if boxes_apart(&thing.bounds, &held) <= 0.0 {
                        open.push((high(&whole, best.0), Bit::Unseen(edge)));
                    }
                    continue;
                }
                let close = self.close_parts(side, edge, piece, dec)?;
                for part in &close {
                    for p in part.ends() {
                        if boxes_apart(&bounds(&[p]), &held) <= 0.0 {
                            better(&mut best, middle(&p));
                        }
                    }
                }
                if best.0 > limit {
                    self.note(best.1, sign);
                    return None;
                }
                for part in close {
                    open.push((high(&part, best.0), Bit::Edge(part)));
                }
            }
        }
        open.push((
            high(&piece.cell, best.0),
            Bit::Face(piece.cell.clone(), piece.inside),
        ));
        for _ in 0..LOOKS {
            self.looked.set(self.looked.get() + 1);
            if self.looked.get() > self.looks {
                return None;
            }
            let Some(at) = (0..open.len()).max_by(|&i, &j| open[i].0[0].total_cmp(&open[j].0[0]))
            else {
                return Some(floor);
            };
            let ([bound, wide], bit) = open.swap_remove(at);
            if best.0 > limit {
                self.note(best.1, sign);
                return None;
            }
            // In front is enough, however far, and a small part of what is allowed
            // need not be known closely.
            // Next to the limit it is known more closely.
            let close = if bound <= self.limit / 2.0 {
                fine.max(bound / 4.0)
            } else {
                let room = (limit - best.0) / 8.0;
                room.clamp(self.limit / 512.0, fine)
            };
            if bound <= fine || bound <= best.0 + close {
                return Some(bound);
            }
            // All of it is this high, unless it is out of the face.
            if let Bit::Face(cell, Where::Across) = &bit
                && (is_ready || bound - wide > best.0.max(0.0) + fine)
                && own.trim(piece.at, dec).locate(cell, dec) == Where::Out
            {
                continue;
            }
            if wide <= close.min(fine) {
                return Some(bound);
            }
            // Not to be measured from this wall as a whole. A curve is cut until
            // it is.
            let short = match &bit {
                Bit::Face(..) => true,
                Bit::Unseen(_) => false,
                Bit::Edge(cell) | Bit::Curve(cell) => cell.measure(0)[0] < NEAR,
            };
            if bound == f64::INFINITY && short {
                return None;
            }
            let known = best.0;
            let mut put = |cell: Cell, bit: fn(Cell, Where) -> Bit, inside: Where| {
                let [own, wide] = high(&cell, known);
                open.push(([own.min(bound), wide], bit(cell, inside)));
            };
            match bit {
                Bit::Face(cell, inside) => {
                    if leans(&cell) {
                        continue;
                    }
                    if inside != Where::Across {
                        better(&mut best, cell.near([0.5; 2]));
                    }
                    for half in cell.halves(self.bent(&near, &cell), dec)? {
                        put(half, Bit::Face, inside);
                    }
                }
                Bit::Unseen(edge) => {
                    for part in self.close_parts(side, edge, piece, dec)? {
                        put(part, |cell, _| Bit::Edge(cell), Where::In);
                    }
                }
                Bit::Edge(cell) => {
                    for p in cell.ends() {
                        if boxes_apart(&bounds(&[p]), &held) <= 0.0 {
                            better(&mut best, middle(&p));
                        }
                    }
                    for half in cell.halves(0, dec)? {
                        if boxes_apart(&bounds(half.hull()), &held) <= 0.0 {
                            put(half, |cell, _| Bit::Edge(cell), Where::In);
                        }
                    }
                }
                Bit::Curve(cell) => {
                    for p in cell.ends() {
                        better(&mut best, middle(&p));
                    }
                    for half in cell.halves(0, dec)? {
                        put(half, |cell, _| Bit::Curve(cell), Where::In);
                    }
                }
            }
        }
        // Far from the origin rounding may keep it from being known closely.
        let bound = open.iter().fold(best.0, |m, ([up, _], _)| m.max(*up));
        (bound <= limit).then_some(bound)
    }

    /// How high another piece reaches over some walls near a piece, if no more
    /// than the limit ([`Self::top`]). Only what is near the first piece counts,
    /// so a piece that is too high elsewhere is cut and its far parts are left
    /// out. So is one that a spline cannot measure, since it measures nothing far
    /// beside it.
    fn over(
        &self,
        own: &Piece,
        piece: &Piece,
        walls: &[(&Wall, f64)],
        limit: f64,
        cuts: usize,
        dec: &mut Decider,
    ) -> Option<f64> {
        let mut high = f64::NEG_INFINITY;
        let mut open = vec![piece.clone()];
        // Cuts to what a spline can measure, and to leave out what is far.
        let mut left = [48, cuts];
        while let Some(part) = open.pop() {
            let blind = self.is_blind(&part, walls);
            if !blind {
                self.highest.set(None);
                let up = self.top(self.other(), &part, (walls, 1.0), limit, dec);
                if let Some(up) = up.filter(|up| *up <= limit) {
                    high = high.max(up);
                    continue;
                }
                // Too high near the piece is too high.
                let spot = self.single(own, &self.highest.get()?);
                if hulls_apart(&spot.cell, own.hull()) <= self.reach {
                    return None;
                }
            }
            let left = &mut left[usize::from(!blind)];
            if *left == 0 {
                return None;
            }
            *left -= 1;
            let axis = usize::from(part.cell.measure(1)[0] > part.cell.measure(0)[0]);
            for cell in part.cell.halves(axis, dec)? {
                if let Some(half) = self.part_of(self.other(), &part, cell, dec)
                    && self.apart(own, &half, dec) <= self.reach
                {
                    open.push(half);
                }
            }
        }
        Some(high.max(-4.0 * self.reach))
    }

    /// How high one neighbour reaches over one wall, asked once in a step.
    fn alone(
        &self,
        task: &Task,
        (at, i): (usize, usize),
        walls: &Walls,
        dec: &mut Decider,
    ) -> Option<f64> {
        const CUTS: usize = 4;
        if let Some(known) = self.ups.borrow().get(&(at, i)) {
            return *known;
        }
        let Task { own, near } = task;
        let most = self.allowed(own.at, near[i].at);
        let up = self.over(own, &near[i], &[(&*walls[at].0, 0.0)], most, CUTS, dec);
        self.ups.borrow_mut().insert((at, i), up);
        up
    }

    /// Part of a piece, unless it is out of the face.
    fn part_of(&self, side: usize, piece: &Piece, cell: Cell, dec: &mut Decider) -> Option<Piece> {
        let inside = match piece.inside {
            Where::In => Where::In,
            _ => self.sides[side].trim(piece.at, dec).locate(&cell, dec),
        };
        (inside != Where::Out).then(|| Piece {
            cell,
            inside,
            held: None,
            sides: Rc::default(),
            ..piece.clone()
        })
    }

    /// Whether every edge of a face is known, so that placing a piece costs
    /// little. Some edges take long to trace.
    fn is_ready(&self, side: usize, at: usize) -> bool {
        let own = &self.sides[side];
        let What::Face(face) = own.things[at].what else {
            return true;
        };
        let mut edges = own.around(face);
        edges.all(|(edge, _)| own.things[edge].cells.get().is_some())
    }

    /// An edge as far as a piece reaches, in parts not much longer than it.
    fn close_parts(
        &self,
        side: usize,
        edge: usize,
        piece: &Piece,
        dec: &mut Decider,
    ) -> Option<Vec<Cell>> {
        let held = bounds(piece.cell.hull());
        let most = 1.5 * piece.reach();
        let mut close = Vec::new();
        let mut parts: Vec<Cell> = self.sides[side].cells(edge, None, dec)?.to_vec();
        while let Some(part) = parts.pop() {
            if boxes_apart(&bounds(part.hull()), &held) > 0.0 {
                continue;
            }
            if part.measure(0)[0] > most {
                parts.extend(part.halves(0, dec)?);
            } else {
                close.push(part);
            }
        }
        Some(close)
    }

    /// Keeps the place that was too far behind a wall, or in front of one.
    fn note(&self, p: F3, sign: f64) {
        if sign < 0.0 {
            self.lowest.borrow_mut().push(p);
        } else {
            self.highest.set(Some(p));
        }
    }

    /// Whether none of some walls can measure a piece.
    fn is_blind(&self, piece: &Piece, walls: &[(&Wall, f64)]) -> bool {
        const CORNERS: [[f64; 2]; 4] = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]];
        piece.reach() > NEAR
            && walls.iter().all(|(wall, _)| {
                let lost = |t: &[f64; 2]| wall.near(&piece.cell.near(*t)).is_nan();
                CORNERS.iter().any(lost) || wall.heights(&piece.cell)[1] == f64::INFINITY
            })
    }

    /// The way of a piece along which its height over a wall bends most.
    fn bent(&self, height: &dyn Fn(&F3) -> f64, cell: &Cell) -> usize {
        let Some(net) = cell.net() else { return 0 };
        if net.count[0] < 2 {
            return 1;
        }
        if net.count[1] < 2 {
            return 0;
        }
        let bend = |axis: usize| {
            [0.0, 0.5, 1.0].iter().fold(0.0_f64, |m, &at| {
                let [a, b, c] = [0.0, 0.5, 1.0]
                    .map(|t| height(&net.near(if axis == 0 { [t, at] } else { [at, t] })));
                m.max((a - 2.0 * b + c).abs())
            })
        };
        let (first, second) = (bend(0), bend(1));
        let reach = [cell.measure(0)[0], cell.measure(1)[0]];
        // Rounding, where neither way bends.
        let bent = 1e-12 * (1.0 + reach[0] + reach[1]);
        if first.max(second) > bent || first.is_nan() || second.is_nan() {
            usize::from(second > first)
        } else {
            usize::from(reach[1] > reach[0])
        }
    }

    /// A number no greater than the distance of two pieces.
    fn apart(&self, own: &Piece, near: &Piece, dec: &mut Decider) -> f64 {
        let (a, b) = (own.hull(), near.hull());
        let mut far = boxes_apart(&bounds(a.hull()), &bounds(b.hull()));
        if far > self.reach {
            return far;
        }
        if let Some(carrier) = self.sides[self.own].surface(own.at, dec) {
            far = far.max(carrier.apart(b));
        }
        if let Some(carrier) = self.sides[self.other()].surface(near.at, dec) {
            far = far.max(carrier.apart(a));
        }
        if far > self.reach {
            return far;
        }
        far.max(hulls_apart(a, b))
            .max(rings_apart(&own.cell, &near.cell))
    }

    /// The faces of the other solid near a box, whole.
    fn around(&self, held: &Box3, dec: &mut Decider) -> Option<Vec<Piece>> {
        let side = &self.sides[self.other()];
        let mut out = Vec::new();
        let mut open: Vec<usize> = side.tree.len().checked_sub(1).into_iter().collect();
        while let Some(branch) = open.pop() {
            let branch = &side.tree[branch];
            if boxes_apart(&branch.bounds, held) > self.reach {
                continue;
            }
            match branch.below {
                Err(below) => open.extend(below),
                Ok(at) => {
                    if matches!(side.things[at].what, What::Face(_)) {
                        let roots = self.roots(self.other(), at, dec)?;
                        let near = |piece: &&Piece| {
                            boxes_apart(&bounds(piece.hull().hull()), held) <= self.reach
                        };
                        out.extend(roots.iter().filter(near).cloned());
                    }
                }
            }
        }
        Some(out)
    }

    /// The depth of this side's boundary in the other solid. The pieces that do not
    /// show what is under them are put aside.
    fn one(&self, aside: &mut Vec<Task>, dec: &mut Decider) -> Result<Depth, Refusal> {
        let side = &self.sides[self.own];
        let mut open: Vec<Task> = Vec::new();
        for at in 0..side.things.len() {
            if !matches!(side.things[at].what, What::Face(_)) {
                continue;
            }
            self.settle(dec)?;
            let Some(near) = self.around(&side.things[at].bounds, dec) else {
                return Ok(Depth::Open);
            };
            if near.is_empty() {
                continue;
            }
            let Some(roots) = self.roots(self.own, at, dec) else {
                return Ok(Depth::Open);
            };
            open.extend(roots.iter().map(|own| Task {
                own: own.clone(),
                near: near.clone(),
            }));
        }
        // The first faces come out first.
        open.reverse();
        let mut most = 0.0_f64;
        let mut told: BTreeSet<usize> = BTreeSet::new();
        let mut steps = 0;
        while let Some(mut task) = open.pop() {
            self.settle(dec)?;
            steps += 1;
            if steps > STEPS || self.looked.get() > self.looks {
                return Ok(Depth::Open);
            }
            if !self.is_beside(&mut task, dec) {
                continue;
            }
            match self.step(&task, dec) {
                Step::Held(depth, opposed) => {
                    most = most.max(depth);
                    told.insert(task.own.at);
                    for near in &task.near {
                        let off = self.allowed(task.own.at, near.at) - self.limit;
                        self.beside.set(self.beside.get().max(off));
                    }
                    if !opposed {
                        if let Some(found) = self.under(&task.own, dec) {
                            return Ok(found);
                        }
                        aside.push(task);
                    }
                }
                Step::Lost => return Ok(Depth::Open),
                Step::Halve(cut) => {
                    if let Some(place) = self.deeper(&task, dec)? {
                        return Ok(Depth::Deeper(place, 0.0));
                    }
                    if !self.cut(task, cut, &mut open, dec) {
                        return Ok(Depth::Open);
                    }
                }
            }
        }
        self.shells(&told, dec).map(|found| match found {
            Depth::Within(_) => Depth::Within(most),
            other => other,
        })
    }

    /// Whether a piece has anything of the other boundary near it. Its task is
    /// brought up to what is known of the two.
    fn is_beside(&self, task: &mut Task, dec: &mut Decider) -> bool {
        let Task { own, near } = task;
        if own.inside == Where::Across && self.is_ready(self.own, own.at) {
            let trim = self.sides[self.own].trim(own.at, dec);
            own.inside = trim.locate(&own.cell, dec);
            if own.inside == Where::Out {
                return false;
            }
        }
        near.retain(|near| self.apart(own, near, dec) <= self.reach);
        self.lowest.borrow_mut().clear();
        self.ups.borrow_mut().clear();
        !near.is_empty()
    }

    /// Halves the piece of a task, or one of its neighbours.
    fn cut(
        &self,
        mut task: Task,
        [who, axis]: [usize; 2],
        open: &mut Vec<Task>,
        dec: &mut Decider,
    ) -> bool {
        let (own, piece) = match who.checked_sub(1) {
            None => (self.own, task.own.clone()),
            Some(i) => (self.other(), task.near.swap_remove(i)),
        };
        let Some(halves) = piece.cell.halves(axis, dec) else {
            return false;
        };
        let halves = halves
            .into_iter()
            .filter_map(|cell| self.part_of(own, &piece, cell, dec));
        let halves: Vec<Piece> = halves.collect();
        if who == 0 {
            for own in halves {
                let near = self.cut_down(&own, &task.near, dec);
                open.push(Task { own, near });
            }
        } else {
            task.near.extend(halves);
            open.push(task);
        }
        true
    }

    /// Whether what is under some pieces is out of the other solid. They are cut
    /// until each shows it. The part of a piece with nothing of the other boundary
    /// near it is out of the other solid, and so is what is under it.
    fn turned(&self, mut open: Vec<Task>, dec: &mut Decider) -> Result<Depth, Refusal> {
        let mut left = TURNS;
        let mut rest: Vec<Task> = Vec::new();
        while let Some(mut task) = open.pop() {
            self.settle(dec)?;
            if !self.is_beside(&mut task, dec) {
                continue;
            }
            let own = &task.own;
            let cut = match self.step(&task, dec) {
                Step::Held(_, true) => continue,
                Step::Held(_, false) => {
                    if let Some(found) = self.under(own, dec) {
                        return Ok(found);
                    }
                    let axis = usize::from(own.cell.measure(1)[0] > own.cell.measure(0)[0]);
                    [0, axis]
                }
                Step::Halve(cut) => cut,
                Step::Lost => return Ok(Depth::Open),
            };
            // What is this small and still on the same side stays so.
            if left == 0 || own.reach() < 4.0 * self.thick {
                rest.push(task);
                continue;
            }
            left -= 1;
            if !self.cut(task, cut, &mut open, dec) {
                return Ok(Depth::Open);
            }
        }
        Ok(if self.looks_one_way(&rest, dec) {
            Depth::Within(0.0)
        } else {
            Depth::Open
        })
    }

    /// Whether some pieces cannot hold a skin between them, since there is a
    /// direction that leads away from all of them or along those that are flat.
    ///
    /// Let the skin of a part that is 2T deep lie only under these pieces, and take
    /// the place of the part that is farthest in this direction. A step on in the
    /// direction comes no nearer to any place of the boundary that is 2T from there,
    /// so it stays in the part, and there is no farthest place.
    fn looks_one_way(&self, tasks: &[Task], dec: &mut Decider) -> bool {
        const TURNS: usize = 60;
        const CLEAR: f64 = 0.05;
        let side = &self.sides[self.own];
        // A flat face may come nearer by next to nothing on the way across the solid,
        // since a direction along it is known to rounding only.
        let across = side.tree.last().map_or(f64::INFINITY, |all| {
            all.bounds
                .iter()
                .fold(0.0_f64, |m, held| m.hypot(held[1] - held[0]))
        });
        let along = 1e-3 * self.limit / across.max(1.0);
        let mut ways: Vec<(P3, F3, bool)> = Vec::new();
        for task in tasks {
            let Some(way) = self.inwards(&task.own, dec) else {
                return false;
            };
            let (mid, flat) = (middle(&way), side.things[task.own.at].flat);
            let known =
                |(_, other, both): &(P3, F3, bool)| *both && fdot(other, &mid) > 1.0 - 1e-15;
            if !(flat && ways.iter().any(known)) {
                ways.push((way, mid, flat));
            }
        }
        work(20 * ways.len());
        let sum: F3 = std::array::from_fn(|k| ways.iter().map(|(_, way, _)| way[k]).sum());
        let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let axes = axes.into_iter().flat_map(|way| [way, way.map(|x| -x)]);
        let first = ways.iter().take(12).map(|(_, way, _)| *way);
        std::iter::once(sum).chain(first).chain(axes).any(|start| {
            let mut way = start;
            // The direction is turned off every piece that it leads to.
            for _ in 0..TURNS {
                let long = fdot(&way, &way).sqrt();
                if long < 1e-3 || !long.is_finite() {
                    return false;
                }
                way = way.map(|x| x / long);
                let mut turned = false;
                for (_, into, flat) in &ways {
                    let (goal, gain) = (if *flat { 0.0 } else { 2.0 * CLEAR }, fdot(into, &way));
                    if gain < goal - 1e-16 {
                        way = std::array::from_fn(|k| way[k] + (goal - gain) * into[k]);
                        turned = true;
                    }
                }
                if !turned {
                    break;
                }
            }
            let long = fdot(&way, &way).sqrt();
            long > 1e-3
                && ways.iter().all(|(into, _, flat)| {
                    let gain = dot(into, &way.map(|x| point(x / long))).lo();
                    gain > if *flat { -along } else { CLEAR / 2.0 }
                })
        })
    }

    /// The ways into this solid from a piece, each of a length of one.
    fn inwards(&self, own: &Piece, dec: &mut Decider) -> Option<P3> {
        let sign = if self.is_out(self.own, own.at) {
            -1.0
        } else {
            1.0
        };
        let way = match self.sides[self.own].surface(own.at, dec) {
            Some(carrier) => carrier.normals(&carrier.cover(&own.cell)),
            None => {
                let slopes = own.cell.slopes();
                let [a, b] = slopes.as_slice() else {
                    return None;
                };
                let normal = cross(a, b);
                let long = length(&normal);
                if long.lo() <= 0.0 {
                    return None;
                }
                normal.map(|x| x / long)
            }
        };
        Some(way.map(|x| x * point(sign)))
    }

    /// Whether what is under a piece is out of the other solid, by some walls whose
    /// common front is. Each wall comes with how far a place has to go along its
    /// way to be in front of the wall and of what is behind it.
    ///
    /// From the place 2T under one of the piece a further way of less than T has to
    /// lead there. Along a single wall's own way it gains all of its length.
    fn opposed(&self, own: &Piece, walls: &[(&Wall, f64)], dec: &mut Decider) -> bool {
        if !self.turning.get() {
            return true;
        }
        let Some(into) = self.inwards(own, dec) else {
            return false;
        };
        let mut rows: Vec<(P3, F3, f64)> = Vec::new();
        for (wall, need) in walls {
            let Some(rise) = wall.rise(&own.cell, self.reach) else {
                return false;
            };
            let along = dot(&into, &rise.change).lo() - BENT;
            let short = need / self.thick - 2.0 * along;
            rows.push((rise.change, middle(&rise.way), short + 1e-9));
        }
        if let [(.., short)] = rows.as_slice() {
            return *short < 1.0 - BENT;
        }
        // A way that gains what is missing at every wall, turned to the wall where
        // it gains too little.
        let mut way = [0.0; 3];
        for (_, front, _) in &rows {
            way = std::array::from_fn(|k| way[k] + front[k]);
        }
        for _ in 0..24 {
            let long = fdot(&way, &way).sqrt();
            if long < 1e-6 || !long.is_finite() {
                return false;
            }
            way = way.map(|x| x / long * (1.0 - BENT));
            let spare = |(change, _, short): &(P3, F3, f64)| {
                dot(change, &way.map(point)).lo() - BENT - short
            };
            let Some((least, front)) = rows
                .iter()
                .map(|row| (spare(row), row.1))
                .min_by(|a, b| a.0.total_cmp(&b.0))
            else {
                return false;
            };
            if least > 0.0 {
                return true;
            }
            way = std::array::from_fn(|k| way[k] + 0.3 * front[k]);
        }
        false
    }

    /// A ball in both solids under a piece where the other solid is on the same
    /// side of its boundary as this one.
    fn under(&self, piece: &Piece, dec: &mut Decider) -> Option<Depth> {
        [[0.5, 0.5], [0.27, 0.62]].into_iter().find_map(|share| {
            let p = piece.cell.near(share);
            let near = self.around(&p.map(|x| [x, x]), dec)?;
            self.under_place(piece, share, &near, dec)
        })
    }

    fn under_place(
        &self,
        piece: &Piece,
        share: [f64; 2],
        near: &[Piece],
        dec: &mut Decider,
    ) -> Option<Depth> {
        if self.sunken.get() >= SUNK {
            return None;
        }
        let p = piece.cell.near(share);
        let into = self.inward(piece.at, &piece.cell, share)?;
        let spot = self.single(piece, &p);
        let same = near.iter().any(|piece| {
            self.apart(&spot, piece, dec) <= self.thick
                && self
                    .wall(self.other(), piece, &p, dec)
                    .and_then(|wall| wall.foot(&p))
                    .is_some_and(|(_, front)| fdot(&front, &into) < -0.5)
        });
        if !same {
            return None;
        }
        let side = &self.sides[self.own];
        if side.trim(piece.at, dec).locate(&spot.cell, dec) != Where::In {
            return None;
        }
        self.sunken.set(self.sunken.get() + 1);
        let least = 4.0 * self.thick;
        let size = piece.reach();
        [0.3, 0.1, 0.03, 0.003, 0.0].iter().find_map(|part| {
            let deep = (part * size).max(least);
            let q: F3 = std::array::from_fn(|k| p[k] + deep * into[k]);
            let clear = (0..2).all(|side| self.clears(side, &q, deep / 2.0, dec))
                && (0..2).all(|side| self.classed(side, &q, dec) == Some(Containment::Inside));
            clear.then_some(Depth::Deeper(q, deep / 2.0))
        })
    }

    /// Neighbours cut to a few times the size of a piece, without their parts that
    /// are far from it. The halves of the piece then start from these.
    fn cut_down(&self, own: &Piece, near: &[Piece], dec: &mut Decider) -> Vec<Piece> {
        const MANY: usize = 24;
        let most = 4.0 * own.reach().max(NEAR);
        let mut out = Vec::with_capacity(near.len());
        let mut open: Vec<Piece> = near.to_vec();
        while let Some(piece) = open.pop() {
            if self.apart(own, &piece, dec) > self.reach {
                continue;
            }
            let axis = usize::from(piece.cell.measure(1)[0] > piece.cell.measure(0)[0]);
            let halves = (piece.reach() > most && out.len() + open.len() < MANY)
                .then(|| piece.cell.halves(axis, dec))
                .flatten();
            let Some(halves) = halves else {
                out.push(piece);
                continue;
            };
            for cell in halves {
                open.extend(self.part_of(self.other(), &piece, cell, dec));
            }
        }
        out
    }

    /// Whether some way or other holds a piece out of the other solid.
    fn step(&self, task: &Task, dec: &mut Decider) -> Step {
        let Task { own, near } = task;
        // The depth by ways that say nothing of what is under the piece.
        let mut held = f64::INFINITY;
        let mut told = |found: Try| match found {
            Try::Held(depth, true) => Some(Step::Held(depth, true)),
            Try::Held(depth, false) => {
                held = held.min(depth);
                None
            }
            _ => None,
        };
        // A small piece next to a place of the other boundary.
        if own.reach() < self.limit {
            const EDGE: f64 = 1e-9;
            for piece in near {
                let [_, q] = self.closest(own, piece);
                let spot = q.map(point);
                let far = own
                    .hull()
                    .hull()
                    .iter()
                    .fold(0.0_f64, |m, p| m.max(length(&minus(p, &spot)).hi()));
                let inside = match piece.inside {
                    Where::Across => {
                        let trim = self.sides[self.other()].trim(piece.at, dec);
                        trim.locate(&Cell::Net(Net::single(spot)), dec)
                    }
                    known => known,
                };
                if far + EDGE <= self.limit && matches!(inside, Where::In | Where::Nearly) {
                    let opposed = !self.turning.get();
                    if let Some(step) = told(Try::Held(far + EDGE, opposed)) {
                        return step;
                    }
                }
            }
        }
        // Every wall with how far the piece may be behind it.
        let mut walls: Walls = Vec::new();
        let mut names: Vec<[usize; 3]> = Vec::new();
        let most = near
            .iter()
            .map(|near| self.allowed(own.at, near.at))
            .fold(self.limit, f64::max);
        let mut add = |name: [usize; 3], wall: Rc<Wall>, walls: &mut Walls, dec: &mut Decider| {
            if let Some(at) = names.iter().position(|known| *known == name) {
                return at;
            }
            names.push(name);
            // A piece lies on its own surface.
            let behind = if name[..2] == [self.own, own.at] {
                Some(0.0)
            } else {
                self.top(self.own, own, (&[(&wall, 0.0)], -1.0), most, dec)
            };
            walls.push((wall, behind));
            walls.len() - 1
        };
        let centre = own.cell.near([0.5; 2]);
        // A spline's spans are walls of their own, any other surface is one.
        let name = |side: usize, piece: &Piece, dec: &mut Decider| {
            let whole = self.sides[side].surface(piece.at, dec).is_some();
            [side, piece.at, if whole { 0 } else { piece.root }]
        };
        let mut theirs: Vec<Option<usize>> = Vec::with_capacity(near.len());
        for piece in near {
            let wall = self.wall(self.other(), piece, &centre, dec);
            let name = name(self.other(), piece, dec);
            theirs.push(wall.map(|wall| add(name, wall, &mut walls, dec)));
        }
        if let Some(wall) = self.wall(self.own, own, &centre, dec) {
            let name = name(self.own, own, dec);
            add(name, wall, &mut walls, dec);
        }
        if let Some((depth, opposed)) = self.before_theirs(task, &walls, &theirs, dec)
            && let Some(step) = told(Try::Held(depth, opposed))
        {
            return step;
        }
        let first = self.behind_one(task, &walls, None, dec);
        if let Some(step) = told(first) {
            return step;
        }
        let second = self.before_one(task, &walls, dec);
        if let Some(step) = told(second) {
            return step;
        }
        if let Some(few) = self.cover(task, &walls, dec)
            && let Some(step) = told(self.behind_one(task, &walls, Some(&few), dec))
        {
            return step;
        }
        // One wall for each face near the piece, the nearest of its spans.
        let mut nearest: BTreeMap<usize, (f64, usize)> = BTreeMap::new();
        for (piece, at) in near.iter().zip(&theirs) {
            if let Some(at) = at {
                let far = self.apart(own, piece, dec);
                let slot = nearest.entry(piece.at).or_insert((far, *at));
                if far < slot.0 {
                    *slot = (far, *at);
                }
            }
        }
        let faces: Vec<usize> = nearest.values().map(|(_, at)| *at).collect();
        let third = self.behind_one(task, &walls, Some(&faces), dec);
        if let Some(step) = told(third) {
            return step;
        }
        // Where no face's own surface serves, a plane between the two may.
        if let Try::Failed(at) = first
            && let Some(wall) = self.between(own, &near[at])
        {
            let at = add([2, 0, 0], Rc::new(wall), &mut walls, dec);
            let mut faces = faces;
            faces.push(at);
            for several in [None, Some(faces.as_slice())] {
                if let Some(step) = told(self.behind_one(task, &walls, several, dec)) {
                    return step;
                }
            }
        }
        if held < f64::INFINITY {
            return Step::Held(held, false);
        }
        match (first, second, third) {
            (Try::Failed(at), Try::Failed(_), Try::Failed(_)) => self.divide(task, at, &walls),
            _ => self.smaller(task),
        }
    }

    /// The depth of a piece that is in front of the surface of every face near it.
    /// `theirs` names each neighbour's own wall.
    ///
    /// The place of the boundary nearest a place in the other solid lies square to
    /// it: straight to the front of a face, or on an edge or a corner a mix of the
    /// ways to the fronts of the faces there. So a place in front of the surfaces
    /// of all of them is out of the solid, and a step that leads to one is no
    /// shorter than the place is deep.
    ///
    /// Where the faces are not opposed no step is needed ([`Self::mixed_ways`]).
    ///
    /// What is 2T under the piece is seen from the same surfaces. Were it in the
    /// other solid, it would be at least T deep there, since nothing of the other
    /// boundary is more than T deep in this solid.
    fn before_theirs(
        &self,
        task: &Task,
        walls: &Walls,
        theirs: &[Option<usize>],
        dec: &mut Decider,
    ) -> Option<(f64, bool)> {
        let Task { own, near } = task;
        let mut needs: BTreeMap<usize, f64> = BTreeMap::new();
        let mut most = f64::INFINITY;
        for (i, piece) in near.iter().enumerate() {
            let at = theirs[i]?;
            let room = self.allowed(own.at, piece.at);
            most = most.min(room);
            // Each lies on its own surface, so nothing of it is in front.
            needs.insert(at, walls[at].1.filter(|behind| *behind <= room)?);
        }
        let depth = self.out_of_theirs(task, walls, theirs, (&needs, most), dec)?;
        let opposed = !self.turning.get() || {
            let into = self.inwards(own, dec);
            let under: Option<BTreeMap<usize, f64>> = needs
                .iter()
                .map(|(&at, need)| {
                    let change = walls[at].0.rise(&own.cell, self.reach)?.change;
                    let along = dot(into.as_ref()?, &change).lo() - BENT;
                    Some((at, need - 2.0 * self.thick * along + 1e-9 * self.thick))
                })
                .collect();
            let less = self.thick * (1.0 - 1e-9);
            under.is_some_and(|under| {
                self.out_of_theirs(task, walls, theirs, (&under, less), dec)
                    .is_some()
            })
        };
        Some((depth, opposed))
    }

    /// How deep a place may be in the other solid that is behind the surface of each
    /// face near a piece by no more than some lengths, if no more than `most`.
    fn out_of_theirs(
        &self,
        task: &Task,
        walls: &Walls,
        theirs: &[Option<usize>],
        (needs, most): (&BTreeMap<usize, f64>, f64),
        dec: &mut Decider,
    ) -> Option<f64> {
        let Task { own, near } = task;
        let need = needs.values().fold(0.0_f64, |m, x| m.max(*x));
        let smooth = near.iter().all(|piece| !piece.cell.is_sharp());
        if smooth && (needs.len() < 2 || need <= 0.0) {
            return (need <= most).then_some(need);
        }
        let rises: Option<Vec<(Rise, f64)>> = needs
            .iter()
            .map(|(&at, &need)| Some((walls[at].0.rise(&own.cell, self.reach)?, need)))
            .collect();
        let step = rises.and_then(|rises| climb(&rises));
        if let Some(depth) = step.filter(|depth| *depth <= most) {
            return Some(depth);
        }
        let longer = self.mixed_ways(task, walls, (theirs, needs), dec)?;
        let depth = (point(need) * point(longer)).hi();
        (smooth && depth <= most).then_some(depth)
    }

    /// The unit normals of a neighbour on a spline as far as it is near a piece.
    fn close_way(&self, own: &Piece, piece: &Piece, dec: &mut Decider) -> Option<Option<P3>> {
        const CUTS: usize = 40;
        const WIDE: f64 = 0.1;
        let mut held: Option<P3> = None;
        let mut open = vec![piece.clone()];
        let mut left = CUTS;
        while let Some(part) = open.pop() {
            if self.apart(own, &part, dec) > self.reach {
                continue;
            }
            let slopes = part.cell.slopes();
            let [a, b] = slopes.as_slice() else {
                return None;
            };
            let normal = cross(a, b);
            let long = length(&normal);
            let way = (long.lo() > 0.0).then(|| normal.map(|x| x / long));
            let wide = way.is_none_or(|way| way.iter().any(|x| x.width() > WIDE));
            if wide && left > 0 && part.reach() > NEAR {
                left -= 1;
                let axis = usize::from(part.cell.measure(1)[0] > part.cell.measure(0)[0]);
                for cell in part.cell.halves(axis, dec)? {
                    open.push(self.single_part(&part, cell));
                }
                continue;
            }
            let way = way?;
            held = Some(held.map_or(way, |held| std::array::from_fn(|k| held[k].hull(&way[k]))));
        }
        Some(held)
    }

    /// Part of a piece, wherever the face ends.
    fn single_part(&self, piece: &Piece, cell: Cell) -> Piece {
        Piece {
            cell,
            held: None,
            sides: Rc::default(),
            ..piece.clone()
        }
    }

    /// How much deeper a place may be than it is behind any surface near it, by how
    /// far the faces there are opposed.
    ///
    /// Let the way to the nearest place be a sum of the ways n to the fronts there,
    /// each by a share a of no less than zero, and the place be behind each surface
    /// by h. The square of the depth is then the sum of a h, and also the square of
    /// that sum of ways. The latter is at least c times the sum of the squares of a,
    /// where c is one less the products under zero of one way with the others, for
    /// the way that has most of them (S. Gershgorin, 1931). The shares of those p
    /// ways whose surfaces the place is behind add up to no more than the root of p
    /// times the root of the squares' sum. So the depth is at most the greatest h
    /// times the root of p over c.
    ///
    /// The spans of one spline count as one way where they agree to 0.9.
    fn mixed_ways(
        &self,
        task: &Task,
        walls: &Walls,
        (theirs, needs): (&[Option<usize>], &BTreeMap<usize, f64>),
        dec: &mut Decider,
    ) -> Option<f64> {
        const ROOM: f64 = 0.01;
        let Task { own, near } = task;
        let front = |at: usize| {
            if self.is_out(self.other(), at) {
                1.0
            } else {
                -1.0
            }
        };
        // The ways of each face, and of each span of a spline.
        let mut ways: Vec<(usize, P3)> = Vec::new();
        let mut round: BTreeSet<usize> = BTreeSet::new();
        let mut behind: BTreeSet<usize> = BTreeSet::new();
        for (piece, at) in near.iter().zip(theirs) {
            let wall = &walls[(*at)?].0;
            if *needs.get(&(*at)?)? > 0.0 {
                behind.insert(piece.at);
            }
            if self.sides[self.other()].surface(piece.at, dec).is_some() {
                if round.insert(piece.at) {
                    ways.push((piece.at, wall.rise(&own.cell, self.reach)?.change));
                }
                continue;
            }
            // Cut to what is near, nothing of it may be left.
            if let Some(way) = self.close_way(own, piece, dec)? {
                ways.push((piece.at, way.map(|x| x * point(front(piece.at)))));
            }
        }
        // Spans that do not agree are ways of their own.
        let mut lone: BTreeSet<usize> = BTreeSet::new();
        for (i, (at, way)) in ways.iter().enumerate() {
            let same = ways[..i].iter().filter(|(other, _)| other == at);
            for (_, second) in same {
                if dot(way, second).lo() < 0.9 {
                    lone.insert(*at);
                }
            }
        }
        let group = |i: usize| {
            let at = ways[i].0;
            (at, if lone.contains(&at) { i + 1 } else { 0 })
        };
        // How far each way is opposed to every other one at most.
        let mut opposed: BTreeMap<(usize, usize), BTreeMap<(usize, usize), f64>> = BTreeMap::new();
        for i in 0..ways.len() {
            let row = opposed.entry(group(i)).or_default();
            for j in (0..ways.len()).filter(|j| group(*j) != group(i)) {
                let slot = row.entry(group(j)).or_insert(0.0);
                *slot = slot.max(-dot(&ways[i].1, &ways[j].1).lo());
            }
        }
        let least = opposed.iter().fold(1.0_f64, |least, ((at, _), row)| {
            let spans = ways.iter().filter(|(other, _)| other == at).count();
            let own = if spans > 1 && !lone.contains(at) {
                0.9
            } else {
                1.0
            };
            // The ways are those next to the piece, not at the place itself.
            least.min(own - ROOM - row.values().sum::<f64>())
        });
        let count = opposed.keys().filter(|(at, _)| behind.contains(at)).count();
        (least > 0.05).then(|| (count.max(1) as f64 / least).sqrt() * (1.0 + 1e-9))
    }

    /// Whether the piece is in front of all of some walls, and every place of the
    /// other boundary near it is behind one or another of them: a face on a face,
    /// and what stands in a corner.
    ///
    /// `several` names walls to be used together. Without it each is tried alone.
    fn behind_one(
        &self,
        task: &Task,
        walls: &Walls,
        several: Option<&[usize]>,
        dec: &mut Decider,
    ) -> Try {
        let Task { own, near } = task;
        let most = near
            .iter()
            .map(|piece| self.allowed(own.at, piece.at))
            .fold(self.limit, f64::max);
        let front: Vec<usize> = (0..walls.len())
            .filter(|&at| walls[at].1.is_some_and(|behind| behind <= most))
            .collect();
        // One wall that serves for all says most, since the step has to pass every
        // wall that is used.
        let sets: Vec<Vec<usize>> = match several {
            None => front.iter().map(|&at| vec![at]).collect(),
            Some(names) => {
                let mut used: Vec<usize> =
                    front.into_iter().filter(|at| names.contains(at)).collect();
                used.dedup();
                (used.len() > 1).then_some(used).into_iter().collect()
            }
        };
        let mut found = Try::Failed(0);
        for used in sets {
            let several: Vec<(&Wall, f64)> = used
                .iter()
                .map(|&at| (&*walls[at].0, walls[at].1.unwrap_or(0.0).max(0.0)))
                .collect();
            let mut high = f64::NEG_INFINITY;
            let missed = (0..near.len()).position(|i| {
                let room = self.allowed(own.at, near[i].at);
                let up = if let [(_, more)] = several.as_slice() {
                    let up = self.alone(task, (used[0], i), walls, dec);
                    up.map(|up| up + more).filter(|up| *up <= room)
                } else {
                    self.over(own, &near[i], &several, room, 48, dec)
                };
                high = high.max(up.unwrap_or(f64::INFINITY));
                up.is_none()
            });
            if let Some(at) = missed {
                if matches!(found, Try::Failed(_)) {
                    found = Try::Failed(at);
                }
                continue;
            }
            // The front of each wall begins where the other pieces end.
            let group: Group = used
                .iter()
                .zip(&several)
                .map(|(&at, (_, more))| (at, high - more))
                .collect();
            if let Some(depth) = self.depth_of(own, walls, &group, most)
                && self.leaves(own, walls, &group, dec)
            {
                let ways: Vec<(&Wall, f64)> = group
                    .iter()
                    .map(|(&at, up)| (&*walls[at].0, walls[at].1.unwrap_or(0.0) + up))
                    .collect();
                if self.opposed(own, &ways, dec) {
                    return Try::Held(depth, true);
                }
                found = match found {
                    Try::Held(known, _) => Try::Held(known.min(depth), false),
                    _ => Try::Held(depth, false),
                };
            } else if !matches!(found, Try::Held(..)) {
                found = Try::Wide;
            }
        }
        found
    }

    /// A few walls that the piece is in front of, with each neighbour behind one of
    /// them and no two opposed. Where several parts of the other solid meet, some of
    /// its faces look away from each other, and not all of them are needed.
    fn cover(&self, task: &Task, walls: &Walls, dec: &mut Decider) -> Option<Vec<usize>> {
        let Task { own, near } = task;
        let normals: Vec<Option<F3>> = walls
            .iter()
            .map(|(wall, behind)| {
                let normal = behind.and_then(|_| wall.normal(&own.cell))?;
                Some(normal.map(|x| x.mid()))
            })
            .collect();
        let mut left: BTreeSet<usize> = (0..near.len()).collect();
        let mut used: Vec<usize> = Vec::new();
        while !left.is_empty() {
            let mut best: Option<(usize, Vec<usize>)> = None;
            for at in 0..walls.len() {
                let Some(normal) = &normals[at] else {
                    continue;
                };
                let opposed =
                    |other: &usize| normals[*other].is_none_or(|other| fdot(normal, &other) < -0.5);
                if used.contains(&at) || used.iter().any(opposed) {
                    continue;
                }
                let held: Vec<usize> = left
                    .iter()
                    .copied()
                    .filter(|&i| self.alone(task, (at, i), walls, dec).is_some())
                    .collect();
                if held.len() > best.as_ref().map_or(0, |(_, held)| held.len()) {
                    best = Some((at, held));
                }
            }
            let (at, held) = best?;
            used.push(at);
            left.retain(|i| !held.contains(i));
        }
        (used.len() > 1).then_some(used)
    }

    /// Whether every place of the piece is in front of one or another of some
    /// walls, and everything of the other boundary near it is behind all of them,
    /// but for what is behind one more wall that all of the piece is in front of.
    /// Without that wall it is a flat face beside what stands on it or goes through
    /// it, and with it a flat face under the shoulder of what goes through it.
    ///
    /// The front of any one of the walls and of the one more is then out of the
    /// other solid, and each place of the piece is next to such a front.
    fn before_one(&self, task: &Task, walls: &Walls, dec: &mut Decider) -> Try {
        let mut found = Try::Failed(0);
        let more = (0..walls.len()).filter(|&at| walls[at].1.is_some_and(|b| b <= self.limit));
        for more in std::iter::once(None).chain(more.map(Some)) {
            found = match (found, self.before_one_with(task, walls, more, dec)) {
                (_, Try::Held(depth, true)) => return Try::Held(depth, true),
                (Try::Held(known, _), Try::Held(depth, _)) => Try::Held(known.min(depth), false),
                (Try::Held(known, _), _) => Try::Held(known, false),
                (Try::Wide, Try::Failed(_)) => Try::Wide,
                (_, other) => other,
            };
        }
        found
    }

    fn before_one_with(
        &self,
        task: &Task,
        walls: &Walls,
        more: Option<usize>,
        dec: &mut Decider,
    ) -> Try {
        let Task { own, near } = task;
        // What the one more wall holds back, and how high that reaches over it.
        let mut shared = Group::new();
        let mut rest: Vec<usize> = (0..near.len()).collect();
        if let Some(at) = more {
            let mut high = f64::NEG_INFINITY;
            rest.retain(|&i| {
                let up = self.alone(task, (at, i), walls, dec);
                high = high.max(up.unwrap_or(high));
                up.is_none()
            });
            if rest.is_empty() || rest.len() == near.len() {
                return Try::Failed(0);
            }
            shared.insert(at, high);
        }
        let with = |at: usize, up: f64| {
            let mut group = shared.clone();
            group.insert(at, up);
            group
        };
        let mut each: Vec<(usize, f64)> = Vec::new();
        for (at, (wall, _)) in walls.iter().enumerate() {
            if wall.rise(&own.cell, self.reach).is_none() {
                continue;
            }
            let mut high = f64::NEG_INFINITY;
            let all = rest.iter().all(|&i| {
                let up = self.alone(task, (at, i), walls, dec);
                high = high.max(up.unwrap_or(f64::INFINITY));
                high <= self.limit
            });
            if all {
                each.push((at, high));
            }
        }
        if each.len() < 2 {
            return Try::Failed(0);
        }
        let found = each.len();
        each.retain(|&(at, up)| self.hangs_together(own, walls, &with(at, up), dec));
        let failed = if each.len() < found {
            Try::Wide
        } else {
            Try::Failed(0)
        };
        if each.len() < 2 {
            return failed;
        }
        let several: Vec<(&Wall, f64)> = each
            .iter()
            .map(|&(at, up)| (&*walls[at].0, up.max(0.0)))
            .collect();
        let behind = self.top(self.own, own, (&several, -1.0), self.limit, dec);
        let Some(behind) = behind.filter(|behind| *behind <= self.limit) else {
            return failed;
        };
        let out = each
            .iter()
            .all(|&(at, up)| self.leaves(own, walls, &with(at, up), dec));
        if !out {
            return Try::Wide;
        }
        // Any of the walls may be the one that a place is in front of.
        let behind = behind.max(0.0);
        let mut depth = 0.0_f64;
        let mut opposed = true;
        for &(at, _) in &each {
            let mut needs = vec![(&*walls[at].0, behind)];
            needs.extend(shared.iter().map(|(&at, up)| {
                let (wall, own) = &walls[at];
                (&**wall, (point(own.unwrap_or(0.0)) + point(*up)).hi())
            }));
            let Some(step) = self.step_past(own, &needs, self.limit) else {
                return Try::Wide;
            };
            depth = depth.max(step);
            opposed = opposed && self.opposed(own, &needs, dec);
        }
        Try::Held(depth, opposed)
    }

    /// The length of a step that takes every place of a piece in front of all
    /// the walls of a group, if no more than allowed.
    fn depth_of(&self, own: &Piece, walls: &Walls, group: &Group, most: f64) -> Option<f64> {
        let mut needs: Vec<(&Wall, f64)> = Vec::new();
        for (&at, up) in group {
            let (wall, behind) = &walls[at];
            needs.push((&**wall, (point((*behind)?) + point(*up)).hi()));
        }
        self.step_past(own, &needs, most)
    }

    /// The length of a step that takes a piece in front of some walls at once, if
    /// no more than allowed. Each comes with how far the piece has to go along its
    /// way.
    fn step_past(&self, own: &Piece, needs: &[(&Wall, f64)], most: f64) -> Option<f64> {
        if needs.iter().all(|(_, need)| *need <= 0.0) {
            return Some(0.0);
        }
        let rises: Option<Vec<(Rise, f64)>> = needs
            .iter()
            .map(|(wall, need)| Some((wall.rise(&own.cell, self.reach)?, *need)))
            .collect();
        climb(&rises?).filter(|depth| *depth <= most)
    }

    /// Whether the front of a group of walls is out of the other solid beside a
    /// piece.
    ///
    /// Nothing of the other boundary is in front near the piece, so one place
    /// tells for all of the front that hangs together. Flat walls and those that
    /// bend round the front leave a front in one part. Beside any other the piece
    /// itself holds it together where all of it is in front, with what of it lies
    /// beyond its face, and so does a wall that bends little ([`Self::is_one`]).
    fn leaves(&self, own: &Piece, walls: &Walls, group: &Group, dec: &mut Decider) -> bool {
        if !self.hangs_together(own, walls, group, dec) {
            return false;
        }
        let raise = self.limit / 16.0;
        let spread = self.spread(own);
        let mut open: Vec<F3> = Vec::new();
        for p in spread {
            let mut q = p;
            for _ in 0..8 {
                for (at, up) in group {
                    let wall = &walls[*at].0;
                    let short = up.max(0.0) + raise - wall.near(&q);
                    if short > 0.0
                        && let Some((_, way)) = wall.foot(&q)
                    {
                        q = std::array::from_fn(|k| q[k] + way[k] * short);
                    }
                }
            }
            let way = fminus(&q, &p);
            let spot = Cell::Net(Net::single(q.map(point)));
            if fdot(&way, &way).sqrt() <= self.reach
                && group
                    .iter()
                    .all(|(at, up)| low(walls[*at].0.heights(&spot)) > up.max(0.0))
            {
                open.push(q);
            }
        }
        // Out of the solid's box is out of the solid.
        open.sort_by_key(|q| !self.is_beyond(self.other(), q));
        open.first()
            .is_some_and(|q| self.classed(self.other(), q, dec) == Some(Containment::Outside))
    }

    /// Whether the front of some walls near a piece is known to be in one part.
    fn hangs_together(&self, own: &Piece, walls: &Walls, group: &Group, dec: &mut Decider) -> bool {
        let spread = self.spread(own);
        // The piece with what of it lies beyond its face, whose places tell nothing
        // of the face.
        let kept = self.lowest.borrow().len();
        let whole = Piece {
            inside: Where::In,
            held: None,
            sides: Rc::default(),
            ..own.clone()
        };
        let one = group.iter().all(|(at, up)| {
            let wall = &walls[*at].0;
            wall.is_hollow()
                || group.len() == 1 && self.is_one(wall, own, &spread, *up)
                || self
                    .top(self.own, &whole, (&[(&**wall, 0.0)], -1.0), self.limit, dec)
                    .is_some_and(|behind| behind <= self.limit)
        });
        self.lowest.borrow_mut().truncate(kept);
        one
    }

    /// Whether the part of a piece's hull in front of a wall hangs together.
    ///
    /// Let the wall's normals near the piece differ by no more than a share, and
    /// let a place of the hull be higher than twice that share of its way to the
    /// farthest place there. A straight way from any other place in front to that
    /// one goes up all along, or starts high enough to stay in front.
    fn is_one(&self, wall: &Wall, own: &Piece, spread: &[F3], up: f64) -> bool {
        let Some(normal) = wall.normal(own.hull()).or_else(|| wall.normal(&own.cell)) else {
            return false;
        };
        let part = length(&normal.map(|x| point(x.width()))).hi();
        spread.iter().any(|p| {
            let far = own.hull().mid().iter().fold(0.0_f64, |m, q| {
                let way = fminus(p, q);
                m.max(fdot(&way, &way).sqrt())
            });
            wall.near(p) - up.max(0.0) > 2.0 * part * (far + self.reach) * 1.001
        })
    }

    /// Places in the hull that tells what is near a piece.
    fn spread(&self, piece: &Piece) -> Vec<F3> {
        let Some(held) = &piece.held else {
            return self.places(piece);
        };
        let centre = held.centre();
        let toward = |p: &F3| std::array::from_fn(|k| centre[k] + 0.9 * (p[k] - centre[k]));
        let step = held.mid().len().div_ceil(16);
        let round = held.mid().iter().step_by(step).map(toward);
        std::iter::once(centre).chain(round).collect()
    }

    /// A place as a piece of a face.
    fn single(&self, of: &Piece, p: &F3) -> Piece {
        Piece {
            cell: Cell::Net(Net::single(p.map(point))),
            inside: Where::In,
            held: None,
            sides: Rc::default(),
            ..of.clone()
        }
    }

    /// Places of a piece that are surely in its face, in plain numbers.
    fn places(&self, piece: &Piece) -> Vec<F3> {
        const SHARES: [[f64; 2]; 17] = [
            [0.5, 0.5],
            [0.0, 0.5],
            [1.0, 0.5],
            [0.5, 0.0],
            [0.5, 1.0],
            [0.0, 0.0],
            [0.0, 1.0],
            [1.0, 0.0],
            [1.0, 1.0],
            // A flat face is seldom all of its rectangle.
            [0.26, 0.23],
            [0.24, 0.77],
            [0.73, 0.24],
            [0.77, 0.76],
            [0.04, 0.47],
            [0.96, 0.53],
            [0.52, 0.04],
            [0.48, 0.96],
        ];
        SHARES.iter().map(|&at| piece.cell.near(at)).collect()
    }

    /// The parameters of two places of two pieces that are nearest each other, as
    /// plain numbers find them, the other piece's last.
    fn nearest(own: &Piece, near: &Piece) -> [[f64; 2]; 2] {
        let cells = [&own.cell, &near.cell];
        let dims = cells.map(Cell::dims);
        let split = |t: &[f64; 4]| [[t[0], t[1]], [t[dims[0]], t[(dims[0] + 1).min(3)]]];
        let far = |t: &[f64; 4]| {
            let [s, t] = split(t);
            let way = fminus(&cells[0].near(s), &cells[1].near(t));
            fdot(&way, &way)
        };
        split(&least_of(dims[0] + dims[1], &far))
    }

    fn closest(&self, own: &Piece, near: &Piece) -> [F3; 2] {
        let [s, t] = Self::nearest(own, near);
        [own.cell.near(s), near.cell.near(t)]
    }

    /// A plane between two pieces, square to the shortest way from one to the
    /// other, or to the other piece where they meet.
    fn between(&self, own: &Piece, near: &Piece) -> Option<Wall> {
        let [s, t] = Self::nearest(own, near);
        let (p, q) = (own.cell.near(s), near.cell.near(t));
        let way = fminus(&p, &q);
        if fdot(&way, &way).sqrt() > 1e-7 {
            return plane(&q, &way);
        }
        let net = near.cell.net()?;
        let at = t.map(|t| t.clamp(1e-4, 1.0 - 1e-4));
        let step = |k: usize| {
            let moved = |by: f64| {
                let mut t = at;
                t[k] += by;
                net.near(t)
            };
            fminus(&moved(1e-4), &moved(-1e-4))
        };
        let (a, b) = (step(0), step(1));
        let sign = if self.is_out(self.other(), near.at) {
            1.0
        } else {
            -1.0
        };
        let up = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        plane(&q, &up.map(|x| x * sign))
    }

    /// Halves the piece that keeps a neighbour from every wall.
    fn divide(&self, task: &Task, at: usize, walls: &Walls) -> Step {
        let Task { own, near } = task;
        let piece = &near[at];
        let lap = |piece: &Piece, wall: &Wall, sign: f64| {
            self.places(piece).iter().map(|p| sign * wall.near(p)).fold(
                f64::NEG_INFINITY,
                |m, x| {
                    if x.is_nan() { f64::MAX } else { m.max(x) }
                },
            )
        };
        // What a spline cannot measure is brought nearer to it first.
        let blind = |(wall, _): &(Rc<Wall>, Option<f64>)| self.is_blind(own, &[(&**wall, 0.0)]);
        if walls.iter().any(blind) {
            let axis = usize::from(own.cell.measure(1)[0] > own.cell.measure(0)[0]);
            return Step::Halve([0, axis]);
        }
        let best = walls
            .iter()
            .map(|(wall, _)| {
                let laps = [
                    lap(own, wall, -1.0).max(0.0),
                    lap(piece, wall, 1.0).max(0.0),
                ];
                (wall, laps)
            })
            .min_by(|(_, a), (_, b)| (a[0] + a[1]).total_cmp(&(b[0] + b[1])));
        // The one that is on both sides of the best wall, unless it is far smaller
        // than the other or cannot be cut.
        let choice = match best {
            Some((wall, [a, b])) if a.max(b) > self.limit / 2.0 && a.max(b) < f64::MAX => {
                Some((&**wall, a > b))
            }
            _ => None,
        };
        let (long, other) = (own.reach(), piece.reach());
        let first = match choice {
            Some((_, true)) => long >= other / 4.0,
            Some((_, false)) => other < long / 4.0,
            None => long >= other,
        };
        let least = self.limit / 8.0;
        let first = if first { long >= least } else { other < least };
        let (who, piece) = if first { (0, own) } else { (at + 1, piece) };
        if piece.reach() < least {
            return Step::Lost;
        }
        let axis = choice.map_or_else(
            || usize::from(piece.cell.measure(1)[0] > piece.cell.measure(0)[0]),
            |(wall, _)| self.varied(wall, &piece.cell),
        );
        Step::Halve([who, axis])
    }

    /// The way of a piece along which its height over a wall changes most.
    fn varied(&self, wall: &Wall, cell: &Cell) -> usize {
        let change = |axis: usize| {
            [0.0, 0.5, 1.0].iter().fold(0.0_f64, |m, &at| {
                let values = [0.0, 0.5, 1.0]
                    .map(|t| wall.near(&cell.near(if axis == 0 { [t, at] } else { [at, t] })));
                let lo = values.iter().fold(f64::INFINITY, |m, x| m.min(*x));
                let hi = values.iter().fold(f64::NEG_INFINITY, |m, x| m.max(*x));
                m.max(hi - lo)
            })
        };
        let (first, second) = (change(0), change(1));
        if first.max(second) > 1e-12 {
            usize::from(second > first)
        } else {
            usize::from(cell.measure(1)[0] > cell.measure(0)[0])
        }
    }

    /// Halves a piece that is too large for what its walls ask at once.
    fn smaller(&self, task: &Task) -> Step {
        let own = &task.own;
        if own.reach() < self.limit / 8.0 {
            return Step::Lost;
        }
        let axis = usize::from(own.cell.measure(1)[0] > own.cell.measure(0)[0]);
        Step::Halve([0, axis])
    }

    /// Whether a place is out of a solid's box.
    fn is_beyond(&self, side: usize, p: &F3) -> bool {
        let held = self.sides[side].tree.last().map(|branch| branch.bounds);
        held.is_some_and(|held| (0..3).any(|k| p[k] < held[k][0] || p[k] > held[k][1]))
    }

    /// Where a place is in a solid, asked exactly where the solid was made.
    fn classed(&self, side: usize, p: &F3, dec: &mut Decider) -> Option<Containment> {
        let own = &self.sides[side];
        if self.is_beyond(side, p) {
            return Some(Containment::Outside);
        }
        if self.asked.get() >= ASKED {
            return None;
        }
        self.asked.set(self.asked.get() + 1);
        let mut scratch = self.scratch.borrow_mut();
        let model = scratch.get_or_insert_with(|| own.model.clone());
        let [x, y, z] = p.map(|x| Rational::from_f64_exact(x).map(Real::from));
        let place = Point3 {
            x: x?,
            y: y?,
            z: z?,
        };
        let (source, map) = catallax_topology::made_from(own.model, self.bodies[side]);
        let place = map.inverse().apply_point(&place);
        match classify_point(model, source, &place, dec) {
            Outcome::Proven(found) => Some(found),
            _ => None,
        }
    }

    /// A place of this boundary that is deeper in the other solid than allowed.
    fn sunk(&self, p: &F3, near: &[Piece], of: &Piece, dec: &mut Decider) -> bool {
        let spot = self.single(of, p);
        let mut least = f64::INFINITY;
        let mut sign = 0.0;
        for piece in near {
            let far = self.apart(&spot, piece, dec);
            if far <= self.allowed(of.at, piece.at) * 1.001 {
                return false;
            }
            if far < least {
                least = far;
                sign = self
                    .wall(self.other(), piece, p, dec)
                    .map_or(0.0, |wall| wall.near(p));
            }
        }
        // In front of the nearest face it is out of the solid.
        // Beside no face at all only the exact question tells.
        if sign >= 0.0 && !near.is_empty() || self.sunken.get() >= SUNK {
            return false;
        }
        self.sunken.set(self.sunken.get() + 1);
        self.classed(self.other(), p, dec) == Some(Containment::Inside)
    }

    /// A place of a piece that is deeper in the other solid than allowed, among
    /// those found far behind a wall and some spread over the piece.
    fn deeper(&self, task: &Task, dec: &mut Decider) -> Result<Option<[f64; 3]>, Refusal> {
        let mut places = self.lowest.take();
        if task.own.inside != Where::Across {
            places.extend(self.places(&task.own));
        }
        let hull = task.own.hull();
        let trim = self.sides[self.own].trim(task.own.at, dec);
        for p in places {
            if !self.tried.borrow_mut().insert(p.map(f64::to_bits)) {
                continue;
            }
            let spot = Cell::Net(Net::single(p.map(point)));
            if task.own.inside == Where::Across && trim.locate(&spot, dec) == Where::Out {
                continue;
            }
            // What is near the piece is all that is near its places alone.
            let spot = self.single(&task.own, &p);
            let sunk = if hulls_apart(&spot.cell, hull) <= 0.0 {
                self.sunk(&p, &task.near, &task.own, dec)
            } else {
                let near = self.around(&p.map(|x| [x, x]), dec);
                near.is_some_and(|near| !near.is_empty() && self.sunk(&p, &near, &task.own, dec))
            };
            if sunk {
                return Ok(Some(p));
            }
        }
        self.settle(dec)?;
        Ok(None)
    }

    /// Whether a place near the middle of a face is deeper in the other solid.
    /// Most solids that overlap have one.
    fn middles(&self, dec: &mut Decider) -> Result<Option<Depth>, Refusal> {
        const MANY: usize = 96;
        let side = &self.sides[self.own];
        let mut left = MANY;
        self.sunken.set(0);
        for (at, thing) in side.things.iter().enumerate() {
            let far = |held: &Box3| {
                let other = self.sides[self.other()].tree.last();
                other.is_some_and(|other| boxes_apart(held, &other.bounds) > self.thick)
            };
            if !matches!(thing.what, What::Face(_))
                || far(&thing.bounds)
                || !self.is_ready(self.own, at)
            {
                continue;
            }
            let Some(roots) = self.roots(self.own, at, dec) else {
                continue;
            };
            let trim = side.trim(at, dec);
            for piece in roots.iter() {
                for share in [[0.5, 0.5], [0.27, 0.62]] {
                    let p = piece.cell.near(share);
                    let spot = Cell::Net(Net::single(p.map(point)));
                    if left == 0 || far(&p.map(|x| [x, x])) {
                        continue;
                    }
                    left -= 1;
                    if trim.locate(&spot, dec) != Where::In {
                        continue;
                    }
                    let Some(near) = self.around(&p.map(|x| [x, x]), dec) else {
                        continue;
                    };
                    if self.sunk(&p, &near, piece, dec) {
                        return Ok(Some(Depth::Deeper(p, 0.0)));
                    }
                    if let Some(found) = self.under_place(piece, share, &near, dec) {
                        return Ok(Some(found));
                    }
                }
            }
            self.settle(dec)?;
        }
        Ok(None)
    }

    /// Whether a corner of this boundary is deeper in the other solid.
    fn corners(&self, dec: &mut Decider) -> Result<Option<Depth>, Refusal> {
        let side = &self.sides[self.own];
        let mut seen: Vec<F3> = Vec::new();
        for (at, thing) in side.things.iter().enumerate() {
            let What::Edge(_) = thing.what else { continue };
            if seen.len() > 256 {
                break;
            }
            let Some(cells) = side.cells(at, None, dec) else {
                continue;
            };
            let (Some(first), Some(last)) = (cells.first(), cells.last()) else {
                continue;
            };
            let of = Piece {
                at,
                root: 0,
                cell: first.clone(),
                inside: Where::In,
                held: None,
                sides: Rc::default(),
            };
            for p in [first.ends()[0], last.ends()[1]] {
                let p = middle(&p);
                if seen.contains(&p) {
                    continue;
                }
                seen.push(p);
                let held = p.map(|x| [x, x]);
                let Some(near) = self.around(&held, dec) else {
                    continue;
                };
                if self.sunk(&p, &near, &of, dec) {
                    return Ok(Some(Depth::Deeper(p, 0.0)));
                }
            }
        }
        self.settle(dec)?;
        Ok(None)
    }

    /// The shells of this boundary with nothing near the other one: each is all
    /// in or all out of the other solid. A shell with a piece that is known to
    /// be no deeper than allowed is out where it is far.
    fn shells(&self, told: &BTreeSet<usize>, dec: &mut Decider) -> Result<Depth, Refusal> {
        let side = &self.sides[self.own];
        let model = side.model;
        for &lump in &model.body(self.bodies[self.own]).lumps {
            for &shell in &model.lump(lump).shells {
                let faces = &model.shell(shell).faces;
                let index = |face: &FaceId| side.index.get(&What::Face(*face)).copied();
                if faces.iter().filter_map(index).any(|at| told.contains(&at)) {
                    continue;
                }
                let place = faces.iter().filter_map(index).find_map(|at| {
                    let roots = self.roots(self.own, at, dec)?;
                    roots.iter().find_map(|piece| {
                        self.places(piece).into_iter().find(|p| {
                            let spot = Cell::Net(Net::single(p.map(point)));
                            side.trim(at, dec).locate(&spot, dec) == Where::In
                        })
                    })
                });
                let Some(place) = place else {
                    return Ok(Depth::Open);
                };
                match self.classed(self.other(), &place, dec) {
                    Some(Containment::Outside) => {}
                    Some(Containment::Inside) => return Ok(Depth::Deeper(place, 0.0)),
                    _ => return Ok(Depth::Open),
                }
                self.settle(dec)?;
            }
        }
        Ok(Depth::Within(0.0))
    }

    /// A ball in both solids next to a place of this boundary that is deep in the
    /// other one: its middle, on the way into this solid, and its radius.
    fn ball(&self, p: &F3, dec: &mut Decider) -> Option<(F3, f64)> {
        const NEAR: f64 = 1e-7;
        let side = &self.sides[self.own];
        let spot = p.map(|x| [x, x]);
        let mut into = [0.0_f64; 3];
        for (at, thing) in side.things.iter().enumerate() {
            if !matches!(thing.what, What::Face(_)) || boxes_apart(&thing.bounds, &spot) > NEAR {
                continue;
            }
            for piece in self.roots(self.own, at, dec)?.iter() {
                if boxes_apart(&bounds(piece.hull().hull()), &spot) > NEAR {
                    continue;
                }
                let wall = self.wall(self.own, piece, p, dec);
                if let Some(wall) = wall
                    && wall.near(p).abs() <= NEAR
                    && let Some((_, way)) = wall.foot(p)
                {
                    into = std::array::from_fn(|k| into[k] + way[k]);
                }
            }
        }
        let long = fdot(&into, &into).sqrt().max(1e-300);
        [0.0, 1.0, 0.5, 0.25].iter().find_map(|share| {
            let q: F3 = std::array::from_fn(|k| p[k] + into[k] / long * share * self.limit);
            let room = self.limit * if *share > 0.0 { share / 2.0 } else { 0.5 };
            let clear = (0..2).all(|side| {
                self.clears(side, &q, room, dec)
                    && self.classed(side, &q, dec) == Some(Containment::Inside)
            });
            clear.then_some((q, room))
        })
    }

    /// Whether every face of a solid is farther than this from a place.
    fn clears(&self, side: usize, p: &F3, room: f64, dec: &mut Decider) -> bool {
        const MANY: usize = 400;
        let own = &self.sides[side];
        let spot = Cell::Net(Net::single(p.map(point)));
        let held = p.map(|x| [x, x]);
        let mut open: Vec<Piece> = Vec::new();
        for (at, thing) in own.things.iter().enumerate() {
            if matches!(thing.what, What::Face(_)) && boxes_apart(&thing.bounds, &held) <= room {
                let Some(roots) = self.roots(side, at, dec) else {
                    return false;
                };
                open.extend(roots.iter().cloned());
            }
        }
        for _ in 0..MANY {
            let Some(piece) = open.pop() else {
                return true;
            };
            let far = boxes_apart(&bounds(piece.hull().hull()), &held);
            let carrier = own.surface(piece.at, dec);
            let far = carrier.map_or(far, |carrier| far.max(carrier.apart(&spot)));
            if far.max(hulls_apart(piece.hull(), &spot)) > room {
                continue;
            }
            if piece.reach() < room / 8.0 {
                return false;
            }
            let axis = usize::from(piece.cell.measure(1)[0] > piece.cell.measure(0)[0]);
            let Some(halves) = piece.cell.halves(axis, dec) else {
                return false;
            };
            for cell in halves {
                open.extend(self.part_of(side, &piece, cell, dec));
            }
        }
        false
    }

    /// The direction into this solid at a place of a piece, in plain numbers.
    fn inward(&self, at: usize, cell: &Cell, share: [f64; 2]) -> Option<F3> {
        let net = cell.net()?;
        let step = |k: usize| {
            let moved = |by: f64| {
                let mut t = share;
                t[k] += by;
                net.near(t)
            };
            fminus(&moved(1e-4), &moved(-1e-4))
        };
        let (a, b) = (step(0), step(1));
        let mut up = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        // A round surface has its normal from its own kind.
        let mut dec = Decider::default();
        if let Some(carrier) = self.sides[self.own].surface(at, &mut dec) {
            let spot = Cell::Net(Net::single(net.near(share).map(point)));
            up = carrier.normals(&carrier.cover(&spot)).map(|x| x.mid());
        }
        let long = fdot(&up, &up).sqrt();
        let sign = if self.is_out(self.own, at) { -1.0 } else { 1.0 };
        (long > 1e-300).then(|| up.map(|x| x * sign / long))
    }
}

/// Spans of a spline whose normals keep within some twenty degrees, so that
/// each can stand as a wall for what is near it.
fn little_bent(cells: Vec<Cell>, dec: &Decider) -> Option<Vec<Cell>> {
    const MOST: usize = 4096;
    let mut out = Vec::new();
    let mut open = cells;
    open.reverse();
    while let Some(cell) = open.pop() {
        let slopes = cell.slopes();
        let bent = |normal: &P3| {
            let long = length(&normal.map(|x| point(x.mid()))).lo();
            normal.iter().fold(0.0_f64, |m, x| m.hypot(x.width() / 2.0)) > 0.35 * long
        };
        let wide = match slopes.as_slice() {
            [a, b] => bent(&cross(a, b)),
            _ => false,
        };
        if !wide || cell.is_sharp() || out.len() + open.len() > MOST {
            out.push(cell);
            continue;
        }
        let axis = usize::from(cell.measure(1)[1] > cell.measure(0)[1]);
        let [low, high] = cell.halves(axis, dec)?;
        open.extend([high, low]);
    }
    Some(out)
}

/// A box as the hull of its corners.
fn boxed(held: &Box3) -> Option<Cell> {
    if held.iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    let corners = (0..8_usize)
        .map(|i| [0, 1, 2].map(|k| point(held[k][i >> k & 1])))
        .map(|p| super::cell::weighted(&p, point(1.0)))
        .collect();
    Some(Cell::Net(Net::new(corners, [8, 1])?))
}

/// The outline of a flat face as places along its edges, for plain numbers only.
struct Outline {
    frame: [F3; 3],
    edges: Vec<Cell>,
    /// Straight ways between places of an edge, with the edge and the two shares
    /// of its way.
    ways: Vec<Way>,
}

struct Way {
    ends: [[f64; 2]; 2],
    edge: usize,
    shares: [f64; 2],
}

impl Outline {
    fn seen(&self, p: &F3) -> [f64; 2] {
        let from = fminus(p, &self.frame[0]);
        [fdot(&from, &self.frame[1]), fdot(&from, &self.frame[2])]
    }

    /// Whether a place seems to be in the face.
    fn holds(&self, p: &F3) -> bool {
        let [x, y] = self.seen(p);
        let passed = self.ways.iter().filter(|way| {
            let [[ax, ay], [bx, by]] = way.ends;
            (ay > y) != (by > y) && x < ax + (bx - ax) * (y - ay) / (by - ay)
        });
        passed.count() % 2 == 1
    }

    /// The shares of a straight way where a straight part of an edge on the same
    /// line begins and ends.
    fn beside(&self, p: [f64; 2], q: [f64; 2]) -> impl Iterator<Item = [f64; 2]> + '_ {
        const NEAR: f64 = 1e-11;
        let way = [q[0] - p[0], q[1] - p[1]];
        let square = way[0] * way[0] + way[1] * way[1];
        self.ways.iter().filter_map(move |edge| {
            let shares = edge.ends.map(|a| {
                let off = [a[0] - p[0], a[1] - p[1]];
                let far = (off[0] * way[1] - off[1] * way[0]).abs() / square.sqrt();
                let size = 1.0 + a[0].abs().max(a[1].abs());
                (far <= NEAR * size).then(|| (off[0] * way[0] + off[1] * way[1]) / square)
            });
            let [Some(s), Some(t)] = shares else {
                return None;
            };
            Some([s.min(t), s.max(t)])
        })
    }

    /// Whether a straight way seems to run along an edge.
    fn follows(&self, from: &F3, to: &F3) -> bool {
        let (p, q) = (self.seen(from), self.seen(to));
        self.beside(p, q).any(|[s, t]| s <= 1e-9 && t >= 1.0 - 1e-9)
    }

    /// Where a straight way between two places seems to pass the outline, as
    /// shares of the way.
    fn passes(&self, from: &F3, to: &F3) -> Vec<f64> {
        let (p, q) = (self.seen(from), self.seen(to));
        let way = [q[0] - p[0], q[1] - p[1]];
        // The share of a way where it passes another, and the other's share.
        let meet = |a: [f64; 2], b: [f64; 2]| {
            let edge = [b[0] - a[0], b[1] - a[1]];
            let det = way[0] * edge[1] - way[1] * edge[0];
            let off = [a[0] - p[0], a[1] - p[1]];
            [
                (off[0] * edge[1] - off[1] * edge[0]) / det,
                (off[0] * way[1] - off[1] * way[0]) / det,
            ]
        };
        let within = |x: f64| (-0.01..=1.01).contains(&x);
        // An edge on the same line passes it where it begins and ends.
        let mut found: Vec<f64> = self
            .beside(p, q)
            .flatten()
            .filter(|t| (0.0..=1.0).contains(t))
            .collect();
        for near in &self.ways {
            let [mut t, s] = meet(near.ends[0], near.ends[1]);
            if !(within(t) && within(s)) {
                continue;
            }
            let [from, to] = near.shares;
            let mut at = from + (to - from) * s;
            // A bent edge passes beside its straight ways.
            if to - from < 1.0 {
                for _ in 0..6 {
                    let on = |at: f64| self.seen(&self.edges[near.edge].near([at, 0.0]));
                    let [next, s] = meet(on(at - 1e-5), on(at + 1e-5));
                    (t, at) = (next, at - 1e-5 + 2e-5 * s);
                }
            }
            if (0.0..=1.0).contains(&t) {
                found.push(t);
            }
        }
        found.sort_by(f64::total_cmp);
        found.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        found
    }
}

/// Whether some way along a piece goes forward along every one of some
/// directions.
fn lean_together(cell: &Cell, normals: &[P3]) -> bool {
    let slopes = cell.slopes();
    let [a, b] = slopes.as_slice() else {
        return false;
    };
    if cell.is_sharp() {
        return false;
    }
    // The middle of the directions, along the piece.
    let along = |slope: &P3| {
        let long = length(slope).mid();
        normals
            .iter()
            .map(|n| dot(n, slope).mid() / length(n).mid() / long)
            .sum::<f64>()
            / long
    };
    let (x, y) = (along(a), along(b));
    if !(x.is_finite() && y.is_finite()) {
        return false;
    }
    let way = plus(&times(a, point(x)), &times(b, point(y)));
    normals.iter().all(|n| dot(n, &way).lo() > 0.0)
}

#[cfg(test)]
mod tests;
