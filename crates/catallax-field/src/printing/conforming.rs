//! Print meshes of a body filled with a constant lattice or gyroid, from values rather
//! than from signs.
//!
//! A grid that only asks which corners are material places the surface to within a
//! cell, so its cells shrink with the accuracy and their number grows with its inverse
//! square. The surfaces here are known in closed form. A beam is a set of points at one
//! distance from its axis, and a gyroid is a level of a smooth function. Interpolating
//! such a function linearly over a tetrahedron of radius `R` errs by at most
//! `H R² / 2` for a bound `H` on its second derivative, so the cells shrink with the
//! square root of the accuracy.
//!
//! # Grid
//!
//! Linear interpolation is only first-order where two beams join. The grid therefore
//! follows the joins. It is the reflected Freudenthal triangulation (Tucker's J1; see
//! Todd, *The Computation of Fixed Points and Applications*, 1976), whose faces fill the
//! planes `x = i` and `x ± y = 2i` of the grid lines, with its even vertices on the
//! lattice nodes. Beams of one radius through one node join on the planes that bisect
//! their axes, and for the cubic, body-centred, face-centred and octet cells those are
//! planes of that family. The faces of the body that are parallel to the lattice move
//! the nearest grid line onto themselves, so they and their edges are exact.
//!
//! The surfaces of the body that follow no grid line, a round wall for one, are
//! interpolated apart from the pattern, and the tetrahedra they share are cut by both.
//!
//! Where a join does not follow the grid, tetrahedra are bisected (Maubach, *Local
//! bisection refinement for n-simplicial grids*, 1995). A midpoint is only inserted
//! together with every vertex of the tetrahedra around its edge, so the grid conforms.
//!
//! # Closed and free of self-intersection
//!
//! The mesh bounds the points where one or two continuous piecewise linear functions on a
//! conforming grid are negative, closed on the aligned faces by the faces of the same tetrahedra. No crossing
//! lies nearer to a grid vertex than a fixed fraction of its edge; one that would is
//! moved along the edge, which the distance below allows for. Every altitude of the pieces a tetrahedron is cut into
//! is then a fixed fraction of the tetrahedron's, and [`Grid::depth`] keeps the cells
//! large enough that rounding to binary32 cannot turn a piece over. A piecewise linear
//! map that keeps every simplex the right way round is one to one.
//!
//! # Distance
//!
//! Let `F` be the body's defining function, `G` the interpolated one and
//! `|F - G| <= e`. If every point `p` with `|F(p)| <= e` can reach, within
//! `d`, a point where `F` has fallen by `e` and one where it has risen by `e`, then
//! each surface lies within `d` of the other: the segment between those two points stays
//! in the ball about `p` and has ends on opposite sides of both surfaces. That property
//! belongs to the body, not to the mesh. It is proved by boxes, one common direction for
//! all functions that can matter, as in Raffalli's separating directions. A lattice
//! repeats, so a box that meets only beams is proved once for all its copies.
//!
//! Where a side is thinner than the accuracy no error is small enough to be worth it. There
//! the mesh only has to stay within `d` of the surface, for which one point on each side
//! is enough, and the thin side itself may be missing.
use super::*;
use crate::{gyroid::Gyroid, lattice::Lattice};
use catallax_shapes::Surface;
use std::collections::HashMap;

mod atom;
mod cut;
mod reach;
mod region;
use atom::{Atom, Shape};
use region::{Region, Repeat, Slab, Tree};

type V = [f64; 3];
type Cube = [i32; 3];
type Fine = [i64; 3];
type Cubes = std::collections::HashSet<Cube>;

fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
fn mul(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn length(a: V) -> f64 {
    dot(a, a).sqrt()
}

/// The least share of an edge between a crossing and a grid vertex, about.
const CLEAR: f64 = 1.0 / 128.0;
/// Bisection levels below the base grid that the index range leaves room for.
const DEPTH: u32 = 6;
const FINE: i64 = 1 << DEPTH;
/// The step by which the interpolation error is lowered where the surface is sharp, and
/// the least share of it that is tried.
const LOWER: f64 = 0.7;
const LEAST: f64 = 0.004;
/// The share of the error that a surface keeps for being moved, where its own
/// interpolation is known to be closer than the pattern's.
const MOVED: f64 = 0.15;
/// The most of the error that thicker beams may take.
const SWELL: f64 = 1.0 / 3.0;

/// The repeating leaf.
enum Pattern<'a> {
    Lattice(Beams),
    Gyroid(&'a Gyroid),
}

/// The straight beams of a constant lattice in its own frame, by position in the cell.
struct Beams {
    period: f64,
    radius: f64,
    /// Added to the radius when interpolating. The interpolant of a convex function
    /// lies above it, by about `h² / 12r` for a grid of spacing `h`, so that the mesh
    /// would be too thin.
    swell: f64,
    /// No beam missing from a block's list comes nearer to the block than this.
    reach: f64,
    /// Surfaces the whole body lies inside. A beam along one that comes no deeper into the
    /// body than `skin` is not part of it.
    ends: region::Ends,
    skin: f64,
    /// Whether the beams have every symmetry of a cube about each node.
    symmetric: bool,
    split: usize,
    blocks: Vec<Vec<(V, V)>>,
}

/// How much thicker straight beams have to be interpolated to keep their volume on a grid,
/// found on one cell of the pattern with all beams of one direction through its corners.
fn swell(along: V, spacing: f64, period: f64, radius: f64) -> f64 {
    let n = (period / spacing).round() as i32;
    // The direction by its least whole multiple, whose length is the beams' in one cell.
    let least = along
        .into_iter()
        .map(f64::abs)
        .filter(|&x| x > 1e-9)
        .fold(f64::INFINITY, f64::min);
    let step = along.map(|x| (x / least).round());
    let volume = std::f64::consts::PI * radius * radius * length(step) * period;
    let value = |v: Fine| {
        let p = v.map(|x| (x / FINE) as f64 * spacing);
        // The nearest copy of the line is among those through the corners around.
        let mut nearest = f64::INFINITY;
        for x in 0..=1 {
            for y in 0..=1 {
                for z in 0..=1 {
                    let corner = [x, y, z].map(|c| f64::from(c) * period);
                    nearest = nearest.min(atom::from_line(corner, along, p).0);
                }
            }
        }
        nearest - radius
    };
    let mut cells = Vec::new();
    let mut whole = 0usize;
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let middle = [x, y, z].map(|c| i64::from(2 * c + 1) * FINE / 2);
                let at = middle.map(|c| c as f64 / FINE as f64 * spacing);
                let mut nearest = f64::INFINITY;
                for bits in 0..8u8 {
                    let corner = [0, 1, 2].map(|i| f64::from(bits >> i & 1) * period);
                    nearest = nearest.min(atom::from_line(corner, along, at).0);
                }
                if nearest - radius < -spacing {
                    whole += 6;
                } else if nearest - radius < 2.0 * spacing {
                    cells.extend(roots([x, y, z]).map(|t| t.map(value)));
                }
            }
        }
    }
    let filled = |level: f64| {
        let part: f64 = cells
            .iter()
            .map(|&t| share_below(t.map(|v| v - level)))
            .sum();
        (part + whole as f64) * spacing * spacing * spacing / 6.0
    };
    let (mut low, mut high) = (0.0, spacing * spacing / (6.0 * radius));
    for _ in 0..40 {
        let level = 0.5 * (low + high);
        if filled(level) < volume {
            low = level;
        } else {
            high = level;
        }
    }
    0.5 * (low + high)
}
/// The share of a tetrahedron where a linear function with these corner values is negative.
fn share_below(mut values: [f64; 4]) -> f64 {
    values.sort_by(f64::total_cmp);
    let [a, b, c, d] = values;
    let to = |x: f64, y: f64| x / (x - y);
    match values.iter().filter(|&&v| v < 0.0).count() {
        0 => 0.0,
        1 => to(a, b) * to(a, c) * to(a, d),
        2 => {
            let (ac, ad, bc, bd) = (to(a, c), to(a, d), to(b, c), to(b, d));
            ac * ad + bd * ac * (1.0 - ad) + (1.0 - ac) * bc * bd
        }
        3 => 1.0 - to(d, a) * to(d, b) * to(d, c),
        _ => 1.0,
    }
}

impl Beams {
    fn new(
        lattice: &Lattice,
        spacing: f64,
        reach: f64,
        ends: region::Ends,
        skin: f64,
    ) -> Option<Self> {
        let (size, radius) = lattice.constant()?;
        let (period, radius) = (size.to_f64_nearest(), radius.to_f64_nearest());
        let lines = lattice.lines()?;
        // The lines cover the first cell and two more each way.
        if radius + reach > period {
            return None;
        }
        let split = ((period / (2.0 * spacing)).ceil() as usize).clamp(1, 8);
        let width = period / split as f64;
        let half = width * 0.5 * 3.0_f64.sqrt();
        let mut blocks = Vec::with_capacity(split * split * split);
        for block in 0..split * split * split {
            let at = [block % split, block / split % split, block / split / split];
            let centre: V = std::array::from_fn(|i| (at[i] as f64 + 0.5) * width);
            blocks.push(
                lines
                    .iter()
                    .copied()
                    .filter(|&(p, u)| atom::from_line(p, u, centre).0 <= radius + reach + half)
                    .collect(),
            );
        }
        Some(Self {
            period,
            radius,
            swell: swell(lines[0].1, spacing, period, radius),
            reach,
            ends,
            skin,
            symmetric: lattice.preset(),
            split,
            blocks,
        })
    }
    fn block(&self, p: V) -> (V, &[(V, V)]) {
        let base = p.map(|x| (x / self.period).floor() * self.period);
        let q = sub(p, base);
        let n = self.split as f64;
        let at = q.map(|x| ((x / self.period * n).max(0.0) as usize).min(self.split - 1));
        (
            base,
            &self.blocks[at[0] + self.split * (at[1] + self.split * at[2])],
        )
    }
    /// Whether a beam comes deeper into the body than the skin anywhere: whether the
    /// parallel surfaces moved in by it leave some of the beam made thinner by it.
    fn enters(&self, point: V, along: V) -> bool {
        let radius = self.radius - self.skin;
        if self.ends.rounds.iter().any(|&(at, axis, size)| {
            let turn = cross(axis, along);
            dot(turn, turn) < 1e-20
                && atom::from_line(at, axis, point).0 >= radius + size - self.skin
        }) {
            return false;
        }
        let beside = |&&(normal, _): &&(V, f64)| dot(normal, along).abs() <= 1e-12;
        let beyond = |&(normal, offset): &(V, f64)| dot(normal, point) - offset + self.skin;
        let planes = || self.ends.planes.iter().filter(beside);
        let most = planes().map(beyond).fold(f64::NEG_INFINITY, f64::max);
        if most <= 0.0 || most >= radius {
            return most <= 0.0;
        }
        let wanted: Vec<_> = planes().map(|p| (mul(p.0, -1.0), beyond(p))).collect();
        reach::shortest(&wanted).is_some_and(|v| length(v) < radius)
    }
    /// The distance to the nearest beam, or `reach` if it is farther.
    fn value(&self, p: V) -> f64 {
        let (base, lines) = self.block(p);
        let q = sub(p, base);
        lines.iter().fold(self.reach, |least, &(o, u)| {
            let value = atom::from_line(o, u, q).0 - self.radius;
            if value < least && self.enters(add(o, base), u) {
                value
            } else {
                least
            }
        })
    }
    fn near(&self, p: V, within: f64, out: &mut Vec<Atom<'_>>) {
        let (base, lines) = self.block(p);
        let q = sub(p, base);
        for &(o, u) in lines {
            if (atom::from_line(o, u, q).0 - self.radius).abs() <= within
                && self.enters(add(o, base), u)
            {
                out.push(Atom {
                    shape: Shape::Line {
                        point: add(o, base),
                        along: u,
                        radius: self.radius,
                    },
                    sign: 1.0,
                });
            }
        }
    }
}

/// The grid lines of one axis.
struct Axis {
    first: i32,
    lines: Vec<f64>,
    /// The aligned faces' lines, in order.
    faces: Vec<i32>,
}
impl Axis {
    fn at(&self, line: i32) -> f64 {
        self.lines[(line - self.first) as usize]
    }
    fn coordinate(&self, fine: i64) -> f64 {
        let line = fine.div_euclid(FINE);
        let part = fine.rem_euclid(FINE);
        let low = self.at(line as i32);
        if part == 0 {
            low
        } else {
            low + (self.at(line as i32 + 1) - low) * (part as f64 / FINE as f64)
        }
    }
    fn slab(&self, cube: i32) -> usize {
        self.faces.partition_point(|&line| line <= cube)
    }
}

struct Grid {
    axes: [Axis; 3],
    /// Bisections, in thirds of a halving, that keep every cell clear of rounding.
    depth: u32,
}
impl Grid {
    fn point(&self, v: Fine) -> V {
        std::array::from_fn(|i| self.axes[i].coordinate(v[i]))
    }
    fn slab(&self, cube: Cube) -> Slab {
        std::array::from_fn(|i| self.axes[i].slab(cube[i]))
    }
    fn bounds(&self, cube: Cube) -> [V; 2] {
        [0, 1].map(|end| std::array::from_fn(|i| self.axes[i].at(cube[i] + end)))
    }
    /// How far cells may be halved so that rounding by `rounding` turns no piece over.
    /// The least altitude of a tetrahedron is over a third of its shortest edge, a piece
    /// keeps a third of `CLEAR` of it, and four vertices move: `4 / (0.35 / 3) < 35`.
    fn depth(least: f64, rounding: f64) -> Option<u32> {
        let mut depth = None;
        for level in 0..=DEPTH {
            if least / f64::from(1u32 << level) * CLEAR > 35.0 * rounding {
                depth = Some(level);
            }
        }
        depth
    }
}

/// The six tetrahedra of a grid cube, each a path along its edges from the corner with
/// even indices to the opposite one.
fn roots(cube: Cube) -> [[Fine; 4]; 6] {
    let start: Fine = cube.map(|c| (i64::from(c) + i64::from(c & 1)) * FINE);
    let step: Fine = cube.map(|c| if c & 1 == 1 { -FINE } else { FINE });
    [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ]
    .map(|order| {
        let mut path = [start; 4];
        for (i, axis) in order.into_iter().enumerate() {
            path[i + 1] = path[i];
            path[i + 1][axis] += step[axis];
        }
        path
    })
}
fn middle(a: Fine, b: Fine) -> Fine {
    std::array::from_fn(|i| (a[i] + b[i]) / 2)
}
/// The midpoint of the longest edge and the two halves. The kind counts bisections
/// modulo three: the longest edge is a cube's diagonal, then a face's, then an edge.
fn halves([a, b, c, d]: [Fine; 4], kind: u8) -> (Fine, [[Fine; 4]; 2]) {
    match kind {
        0 => {
            let m = middle(a, d);
            (m, [[a, b, c, m], [d, c, b, m]])
        }
        1 => {
            let m = middle(a, c);
            (m, [[a, b, m, d], [c, b, m, d]])
        }
        _ => {
            let m = middle(a, b);
            (m, [[a, m, c, d], [b, m, c, d]])
        }
    }
}
/// The cubes around a grid vertex.
fn around(v: Fine) -> [Cube; 8] {
    let cubes = v.map(|x| {
        let cube = x.div_euclid(FINE) as i32;
        [cube - i32::from(x.rem_euclid(FINE) == 0), cube]
    });
    std::array::from_fn(|bits| std::array::from_fn(|i| cubes[i][bits >> i & 1]))
}
fn pack(v: Fine) -> u64 {
    v.into_iter()
        .fold(0, |k, x| k << 21 | (x + (1 << 20)) as u64 & 0x1f_ffff)
}

/// A box, about its cube's centre, that the mesh may not enter. The surface is not in it,
/// or only as a touch without thickness, and a point in it may be too far from any.
#[derive(Clone, Copy)]
struct Bare {
    centre: V,
    half: V,
    /// No material here, rather than no gap.
    empty: bool,
}

/// A box, about its cube's centre, whose points reach both sides only by a smaller error.
/// The interpolation has to be that close within the distance of the box.
#[derive(Clone, Copy)]
struct Sharp {
    centre: V,
    half: V,
    error: f64,
}

/// What was proved of a cube.
struct Proof {
    /// The interpolation error the boxes were first asked for.
    error: f64,
    /// The depth from which boxes beside the surface were left bare.
    rough: u32,
    bare: Vec<Bare>,
    sharp: Vec<Sharp>,
}

/// Cubes that symmetry carries onto each other with all that is near them.
#[derive(Clone, PartialEq, Eq, Hash)]
struct Place {
    /// Where the cube is in the pattern.
    index: Cube,
    /// The aligned faces near: the axis, the line from the cube and how far the line was
    /// moved.
    faces: Vec<(usize, i32, u64)>,
    /// What the body is between those faces.
    between: Vec<Tree>,
    /// A cube near a surface that follows no grid line has no copies.
    own: Option<Cube>,
}
/// How a cube lies on the representative of its place: the cube's axis for each axis of
/// the place, and whether it is reversed.
#[derive(Clone, Copy)]
struct Fold {
    order: [usize; 3],
    turn: V,
}
impl Fold {
    fn to_place(self, v: V) -> V {
        std::array::from_fn(|k| v[self.order[k]] * self.turn[self.order[k]])
    }
    fn to_cube(self, v: V) -> V {
        let mut out = [0.0; 3];
        for k in 0..3 {
            out[self.order[k]] = v[k] * self.turn[self.order[k]];
        }
        out
    }
}

struct Mesher<'a, 'b> {
    region: Region<'a>,
    pattern: Pattern<'a>,
    grid: Grid,
    /// How far a point may look for the other side.
    distance: f64,
    /// Material or a gap that is nowhere deeper than this is never followed.
    feather: f64,
    /// Material or a gap that is nowhere deeper than this may be missing.
    thin: f64,
    /// A box needs the certificate only this near the surface.
    slope: f64,
    period: i32,
    spacing: f64,
    proofs: HashMap<Place, Proof>,
    /// The boxes in the grid's frame that ask for a smaller error, for every cube within
    /// the distance of them.
    sharp: HashMap<Cube, Vec<Sharp>>,
    limit: f64,
    split: std::collections::HashSet<u64>,
    /// The bisected tetrahedra looked at so far, each counted once.
    seen: std::collections::HashSet<[u64; 4]>,
    /// The share of the swell for each grid vertex where it is not the whole.
    shares: HashMap<u64, f64>,
    /// Cubes to look at again: for the error, for the swell and for boxes left bare.
    dirty: Cubes,
    unmeasured: Cubes,
    unchecked: Cubes,
    /// Cubes with a vertex whose swell was lowered, which are unlike others at their place.
    changed: Cubes,
    values: HashMap<u64, [f64; 2]>,
    vertices: HashMap<cut::Spot, usize>,
    /// The vertices in the grid's frame.
    places: Vec<V>,
    mesh: Mesh,
    options: &'b Options,
}

fn unresolved(detail: &str) -> Refusal {
    refusal("field.print-unresolved", detail)
}
fn placed(p: V) -> String {
    let [x, y, z] = p.map(|v| (v * 100.0).round() / 100.0 + 0.0);
    format!("near ({x}, {y}, {z})")
}

impl<'a> Mesher<'a, '_> {
    fn spend(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        certified::spend(&mut self.mesh.cells, self.options, dec)
    }
    fn margin(&self) -> f64 {
        match &self.pattern {
            Pattern::Lattice(beams) => beams.swell,
            Pattern::Gyroid(_) => 0.0,
        }
    }
    fn pattern_value(&self, p: V) -> f64 {
        match &self.pattern {
            Pattern::Lattice(beams) => beams.value(p),
            Pattern::Gyroid(gyroid) => atom::wave(gyroid, p).0,
        }
    }
    /// The least error asked for within the distance of some points of one cube.
    fn limit_at(&self, cube: Cube, points: &[V]) -> f64 {
        let Some(sharp) = self.sharp.get(&cube) else {
            return self.limit;
        };
        let [lo, hi] = [f64::min, f64::max].map(|pick| -> V {
            std::array::from_fn(|i| points.iter().map(|p| p[i]).reduce(pick).expect("points"))
        });
        let near = |part: &&Sharp| {
            (0..3).all(|i| {
                let reach = part.half[i] + self.distance;
                hi[i] >= part.centre[i] - reach && lo[i] <= part.centre[i] + reach
            })
        };
        sharp
            .iter()
            .filter(near)
            .map(|part| part.error)
            .fold(self.limit, f64::min)
    }
    /// The share of the pattern's swell at a grid vertex.
    fn share(&self, v: Fine) -> f64 {
        self.shares.get(&pack(v)).copied().unwrap_or(1.0)
    }

    /// Lowers the swell at each vertex of the divided cells to what the smallest of them
    /// needs, by the square of its longest edge, and to the error it is allowed.
    fn measure(&mut self, cubes: &[Cube], dec: &mut Decider) -> Result<(), Refusal> {
        let swell = self.margin();
        let fresh = std::mem::take(&mut self.unmeasured);
        if swell <= 0.0 {
            return Ok(());
        }
        for &cube in cubes {
            if !fresh.contains(&cube) {
                continue;
            }
            for root in roots(cube) {
                let mut pending = vec![(root, 0u32)];
                while let Some((tetra, depth)) = pending.pop() {
                    let (m, parts) = halves(tetra, (depth % 3) as u8);
                    if self.divided(m, depth) {
                        pending.extend(parts.map(|t| (t, depth + 1)));
                        continue;
                    }
                    charge(dec)?;
                    let size =
                        f64::from(3 - depth % 3) / 3.0 / f64::from(1u32 << (2 * (depth / 3)));
                    let limit = self.limit_at(cube, &tetra.map(|v| self.grid.point(v)));
                    let share = size.min(SWELL * limit / swell);
                    for v in tetra {
                        if share < self.share(v) {
                            self.shares.insert(pack(v), share);
                            self.values.remove(&pack(v));
                            for near in around(v) {
                                self.changed.insert(near);
                                self.dirty.insert(near);
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Whether a cell is bisected at its midpoint. The finest cells have none.
    fn divided(&self, midpoint: Fine, depth: u32) -> bool {
        depth < 3 * DEPTH && self.split.contains(&pack(midpoint))
    }

    /// Inserts a midpoint with every vertex of the tetrahedra around its edge.
    fn insert(&mut self, midpoint: Fine) {
        let mut pending = vec![midpoint];
        while let Some(m) = pending.pop() {
            let zeros = m.map(i64::trailing_zeros);
            let level = zeros.into_iter().min().expect("three axes");
            if level >= DEPTH || !self.split.insert(pack(m)) {
                continue;
            }
            for near in around(m) {
                self.dirty.insert(near);
                self.unmeasured.insert(near);
            }
            let unit = 1i64 << level;
            let mut around = |axes: &[usize]| {
                for bits in 0..1usize << axes.len() {
                    let mut v = m;
                    for (i, &axis) in axes.iter().enumerate() {
                        v[axis] += if bits >> i & 1 == 1 { unit } else { -unit };
                    }
                    pending.push(v);
                }
            };
            let (odd, even): (Vec<_>, Vec<_>) = (0..3).partition(|&i| zeros[i] == level);
            around(&odd);
            if odd.len() == 2 {
                around(&even);
            }
            if odd.len() == 1 {
                around(&even[..1]);
                around(&even[1..]);
                around(&even);
            }
        }
    }

    /// A bound on the interpolation error of both functions over one tetrahedron.
    fn error(&mut self, tetra: &[Fine; 4], limit: f64) -> f64 {
        let p = tetra.map(|v| self.grid.point(v));
        let centre: V = std::array::from_fn(|i| {
            let (lo, hi) = p
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
                    (a.min(v[i]), b.max(v[i]))
                });
            (lo + hi) * 0.5
        });
        let arms = p.map(|v| sub(v, centre));
        let radius = arms.map(length).into_iter().fold(0.0, f64::max);
        let within = radius * self.slope;
        let pattern = self.pattern_value(centre);
        let region = &self.region;
        let rest = region.rest.as_ref().map_or(f64::NEG_INFINITY, |n| {
            n.value(&region.atoms, pattern, centre)
        });
        // Beyond this neither a function nor its interpolant is zero here.
        let far = 2.0 * within + self.margin();
        if pattern > far || rest > far || pattern.max(rest) < -far {
            return 0.0;
        }
        let mut error = 0.0f64;
        let mut parted = [0.0; 2];
        if pattern.abs() <= far {
            error = self.error_of(&region::Node::Pattern, tetra, limit, centre, radius);
        }
        if rest.abs() <= far
            && let Some(node) = &self.region.rest
        {
            let rest = self.error_of(node, tetra, limit, centre, radius);
            parted = self.parted(tetra);
            error = (error + parted[0]).max(rest + parted[1]);
        }
        error.max(parted[1] / MOVED)
    }

    /// The bound for one function.
    fn error_of(
        &self,
        node: &region::Node,
        tetra: &[Fine; 4],
        limit: f64,
        centre: V,
        radius: f64,
    ) -> f64 {
        let p = tetra.map(|v| self.grid.point(v));
        let arms = p.map(|v| sub(v, centre));
        let pattern = self.pattern_value(centre);
        let mut swell = 0.0;
        let mut own = Vec::new();
        let reach = 2.0 * radius * self.slope;
        let repeats = node.deciding(&self.region.atoms, pattern, centre, reach, &mut own);
        let mut atoms: Vec<Atom<'a>> = Vec::new();
        if repeats {
            match &self.pattern {
                Pattern::Lattice(beams) => {
                    swell =
                        beams.swell * tetra.map(|v| self.share(v)).into_iter().fold(0.0, f64::max);
                    // More than this is taken away once the cells are measured.
                    swell = swell.min(SWELL * limit);
                    // A beam farther than the least by the box's reach is never least.
                    let least = beams.value(centre);
                    beams.near(centre, f64::INFINITY, &mut atoms);
                    atoms.retain(|a| a.value(centre) <= least + 2.0 * radius);
                    reach::least_only(&mut atoms, &p);
                }
                Pattern::Gyroid(gyroid) => atoms.push(Atom {
                    shape: Shape::Wave(gyroid),
                    sign: 1.0,
                }),
            }
        }
        for i in own {
            atoms.push(self.region.atoms[i].atom.clone());
        }
        let bend_of = |atom: &Atom<'_>| {
            match atom.shape {
                Shape::Plane { .. } => 0.0,
                Shape::Line {
                    along,
                    radius: size,
                    ..
                } if atom.sign > 0.0 => {
                    // The mean of the corners' squared distances from the axis exceeds the
                    // squared distance `d` at a point by at most their greatest square
                    // across the axis, `a`. The interpolant is no more than the root of
                    // that mean, `√(d² + a) - d` too large, and what matters is near the
                    // surface.
                    let a = arms
                        .map(|a| dot(a, a) - dot(a, along) * dot(a, along))
                        .into_iter()
                        .fold(0.0, f64::max);
                    let d = size - self.limit;
                    if d > 0.0 {
                        (d * d + a).sqrt() - d
                    } else {
                        f64::INFINITY
                    }
                }
                _ => atom.bend(centre, radius) * radius * radius * 0.5,
            }
        };
        let bend = atoms.iter().map(bend_of).fold(0.0, f64::max);
        if atoms.len() < 2 {
            return bend.max(swell);
        }
        let gradients: Vec<V> = atoms.iter().map(|a| a.gradient(centre)).collect();
        let mean = mul(
            gradients.iter().copied().fold([0.0; 3], add),
            1.0 / gradients.len() as f64,
        );
        let spread = gradients
            .iter()
            .map(|&g| length(sub(g, mean)))
            .fold(0.0, f64::max);
        let whole = spread * radius + 2.0 * bend + swell;
        if repeats
            && atoms.iter().all(|a| matches!(a.shape, Shape::Line { .. }))
            && matches!(node, region::Node::Pattern)
            && let Pattern::Lattice(beams) = &self.pattern
        {
            // Beams that join a little off the grid.
            let from = beams.radius - self.limit;
            whole.min(reach::nearly_one(&atoms, &p, from, bend_of).max(swell))
        } else {
            whole
        }
    }

    /// Bisects tetrahedra until the interpolation error meets each one's limit.
    fn refine(&mut self, cubes: &[Cube], dec: &mut Decider) -> Result<(), Refusal> {
        let mut settled = HashMap::<Place, bool>::new();
        let mut done = std::collections::HashSet::new();
        while !self.dirty.is_empty() {
            let dirty = std::mem::take(&mut self.dirty);
            for &cube in cubes {
                if !dirty.contains(&cube) {
                    continue;
                }
                self.unchecked.insert(cube);
                if self.region.reduced(self.grid.slab(cube)) != Tree::Curved {
                    continue;
                }
                // Cubes at one place have the same tetrahedra with the same errors.
                let place = (!self.sharp.contains_key(&cube) && !self.changed.contains(&cube))
                    .then(|| self.place(cube).0);
                let known = place
                    .as_ref()
                    .is_some_and(|place| settled.get(place).copied() == Some(true));
                let mut whole = true;
                for root in roots(cube) {
                    let mut pending = vec![(root, 0u8, 0u32)];
                    while let Some((tetra, kind, depth)) = pending.pop() {
                        let (m, parts) = halves(tetra, kind);
                        if self.divided(m, depth) {
                            whole = false;
                            if self.seen.insert(tetra.map(pack)) {
                                self.spend(dec)?;
                            }
                        } else {
                            if depth == 0 && known {
                                continue;
                            }
                            let key = tetra.map(pack);
                            if done.contains(&key) {
                                continue;
                            }
                            charge(dec)?;
                            let limit = self.limit_at(cube, &tetra.map(|v| self.grid.point(v)));
                            if self.error(&tetra, limit) <= limit
                                && (self.region.rest.is_none() || self.patches(&tetra).is_some())
                            {
                                done.insert(key);
                                continue;
                            }
                            whole = false;
                            if depth >= 3 * self.grid.depth {
                                return Err(unresolved(&format!(
                                    "an edge or gap of the body {} needs cells finer than binary32 output can carry",
                                    placed(self.region.place(self.grid.point(m)))
                                )));
                            }
                            self.insert(m);
                            // Each bisection makes one cell more.
                            if self.seen.insert(key) {
                                self.spend(dec)?;
                            }
                        }
                        pending.extend(parts.map(|t| (t, (kind + 1) % 3, depth + 1)));
                    }
                }
                if let Some(place) = place {
                    settled.entry(place).or_insert(whole);
                }
            }
        }
        Ok(())
    }

    /// A cube's place among those with the same surroundings.
    fn place(&self, cube: Cube) -> (Place, Fold) {
        let [lo, hi] = self.grid.bounds(cube);
        let centre = mul(add(lo, hi), 0.5);
        let within = length(sub(hi, lo)) * 0.5 + 2.0 * self.distance;
        let near: [std::ops::Range<usize>; 3] = std::array::from_fn(|i| {
            let axis = &self.grid.axes[i];
            let near = |line: i32| {
                (cube[i] - 1..=cube[i] + 2).contains(&line)
                    || (axis.at(line) - centre[i]).abs() < within
            };
            let first = axis
                .faces
                .partition_point(|&line| line < cube[i] && !near(line));
            let last = axis
                .faces
                .partition_point(|&line| line <= cube[i] || near(line));
            first..last
        });
        let own = self
            .region
            .atoms
            .iter()
            .any(|a| a.plane.is_none() && a.atom.value(centre).abs() < within * a.atom.slope())
            .then_some(cube);
        let symmetric = matches!(&self.pattern, Pattern::Lattice(beams) if beams.symmetric);
        // Each axis as it is and as its mirror image: the smaller of the two stands for both.
        let mut turn = [1.0; 3];
        let mut index = [0; 3];
        let mut lines: [Vec<(i32, u64)>; 3] = Default::default();
        for i in 0..3 {
            index[i] = cube[i].rem_euclid(self.period);
            let axis = &self.grid.axes[i];
            let moved = |line: i32, way: f64| {
                (((axis.at(line) - f64::from(line) * self.spacing) * way) as f32 + 0.0).to_bits()
            };
            lines[i] = axis.faces[near[i].clone()]
                .iter()
                .map(|&line| (line - cube[i], u64::from(moved(line, 1.0))))
                .collect();
            if symmetric && own.is_none() {
                let mirrored = self.period - 1 - index[i];
                let image: Vec<_> = axis.faces[near[i].clone()]
                    .iter()
                    .rev()
                    .map(|&line| (1 - (line - cube[i]), u64::from(moved(line, -1.0))))
                    .collect();
                if (mirrored, &image) < (index[i], &lines[i]) {
                    index[i] = mirrored;
                    lines[i] = image;
                    turn[i] = -1.0;
                }
            }
        }
        // Faces off the grid lines, by where they cut the cube.
        for (at, part) in self.region.atoms.iter().enumerate() {
            let Some((i, x)) = part.plane.filter(|_| !part.aligned) else {
                continue;
            };
            if (x - centre[i]).abs() < within {
                let turned = turn[i] < 0.0;
                let from = if turned { hi[i] - x } else { x - lo[i] };
                let tag = 2 * at as i32 + i32::from(turned) + (1 << 20);
                lines[i].push((tag, u64::from((from as f32 + 0.0).to_bits())));
            }
        }
        let mut order = [0, 1, 2];
        if symmetric && own.is_none() {
            order.sort_by(|&a, &b| (index[a], &lines[a]).cmp(&(index[b], &lines[b])));
        }
        let mut faces = Vec::new();
        for (k, &i) in order.iter().enumerate() {
            faces.extend(lines[i].iter().map(|&(line, moved)| (k, line, moved)));
        }
        let mut between = Vec::new();
        let count = order.map(|i| near[i].len() + 1);
        for a in 0..count[0] {
            for b in 0..count[1] {
                for c in 0..count[2] {
                    let mut slab = [0; 3];
                    for (k, step) in [a, b, c].into_iter().enumerate() {
                        let i = order[k];
                        slab[i] = if turn[i] > 0.0 {
                            near[i].start + step
                        } else {
                            near[i].end - step
                        };
                    }
                    between.push(self.region.reduced(slab));
                }
            }
        }
        (
            Place {
                index: order.map(|i| index[i]),
                faces,
                between,
                own,
            },
            Fold { order, turn },
        )
    }

    /// The cubes that can hold a part of the surface, in a fixed order.
    fn cubes(&mut self, limit: f64, dec: &mut Decider) -> Result<Vec<Cube>, Refusal> {
        let first: Cube = std::array::from_fn(|i| self.grid.axes[i].first);
        let last: Cube =
            std::array::from_fn(|i| first[i] + self.grid.axes[i].lines.len() as i32 - 1);
        let mut pending = vec![(first, last)];
        let mut found = Vec::new();
        while let Some((lo, hi)) = pending.pop() {
            charge(dec)?;
            let one = (0..3).all(|i| hi[i] - lo[i] == 1);
            let slabs = [self.grid.slab(lo), self.grid.slab(hi.map(|x| x - 1))];
            let own = (slabs[0] == slabs[1]).then(|| self.region.reduced(slabs[0]));
            // A cube beside an aligned face that ends the material may close it.
            let beside = (0..3).any(|i| {
                self.grid.axes[i]
                    .faces
                    .iter()
                    .any(|&line| lo[i] <= line && line <= hi[i])
            });
            let low: V = std::array::from_fn(|i| self.grid.axes[i].at(lo[i]));
            let high: V = std::array::from_fn(|i| self.grid.axes[i].at(hi[i]));
            let centre = mul(add(low, high), 0.5);
            let half = length(sub(high, low)) * 0.5;
            let settled = own.is_some_and(|tree| {
                tree != Tree::Curved || {
                    let pattern = self.pattern_value(centre);
                    let value = self
                        .region
                        .curved
                        .value(&self.region.atoms, pattern, centre);
                    value.abs() > half * self.slope + limit
                }
            });
            if settled && (own == Some(Tree::Outside) || !beside) {
                continue;
            }
            if one {
                let own = own.expect("one cube is in one slab");
                let closes = (0..3).any(|i| {
                    [0, 1].into_iter().any(|end| {
                        let mut beyond = lo;
                        beyond[i] += 2 * end - 1;
                        self.grid.axes[i]
                            .faces
                            .binary_search(&(lo[i] + end))
                            .is_ok()
                            && self.region.reduced(self.grid.slab(beyond)) != own
                    })
                });
                if !settled || closes {
                    self.spend(dec)?;
                    found.push(lo);
                }
                continue;
            }
            let axis = (0..3).max_by_key(|&i| hi[i] - lo[i]).expect("three axes");
            let cut = lo[axis] + (hi[axis] - lo[axis]) / 2;
            let (mut a, mut b) = (hi, lo);
            a[axis] = cut;
            b[axis] = cut;
            pending.push((lo, a));
            pending.push((b, hi));
        }
        found.sort_unstable();
        Ok(found)
    }
}

/// Removes every piece but the largest whose mean thickness, twice its volume over its
/// surface, is no more than `thin`.
fn drop_loose(mesh: &mut Mesh, thin: f64) {
    let mut parent: Vec<usize> = (0..mesh.positions.len()).collect();
    fn root(parent: &mut [usize], mut v: usize) -> usize {
        while parent[v] != v {
            parent[v] = parent[parent[v]];
            v = parent[v];
        }
        v
    }
    for t in &mesh.triangles {
        for v in [t[1], t[2]] {
            let (a, b) = (root(&mut parent, t[0]), root(&mut parent, v));
            parent[a.max(b)] = a.min(b);
        }
    }
    // Volume and surface of each piece, about one of its own points.
    let mut sizes = std::collections::BTreeMap::<usize, [f64; 2]>::new();
    for t in &mesh.triangles {
        let piece = root(&mut parent, t[0]);
        let from = mesh.positions[piece].map(f64::from);
        let [a, b, c] = t.map(|v| sub(mesh.positions[v].map(f64::from), from));
        let normal = cross(sub(b, a), sub(c, a));
        let size = sizes.entry(piece).or_default();
        size[0] += dot(a, normal) / 6.0;
        size[1] += length(normal) * 0.5;
    }
    let most = sizes.values().fold(0.0f64, |m, s| m.max(s[0].abs()));
    let loose = |piece: usize| {
        let [volume, surface] = sizes[&piece];
        volume.abs() < most && 2.0 * volume.abs() <= thin * surface
    };
    if !sizes.keys().any(|&piece| loose(piece)) {
        return;
    }
    let kept: Vec<bool> = (0..parent.len())
        .map(|v| {
            let piece = root(&mut parent, v);
            sizes.contains_key(&piece) && !loose(piece)
        })
        .collect();
    let mut next = 0;
    let index: Vec<usize> = kept
        .iter()
        .map(|&kept| {
            next += usize::from(kept);
            next.wrapping_sub(1)
        })
        .collect();
    let mut kept_too = kept.iter();
    mesh.positions
        .retain(|_| *kept_too.next().expect("one mark for each vertex"));
    mesh.triangles.retain(|t| kept[t[0]]);
    for v in mesh.triangles.iter_mut().flatten() {
        *v = index[*v];
    }
}

/// Builds the mesh, or lets another route try a plan that this one does not describe or
/// cannot prove. If that fails too, the first refusal says where the body is at fault.
pub(crate) fn mesh_or(
    plan: &Plan,
    options: &Options,
    detail: Option<&Rational>,
    dec: &mut Decider,
    other: impl FnOnce(&mut Decider) -> Result<Mesh, Refusal>,
) -> Result<Mesh, Refusal> {
    match mesh(plan, options, detail, dec) {
        Ok(Some(mesh)) => Ok(mesh),
        Ok(None) => other(dec),
        Err(first) if ["field.print-unresolved", "field.print-budget"].contains(&first.code) => {
            other(dec).map_err(|second| {
                if second.code.starts_with("field.") || second.code == "numbers.operation-budget" {
                    first
                } else {
                    second
                }
            })
        }
        Err(refusal) => Err(refusal),
    }
}

/// Builds the mesh, or `None` for a plan this method does not describe.
pub(crate) fn mesh(
    plan: &Plan,
    options: &Options,
    detail: Option<&Rational>,
    dec: &mut Decider,
) -> Result<Option<Mesh>, Refusal> {
    let Some((leaf, pattern)) = region::pattern(plan) else {
        return Ok(None);
    };
    let accuracy = options.tolerance.to_f64_nearest();
    if !(accuracy > 0.0 && accuracy.is_finite()) || options.max_cells == 0 {
        return Ok(None);
    }
    // An accuracy near the size of the beams would let the search for the other side of a
    // surface run across a beam. The curvature sets the size, as a beam's radius does.
    let size = match pattern {
        Repeat::Lattice(lattice) => lattice
            .constant()
            .map(|(_, radius)| radius.to_f64_nearest()),
        Repeat::Gyroid(gyroid) => Some(gyroid.period().to_f64_nearest() / std::f64::consts::TAU),
    };
    let Some(size) = size else { return Ok(None) };
    let accuracy = accuracy.min(0.2 * size);
    let Some(mut region) = Region::new(plan, (leaf, pattern), dec)? else {
        return Ok(None);
    };
    let world = bounds(plan, dec)?;
    let extent = world
        .iter()
        .flatten()
        .map(|x| x.to_f64_nearest().abs())
        .fold(0.0, f64::max);
    // Half a binary32 spacing on each axis.
    let rounding =
        0.5 * 3.0_f64.sqrt() * (extent * 2.0_f64.powi(-23)).max(f64::from(f32::MIN_POSITIVE));
    // The way out of a joint of two beams gains on both by the sine of half their angle.
    // Three quarters of that go to the interpolation and the rest leaves the boxes room.
    let share = match pattern {
        Repeat::Lattice(lattice) => {
            let Some(lines) = lattice.lines() else {
                return Ok(None);
            };
            let most = lines
                .iter()
                .flat_map(|&(_, u)| lines.iter().map(move |&(_, v)| dot(u, v).abs()))
                .filter(|&cosine| cosine < 1.0 - 1e-9)
                .fold(0.0, f64::max);
            ((1.0 - most) * 0.5).sqrt()
        }
        Repeat::Gyroid(_) => 1.0,
    };
    let limit = accuracy * (0.75 * share).min(0.5);
    let (period, spacing, slope) = match pattern {
        Repeat::Lattice(lattice) => {
            let Some((size, radius)) = lattice.constant() else {
                return Ok(None);
            };
            let (size, radius) = (size.to_f64_nearest(), radius.to_f64_nearest());
            let Some(lines) = lattice.lines() else {
                return Ok(None);
            };
            // The square of a unit cube's reach across the beams.
            let across = lines
                .iter()
                .flat_map(|&(_, u)| {
                    (0..8usize).map(move |bits| {
                        let v: V =
                            std::array::from_fn(|i| if bits >> i & 1 == 1 { 0.5 } else { -0.5 });
                        dot(v, v) - dot(v, u) * dot(v, u)
                    })
                })
                .fold(0.0, f64::max);
            // The largest spacing whose bound fits. The swell only makes up for some of it.
            let fits = |h: f64| {
                let d = radius - limit;
                let swell = h * h / (12.0 * radius);
                swell <= SWELL * limit && (d * d + across * h * h).sqrt() - d <= limit
            };
            // Joins follow the grid if each node's three indices are even or odd alike.
            let step = if lattice.nodes_alike() { 1 } else { 2 };
            let mut n = step;
            while !fits(size / f64::from(2 * n)) {
                n += step;
                if n > 1 << 13 {
                    return Err(refusal(
                        "field.print-budget",
                        "the beams are too thin for the requested accuracy",
                    ));
                }
            }
            // Faces of the body parallel to the cells are best on grid lines, which move at
            // most as far as the error leaves room for without halved cells, or else with
            // them. Where two such faces miss, the edge between them takes cells as small as
            // the error, which costs more than a somewhat finer grid.
            let mut close = None;
            for finer in (n..=n * 17 / 10).step_by(step as usize) {
                let h = size / f64::from(2 * finer);
                let d = radius - limit;
                let room = limit - ((d * d + across * h * h).sqrt() - d);
                let missed = region.missed(h);
                if missed <= room {
                    close = Some(finer);
                    break;
                }
                if missed <= limit && close.is_none() {
                    close = Some(finer);
                }
            }
            let n = close.unwrap_or(n);
            (2 * n, size / f64::from(2 * n), 1.0)
        }
        Repeat::Gyroid(gyroid) => {
            let size = gyroid.period().to_f64_nearest();
            let bend = Atom {
                shape: Shape::Wave(gyroid),
                sign: 1.0,
            }
            .bend([0.0; 3], 0.0);
            let n = (size / (limit * 0.99 * 8.0 / (3.0 * bend)).sqrt()).ceil();
            let n = (n / 2.0).ceil().max(4.0) * 2.0;
            if n > f64::from(1 << 14) {
                return Err(refusal(
                    "field.print-budget",
                    "the gyroid is too fine for the requested accuracy",
                ));
            }
            (n as i32, size / n, atom::WAVE_SLOPE)
        }
    };
    let slope = region
        .atoms
        .iter()
        .fold(slope, |s, a| s.max(a.atom.slope()));
    // Beams no longer join on the grid beside a line that was moved far. A face there is
    // interpolated apart, as a round wall is.
    let shift = match pattern {
        Repeat::Lattice(_) => limit,
        Repeat::Gyroid(_) => spacing,
    };
    let Some(axes) = region.axes(&world, spacing, shift) else {
        return Err(refusal(
            "field.print-grid",
            "print grid index range exhausted",
        ));
    };
    let least = axes
        .iter()
        .flat_map(|a| a.lines.windows(2).map(|w| w[1] - w[0]))
        .fold(f64::INFINITY, f64::min);
    let Some(depth) = Grid::depth(least, rounding) else {
        return Err(refusal(
            "field.print-coordinate",
            "binary32 output cannot carry this accuracy at this placement",
        ));
    };
    let most = axes
        .iter()
        .flat_map(|a| a.lines.windows(2).map(|w| w[1] - w[0]))
        .fold(0.0, f64::max);
    let distance =
        accuracy * (1.0 - 2.0_f64.powi(-10)) - 2.0 * rounding - CLEAR * 3.0_f64.sqrt() * most;
    if distance <= limit {
        return Err(refusal(
            "field.print-coordinate",
            "binary32 output cannot carry this accuracy at this placement",
        ));
    }
    let detail = detail.map_or(f64::INFINITY, Rational::to_f64_nearest);
    let feather = (0.25 * distance).min(0.25 * detail);
    let thin = (0.5 * accuracy).min(0.5 * detail);
    let pattern = match pattern {
        Repeat::Lattice(lattice) => {
            match Beams::new(
                lattice,
                spacing,
                4.0 * spacing + 2.0 * distance,
                region.ends(),
                feather,
            ) {
                Some(beams) => Pattern::Lattice(beams),
                None => return Ok(None),
            }
        }
        Repeat::Gyroid(gyroid) => Pattern::Gyroid(gyroid),
    };
    let mut mesher = Mesher {
        region,
        pattern,
        grid: Grid { axes, depth },
        distance,
        feather,
        thin,
        slope,
        period,
        spacing,
        proofs: HashMap::new(),
        sharp: HashMap::new(),
        limit,
        split: std::collections::HashSet::new(),
        seen: std::collections::HashSet::new(),
        shares: HashMap::new(),
        dirty: Cubes::new(),
        unmeasured: Cubes::new(),
        unchecked: Cubes::new(),
        changed: Cubes::new(),
        values: HashMap::new(),
        vertices: HashMap::new(),
        places: Vec::new(),
        mesh: Mesh {
            positions: vec![],
            triangles: vec![],
            max_deviation: q(0),
            cells: 0,
        },
        options,
    };
    let cubes = mesher.cubes(limit, dec)?;
    mesher.reached(&cubes, dec)?;
    mesher.dirty.extend(&cubes);
    mesher.spread(&cubes);
    loop {
        while !mesher.dirty.is_empty() {
            mesher.refine(&cubes, dec)?;
            mesher.measure(&cubes, dec)?;
        }
        // A mesh that comes where it may not is drawn to the surface by smaller cells. Once
        // those are smaller than the distance the place is looked at closer.
        let (large, small) = mesher.entered(&cubes, dec)?;
        if large.is_empty() && small.is_empty() {
            break;
        }
        for midpoint in large {
            mesher.insert(midpoint);
        }
        if !small.is_empty() {
            mesher.prove_again(&small, &cubes, dec)?;
            mesher.spread(&cubes);
        }
    }
    for &cube in &cubes {
        let own = mesher.region.reduced(mesher.grid.slab(cube));
        for root in roots(cube) {
            let mut pending = vec![(root, 0u32)];
            while let Some((tetra, depth)) = pending.pop() {
                let (m, parts) = halves(tetra, (depth % 3) as u8);
                if mesher.divided(m, depth) {
                    pending.extend(parts.map(|t| (t, depth + 1)));
                    continue;
                }
                charge(dec)?;
                if own == Tree::Curved {
                    mesher.cut(&tetra)?;
                }
                mesher.close(&tetra, cube, own)?;
            }
        }
    }
    let mut mesh = mesher.mesh;
    if mesh.triangles.is_empty() {
        return Err(unresolved(
            "the body holds no material the print grid can see",
        ));
    }
    drop_loose(&mut mesh, thin);
    check_topology(&mesh)?;
    mesh.max_deviation = Rational::from_f64_exact(accuracy.next_down())
        .filter(|bound| *bound > q(0))
        .ok_or_else(|| refusal("field.print-grid", "certificate bound underflows"))?;
    Ok(Some(mesh))
}
