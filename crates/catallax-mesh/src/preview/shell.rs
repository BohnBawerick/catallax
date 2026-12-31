//! The one check of a drawn shell, for every route that draws one.
//!
//! A boundary on a closed surface has a finite part on either side, and the
//! sense flag of its face says which is meant. The face alone cannot show a
//! wrong flag, but its shell can. Just outside every face of a solid's boundary
//! the shell goes round nothing, and just inside it goes round once: a shell
//! with a face on the wrong part goes round some places minus once or twice.
//! How often it goes round a place is the sum of its crossings along any ray
//! from there, each by the way it faces (the winding number of a closed
//! polyhedron; Jacobson, Kavan and Sorkine-Hornung, "Robust inside-outside
//! segmentation using generalized winding numbers", 2013).
//!
//! Which faces have two parts to choose from comes from their surfaces, so no way
//! of drawing a face can leave it out of this check.
use std::{collections::BTreeMap, ops::Range};

use catallax_numbers::{Decider, Refusal};

use super::region::{Drawn, optional};
use crate::{PreviewFace, PreviewMesh, Triangle};

type P = [f64; 3];

/// Places looked at on each face.
const PROBES: usize = 16;

/// A direction no wall of a made part is likely to lie along.
const RAY: P = [0.540_302_305_868, 0.341_470_984_808, 0.769_112_375_934];

/// Draws a face as the other part of its surface into a scratch mesh.
pub(super) type Other<'a, F, E> =
    dyn FnMut(usize, &mut PreviewMesh<F, E>, &mut Decider) -> Result<Drawn, Refusal> + 'a;

/// One face's triangles as one of its two parts.
struct Side {
    face: usize,
    other: bool,
    triangles: Vec<[usize; 3]>,
    against: bool,
    border: Vec<[usize; 2]>,
}

/// Gives every face of a body the part of its surface its shell asks for, and
/// turns the faces of each shell one way.
///
/// `drawn` holds what was found of each of the mesh's faces, which are drawn with
/// their boundaries on their left. Faces that share points of their boundaries
/// make a shell. `solids` parts the faces by the solid they bound: one solid's
/// hollows are seen with its outside, and apart from other solids.
pub(super) fn settle<F: Clone, E>(
    mesh: &mut PreviewMesh<F, E>,
    drawn: &[Drawn],
    solids: &[Range<usize>],
    other: &mut Other<'_, F, E>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let shells = shells(drawn, mesh.positions.len());
    let mostly_against = |shell: &[usize], against: &dyn Fn(usize) -> bool| {
        shell.iter().filter(|&&face| against(face)).count() * 2 > shell.len()
    };
    if !drawn.iter().any(|face| face.choice) {
        // Turned as a shell, faces whose flags most others contradict face the
        // other way with them.
        for shell in &shells {
            if mostly_against(shell, &|face| drawn[face].against) {
                for &face in shell {
                    let place = mesh.faces[face].triangles.clone();
                    let triangles = &mut mesh.triangles[place];
                    for triangle in triangles.iter_mut() {
                        triangle.vertices.swap(1, 2);
                    }
                    triangles.sort_unstable_by_key(|triangle| triangle.vertices);
                }
            }
        }
        return Ok(());
    }
    let mut scratch = PreviewMesh {
        positions: mesh.positions.clone(),
        ..PreviewMesh::default()
    };
    // Each face as its flag gives it.
    let told = |mesh: &PreviewMesh<F, E>, face: usize| Side {
        face,
        other: false,
        triangles: mesh.triangles[mesh.faces[face].triangles.clone()]
            .iter()
            .map(|triangle| triangle.vertices)
            .collect(),
        against: drawn[face].against,
        border: drawn[face].border.clone(),
    };
    let mut chosen: Vec<Side> = (0..drawn.len()).map(|face| told(mesh, face)).collect();
    let mut changed = false;
    // Where most faces that have no choice contradict their flags, so do those
    // that have one.
    for shell in &shells {
        let plain: Vec<usize> = shell
            .iter()
            .copied()
            .filter(|&face| !drawn[face].choice)
            .collect();
        if mostly_against(&plain, &|face| drawn[face].against) {
            for &face in shell.iter().filter(|&&face| drawn[face].choice) {
                if let Some(side) = optional(read_other(face, &mut scratch, other, dec))? {
                    chosen[face] = side;
                    changed = true;
                }
            }
        }
    }
    let mut turned = vec![false; drawn.len()];
    for shell in &shells {
        if mostly_against(shell, &|face| chosen[face].against) {
            for &face in shell {
                turned[face] = true;
                chosen[face].turn();
            }
        }
    }
    // A shell with a side open goes round no place a whole number of times.
    let whole: Vec<&Vec<usize>> = shells
        .iter()
        .filter(|shell| closed(shell.iter().flat_map(|&face| &chosen[face].border)))
        .collect();
    for solid in solids {
        let whole: Vec<usize> = whole
            .iter()
            .filter(|shell| solid.contains(&shell[0]))
            .flat_map(|shell| shell.iter().copied())
            .collect();
        if !whole.iter().any(|&face| drawn[face].choice) {
            continue;
        }
        let sides: Vec<&Side> = whole.iter().map(|&face| &chosen[face]).collect();
        let state = vec![true; sides.len()];
        let asked = |side: usize| drawn[sides[side].face].choice;
        let sight = Sight::new(&scratch.positions, &sides, asked, dec)?;
        let mut doubted = Vec::new();
        for (probes, side) in sight.probes.iter().zip(&sides) {
            if probes.iter().any(|probe| probe.wrong(&state)) {
                doubted.push(side.face);
            }
        }
        if doubted.is_empty() {
            continue;
        }
        let mut others = Vec::with_capacity(doubted.len());
        for &face in &doubted {
            let side = if chosen[face].other {
                Some(told(mesh, face))
            } else {
                optional(read_other(face, &mut scratch, other, dec))?
            };
            others.extend(side.map(|mut side| {
                if turned[face] {
                    side.turn();
                }
                side
            }));
        }
        let flipped = choose(&scratch.positions, &sides, &others, dec)?;
        for (side, flip) in others.into_iter().zip(flipped) {
            if flip {
                let face = side.face;
                chosen[face] = side;
                changed = true;
            }
        }
    }
    if changed {
        relay(mesh, scratch, &chosen);
    } else if turned.contains(&true) {
        for side in chosen {
            let place = mesh.faces[side.face].triangles.clone();
            for (triangle, vertices) in mesh.triangles[place].iter_mut().zip(side.triangles) {
                triangle.vertices = vertices;
            }
        }
    }
    Ok(())
}

impl Side {
    /// Faces the triangles the other way.
    fn turn(&mut self) {
        for triangle in &mut self.triangles {
            triangle.swap(1, 2);
        }
        self.triangles.sort_unstable();
        for side in &mut self.border {
            side.swap(0, 1);
        }
    }
}

fn read_other<F, E>(
    face: usize,
    scratch: &mut PreviewMesh<F, E>,
    other: &mut Other<'_, F, E>,
    dec: &mut Decider,
) -> Result<Side, Refusal> {
    let start = scratch.triangles.len();
    let drawn = other(face, scratch, dec)?;
    Ok(Side {
        face,
        other: true,
        triangles: scratch
            .triangles
            .drain(start..)
            .map(|triangle| triangle.vertices)
            .collect(),
        against: drawn.against,
        border: drawn.border,
    })
}

/// Puts the chosen triangles in the mesh, with the points they use.
fn relay<F: Clone, E>(mesh: &mut PreviewMesh<F, E>, scratch: PreviewMesh<F, E>, chosen: &[Side]) {
    // The body's own points stay where they are. Points made inside a face go
    // with the part they were made for.
    let edges = mesh.edges.iter().flat_map(|edge| &edge.vertices);
    let count = mesh.positions.len();
    let mut used = vec![false; scratch.positions.len()];
    for &at in edges {
        used[at] = true;
    }
    let mut inside = vec![false; scratch.positions.len()];
    for triangle in &mesh.triangles {
        for at in triangle.vertices {
            inside[at] = true;
        }
    }
    for at in chosen.iter().flat_map(|side| &side.triangles).flatten() {
        used[*at] = true;
    }
    for at in 0..count {
        used[at] |= !inside[at];
    }
    let mut place = vec![usize::MAX; used.len()];
    let mut positions = Vec::with_capacity(count);
    for (at, position) in scratch.positions.into_iter().enumerate() {
        if used[at] {
            place[at] = positions.len();
            positions.push(position);
        }
    }
    mesh.positions = positions;
    for edge in &mut mesh.edges {
        for at in &mut edge.vertices {
            *at = place[*at];
        }
    }
    let names: Vec<F> = mesh.faces.iter().map(|face| face.face.clone()).collect();
    mesh.triangles.clear();
    mesh.faces.clear();
    for (side, name) in chosen.iter().zip(names) {
        let start = mesh.triangles.len();
        mesh.triangles
            .extend(side.triangles.iter().map(|vertices| Triangle {
                vertices: vertices.map(|at| place[at]),
                face: name.clone(),
            }));
        mesh.faces.push(PreviewFace {
            face: name,
            triangles: start..mesh.triangles.len(),
        });
    }
}

/// The faces that hang together by the points of their boundaries.
fn shells(drawn: &[Drawn], points: usize) -> Vec<Vec<usize>> {
    fn root(parent: &mut [usize], mut at: usize) -> usize {
        while parent[at] != at {
            parent[at] = parent[parent[at]];
            at = parent[at];
        }
        at
    }
    let mut owner = vec![usize::MAX; points];
    let mut parent: Vec<usize> = (0..drawn.len()).collect();
    for (face, drawn) in drawn.iter().enumerate() {
        for &at in drawn.border.iter().flatten() {
            if owner[at] == usize::MAX {
                owner[at] = face;
            } else if owner[at] != face {
                let [a, b] = [owner[at], face].map(|face| root(&mut parent, face));
                parent[a.max(b)] = a.min(b);
            }
        }
    }
    let mut shells: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for face in 0..drawn.len() {
        shells
            .entry(root(&mut parent, face))
            .or_default()
            .push(face);
    }
    shells.into_values().collect()
}

/// Whether some faces' borders meet, each side run as often one way as the
/// other. Every face is checked to close up to its border when it is drawn.
fn closed<'a>(borders: impl Iterator<Item = &'a [usize; 2]>) -> bool {
    let mut sides: Vec<([usize; 2], i32)> = borders
        .map(|&[a, b]| ([a.min(b), a.max(b)], if a < b { 1 } else { -1 }))
        .collect();
    sides.sort_unstable();
    sides
        .chunk_by(|a, b| a.0 == b.0)
        .all(|side| side.iter().map(|(_, run)| run).sum::<i32>() == 0)
}

/// A place on a face, and what a ray from it crosses.
struct Probe {
    /// How often the shell goes round the outside of its face, but for the
    /// crossings.
    own: i32,
    side: usize,
    /// The sides crossed, each by how often it faces along the ray.
    crossed: Vec<(usize, i32)>,
}
impl Probe {
    /// Whether the shell goes round the outside of the face at this place.
    fn wrong(&self, state: &[bool]) -> bool {
        state[self.side] && self.round(state) != 0
    }
    fn round(&self, state: &[bool]) -> i32 {
        let crossed = self.crossed.iter().filter(|(side, _)| state[*side]);
        self.own + crossed.map(|(_, facing)| facing).sum::<i32>()
    }
}

/// Every probe of some sides, seen along one direction.
struct Sight {
    probes: Vec<Vec<Probe>>,
}

impl Sight {
    /// Looks from the sides that are `asked` for at all of them.
    fn new(
        positions: &[P],
        sides: &[&Side],
        asked: impl Fn(usize) -> bool,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let norm = RAY.iter().fold(0.0f64, |norm, v| norm.hypot(*v));
        let ray = RAY.map(|v| v / norm);
        let level = ray[0].hypot(ray[1]);
        let right = [-ray[1] / level, ray[0] / level, 0.0];
        let up: P = std::array::from_fn(|i| {
            let [j, k] = [(i + 1) % 3, (i + 2) % 3];
            ray[j] * right[k] - ray[k] * right[j]
        });
        let dot = |a: P, b: P| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
        // Every point across the ray in the first two places, along it in the
        // third.
        let seen: Vec<P> = positions
            .iter()
            .map(|p| [dot(*p, right), dot(*p, up), dot(*p, ray)])
            .collect();
        let mut probes: Vec<Vec<Probe>> = Vec::with_capacity(sides.len());
        let mut places = Vec::new();
        for (side, face) in sides.iter().enumerate() {
            let mut row = Vec::new();
            let looked_from = if asked(side) {
                spread(positions, &face.triangles)
            } else {
                Vec::new()
            };
            for corners in looked_from {
                let [a, b, c] = corners.map(|at| seen[at]);
                let facing = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
                if facing == 0.0 || !facing.is_finite() {
                    continue;
                }
                let at: P = std::array::from_fn(|i| (a[i] + b[i] + c[i]) / 3.0);
                places.push((at, corners, [side, row.len()]));
                row.push(Probe {
                    own: if facing > 0.0 { 0 } else { -1 },
                    side,
                    crossed: Vec::new(),
                });
            }
            probes.push(row);
        }
        let grid = Grid::new(places.iter().map(|(at, ..)| [at[0], at[1]]));
        let mut looked = 0u64;
        for (side, face) in sides.iter().enumerate() {
            for corners in &face.triangles {
                let triangle = corners.map(|at| seen[at]);
                for cell in grid.cells(triangle) {
                    looked += 1;
                    for &place in cell {
                        let (at, own, [from, number]) = &places[place];
                        if own == corners && *from == side {
                            continue;
                        }
                        let way = faces(*corners, &seen, *at);
                        if way != 0 && ahead(triangle, *at) {
                            let crossed = &mut probes[*from][*number].crossed;
                            match crossed.last_mut() {
                                Some((last, sum)) if *last == side => *sum += way,
                                _ => crossed.push((side, way)),
                            }
                        }
                    }
                    looked += cell.len() as u64;
                }
            }
            dec.charge_traversal(face.triangles.len() as u64 + std::mem::take(&mut looked))?;
        }
        Ok(Self { probes })
    }
}

/// Places in sight by the squares of a grid they lie in, about one to each.
struct Grid {
    low: [f64; 2],
    scale: [f64; 2],
    size: usize,
    cells: Vec<Vec<usize>>,
}
impl Grid {
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn new(places: impl ExactSizeIterator<Item = [f64; 2]> + Clone) -> Self {
        let size = (places.len() as f64).sqrt().ceil().max(1.0) as usize;
        let low = places.clone().fold([f64::INFINITY; 2], |low, at| {
            [low[0].min(at[0]), low[1].min(at[1])]
        });
        let high = places.clone().fold([f64::NEG_INFINITY; 2], |high, at| {
            [high[0].max(at[0]), high[1].max(at[1])]
        });
        let scale = [0, 1].map(|i| {
            let scale = size as f64 / (high[i] - low[i]);
            if scale.is_finite() { scale } else { 0.0 }
        });
        let mut grid = Self {
            low,
            scale,
            size,
            cells: vec![Vec::new(); size * size],
        };
        for (place, at) in places.enumerate() {
            let [u, v] = [0, 1].map(|i| grid.line(i, at[i]));
            grid.cells[u * size + v].push(place);
        }
        grid
    }
    /// The row or column of a place, which rounds the same way for a triangle as
    /// for the places inside it.
    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn line(&self, axis: usize, at: f64) -> usize {
        (((at - self.low[axis]) * self.scale[axis]) as usize).min(self.size - 1)
    }
    /// The squares a triangle's box reaches.
    fn cells(&self, triangle: [P; 3]) -> impl Iterator<Item = &[usize]> {
        let [u, v] = [0, 1].map(|i| {
            let [a, b, c] = triangle.map(|corner| corner[i]);
            self.line(i, a.min(b).min(c))..=self.line(i, a.max(b).max(c))
        });
        u.flat_map(move |u| {
            v.clone()
                .map(move |v| self.cells[u * self.size + v].as_slice())
        })
    }
}

/// Triangles spread evenly over a face's area.
fn spread(positions: &[P], triangles: &[[usize; 3]]) -> Vec<[usize; 3]> {
    let area = |corners: &[usize; 3]| {
        let [a, b, c] = corners.map(|at| positions[at]);
        let [u, v]: [P; 2] = [b, c].map(|p| std::array::from_fn(|i| p[i] - a[i]));
        let part = |i: usize, j: usize| u[i] * v[j] - u[j] * v[i];
        part(0, 1).hypot(part(1, 2)).hypot(part(2, 0))
    };
    let whole: f64 = triangles.iter().map(area).sum();
    let mut found = Vec::with_capacity(PROBES);
    let mut sum = 0.0;
    for triangle in triangles {
        sum += area(triangle);
        let due = whole * (found.len() as f64 + 0.5) / PROBES as f64;
        if sum >= due && found.len() < PROBES {
            found.push(*triangle);
        }
    }
    found
}

/// Which way a triangle over a place in sight faces along the ray, or zero where
/// it is not over it. Two triangles read a side they share the same way, so no
/// place falls between them or on both.
fn faces(corners: [usize; 3], seen: &[P], from: P) -> i32 {
    let mut way = 0;
    for i in 0..3 {
        let [a, b] = [corners[i], corners[(i + 1) % 3]];
        let [p, q] = [seen[a.min(b)], seen[a.max(b)]];
        if (p[1] > from[1]) != (q[1] > from[1])
            && from[0] < p[0] + (from[1] - p[1]) * (q[0] - p[0]) / (q[1] - p[1])
        {
            way += if seen[b][1] > seen[a][1] { 1 } else { -1 };
        }
    }
    way
}

/// Whether a triangle over a place in sight is deeper than it.
fn ahead([a, b, c]: [P; 3], from: P) -> bool {
    let cross = |p: P, q: P, r: P| (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
    let whole = cross(a, b, c);
    let [u, v, w] = [cross(b, c, from), cross(c, a, from), cross(a, b, from)];
    if whole == 0.0 {
        return (a[2] + b[2] + c[2]) / 3.0 > from[2];
    }
    (u * a[2] + v * b[2] + w * c[2]) / whole > from[2]
}

/// Which of some sides to swap for their others so that the fewest places are
/// gone round wrongly.
///
/// It swaps the side that helps most, or harms least, and so on until each was
/// swapped once, and keeps the best it came by: two faces with wrong flags can
/// show no gain until both are swapped (Kernighan and Lin, 1970). No swap is
/// made that does not pay.
fn choose(
    positions: &[P],
    sides: &[&Side],
    others: &[Side],
    dec: &mut Decider,
) -> Result<Vec<bool>, Refusal> {
    let all: Vec<&Side> = sides.iter().copied().chain(others).collect();
    let sight = Sight::new(positions, &all, |_| true, dec)?;
    let mut state: Vec<bool> = (0..all.len()).map(|side| side < sides.len()).collect();
    let pairs: Vec<[usize; 2]> = others
        .iter()
        .enumerate()
        .filter_map(|(i, side)| {
            let first = sides.iter().position(|other| other.face == side.face)?;
            Some([first, sides.len() + i])
        })
        .collect();
    let probes: Vec<&Probe> = sight.probes.iter().flatten().collect();
    let crossings: usize = probes.iter().map(|probe| probe.crossed.len() + 1).sum();
    let mut pair_of = vec![None; all.len()];
    for (i, pair) in pairs.iter().enumerate() {
        for side in pair {
            pair_of[*side] = Some(i);
        }
    }
    let wrong = |state: &[bool]| probes.iter().filter(|probe| probe.wrong(state)).count();
    let mut score = wrong(&state);
    let mut best = (score, 0);
    let mut order: Vec<usize> = Vec::with_capacity(pairs.len());
    let mut left = vec![true; pairs.len()];
    while order.len() < pairs.len() && best.0 > 0 {
        dec.check_deadline()?;
        dec.charge_traversal(crossings as u64)?;
        // What each swap would change, from the probes that see it.
        let mut change = vec![0i64; pairs.len()];
        for probe in &probes {
            let now = probe.wrong(&state);
            let mut asked = Vec::with_capacity(probe.crossed.len() + 1);
            let near = probe.crossed.iter().map(|(side, _)| *side);
            for pair in near.chain([probe.side]).filter_map(|side| pair_of[side]) {
                if left[pair] && !asked.contains(&pair) {
                    asked.push(pair);
                }
            }
            for pair in asked {
                let there = |side: usize| state[side] != pairs[pair].contains(&side);
                let crossed = probe.crossed.iter().filter(|(side, _)| there(*side));
                let round = probe.own + crossed.map(|(_, way)| way).sum::<i32>();
                let then = there(probe.side) && round != 0;
                change[pair] += i64::from(then) - i64::from(now);
            }
        }
        let Some(next) = (0..pairs.len())
            .filter(|&pair| left[pair])
            .min_by_key(|&pair| change[pair])
        else {
            break;
        };
        left[next] = false;
        for side in pairs[next] {
            state[side] = !state[side];
        }
        order.push(next);
        score = wrong(&state);
        if score < best.0 {
            best = (score, order.len());
        }
    }
    let mut flipped = vec![false; others.len()];
    for &pair in &order[..best.1] {
        flipped[pair] = true;
    }
    Ok(flipped)
}
