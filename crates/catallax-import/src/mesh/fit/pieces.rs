//! Cuts the areas that no simple surface fits into pieces that each face one way.
//!
//! A piece unrolls onto a plane when all of its triangles face that plane and no
//! two lie over each other. The pieces grow together from seeds over the way
//! the normals point (Cohen-Steiner, Alliez and Desbrun, "Variational shape
//! approximation", 2004), and do not grow over sharp edges. Seeds are added only
//! while a piece turns too far or covers itself.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap};

use catallax_numbers::{Decider, Refusal};

use super::linalg::{V, add, cross, dot, mul, norm, perpendicular, sub, unit};
use super::patch::Frame;
use super::segment::Shape;

/// How far the triangles of a piece may turn from its plane, as a cosine.
const LEAN: f64 = 0.45;
/// Below this a triangle says nothing of the height over the plane any more.
pub(super) const STEEP: f64 = 0.2;
/// The most pieces an area is cut into. Of some 150 meshes that became solids none had more
/// than 32 spline faces. Those cut into more than 70 pieces stayed flat.
const MAX_PIECES: usize = 100;
/// So many rounds of cutting without a piece more lead nowhere.
const STALLED: usize = 8;

/// Not taken by a piece yet, and not to be taken.
const NONE: u32 = u32::MAX;
const OUT: u32 = u32::MAX - 1;

/// How a mesh turns from triangle to triangle.
#[derive(Clone)]
pub(super) struct Turns {
    /// Normals, with those of slivers taken from their neighbours.
    steady: Vec<V>,
    /// Whether the mesh turns sharply across each side of a triangle.
    pub sharp: Vec<[bool; 3]>,
}

impl Turns {
    /// `within` is the tolerance the mesh is fitted at.
    pub fn new(shape: &Shape, within: f64) -> Self {
        let steady = steady(shape, within);
        let sharp = sharp_edges(shape, &steady);
        Self { steady, sharp }
    }
}

/// The area's triangles, with what the cutting needs of them.
pub(super) struct Areas<'a, 'm> {
    shape: &'a Shape<'m>,
    /// Whether a triangle belongs to an area.
    inside: Vec<bool>,
    /// Whether the mesh turns sharply across each side of a triangle.
    sharp: Vec<[bool; 3]>,
    /// Normals, with those of slivers taken from their neighbours.
    steady: Vec<V>,
    /// Those with the noise of single triangles averaged out.
    calm: Vec<V>,
}

impl<'a, 'm> Areas<'a, 'm> {
    pub fn new(shape: &'a Shape<'m>, turns: &Turns, triangles: impl Iterator<Item = u32>) -> Self {
        let n = shape.normals.len();
        let mut inside = vec![false; n];
        for t in triangles {
            inside[t as usize] = true;
        }
        let Turns { steady, mut sharp } = turns.clone();
        join_crumbs(shape, &inside, &mut sharp);
        let mut calm = steady.clone();
        for _ in 0..3 {
            calm = (0..n)
                .map(|t| {
                    if !inside[t] {
                        return calm[t];
                    }
                    let mut sum = mul(calm[t], shape.areas[t]);
                    for slot in 0..3 {
                        let u = shape.mesh.twin(t as u32, slot) as usize;
                        if inside[u] && !sharp[t][slot] {
                            sum = add(sum, mul(calm[u], shape.areas[u]));
                        }
                    }
                    unit(sum).unwrap_or(calm[t])
                })
                .collect();
        }
        Self {
            shape,
            inside,
            sharp,
            steady,
            calm,
        }
    }

    /// The neighbours inside the same smooth area.
    fn smooth(&self, t: u32) -> impl Iterator<Item = u32> {
        (0..3).filter_map(move |slot| {
            let u = self.shape.mesh.twin(t, slot);
            (self.inside[u as usize] && !self.sharp[t as usize][slot]).then_some(u)
        })
    }

    /// The smooth areas, each with its triangles: no sharp edge parts one.
    pub fn whole(&self) -> Vec<Vec<u32>> {
        let mut seen = vec![false; self.inside.len()];
        let mut out = Vec::new();
        for start in 0..self.inside.len() as u32 {
            if !self.inside[start as usize] || seen[start as usize] {
                continue;
            }
            seen[start as usize] = true;
            let mut members = vec![start];
            let mut next = 0;
            while next < members.len() {
                for u in self.smooth(members[next]) {
                    if !seen[u as usize] {
                        seen[u as usize] = true;
                        members.push(u);
                    }
                }
                next += 1;
            }
            members.sort_unstable();
            out.push(members);
        }
        out
    }

    /// Cuts a piece that one face cannot follow into two that lie side by side.
    pub fn halve(&mut self, members: &[u32], dec: &mut Decider) -> Result<Vec<Piece>, Refusal> {
        dec.charge_work(4 * members.len() as u64)?;
        let mut halves = self.halves(members);
        if halves.len() < 2 {
            // Sharp edges part a few triangles from the rest. The piece hangs together as
            // it is, so they count for nothing here.
            let held: Vec<[bool; 3]> = members
                .iter()
                .map(|&t| std::mem::take(&mut self.sharp[t as usize]))
                .collect();
            halves = self.halves(members);
            for (&t, sharp) in members.iter().zip(held) {
                self.sharp[t as usize] = sharp;
            }
        }
        // What lay over one plane as a whole does so in parts.
        let n = self.facing(members);
        let piece = |mut triangles: Vec<u32>| {
            self.piece(&triangles).unwrap_or_else(|_| {
                triangles.sort_unstable();
                Piece {
                    frame: self.frame(&triangles, n),
                    triangles,
                }
            })
        };
        Ok(halves.into_iter().map(piece).collect())
    }

    fn halves(&self, members: &[u32]) -> Vec<Vec<u32>> {
        let mut seeds = self.far_apart(members);
        let mut parts = Vec::new();
        for _ in 0..8 {
            parts = self.grow(members, &seeds, true);
            let moved: Vec<u32> = parts.iter().map(|p| self.centre(p)).collect();
            if moved == seeds {
                break;
            }
            seeds = moved;
        }
        // All of it has to be in one of them.
        if parts.iter().map(Vec::len).sum::<usize>() < members.len() {
            return Vec::new();
        }
        self.smoothed(parts)
    }

    /// Cuts one smooth area into as few pieces as unroll.
    pub fn cut(&self, members: &[u32], dec: &mut Decider) -> Result<Vec<Piece>, Refusal> {
        let mut seeds = vec![self.middle(members, self.facing(members))];
        let mut best = Vec::new();
        let mut stalled = 0;
        for round in 0..64 {
            dec.charge_work(members.len() as u64)?;
            let mut parts = Vec::new();
            for turn in 0..8 {
                parts = self.grow(members, &seeds, false);
                let moved: Vec<u32> = parts
                    .iter()
                    .map(|p| self.middle(p, self.facing(p)))
                    .collect();
                if moved == seeds || turn == 7 {
                    break;
                }
                seeds = moved;
            }
            let smoothed = self.smoothed(parts);
            let pieces: Vec<Result<Piece, u32>> = smoothed.iter().map(|p| self.piece(p)).collect();
            let wrong: Vec<u32> = (pieces.iter().zip(&smoothed))
                .filter_map(|(p, part)| {
                    let t = *p.as_ref().err()?;
                    let again = seeds.contains(&t);
                    Some(if again { self.far_apart(part)[1] } else { t })
                })
                .collect();
            best = pieces.into_iter().filter_map(Result::ok).collect();
            if wrong.is_empty() {
                break;
            }
            stalled += 1;
            if stalled > STALLED || round == 63 || seeds.len() + wrong.len() > MAX_PIECES {
                return Ok(Vec::new());
            }
            for t in wrong {
                if !seeds.contains(&t) {
                    seeds.push(t);
                    stalled = 0;
                }
            }
        }
        Ok(best)
    }

    /// The direction the triangles face together.
    fn facing(&self, members: &[u32]) -> V {
        let sum = members.iter().fold([0.0; 3], |s, &t| {
            add(s, mul(self.calm[t as usize], self.shape.areas[t as usize]))
        });
        let mut n = unit(sum).unwrap_or(self.calm[members[0] as usize]);
        // One normal for all that are within a degree or so of each other.
        let mut apart: HashMap<[i8; 3], V> = HashMap::new();
        for &t in members {
            let m = self.calm[t as usize];
            apart.entry(m.map(|x| (x * 64.0) as i8)).or_insert(m);
        }
        let mut apart: Vec<V> = apart.into_values().collect();
        apart.sort_by(|a, b| a.partial_cmp(b).expect("normals are numbers"));
        // Towards the middle of the cone round all of them.
        let mut step = 0.5;
        for _ in 0..40 {
            let worst = apart
                .iter()
                .copied()
                .min_by(|a, b| dot(*a, n).total_cmp(&dot(*b, n)))
                .expect("a piece has triangles");
            n = unit(add(n, mul(sub(worst, n), 0.1 * step))).unwrap_or(n);
            step *= 0.93;
        }
        n
    }

    /// The triangle that faces a direction most nearly.
    fn middle(&self, members: &[u32], n: V) -> u32 {
        *members
            .iter()
            .max_by(|&&a, &&b| {
                dot(self.calm[a as usize], n)
                    .total_cmp(&dot(self.calm[b as usize], n))
                    .then(b.cmp(&a))
            })
            .expect("a piece has triangles")
    }

    fn at(&self, t: u32) -> V {
        let [a, b, c] = self.shape.corners(t);
        mul(add(add(a, b), c), 1.0 / 3.0)
    }

    /// The triangle nearest the middle of the piece.
    fn centre(&self, members: &[u32]) -> u32 {
        let total: f64 = members.iter().map(|&t| self.shape.areas[t as usize]).sum();
        let middle = members.iter().fold([0.0; 3], |s, &t| {
            add(s, mul(self.at(t), self.shape.areas[t as usize] / total))
        });
        *members
            .iter()
            .min_by(|&&a, &&b| {
                norm(sub(self.at(a), middle))
                    .total_cmp(&norm(sub(self.at(b), middle)))
                    .then(a.cmp(&b))
            })
            .expect("a piece has triangles")
    }

    /// Two triangles at opposite ends of the piece.
    fn far_apart(&self, members: &[u32]) -> Vec<u32> {
        let far = |from: V| {
            *members
                .iter()
                .max_by(|&&a, &&b| {
                    norm(sub(self.at(a), from))
                        .total_cmp(&norm(sub(self.at(b), from)))
                        .then(b.cmp(&a))
                })
                .expect("a piece has triangles")
        };
        let a = far(self.at(self.centre(members)));
        let b = far(self.at(a));
        vec![a, b]
    }

    /// Grows all seeds together, each triangle to the seed whose way it faces
    /// most nearly, or to the one that is nearest.
    fn grow(&self, members: &[u32], seeds: &[u32], by_place: bool) -> Vec<Vec<u32>> {
        let mut of = vec![OUT; self.inside.len()];
        for &t in members {
            of[t as usize] = NONE;
        }
        let size = members
            .iter()
            .map(|&t| self.shape.areas[t as usize])
            .sum::<f64>()
            .sqrt();
        let cost = |seed: usize, from: u32, t: u32, before: f64| {
            let step = norm(sub(self.at(from), self.at(t))) / size;
            if by_place {
                before + step
            } else {
                let d = sub(self.calm[t as usize], self.calm[seeds[seed] as usize]);
                // A little of the way keeps the borders short where all faces alike.
                before.max(dot(d, d)) + 0.02 * step
            }
        };
        let mut heap = BinaryHeap::new();
        for (s, &t) in seeds.iter().enumerate() {
            heap.push((Reverse(0u64), Reverse(t), s));
        }
        let mut parts = vec![Vec::new(); seeds.len()];
        while let Some((Reverse(bits), Reverse(t), s)) = heap.pop() {
            let slot = &mut of[t as usize];
            if *slot != NONE {
                continue;
            }
            *slot = s as u32;
            parts[s].push(t);
            let before = f64::from_bits(bits);
            for u in self.smooth(t) {
                if of[u as usize] == NONE {
                    // Positive numbers sort by their bits.
                    heap.push((Reverse(cost(s, t, u, before).to_bits()), Reverse(u), s));
                }
            }
        }
        parts.retain(|p| !p.is_empty());
        parts
    }

    /// The same pieces without the teeth of their borders, each in one part.
    fn smoothed(&self, mut parts: Vec<Vec<u32>>) -> Vec<Vec<u32>> {
        if parts.len() == 1 {
            return parts;
        }
        let mut of = vec![OUT; self.inside.len()];
        for (p, part) in parts.iter().enumerate() {
            for &t in part {
                of[t as usize] = p as u32;
            }
        }
        let mut order: Vec<u32> = parts.iter().flatten().copied().collect();
        order.sort_unstable();
        // A triangle, or two side by side, goes over where that makes the border
        // shorter, and only to a piece that it faces.
        let facing: Vec<V> = parts.iter().map(|p| self.facing(p)).collect();
        let long = |t: u32, slot: usize| {
            let p = self.shape.corners(t);
            norm(sub(p[(slot + 1) % 3], p[slot]))
        };
        let saving = |of: &[u32], own: u32, to: u32, moved: &[u32]| {
            let mut less = 0.0;
            for &t in moved {
                for slot in 0..3 {
                    let u = self.shape.mesh.twin(t, slot);
                    if moved.contains(&u) || self.sharp[t as usize][slot] {
                        continue;
                    }
                    let p = of[u as usize];
                    if p == to {
                        less += long(t, slot);
                    } else if p == own {
                        less -= long(t, slot);
                    }
                }
            }
            less
        };
        for _ in 0..40 {
            let mut changed = false;
            for &t in &order {
                let own = of[t as usize];
                let at = |u: u32| of[u as usize];
                if self.smooth(t).all(|u| at(u) == own || at(u) == OUT) {
                    continue;
                }
                let mut best: Option<(f64, u32, Vec<u32>)> = None;
                let beside: Vec<u32> = self.smooth(t).filter(|&u| at(u) != OUT).collect();
                for to in beside.iter().map(|&u| at(u)).filter(|&p| p != own) {
                    let sets = std::iter::once(vec![t]).chain(
                        beside
                            .iter()
                            .filter(|&&u| at(u) == own)
                            .map(|&u| vec![t, u]),
                    );
                    for set in sets {
                        let faces = |&t: &u32| {
                            dot(self.calm[t as usize], facing[to as usize]) > LEAN + 0.02
                        };
                        let less = saving(&of, own, to, &set);
                        if less > 1e-9 * (1.0 + less.abs())
                            && best.as_ref().is_none_or(|b| less > b.0)
                            && set.iter().all(faces)
                        {
                            best = Some((less, to, set));
                        }
                    }
                }
                if let Some((_, to, set)) = best {
                    for t in set {
                        of[t as usize] = to;
                    }
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        // Each piece keeps its largest connected part. The rest goes to a neighbour.
        let mut seen = vec![false; self.inside.len()];
        let mut blocks: Vec<(u32, Vec<u32>)> = Vec::new();
        for &start in &order {
            if seen[start as usize] {
                continue;
            }
            let own = of[start as usize];
            let mut block = vec![start];
            seen[start as usize] = true;
            let mut next = 0;
            while next < block.len() {
                for u in self.smooth(block[next]) {
                    if of[u as usize] == own && !seen[u as usize] {
                        seen[u as usize] = true;
                        block.push(u);
                    }
                }
                next += 1;
            }
            blocks.push((own, block));
        }
        let mut largest: BTreeMap<u32, usize> = BTreeMap::new();
        for (i, (own, block)) in blocks.iter().enumerate() {
            let slot = largest.entry(*own).or_insert(i);
            if block.len() > blocks[*slot].1.len() {
                *slot = i;
            }
        }
        for (i, (own, block)) in blocks.iter().enumerate() {
            if largest[own] == i {
                continue;
            }
            let mut beside: BTreeMap<u32, usize> = BTreeMap::new();
            for u in block.iter().flat_map(|&t| self.smooth(t)) {
                let p = of[u as usize];
                if p != OUT && p != *own {
                    *beside.entry(p).or_default() += 1;
                }
            }
            if let Some((&p, _)) = beside.iter().max_by_key(|(_, n)| **n) {
                for &t in block {
                    of[t as usize] = p;
                }
            }
        }
        for part in &mut parts {
            part.clear();
        }
        for &t in &order {
            parts[of[t as usize] as usize].push(t);
        }
        parts.retain(|p| !p.is_empty());
        parts
    }

    /// The piece over its plane, or a triangle that does not fit there.
    fn piece(&self, members: &[u32]) -> Result<Piece, u32> {
        let n = self.facing(members);
        let worst = members
            .iter()
            .copied()
            .min_by(|&a, &b| {
                dot(self.calm[a as usize], n).total_cmp(&dot(self.calm[b as usize], n))
            })
            .expect("a piece has triangles");
        let away = |t: &u32| dot(self.calm[*t as usize], n) < LEAN;
        let away: Vec<u32> = members.iter().copied().filter(away).collect();
        if self.many(&away, members) {
            return Err(worst);
        }
        // Averaged normals hide a wall that stands straight up or leans over.
        let over = |t: &u32| dot(self.steady[*t as usize], n) < 0.1;
        let over: Vec<u32> = members.iter().copied().filter(over).collect();
        if self.many(&over, members) {
            return Err(over[over.len() / 2]);
        }
        let frame = self.frame(members, n);
        if let Some(t) = self.covered(members, &frame) {
            return Err(t);
        }
        let mut triangles = members.to_vec();
        triangles.sort_unstable();
        Ok(Piece { triangles, frame })
    }

    /// The plane's coordinates, with the first direction along the piece.
    fn frame(&self, members: &[u32], n: V) -> Frame {
        let total: f64 = members.iter().map(|&t| self.shape.areas[t as usize]).sum();
        let middle = members.iter().fold([0.0; 3], |s, &t| {
            add(s, mul(self.at(t), self.shape.areas[t as usize] / total))
        });
        let e = perpendicular(n);
        let f = cross(n, e);
        let (mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0);
        for &t in members {
            let d = sub(self.at(t), middle);
            let (x, y) = (dot(d, e), dot(d, f));
            let w = self.shape.areas[t as usize];
            xx += w * x * x;
            xy += w * x * y;
            yy += w * y * y;
        }
        let angle = 0.5 * libm::atan2(2.0 * xy, xx - yy);
        let x = add(mul(e, libm::cos(angle)), mul(f, libm::sin(angle)));
        Frame {
            origin: middle,
            axes: [x, cross(n, x), n],
        }
    }

    /// A triangle that lies over another one of the piece.
    fn covered(&self, members: &[u32], frame: &Frame) -> Option<u32> {
        let plan = Plan::new(self.shape, members, frame);
        let over = |&t: &u32| plan.holds(plan.middle(t), t);
        let over: Vec<u32> = members.iter().copied().filter(over).collect();
        self.many(&over, members).then(|| over[over.len() / 2])
    }

    /// Whether these triangles of a piece are more than the slivers that noise
    /// turns over.
    fn many(&self, some: &[u32], members: &[u32]) -> bool {
        let area =
            |list: &[u32]| -> f64 { list.iter().map(|&t| self.shape.areas[t as usize]).sum() };
        area(some) > 0.002 * area(members)
    }

    /// The triangles about a piece that its surface still has to follow, so that
    /// it runs on over its borders: as far as the mesh stays smooth.
    pub fn beyond(&self, piece: &Piece, reach: f64) -> Vec<u32> {
        let shape = self.shape;
        let n = piece.frame.axes[2];
        let own: std::collections::HashSet<u32> = piece.triangles.iter().copied().collect();
        let mut seen: HashMap<u32, f64> = HashMap::new();
        let mut heap = BinaryHeap::new();
        let mut look = |t: u32, before: f64, heap: &mut BinaryHeap<_>| {
            for slot in 0..3 {
                let u = shape.mesh.twin(t, slot);
                if own.contains(&u)
                    || self.sharp[t as usize][slot]
                    || dot(shape.normals[u as usize], n) < STEEP + 0.05
                {
                    continue;
                }
                let d = before + norm(sub(self.at(t), self.at(u)));
                if d <= reach && seen.get(&u).is_none_or(|&old| d < old) {
                    seen.insert(u, d);
                    heap.push((Reverse(d.to_bits()), Reverse(u)));
                }
            }
        };
        for &t in &piece.triangles {
            look(t, 0.0, &mut heap);
        }
        while let Some((Reverse(d), Reverse(t))) = heap.pop() {
            look(t, f64::from_bits(d), &mut heap);
        }
        // What folds back over the piece says nothing of its surface.
        let plan = Plan::new(shape, &piece.triangles, &piece.frame);
        let clear = |t: &u32| !plan.holds(plan.middle(*t), *t);
        let mut out: Vec<u32> = seen.into_keys().filter(clear).collect();
        out.sort_unstable();
        out
    }
}

/// The triangles of a piece over its plane, to be found by place.
struct Plan<'a> {
    shape: &'a Shape<'a>,
    frame: &'a Frame,
    cell: f64,
    grid: HashMap<[i64; 2], Vec<u32>>,
}

impl<'a> Plan<'a> {
    fn new(shape: &'a Shape, members: &[u32], frame: &'a Frame) -> Self {
        let total: f64 = members.iter().map(|&t| shape.areas[t as usize]).sum();
        let cell = 2.0 * (total / members.len() as f64).sqrt();
        let mut plan = Self {
            shape,
            frame,
            cell,
            grid: HashMap::new(),
        };
        for &t in members {
            let [a, b, c] = plan.flat(t);
            let lo = plan.key([0, 1].map(|i| a[i].min(b[i]).min(c[i])));
            let hi = plan.key([0, 1].map(|i| a[i].max(b[i]).max(c[i])));
            for i in lo[0]..=hi[0] {
                for j in lo[1]..=hi[1] {
                    plan.grid.entry([i, j]).or_default().push(t);
                }
            }
        }
        plan
    }

    fn key(&self, p: [f64; 2]) -> [i64; 2] {
        p.map(|x| (x / self.cell).floor() as i64)
    }

    fn flat(&self, t: u32) -> [[f64; 2]; 3] {
        self.shape.corners(t).map(|p| {
            let [x, y, _] = self.frame.local(p);
            [x, y]
        })
    }

    fn middle(&self, t: u32) -> [f64; 2] {
        let [a, b, c] = self.flat(t);
        [0, 1].map(|i| (a[i] + b[i] + c[i]) / 3.0)
    }

    /// Whether another triangle than `t` lies over a place.
    fn holds(&self, p: [f64; 2], t: u32) -> bool {
        let inside = |u: u32| {
            let q = self.flat(u);
            (0..3).all(|i| {
                let (a, b) = (q[i], q[(i + 1) % 3]);
                (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) > 0.0
            })
        };
        let list = self.grid.get(&self.key(p));
        list.is_some_and(|list| list.iter().any(|&u| u != t && inside(u)))
    }
}

/// Part of an area, and the plane it unrolls onto.
#[derive(Clone, Debug)]
pub(super) struct Piece {
    pub triangles: Vec<u32>,
    pub frame: Frame,
}

/// The triangles' normals, with those of slivers taken from their neighbours: a
/// height that is small against the tolerance says nothing of the way a thin
/// triangle faces.
fn steady(shape: &Shape, within: f64) -> Vec<V> {
    let sliver: Vec<Option<u32>> = (0..shape.normals.len() as u32)
        .map(|t| {
            let p = shape.corners(t);
            let sides = [0, 1, 2].map(|i| norm(sub(p[(i + 1) % 3], p[i])));
            let mut slots = [0, 1, 2];
            slots.sort_by(|&i, &j| sides[j].total_cmp(&sides[i]));
            let long = sides[slots[0]];
            let high = 2.0 * shape.areas[t as usize] / long;
            if high >= 2.0 * within || high >= 0.2 * long {
                return None;
            }
            let [a, b] = [slots[0], slots[1]].map(|slot| shape.mesh.twin(t, slot));
            // One that is not all too thin lies along a sharp edge, and not across it.
            let own = shape.normals[t as usize];
            let sharp = |u: u32| dot(own, shape.normals[u as usize]) < shape.turn_cos;
            let over = high > 0.1 * within && sharp(a) && !sharp(b);
            Some(if over { b } else { a })
        })
        .collect();
    let mut out = shape.normals.clone();
    for (t, next) in sliver.iter().enumerate() {
        // Slivers lie side by side in fans.
        let mut at = *next;
        for _ in 0..8 {
            let Some(u) = at else { break };
            out[t] = shape.normals[u as usize];
            at = sliver[u as usize];
        }
    }
    out
}

/// A few triangles that sharp edges part from all others belong to the neighbour
/// they share the longest border with.
fn join_crumbs(shape: &Shape, inside: &[bool], sharp: &mut [[bool; 3]]) {
    const CRUMB: usize = 12;
    let mut seen = vec![false; inside.len()];
    for start in 0..inside.len() as u32 {
        if !inside[start as usize] || seen[start as usize] {
            continue;
        }
        seen[start as usize] = true;
        let mut members = vec![start];
        let mut next = 0;
        while next < members.len() {
            let t = members[next];
            for slot in 0..3 {
                let u = shape.mesh.twin(t, slot);
                if inside[u as usize] && !sharp[t as usize][slot] && !seen[u as usize] {
                    seen[u as usize] = true;
                    members.push(u);
                }
            }
            next += 1;
        }
        if members.len() >= CRUMB {
            continue;
        }
        let border = members
            .iter()
            .flat_map(|&t| (0..3).map(move |slot| (t, slot)));
        let border = border.filter(|&(t, slot)| {
            let u = shape.mesh.twin(t, slot);
            inside[u as usize] && !members.contains(&u)
        });
        let long = |&(t, slot): &(u32, usize)| {
            let p = shape.corners(t);
            norm(sub(p[(slot + 1) % 3], p[slot]))
        };
        let Some((t, slot)) = border.max_by(|a, b| long(a).total_cmp(&long(b))) else {
            continue;
        };
        let u = shape.mesh.twin(t, slot);
        sharp[t as usize][slot] = false;
        for back in 0..3 {
            if shape.mesh.twin(u, back) == t {
                sharp[u as usize][back] = false;
            }
        }
    }
}

/// The sides of triangles where the mesh turns sharply: more than one curved
/// face may, or much more than all about it, in a line of some length.
fn sharp_edges(shape: &Shape, normals: &[V]) -> Vec<[bool; 3]> {
    let n = normals.len();
    let turn = |t: u32, slot: usize| {
        let u = shape.mesh.twin(t, slot);
        let (a, b) = (normals[t as usize], normals[u as usize]);
        libm::atan2(norm(cross(a, b)), dot(a, b))
    };
    let turns: Vec<[f64; 3]> = (0..n as u32)
        .map(|t| std::array::from_fn(|slot| turn(t, slot)))
        .collect();
    let limit = libm::acos(shape.turn_cos);
    let least = 8f64.to_radians();
    let mut sharp = vec![[false; 3]; n];
    for t in 0..n as u32 {
        for slot in 0..3 {
            let own = turns[t as usize][slot];
            if own > limit {
                sharp[t as usize][slot] = true;
                continue;
            }
            if own < least {
                continue;
            }
            // The other edges of the two triangles and of the ones beside them.
            let u = shape.mesh.twin(t, slot);
            let mut about = Vec::new();
            for start in [t, u] {
                for s in 0..3 {
                    let w = shape.mesh.twin(start, s);
                    if w == t || w == u {
                        continue;
                    }
                    about.push(turns[start as usize][s]);
                    let others = (0..3).filter(|&k| shape.mesh.twin(w, k) != start);
                    about.extend(others.map(|k| turns[w as usize][k]));
                }
            }
            about.sort_by(f64::total_cmp);
            // A crease runs on through a few of them.
            let usual = about[(about.len() * 3) / 5];
            sharp[t as usize][slot] = own > 3.5 * usual;
        }
    }
    // A short one is noise.
    let mut ends: HashMap<u32, Vec<(u32, usize)>> = HashMap::new();
    for t in 0..n as u32 {
        for slot in 0..3 {
            if sharp[t as usize][slot] && turns[t as usize][slot] <= limit {
                let v = shape.mesh.triangles()[t as usize];
                ends.entry(v[slot]).or_default().push((t, slot));
                ends.entry(v[(slot + 1) % 3]).or_default().push((t, slot));
            }
        }
    }
    let mut seen: std::collections::HashSet<(u32, usize)> = Default::default();
    for t in 0..n as u32 {
        for slot in 0..3 {
            if !sharp[t as usize][slot]
                || turns[t as usize][slot] > limit
                || !seen.insert((t, slot))
            {
                continue;
            }
            let mut line = vec![(t, slot)];
            let mut next = 0;
            while next < line.len() {
                let (t, slot) = line[next];
                let v = shape.mesh.triangles()[t as usize];
                for end in [v[slot], v[(slot + 1) % 3]] {
                    for &e in &ends[&end] {
                        if seen.insert(e) {
                            line.push(e);
                        }
                    }
                }
                next += 1;
            }
            // Each edge is listed from both sides. One that is long against the triangles
            // beside it, as along an extruded part, counts as often as they are wide.
            let count: f64 = line
                .iter()
                .map(|&(t, slot)| {
                    let p = shape.corners(t);
                    let long = norm(sub(p[(slot + 1) % 3], p[slot]));
                    let u = shape.mesh.twin(t, slot);
                    let area = shape.areas[t as usize].max(shape.areas[u as usize]);
                    let times = long * long / (2.0 * area);
                    if times > 4.0 { times } else { 1.0 }
                })
                .sum();
            if count < 12.0 {
                for (t, slot) in line {
                    sharp[t as usize][slot] = false;
                }
            }
        }
    }
    sharp
}
