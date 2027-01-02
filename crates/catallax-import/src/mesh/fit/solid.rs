//! The faces, edges and vertices of a segmented mesh, written as a STEP solid.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};

use crate::mesh::bvh::Bvh;
use crate::step_text::{StepText, tidy};

use super::apart::{self, apart};
use super::back::{Rim, between};
use super::curves::{Curve, Spline, meet, onto, trace};
use super::linalg::{V, add, dot, mul, norm, perpendicular, sub, unit};
use super::seams::{self, Held, Soft};
use super::segment::{Limits, Region, Shape, facing};
use super::surface::FittedSurface;

/// How far a straight edge may lie from the faces beside it. The importer takes 0.01 mm.
const STRAIGHT: f64 = 0.002;

/// A chain of mesh edges between two regions, seen from the first.
struct Chain {
    vertices: Vec<u32>,
    sides: [u32; 2],
    /// No topological vertex lies on it.
    ring: bool,
}

/// One loop of a face: chains with whether each is walked forwards.
type Loop = Vec<(usize, bool)>;

pub(super) struct Topology {
    chains: Vec<Chain>,
    loops: Vec<Vec<Loop>>,
}

/// Why a region cannot keep its surface.
pub(super) struct Problem {
    pub regions: Vec<u32>,
    /// Mesh vertices that must become corners before the next try.
    pub corners: Vec<u32>,
    pub reason: String,
}

pub(super) fn regions_of(shape: &Shape, regions: &[Region]) -> Vec<u32> {
    let mut of = vec![0u32; shape.normals.len()];
    for (r, region) in regions.iter().enumerate() {
        for &t in &region.triangles {
            of[t as usize] = r as u32;
        }
    }
    of
}

/// Reads the boundary chains and loops of the regions off the mesh.
pub(super) fn topology(shape: &Shape, regions: &[Region], corners: &BTreeSet<u32>) -> Topology {
    let of = regions_of(shape, regions);
    let mesh = shape.mesh;
    let slot_from = |t: u32, v: u32| {
        mesh.triangles()[t as usize]
            .iter()
            .position(|&x| x == v)
            .expect("the vertex belongs to the triangle")
    };
    let is_boundary = |t: u32, slot: usize| of[mesh.twin(t, slot) as usize] != of[t as usize];
    // How many boundary edges leave each vertex.
    let mut degree = vec![0u32; mesh.vertex_count()];
    for t in 0..of.len() as u32 {
        for slot in 0..3 {
            if is_boundary(t, slot) {
                degree[mesh.triangles()[t as usize][slot] as usize] += 1;
            }
        }
    }
    let corner = |v: u32| degree[v as usize] != 2 || corners.contains(&v);
    // The next boundary edge of the same region after (t, slot).
    let next = |t: u32, slot: usize| {
        let v = mesh.triangles()[t as usize][(slot + 1) % 3];
        let (mut t, mut slot) = (t, (slot + 1) % 3);
        while !is_boundary(t, slot) {
            t = mesh.twin(t, slot);
            slot = slot_from(t, v);
        }
        (t, slot)
    };
    let mut chains: Vec<Chain> = Vec::new();
    // Each boundary edge's chain and direction, by its directed vertices.
    let mut chain_of: BTreeMap<(u32, u32), (usize, bool)> = BTreeMap::new();
    let mut loops = vec![Vec::new(); regions.len()];
    let mut done = BTreeSet::new();
    for t in 0..of.len() as u32 {
        for slot in 0..3 {
            if !is_boundary(t, slot) || done.contains(&(t, slot)) {
                continue;
            }
            let mut walk = vec![(t, slot)];
            loop {
                let step = next(walk[walk.len() - 1].0, walk[walk.len() - 1].1);
                if step == walk[0] {
                    break;
                }
                walk.push(step);
            }
            done.extend(walk.iter().copied());
            let start = |&(t, slot): &(u32, usize)| mesh.triangles()[t as usize][slot];
            // Start the walk at a corner, or for a ring at its least vertex,
            // so both of its faces cut it at the same place.
            let first = (0..walk.len())
                .find(|&i| corner(start(&walk[i])))
                .or_else(|| (0..walk.len()).min_by_key(|&i| start(&walk[i])))
                .expect("a boundary loop has edges");
            walk.rotate_left(first);
            let ring = !corner(start(&walk[0]));
            let mut lp: Loop = Vec::new();
            let mut i = 0;
            while i < walk.len() {
                let mut vertices = vec![start(&walk[i])];
                let mut j = i;
                loop {
                    j += 1;
                    let v = start(&walk[j % walk.len()]);
                    vertices.push(v);
                    if j == walk.len() || corner(v) {
                        break;
                    }
                }
                let key = (vertices[0], vertices[1]);
                let other = of[mesh.twin(walk[i].0, walk[i].1) as usize];
                if let Some(&(c, _)) = chain_of.get(&key) {
                    lp.push((c, false));
                } else {
                    let c = chains.len();
                    let n = vertices.len();
                    // The neighbour meets the chain from its far end.
                    chain_of.insert((vertices[n - 1], vertices[n - 2]), (c, false));
                    chains.push(Chain {
                        vertices,
                        sides: [of[walk[i].0 as usize], other],
                        ring,
                    });
                    lp.push((c, true));
                }
                i = j;
            }
            loops[of[t as usize] as usize].push(lp);
        }
    }
    Topology { chains, loops }
}

struct Edge {
    curve: Curve,
    spline: Option<Spline>,
    /// The points that free-form faces beside it go through.
    points: Option<seams::Seam>,
    ends: [u32; 2],
    /// A free-form face runs on smoothly over it.
    smooth: bool,
    /// The normal that all smooth faces have at each end.
    square: [Option<V>; 2],
}

/// The solid's geometry over a [`Topology`].
pub(super) struct Solid {
    /// The regions with their final surfaces.
    pub regions: Vec<Region>,
    topology: Topology,
    edges: Vec<Edge>,
    /// Corner positions by mesh vertex.
    corners: BTreeMap<u32, V>,
    /// Largest distance from a boundary vertex of the mesh to its edge.
    pub edge_deviation: f64,
}

/// The point this far along a line of points, and the index of the next one.
fn ahead(points: &[V], far: f64) -> (V, usize) {
    let mut left = far;
    for (i, w) in points.windows(2).enumerate() {
        let long = norm(sub(w[1], w[0]));
        if long >= left && long > 0.0 {
            return (add(w[0], mul(sub(w[1], w[0]), left / long)), i + 1);
        }
        left -= long;
    }
    (points[points.len() - 1], points.len() - 1)
}

/// Corners of free-form faces that are not fixed by the mesh, each with its new
/// place and how much of the edges there is drawn anew. Where three or more smooth
/// edges meet it lies amid them. Where one ends on the border with a simple face, it
/// lies straight across from it. Two edges that left a corner side by side would
/// leave a face with a tip thinner than any later cut can tell apart.
fn spread(
    shape: &Shape,
    regions: &[Region],
    topology: &Topology,
    at: &BTreeMap<u32, Vec<usize>>,
) -> BTreeMap<u32, (V, f64)> {
    let soft = |r: u32| regions[r as usize].soft.as_ref();
    let line = |c: usize, v: u32| -> Vec<V> {
        let own = &topology.chains[c].vertices;
        let of = |&v: &u32| shape.points[v as usize];
        if own[0] == v {
            own.iter().map(of).collect()
        } else {
            own.iter().rev().map(of).collect()
        }
    };
    let length = |points: &[V]| -> f64 { points.windows(2).map(|w| norm(sub(w[1], w[0]))).sum() };
    let mut out = BTreeMap::new();
    for (&v, meeting) in at {
        let mut own = meeting.clone();
        own.dedup();
        // An edge that comes back to its corner has no free end to move.
        if own.len() != meeting.len() || own.len() < 3 {
            continue;
        }
        let sides: Vec<[u32; 2]> = own.iter().map(|&c| topology.chains[c].sides).collect();
        let Some(usual) = sides
            .iter()
            .flatten()
            .filter_map(|&r| Some(soft(r)?.edge))
            .reduce(f64::max)
        else {
            continue;
        };
        let lines: Vec<Vec<V>> = own.iter().map(|&c| line(c, v)).collect();
        let short = lines
            .iter()
            .map(|l| length(l))
            .fold(f64::INFINITY, f64::min);
        let cut = (5.0 * usual).min(0.3 * short);
        let free: Vec<usize> = (0..own.len())
            .filter(|&i| {
                let [a, b] = sides[i].map(|r| &regions[r as usize].surface);
                sides[i].iter().all(|&r| soft(r).is_some()) && seams::runs_on(a, b, &lines[i])
            })
            .collect();
        let ends: Vec<V> = lines.iter().map(|l| ahead(l, cut).0).collect();
        if free.len() == own.len() {
            let sum = ends.iter().fold([0.0; 3], |s, &p| add(s, p));
            out.insert(v, (mul(sum, 1.0 / ends.len() as f64), cut));
            continue;
        }
        let rim: Vec<usize> = (0..own.len()).filter(|i| !free.contains(i)).collect();
        let hard = |i: usize| sides[i].into_iter().find(|&r| soft(r).is_none());
        if let ([one], [a, b]) = (&free[..], &rim[..])
            && let (Some(h), Some(k)) = (hard(*a), hard(*b))
            && h == k
            && !regions[h as usize].facet
        {
            // The nearest place of the border, no farther than it is drawn anew.
            let to = ends[*one];
            let near = [*a, *b]
                .into_iter()
                .flat_map(|i| (0..=8).map(move |k| (i, 0.7 * f64::from(k) / 8.0)))
                .map(|(i, share)| ahead(&lines[i], cut * share).0)
                .min_by(|p, q| norm(sub(*p, to)).total_cmp(&norm(sub(*q, to))));
            if let Some(p) = near {
                out.insert(v, (p, cut));
            }
        }
    }
    out
}

/// What came of fitting free-form faces through their edges. One whose edges are as they
/// were in an earlier round comes out as it did then.
#[derive(Default)]
pub(super) struct Refits(BTreeMap<u32, Refit>);

struct Refit {
    soft: Arc<Soft>,
    edges: Vec<HeldTo>,
    came: Result<Region, String>,
}

/// What an edge asked of the face.
struct HeldTo {
    points: Vec<V>,
    beside: Option<FittedSurface>,
    square: [Option<V>; 2],
    facet: bool,
}

impl HeldTo {
    fn of(held: &Held) -> Self {
        Self {
            points: held.seam.points.clone(),
            beside: held.beside.cloned(),
            square: held.square,
            facet: held.facet,
        }
    }

    fn same(&self, held: &Held) -> bool {
        self.points == held.seam.points
            && self.beside.as_ref() == held.beside
            && self.square == held.square
            && self.facet == held.facet
    }
}

impl Refits {
    fn known(&self, region: &Region, held: &[Held]) -> Option<Result<Region, String>> {
        let before = self.0.get(&region.triangles[0])?;
        let same = Arc::ptr_eq(&before.soft, region.soft.as_ref()?)
            && before.edges.len() == held.len()
            && before.edges.iter().zip(held).all(|(a, b)| a.same(b));
        same.then(|| before.came.clone())
    }

    fn keep(&mut self, region: &Region, held: &[Held], came: Result<Region, String>) {
        if let Some(soft) = region.soft.clone() {
            let edges = held.iter().map(HeldTo::of).collect();
            let refit = Refit { soft, edges, came };
            self.0.insert(region.triangles[0], refit);
        }
    }
}

/// Finds every edge's curve and every corner's position, or says which region
/// stands in the way.
pub(super) fn build(
    [shape, raw]: [&Shape; 2],
    (tree, refits): (&Bvh, &mut Refits),
    regions: &[Region],
    topology: Topology,
    limits: Limits,
    dec: &mut Decider,
) -> Result<Result<Solid, Vec<Problem>>, Refusal> {
    let surface = |r: u32| &regions[r as usize].surface;
    let flat = |r: u32| matches!(surface(r), FittedSurface::Plane { .. });
    let soft = |r: u32| regions[r as usize].soft.is_some();
    let facet = |r: u32| regions[r as usize].facet;
    let near = 1e-7 * shape.extent.max(1.0);
    let mut edges = Vec::new();
    let mut problems = Vec::new();
    let mut edge_deviation = 0.0f64;
    for chain in &topology.chains {
        let [a, b] = chain.sides;
        if soft(a) || soft(b) {
            let last = chain.vertices.len() - 1;
            if chain.ring {
                // Its spline runs from corner to corner.
                problems.push(Problem {
                    regions: Vec::new(),
                    corners: vec![chain.vertices[0], chain.vertices[last / 2]],
                    reason: String::new(),
                });
            }
            edges.push(Edge {
                curve: Curve::Traced,
                spline: None,
                points: None,
                ends: [chain.vertices[0], chain.vertices[last]],
                smooth: false,
                square: [None; 2],
            });
            continue;
        }
        let points: Vec<V> = chain
            .vertices
            .iter()
            .map(|&v| shape.points[v as usize])
            .collect();
        let found = meet(surface(a), surface(b), &points, near, limits.whole);
        let (curve, miss) = match found {
            Some(found) => found,
            None if flat(a) && flat(b) => {
                // Nearly parallel planes: the mesh's own edges are the answer.
                let last = points.len() - 1;
                let dir = unit(sub(points[last], points[0]));
                let line = dir.map(|dir| Curve::Line {
                    origin: points[0],
                    dir,
                });
                let miss = line.as_ref().map_or(f64::INFINITY, |line| {
                    points
                        .iter()
                        .map(|&p| norm(sub(p, line.nearest(p).expect("a line"))))
                        .fold(0.0, f64::max)
                });
                match line {
                    Some(line) if miss <= limits.vertex => (line, miss),
                    _ => {
                        problems.push(Problem {
                            regions: Vec::new(),
                            corners: chain.vertices.clone(),
                            reason: String::new(),
                        });
                        continue;
                    }
                }
            }
            None => {
                problems.push(Problem {
                    regions: vec![a, b],
                    corners: Vec::new(),
                    reason: format!(
                        "its {} does not meet the neighbouring {} along the mesh's edges",
                        surface(a).kind(),
                        surface(b).kind()
                    ),
                });
                continue;
            }
        };
        edge_deviation = edge_deviation.max(miss);
        if chain.ring && !matches!(curve, Curve::Circle { .. }) {
            // Exchange readers take a closed edge only as a circle.
            let half = chain.vertices.len() / 2;
            problems.push(Problem {
                regions: Vec::new(),
                corners: vec![chain.vertices[0], chain.vertices[half]],
                reason: String::new(),
            });
            continue;
        }
        // Run the curve the way the chain runs.
        let curve = match curve {
            Curve::Line { dir, .. } => {
                let last = points.len() - 1;
                if dot(sub(points[last], points[0]), dir) < 0.0 {
                    curve.reversed()
                } else {
                    curve
                }
            }
            Curve::Circle { .. } | Curve::Ellipse { .. } => {
                let turn = |c: &Curve| {
                    points
                        .windows(2)
                        .map(|w| {
                            let d = c.angle(w[1]) - c.angle(w[0]);
                            let whole = 2.0 * std::f64::consts::PI;
                            d - whole * (d / whole).round()
                        })
                        .sum::<f64>()
                };
                if turn(&curve) < 0.0 {
                    curve.reversed()
                } else {
                    curve
                }
            }
            Curve::Traced => curve,
        };
        let last = chain.vertices.len() - 1;
        edges.push(Edge {
            curve,
            spline: None,
            points: None,
            ends: [chain.vertices[0], chain.vertices[last]],
            smooth: false,
            square: [None; 2],
        });
    }

    if !problems.is_empty() {
        return Ok(Err(problems));
    }

    // A corner lies on every curve and surface that reaches it.
    let mut at: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (e, edge) in edges.iter().enumerate() {
        for v in edge.ends {
            at.entry(v).or_default().push(e);
        }
    }
    // Smooth borders are only where the pieces came to an end, so their corners may
    // move: to where the edges part widely.
    let spread = spread(shape, regions, &topology, &at);
    let mut corners = BTreeMap::new();
    let mut squares: BTreeMap<u32, V> = BTreeMap::new();
    // The length of the mesh's edges at a vertex of a boundary.
    let mut reaches: BTreeMap<u32, f64> = BTreeMap::new();
    for chain in &topology.chains {
        for w in chain.vertices.windows(2) {
            let d = norm(sub(
                shape.points[w[0] as usize],
                shape.points[w[1] as usize],
            ));
            for v in w {
                let slot = reaches.entry(*v).or_default();
                *slot = slot.max(d);
            }
        }
    }
    let reach = |v: u32| reaches.get(&v).copied().unwrap_or(0.0);
    for (&v, meeting) in &at {
        let raw = spread.get(&v).map_or(shape.points[v as usize], |s| s.0);
        let mut faces: Vec<u32> = meeting
            .iter()
            .flat_map(|&e| topology.chains[e].sides)
            .collect();
        faces.sort_unstable();
        faces.dedup();
        let free: Vec<u32> = faces.iter().copied().filter(|&f| soft(f)).collect();
        let raw = if free.is_empty() || faces.iter().any(|&f| regions[f as usize].facet) {
            // Flat facets keep the mesh's own corner.
            raw
        } else {
            let on: Vec<&FittedSurface> = faces.iter().map(|&f| surface(f)).collect();
            let p = seams::corner(&on, raw);
            if norm(sub(p, raw)) > limits.whole.max(reach(v)) {
                // The faces alone do not settle it. They are fitted again through
                // their corners, so a place halfway between them does.
                seams::between(&on, raw)
            } else {
                p
            }
        };
        let all: Vec<&FittedSurface> = faces.iter().map(|&f| surface(f)).collect();
        let square = seams::square(&all, raw);
        faces.retain(|&f| !soft(f));
        if let Some(n) = square {
            squares.insert(v, n);
        }
        if faces.is_empty() {
            corners.insert(v, raw);
            continue;
        }
        let ring = topology.chains[meeting[0]].ring;
        let p = if ring
            && let Curve::Circle {
                center, x, radius, ..
            } = edges[meeting[0]].curve
        {
            // Rings about one axis all start on one side of it.
            add(center, mul(x, radius))
        } else {
            let on: Vec<&FittedSurface> = faces.iter().map(|&f| surface(f)).collect();
            let mut p = onto(&on, raw);
            for _ in 0..60 {
                let before = p;
                for &e in meeting {
                    if let Some(q) = edges[e].curve.nearest(p) {
                        p = q;
                    }
                }
                if norm(sub(p, before)) < 1e-15 * (1.0 + norm(p)) {
                    break;
                }
            }
            p
        };
        let tidied = p.map(tidy);
        let miss = faces
            .iter()
            .map(|&f| surface(f).distance(tidied).abs())
            .fold(0.0, f64::max);
        let moved = if ring { 0.0 } else { norm(sub(tidied, raw)) };
        let curved: Vec<u32> = faces.iter().copied().filter(|&f| !flat(f)).collect();
        if !curved.is_empty() && (miss > near || moved > limits.whole) {
            problems.push(Problem {
                regions: curved,
                corners: Vec::new(),
                reason: "its surface and its neighbours do not share the corner the mesh has"
                    .into(),
            });
            continue;
        }
        // Flat faces that meet in a corner the planes miss keep the mesh's own.
        if miss > near || moved > limits.whole {
            corners.insert(v, raw);
        } else {
            edge_deviation = edge_deviation.max(moved);
            corners.insert(v, tidied);
        }
    }
    if !problems.is_empty() {
        return Ok(Err(problems));
    }
    for (chain, edge) in topology.chains.iter().zip(&mut edges) {
        let [a, b] = chain.sides;
        let usual = [a, b]
            .iter()
            .filter_map(|&r| Some(regions[r as usize].soft.as_ref()?.edge))
            .fold(f64::INFINITY, f64::min);
        if let (true, [v, w]) = (facet(a) || facet(b), &chain.vertices[..])
            && (soft(a) || soft(b))
        {
            // The mesh's own edge, which the facet keeps.
            let (from, to) = (corners[v], corners[w]);
            if let Some(dir) = unit(sub(to, from)) {
                edge.curve = Curve::Line { origin: from, dir };
                edge.points = seams::straight(from, to, usual);
                continue;
            }
        }
        if soft(a) || soft(b) {
            let mut points: Vec<V> = chain
                .vertices
                .iter()
                .map(|&v| shape.points[v as usize])
                .collect();
            dec.charge_work(points.len() as u64 * 8 + 64)?;
            edge.smooth = seams::runs_on(surface(a), surface(b), &points);
            for (k, v) in edge.ends.into_iter().enumerate() {
                if k == 1 {
                    points.reverse();
                }
                if let Some(&(_, cut)) = spread.get(&v) {
                    let far = ahead(&points, cut);
                    points.splice(..far.1, [points[0], far.0]);
                }
                points[0] = corners[&v];
            }
            points.reverse();
            // A corner that moved may have passed the next places.
            let last = points.len() - 1;
            let ends = [0, last].map(|k| (points[k], reach(edge.ends[usize::from(k > 0)])));
            let mut k = 0;
            points.retain(|&p| {
                k += 1;
                let inner = k > 1 && k <= last;
                !inner || ends.iter().all(|&(q, near)| norm(sub(p, q)) > 0.5 * near)
            });
            let long = chain
                .vertices
                .iter()
                .map(|&v| reach(v))
                .fold(0.0, f64::max)
                .min(1.5 * usual);
            edge.square = edge.ends.map(|v| squares.get(&v).copied());
            edge.points = seams::seam(
                [surface(a), surface(b)],
                &points,
                edge.smooth,
                (long, limits.whole),
                edge.square,
            );
            edge.spline = edge.points.as_ref().map(|s| s.spline.clone());
            if edge.spline.is_none() {
                problems.push(Problem {
                    regions: vec![a, b],
                    corners: Vec::new(),
                    reason: "its free-form face has no clean edge with its neighbour".into(),
                });
            }
            continue;
        }
        let (from, to) = (corners[&edge.ends[0]], corners[&edge.ends[1]]);
        let arc = edge.curve.arc(from, to);
        dec.charge_work(arc.len() as u64)?;
        let strays = arc
            .iter()
            .any(|&p| apart::nearest(raw, tree, p, None).0 > limits.whole);
        // How near its surfaces the edge has to stay.
        let mut accuracy = 1e-6;
        if strays {
            // Two faces that meet at a very small angle cross in a long thin curve. Round
            // its tip it runs off and comes back. The mesh's own edge does not.
            let sides = [surface(a), surface(b)];
            let off = |p: V| {
                sides
                    .iter()
                    .map(|s| s.distance(p).abs())
                    .fold(0.0, f64::max)
            };
            accuracy += 2.0 * off(from).max(off(to));
            let straight = between(from, to).map(off).fold(0.0, f64::max) <= STRAIGHT;
            edge.curve = match unit(sub(to, from)) {
                Some(dir) if straight && chain.vertices.len() == 2 => {
                    Curve::Line { origin: from, dir }
                }
                _ => Curve::Traced,
            };
        }
        if matches!(edge.curve, Curve::Traced) {
            // The spline through the points takes a dense solve.
            dec.charge_work((chain.vertices.len() as u64).pow(2) + 64)?;
            let mut points: Vec<V> = chain
                .vertices
                .iter()
                .map(|&v| shape.points[v as usize])
                .collect();
            let last = points.len() - 1;
            points[0] = corners[&edge.ends[0]];
            points[last] = corners[&edge.ends[1]];
            edge.spline = trace(surface(a), surface(b), &points, accuracy);
            if edge.spline.is_none() {
                return Ok(Err(vec![Problem {
                    regions: vec![a, b],
                    corners: Vec::new(),
                    reason: "its edge is too long or too bent to trace".into(),
                }]));
            }
        }
    }
    if !problems.is_empty() {
        return Ok(Err(problems));
    }
    let mut last = Vec::with_capacity(regions.len());
    for (r, region) in regions.iter().enumerate() {
        let uses = || topology.loops[r].iter().flatten().map(|&(c, _)| c);
        let lines: Vec<&[V]> = uses()
            .filter_map(|c| Some(edges[c].points.as_ref()?.points.as_slice()))
            .collect();
        if region.soft.is_none() {
            let beside = || uses().flat_map(|c| topology.chains[c].sides);
            let usual = beside().filter_map(|f| Some(regions[f as usize].soft.as_ref()?.edge));
            let usual = usual.fold(f64::INFINITY, f64::min);
            if !lines.is_empty() && seams::tangled(&region.surface, &lines, usual) {
                let mut all: Vec<u32> = beside().filter(|&f| soft(f)).collect();
                all.push(r as u32);
                problems.push(Problem {
                    regions: all,
                    corners: Vec::new(),
                    reason: "its edges with the free-form faces beside it would cross".into(),
                });
            }
            last.push(region.clone());
            continue;
        }
        let held: Vec<Held> = uses()
            .filter_map(|c| {
                let [a, b] = topology.chains[c].sides;
                let other = if a as usize == r { b } else { a };
                Some(Held {
                    seam: edges[c].points.as_ref()?,
                    beside: edges[c].smooth.then(|| surface(other)),
                    square: edges[c].square,
                    facet: matches!(edges[c].curve, Curve::Line { .. }),
                })
            })
            .collect();
        let usual = region.soft.as_ref().map_or(1.0, |s| s.edge);
        let tied = match refits.known(region, &held) {
            Some(tied) => tied,
            None => {
                let tied = match seams::tie(region, &held, dec)? {
                    Ok(tied) if seams::tangled(&tied.surface, &lines, usual) => {
                        Err("the edges of its free-form face would cross".into())
                    }
                    Ok(tied) => {
                        dec.charge_work(tied.triangles.len() as u64)?;
                        let off = apart(raw, tree, &tied);
                        if off <= limits.whole {
                            Ok(tied)
                        } else {
                            Err(format!("its free-form face is {off:.3} mm from the mesh"))
                        }
                    }
                    Err(reason) => Err(reason),
                };
                refits.keep(region, &held, tied.clone());
                tied
            }
        };
        let reason = match tied {
            Ok(tied) => {
                last.push(tied);
                continue;
            }
            Err(reason) => reason,
        };
        problems.push(Problem {
            regions: vec![r as u32],
            corners: Vec::new(),
            reason,
        });
    }
    if !problems.is_empty() {
        return Ok(Err(problems));
    }
    Ok(Ok(Solid {
        regions: last,
        topology,
        edges,
        corners,
        edge_deviation,
    }))
}

impl Solid {
    /// Points along every edge as it is written, with the regions beside it. Those of
    /// [`Self::rims`] are near the mesh's own edges and miss what runs past a corner.
    pub fn along(&self, shape: &Shape) -> Vec<([u32; 2], V)> {
        let mut out = Vec::new();
        for (chain, edge) in self.topology.chains.iter().zip(&self.edges) {
            let [from, to] = edge.ends.map(|v| self.corners[&v]);
            let mut see = |p: V| out.push((chain.sides, p));
            match edge.curve {
                Curve::Traced => {}
                Curve::Line { .. } => {
                    let moved = |v: u32, p: V| norm(sub(p, shape.points[v as usize])) > 0.0;
                    if moved(edge.ends[0], from) || moved(edge.ends[1], to) {
                        [from, to]
                            .into_iter()
                            .chain(between(from, to))
                            .for_each(&mut see);
                    }
                }
                Curve::Circle { .. } | Curve::Ellipse { .. } if chain.ring => {}
                Curve::Circle { .. } | Curve::Ellipse { .. } => {
                    edge.curve.arc(from, to).into_iter().for_each(&mut see);
                }
            }
        }
        out
    }

    /// Points of every curved edge between the mesh's vertices.
    pub fn rims(&self, shape: &Shape) -> Vec<Rim> {
        let mut rims = Vec::new();
        for (chain, edge) in self.topology.chains.iter().zip(&self.edges) {
            if matches!(edge.curve, Curve::Line { .. }) {
                continue;
            }
            let sides = chain.sides.map(|r| &self.regions[r as usize].surface);
            if let Some(spline) = edge.spline.as_ref().filter(|_| {
                chain
                    .sides
                    .iter()
                    .any(|&r| self.regions[r as usize].soft.is_some())
            }) {
                let count = 4 * chain.vertices.len();
                for k in 1..count {
                    let share = k as f64 / count as f64;
                    let now = spline.part(share);
                    let i = ((share * (chain.vertices.len() - 1) as f64) as usize)
                        .min(chain.vertices.len() - 2);
                    rims.push(Rim {
                        sides: chain.sides,
                        ends: [chain.vertices[i], chain.vertices[i + 1]],
                        was: now,
                        now,
                        moved: true,
                    });
                }
                continue;
            }
            for ends in chain.vertices.windows(2) {
                let ends = [ends[0], ends[1]];
                let [a, b] = ends.map(|v| shape.points[v as usize]);
                rims.extend(between(a, b).map(|was| Rim {
                    sides: chain.sides,
                    ends,
                    was,
                    now: edge.curve.nearest(was).unwrap_or_else(|| onto(&sides, was)),
                    moved: false,
                }));
            }
        }
        rims
    }

    /// Writes the solid. Each lump becomes one solid with its cavities as voids.
    /// Also gives each region's face as a STEP reference.
    pub fn step(&self, shape: &Shape) -> (Vec<u8>, Vec<String>) {
        let mut w = StepText::new("solid fitted to a closed mesh");
        let vertices: BTreeMap<u32, u32> = self
            .corners
            .iter()
            .map(|(&v, &p)| (v, w.vertex(p)))
            .collect();
        let edges: Vec<u32> = self
            .edges
            .iter()
            .map(|e| {
                let curve = match e.curve {
                    Curve::Line { origin, dir } => w.line(origin, dir),
                    Curve::Circle {
                        center,
                        axis,
                        x,
                        radius,
                    } => w.circle(center, axis, x, radius),
                    Curve::Ellipse {
                        center,
                        axis,
                        x,
                        major,
                        minor,
                    } => w.ellipse(center, axis, x, major, minor),
                    Curve::Traced => {
                        let s = e.spline.as_ref().expect("traced edges carry their spline");
                        w.spline(&s.poles, &s.full_knots(), None)
                    }
                };
                w.edge(e.ends.map(|v| vertices[&v]), curve, true)
            })
            .collect();
        let faces: Vec<u32> = (0..self.regions.len())
            .map(|r| self.face(&mut w, shape, r, &edges))
            .collect();
        let mut shell_of = vec![0usize; shape.normals.len()];
        for (i, shell) in shape.mesh.shells().iter().enumerate() {
            for &t in &shell.triangles {
                shell_of[t as usize] = i;
            }
        }
        let shell = |i: usize| -> Vec<u32> {
            self.regions
                .iter()
                .zip(&faces)
                .filter(|(r, _)| shell_of[r.triangles[0] as usize] == i)
                .map(|(_, &f)| f)
                .collect()
        };
        let solids: Vec<u32> = shape
            .mesh
            .lumps()
            .into_iter()
            .enumerate()
            .map(|(i, (outer, cavities))| {
                let cavities: Vec<Vec<u32>> = cavities.into_iter().map(shell).collect();
                w.solid(&format!("solid-{}", i + 1), &shell(outer), &cavities)
            })
            .collect();
        let keys = faces.iter().map(|f| format!("#{f}")).collect();
        (w.finish(&solids), keys)
    }

    fn face(&self, w: &mut StepText, shape: &Shape, r: usize, edges: &[u32]) -> u32 {
        let region = &self.regions[r];
        let loops = &self.topology.loops[r];
        // Which way the material's outside faces, against the surface's own normal.
        let outward = facing(shape, &region.triangles, &region.surface);
        let mut bounds: Vec<u32> = loops
            .iter()
            .map(|lp| {
                let uses: Vec<(u32, bool)> = lp.iter().map(|&(c, fwd)| (edges[c], fwd)).collect();
                w.bound(&uses)
            })
            .collect();
        let ends: Vec<V> = loops
            .iter()
            .flatten()
            .flat_map(|&(c, _)| self.edges[c].ends)
            .map(|v| self.corners[&v])
            .collect();
        let mut whole = |p: V, w: &mut StepText| {
            let v = w.vertex(p);
            bounds.push(w.point_bound(v));
        };
        let surface = match region.surface {
            FittedSurface::FreeForm(ref s) => {
                let controls = s.controls();
                let rows: Vec<&[V]> = controls.iter().map(Vec::as_slice).collect();
                w.spline_surface(&rows, s.knots(), None)
            }
            FittedSurface::Plane { origin, normal } => {
                w.plane(origin, normal, perpendicular(normal), &ends)
            }
            FittedSurface::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let p = w.placement(origin, axis, perpendicular(axis));
                w.add(&format!(
                    "CYLINDRICAL_SURFACE('',#{p},{})",
                    StepText::number(radius)
                ))
            }
            FittedSurface::Cone {
                apex,
                axis,
                half_angle,
            } => {
                let tip = region.triangles.iter().any(|&t| {
                    let corners = shape.corners(t);
                    corners
                        .iter()
                        .any(|&p| norm(sub(p, apex)) < 1e-6 * shape.extent)
                });
                if tip && loops.len() == 1 {
                    whole(apex, w);
                }
                // Placed at its lowest edge, where its radius is known.
                let h = ends
                    .iter()
                    .map(|&p| dot(sub(p, apex), axis))
                    .fold(f64::INFINITY, f64::min);
                let h = if h.is_finite() { h.max(0.0) } else { 0.0 };
                let p = w.placement(add(apex, mul(axis, h)), axis, perpendicular(axis));
                w.add(&format!(
                    "CONICAL_SURFACE('',#{p},{},{half_angle})",
                    StepText::number(h * libm::tan(half_angle)),
                ))
            }
            FittedSurface::Sphere { center, radius } => {
                if loops.is_empty() {
                    whole(add(center, [0.0, 0.0, -radius]), w);
                }
                // A cap's rim lies on a parallel, with the pole in its middle.
                let axis = loops
                    .iter()
                    .flatten()
                    .find_map(|&(c, _)| match self.edges[c].curve {
                        Curve::Circle { axis, .. } => Some(axis),
                        _ => None,
                    });
                let axis = axis.unwrap_or([0.0, 0.0, 1.0]);
                let p = w.placement(center, axis, perpendicular(axis));
                w.add(&format!(
                    "SPHERICAL_SURFACE('',#{p},{})",
                    StepText::number(radius)
                ))
            }
            FittedSurface::Torus {
                center,
                axis,
                major,
                minor,
            } => {
                if loops.is_empty() {
                    whole(add(center, mul(perpendicular(axis), major + minor)), w);
                }
                let p = w.placement(center, axis, perpendicular(axis));
                w.add(&format!(
                    "TOROIDAL_SURFACE('',#{p},{},{})",
                    StepText::number(major),
                    StepText::number(minor)
                ))
            }
        };
        let name = format!("{}-{}", region.surface.kind(), r + 1);
        w.face(&name, &bounds, surface, outward > 0.0)
    }
}
