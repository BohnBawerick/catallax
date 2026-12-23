//! The faces, edges and vertices of a segmented mesh, written as a STEP solid.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Refusal};

use crate::step_text::{StepText, tidy};

use super::back::{Rim, between};
use super::curves::{Curve, Spline, meet, onto, trace};
use super::linalg::{V, add, dot, mul, norm, perpendicular, sub, unit};
use super::segment::{Limits, Region, Shape, facing};
use super::surface::FittedSurface;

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
    ends: [u32; 2],
}

/// The solid's geometry over a [`Topology`].
pub(super) struct Solid<'a> {
    regions: &'a [Region],
    topology: Topology,
    edges: Vec<Edge>,
    /// Corner positions by mesh vertex.
    corners: BTreeMap<u32, V>,
    /// Largest distance from a boundary vertex of the mesh to its edge.
    pub edge_deviation: f64,
}

/// Finds every edge's curve and every corner's position, or says which region
/// stands in the way.
pub(super) fn build<'a>(
    shape: &Shape,
    regions: &'a [Region],
    topology: Topology,
    limits: Limits,
    dec: &mut Decider,
) -> Result<Result<Solid<'a>, Vec<Problem>>, Refusal> {
    let surface = |r: u32| &regions[r as usize].surface;
    let flat = |r: u32| matches!(surface(r), FittedSurface::Plane { .. });
    let near = 1e-7 * shape.extent.max(1.0);
    let mut edges = Vec::new();
    let mut problems = Vec::new();
    let mut edge_deviation = 0.0f64;
    for chain in &topology.chains {
        let [a, b] = chain.sides;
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
            ends: [chain.vertices[0], chain.vertices[last]],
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
    let mut corners = BTreeMap::new();
    for (&v, meeting) in &at {
        let raw = shape.points[v as usize];
        let mut faces: Vec<u32> = meeting
            .iter()
            .flat_map(|&e| topology.chains[e].sides)
            .collect();
        faces.sort_unstable();
        faces.dedup();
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
        if matches!(edge.curve, Curve::Traced) {
            let [a, b] = chain.sides;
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
            edge.spline = trace(surface(a), surface(b), &points, 1e-6);
            if edge.spline.is_none() {
                return Ok(Err(vec![Problem {
                    regions: vec![a, b],
                    corners: Vec::new(),
                    reason: "its edge is too long or too bent to trace".into(),
                }]));
            }
        }
    }
    Ok(Ok(Solid {
        regions,
        topology,
        edges,
        corners,
        edge_deviation,
    }))
}

impl Solid<'_> {
    /// Points of every curved edge between the mesh's vertices.
    pub fn rims(&self, shape: &Shape) -> Vec<Rim> {
        let mut rims = Vec::new();
        for (chain, edge) in self.topology.chains.iter().zip(&self.edges) {
            if matches!(edge.curve, Curve::Line { .. }) {
                continue;
            }
            let sides = chain.sides.map(|r| &self.regions[r as usize].surface);
            for ends in chain.vertices.windows(2) {
                let ends = [ends[0], ends[1]];
                let [a, b] = ends.map(|v| shape.points[v as usize]);
                rims.extend(between(a, b).map(|was| Rim {
                    sides: chain.sides,
                    ends,
                    was,
                    now: edge.curve.nearest(was).unwrap_or_else(|| onto(&sides, was)),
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
