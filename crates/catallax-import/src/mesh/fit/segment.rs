//! Splits a closed mesh into regions, each on one plane, cylinder, cone,
//! sphere or torus.
//!
//! Coplanar neighbours join first. Curved surfaces then grow over those flat
//! pieces from small patches, keeping a piece only while every vertex and a
//! grid of points on every triangle stay within the limits. Everything runs in
//! index order, so the answer does not depend on threads or hashing.

use catallax_numbers::{Decider, Refusal};

use super::linalg::{V, add, cross, dot, mul, norm, sub, unit};
use super::surface::{Facet, FittedSurface, candidates};
use crate::mesh::ClosedMesh;

/// Binary64 view of the mesh with what the fits need per triangle.
pub(super) struct Shape<'a> {
    pub mesh: &'a ClosedMesh,
    pub points: Vec<V>,
    pub normals: Vec<V>,
    pub areas: Vec<f64>,
    /// The diagonal of the mesh's box.
    pub extent: f64,
    /// Largest facet-to-facet turn that can belong to one curved face.
    pub turn_cos: f64,
}

/// The limits one segmentation runs at.
#[derive(Clone, Copy)]
pub(super) struct Limits {
    /// How far a vertex may lie from its surface.
    pub vertex: f64,
    /// How far any point of a triangle may lie from its surface.
    pub whole: f64,
}

#[derive(Clone, Debug)]
pub(super) struct Region {
    pub triangles: Vec<u32>,
    pub surface: FittedSurface,
    /// One flat facet of an area no surface fits.
    pub facet: bool,
    /// What a free-form face is fitted to.
    pub soft: Option<std::sync::Arc<super::seams::Soft>>,
}

impl Region {
    /// A region on one of the simple surfaces.
    pub fn new(triangles: Vec<u32>, surface: FittedSurface) -> Self {
        Self {
            triangles,
            surface,
            facet: false,
            soft: None,
        }
    }
}

/// Failed starts in the middle of smooth areas after which the rest of the mesh
/// is taken as free-form. A modelled part has few faces with no sharp edge.
const MAX_MISSES: usize = 500;

/// Points per triangle side at which the deviation is measured.
const SAMPLES: usize = 8;

impl<'a> Shape<'a> {
    pub fn new(mesh: &'a ClosedMesh, turn: f64) -> Option<Self> {
        let points: Vec<V> = (0..mesh.vertex_count() as u32)
            .map(|v| mesh.vertex(v).each_ref().map(|x| x.to_f64_nearest()))
            .collect();
        let mut used = vec![false; points.len()];
        let (mut normals, mut areas) = (Vec::new(), Vec::new());
        for t in mesh.triangles() {
            let [a, b, c] = t.map(|v| {
                used[v as usize] = true;
                points[v as usize]
            });
            let n = cross(sub(b, a), sub(c, a));
            areas.push(norm(n) / 2.0);
            // A triangle too thin for binary64 still has positive exact area.
            normals.push(unit(n).unwrap_or([0.0; 3]));
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for (p, _) in points.iter().zip(&used).filter(|(_, used)| **used) {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        let extent = norm(sub(hi, lo));
        (extent.is_finite() && extent > 0.0).then(|| Self {
            mesh,
            points,
            normals,
            areas,
            extent,
            turn_cos: libm::cos(turn),
        })
    }

    /// The same mesh turned by a rotation matrix given by rows.
    pub fn turned(&self, rows: [V; 3]) -> Self {
        let turn = |p: &V| rows.map(|r| dot(r, *p));
        Self {
            mesh: self.mesh,
            points: self.points.iter().map(turn).collect(),
            normals: self.normals.iter().map(turn).collect(),
            areas: self.areas.clone(),
            extent: self.extent,
            turn_cos: self.turn_cos,
        }
    }

    /// The same mesh with the noise of its vertices taken out where `inside` says,
    /// without shrinking it (Taubin, 1995), and how far that moved them usually.
    /// None moves farther than `most`, and one on a sharp edge moves along it only
    /// with the others there. The borders of the area stay.
    pub fn calmed(&self, inside: &[bool], sharp: &[[bool; 3]], most: f64) -> (Self, f64) {
        let count = self.points.len();
        let mut held = vec![false; count];
        let mut used = vec![false; count];
        let mut edged = vec![false; count];
        for (t, v) in self.mesh.triangles().iter().enumerate() {
            for slot in 0..3 {
                used[v[slot] as usize] |= inside[t];
                held[v[slot] as usize] |= !inside[t];
                if sharp[t][slot] {
                    edged[v[slot] as usize] = true;
                    edged[v[(slot + 1) % 3] as usize] = true;
                }
            }
        }
        // Each edge once from either of its sides, by where it starts.
        let mut beside: Vec<Vec<u32>> = vec![Vec::new(); count];
        for (t, v) in self.mesh.triangles().iter().enumerate() {
            for slot in 0..3 {
                let (a, b) = (v[slot], v[(slot + 1) % 3]);
                if !edged[a as usize] || sharp[t][slot] {
                    beside[a as usize].push(b);
                }
                if edged[b as usize] && sharp[t][slot] {
                    beside[b as usize].push(a);
                }
            }
        }
        let mut out = self.points.clone();
        for round in 0..40 {
            let share = if round % 2 == 0 { 0.5 } else { -0.53 };
            let next: Vec<V> = (0..count)
                .map(|v| {
                    let p = out[v];
                    if held[v] || !used[v] || beside[v].len() < 2 {
                        return p;
                    }
                    let sum = beside[v]
                        .iter()
                        .fold([0.0; 3], |s, &u| add(s, out[u as usize]));
                    let middle = mul(sum, 1.0 / beside[v].len() as f64);
                    let p = add(p, mul(sub(middle, p), share));
                    let moved = sub(p, self.points[v]);
                    let far = norm(moved);
                    if far <= most {
                        p
                    } else {
                        add(self.points[v], mul(moved, most / far))
                    }
                })
                .collect();
            out = next;
        }
        let mut shape = Self {
            mesh: self.mesh,
            points: out,
            normals: self.normals.clone(),
            areas: self.areas.clone(),
            extent: self.extent,
            turn_cos: self.turn_cos,
        };
        let (mut sum, mut all) = (0.0, 0.0);
        for t in (0..inside.len()).filter(|&t| inside[t]) {
            let [a, b, c] = shape.corners(t as u32);
            let n = cross(sub(b, a), sub(c, a));
            shape.areas[t] = norm(n) / 2.0;
            let n = unit(n).unwrap_or(self.normals[t]);
            shape.normals[t] = n;
            for v in self.mesh.triangles()[t] {
                // Along the surface is no noise.
                let moved = sub(shape.points[v as usize], self.points[v as usize]);
                let d = dot(moved, n);
                sum += d * d;
                all += 1.0;
            }
        }
        (shape, (sum / f64::max(all, 1.0)).sqrt())
    }

    pub fn corners(&self, t: u32) -> [V; 3] {
        self.mesh.triangles()[t as usize].map(|v| self.points[v as usize])
    }

    /// Largest distance from the surface over a grid of points on the triangle.
    pub fn triangle_deviation(&self, t: u32, surface: &FittedSurface) -> f64 {
        self.grid(t)
            .map(|p| surface.distance(p).abs())
            .fold(0.0, f64::max)
    }

    /// The distances of that grid, each with its shares of the triangle's first two sides.
    pub fn triangle_peak(
        &self,
        t: u32,
        surface: &FittedSurface,
        mut see: impl FnMut(f64, [f64; 2]),
    ) {
        let shares = (0..=SAMPLES).flat_map(|i| (0..=SAMPLES - i).map(move |j| [i, j]));
        for (p, at) in self.grid(t).zip(shares) {
            see(
                surface.distance(p).abs(),
                at.map(|k| k as f64 / SAMPLES as f64),
            );
        }
    }

    /// The grid of points on the triangle at which it is measured.
    pub fn grid(&self, t: u32) -> impl Iterator<Item = V> {
        let [a, b, c] = self.corners(t);
        let n = SAMPLES;
        (0..=n).flat_map(move |i| {
            (0..=n - i).map(move |j| {
                let (u, v) = (i as f64 / n as f64, j as f64 / n as f64);
                add(a, add(mul(sub(b, a), u), mul(sub(c, a), v)))
            })
        })
    }

    /// A triangle so thin that its normal says nothing at this vertex limit.
    pub fn thin(&self, t: u32, limit: f64) -> bool {
        let [a, b, c] = self.corners(t);
        let longest = norm(sub(b, a)).max(norm(sub(c, b))).max(norm(sub(a, c)));
        2.0 * self.areas[t as usize] <= 20.0 * limit * longest
    }

    /// Whether the triangle lies on the surface within both limits, facing `side`.
    pub fn fits(&self, t: u32, surface: &FittedSurface, limits: Limits, side: f64) -> bool {
        let corners = self.corners(t);
        if corners
            .iter()
            .any(|&p| surface.distance(p).abs() > limits.vertex)
        {
            return false;
        }
        let middle = mul(add(add(corners[0], corners[1]), corners[2]), 1.0 / 3.0);
        let facing = side * dot(self.normals[t as usize], surface.gradient(middle));
        (facing > 0.9 || self.thin(t, limits.vertex))
            && self.triangle_deviation(t, surface) <= limits.whole
    }
}

/// Flat pieces: edge-connected triangles on one plane.
struct Pieces {
    of: Vec<u32>,
    triangles: Vec<Vec<u32>>,
    planes: Vec<FittedSurface>,
    areas: Vec<f64>,
    /// Neighbouring pieces met at a turn small enough for a curved face.
    smooth: Vec<Vec<u32>>,
    /// Pieces met at a sharper turn somewhere.
    sharp: Vec<bool>,
}

fn plane_of(shape: &Shape, triangles: &[u32]) -> FittedSurface {
    let (mut normal, mut middle, mut area) = ([0.0; 3], [0.0; 3], 0.0);
    for &t in triangles {
        let a = shape.areas[t as usize];
        normal = add(normal, mul(shape.normals[t as usize], a));
        let [p, q, r] = shape.corners(t);
        middle = add(middle, mul(add(add(p, q), r), a / 3.0));
        area += a;
    }
    FittedSurface::Plane {
        origin: if area > 0.0 {
            mul(middle, 1.0 / area)
        } else {
            shape.corners(triangles[0])[0]
        },
        normal: unit(normal).unwrap_or([0.0, 0.0, 1.0]),
    }
}

fn flat_pieces(
    shape: &Shape,
    limits: Limits,
    passes: usize,
    dec: &mut Decider,
) -> Result<Pieces, Refusal> {
    let n = shape.normals.len();
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_by(|&a, &b| {
        shape.areas[b as usize]
            .total_cmp(&shape.areas[a as usize])
            .then(a.cmp(&b))
    });
    let mut of = vec![u32::MAX; n];
    let mut triangles: Vec<Vec<u32>> = Vec::new();
    for &seed in &order {
        if of[seed as usize] != u32::MAX {
            continue;
        }
        let id = triangles.len() as u32;
        let mut plane = plane_of(shape, &[seed]);
        let mut members = vec![seed];
        // A further pass uses the plane of everything the one before reached.
        let mut reached = 0;
        for pass in 0..passes {
            for &t in &members {
                of[t as usize] = u32::MAX;
            }
            members = vec![seed];
            of[seed as usize] = id;
            let mut next = 0;
            while next < members.len() {
                let t = members[next];
                next += 1;
                for slot in 0..3 {
                    let u = shape.mesh.twin(t, slot);
                    if of[u as usize] == u32::MAX && shape.fits(u, &plane, limits, 1.0) {
                        of[u as usize] = id;
                        members.push(u);
                    }
                }
            }
            dec.charge_work(members.len() as u64)?;
            if pass + 1 < passes {
                if pass > 0 && members.len() <= reached {
                    break;
                }
                reached = members.len();
                plane = plane_of(shape, &members);
            }
        }
        triangles.push(members);
    }
    let planes: Vec<_> = triangles.iter().map(|m| plane_of(shape, m)).collect();
    let areas = triangles
        .iter()
        .map(|m| m.iter().map(|&t| shape.areas[t as usize]).sum())
        .collect();
    let mut smooth = vec![Vec::new(); triangles.len()];
    let mut sharp = vec![false; triangles.len()];
    for t in 0..n as u32 {
        for slot in 0..3 {
            let (p, q) = (of[t as usize], of[shape.mesh.twin(t, slot) as usize]);
            if p != q {
                let (a, b) = (
                    plane_normal(&planes[p as usize]),
                    plane_normal(&planes[q as usize]),
                );
                if dot(a, b) >= shape.turn_cos {
                    smooth[p as usize].push(q);
                } else {
                    sharp[p as usize] = true;
                }
            }
        }
    }
    for list in &mut smooth {
        list.sort_unstable();
        list.dedup();
    }
    Ok(Pieces {
        of,
        triangles,
        planes,
        areas,
        smooth,
        sharp,
    })
}

fn plane_normal(s: &FittedSurface) -> V {
    match *s {
        FittedSurface::Plane { normal, .. } => normal,
        _ => unreachable!("a flat piece has a plane"),
    }
}

/// At most `limit` of the distinct vertices of these pieces, evenly spread.
fn vertices(shape: &Shape, pieces: &Pieces, members: &[u32], limit: usize) -> Vec<V> {
    let mut ids: Vec<u32> = members
        .iter()
        .flat_map(|&p| &pieces.triangles[p as usize])
        .flat_map(|&t| shape.mesh.triangles()[t as usize])
        .collect();
    ids.sort_unstable();
    ids.dedup();
    let step = ids.len().div_ceil(limit).max(1);
    ids.iter()
        .step_by(step)
        .map(|&v| shape.points[v as usize])
        .collect()
}

struct Grown {
    members: Vec<u32>,
    surface: FittedSurface,
    area: f64,
}

/// Grows `surface` from `seed` over free pieces, refitting as it spreads.
fn grow(
    shape: &Shape,
    pieces: &Pieces,
    free: &[bool],
    seed: u32,
    mut surface: FittedSurface,
    limits: Limits,
    dec: &mut Decider,
) -> Result<Option<Grown>, Refusal> {
    let mut best: Option<Grown> = None;
    for _ in 0..8 {
        let first = pieces.triangles[seed as usize][0];
        let [a, b, c] = shape.corners(first);
        let middle = mul(add(add(a, b), c), 1.0 / 3.0);
        let side = dot(
            plane_normal(&pieces.planes[seed as usize]),
            surface.gradient(middle),
        )
        .signum();
        let fits = |p: u32| {
            pieces.triangles[p as usize]
                .iter()
                .all(|&t| shape.fits(t, &surface, limits, side))
        };
        if !fits(seed) {
            break;
        }
        let mut seen = std::collections::BTreeSet::from([seed]);
        let mut members = vec![seed];
        let mut next = 0;
        while next < members.len() {
            for &q in &pieces.smooth[members[next] as usize] {
                if free[q as usize] && seen.insert(q) {
                    dec.charge_work(pieces.triangles[q as usize].len() as u64)?;
                    if fits(q) {
                        members.push(q);
                    }
                }
            }
            next += 1;
        }
        let area: f64 = members.iter().map(|&p| pieces.areas[p as usize]).sum();
        if best
            .as_ref()
            .is_some_and(|b| members.len() <= b.members.len())
        {
            break;
        }
        let refit = surface
            .clone()
            .refine(&vertices(shape, pieces, &members, 600), shape.extent);
        best = Some(Grown {
            members,
            surface,
            area,
        });
        match refit {
            Some(s) => surface = s,
            None => break,
        }
    }
    // The last refit is the better surface when it still holds every member.
    if let Some(b) = &mut best
        && let Some(s) = b
            .surface
            .clone()
            .refine(&vertices(shape, pieces, &b.members, 2000), shape.extent)
    {
        let side = {
            let t = pieces.triangles[seed as usize][0];
            let [p, q, r] = shape.corners(t);
            let middle = mul(add(add(p, q), r), 1.0 / 3.0);
            dot(
                plane_normal(&pieces.planes[seed as usize]),
                s.gradient(middle),
            )
            .signum()
        };
        if b.members.iter().all(|&p| {
            pieces.triangles[p as usize]
                .iter()
                .all(|&t| shape.fits(t, &s, limits, side))
        }) {
            b.surface = s;
        }
    }
    Ok(best)
}

/// Whether the mesh really shows this surface: enough flat pieces and enough
/// distinct points that a chance fit is unlikely.
fn supported(shape: &Shape, pieces: &Pieces, grown: &Grown, noisy: bool) -> bool {
    let (strips, points) = match grown.surface {
        FittedSurface::Plane { .. } => return false,
        FittedSurface::Cylinder { .. } | FittedSurface::Cone { .. } => (3, 6),
        FittedSurface::Sphere { .. } => (6, 7),
        FittedSurface::Torus { .. } => (8, 10),
        FittedSurface::FreeForm(_) => return false,
    };
    let strips = if noisy { strips + 2 } else { strips };
    // A flat face with a thin strip on each side lies on a very wide cylinder.
    let largest = grown
        .members
        .iter()
        .map(|&p| pieces.areas[p as usize])
        .fold(0.0, f64::max);
    grown.members.len() >= strips
        && largest <= 0.6 * grown.area
        && vertices(shape, pieces, &grown.members, 4 * points).len() >= points
}

/// Which way a region faces against its surface's own normal.
pub(super) fn facing(shape: &Shape, triangles: &[u32], surface: &FittedSurface) -> f64 {
    triangles
        .iter()
        .map(|&t| {
            let [a, b, c] = shape.corners(t);
            let middle = mul(add(add(a, b), c), 1.0 / 3.0);
            shape.areas[t as usize] * dot(shape.normals[t as usize], surface.gradient(middle))
        })
        .sum::<f64>()
        .signum()
}

/// Joins neighbouring curved regions that one surface holds. Growth from a
/// narrow patch can stop short of the whole face.
fn merge(
    shape: &Shape,
    regions: &mut Vec<Region>,
    limits: Limits,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let rank = |s: &FittedSurface| match s {
        FittedSurface::Plane { .. } => 0,
        FittedSurface::Cylinder { .. } => 1,
        FittedSurface::Cone { .. } => 2,
        FittedSurface::Sphere { .. } => 3,
        FittedSurface::Torus { .. } => 4,
        FittedSurface::FreeForm(_) => 5,
    };
    // A part of a face can hold a sliver of its neighbour, which the whole
    // face's surface then misses by a little more than the limit.
    let loose = Limits {
        vertex: 4.0 * limits.vertex,
        whole: limits.whole,
    };
    let mut refused = std::collections::BTreeSet::new();
    'again: loop {
        dec.charge_work(shape.normals.len() as u64 / 8 + 1)?;
        let mut of = vec![usize::MAX; shape.normals.len()];
        for (r, region) in regions.iter().enumerate() {
            for &t in &region.triangles {
                of[t as usize] = r;
            }
        }
        let mut pairs = std::collections::BTreeSet::new();
        for t in 0..of.len() as u32 {
            for slot in 0..3 {
                let (a, b) = (of[t as usize], of[shape.mesh.twin(t, slot) as usize]);
                if a < b && b != usize::MAX {
                    pairs.insert((a, b));
                }
            }
        }
        for (a, b) in pairs {
            let key = [&regions[a], &regions[b]].map(|r| (r.triangles[0], r.triangles.len()));
            if refused.contains(&key) {
                continue;
            }
            let mut triangles = regions[a].triangles.clone();
            triangles.extend(&regions[b].triangles);
            triangles.sort_unstable();
            dec.charge_work(triangles.len() as u64)?;
            let mut starts = [&regions[a], &regions[b]].map(|r| r.surface.clone());
            starts.sort_by_key(rank);
            let sample = corners_of(shape, &triangles);
            let one = starts.iter().find_map(|s| {
                let s = s.clone().refine(&sample, shape.extent)?;
                let side = facing(shape, &triangles, &s);
                triangles
                    .iter()
                    .all(|&t| shape.fits(t, &s, loose, side))
                    .then_some(s)
            });
            if let Some(surface) = one {
                regions[a] = Region::new(triangles, surface);
                regions.remove(b);
                continue 'again;
            }
            refused.insert(key);
        }
        return Ok(());
    }
}

/// Whether a region's surface holds it only by chance, in the middle of an area
/// that bends freely. A face ends where the mesh turns away from its surface. A
/// chance fit ends where the limit does, so at twice the limit it goes on, and no
/// better surface holds all of that.
pub(super) fn by_chance(shape: &Shape, region: &Region, limits: Limits) -> bool {
    let twice = Limits {
        vertex: 2.0 * limits.vertex,
        whole: 2.0 * limits.whole,
    };
    let area = |list: &[u32]| -> f64 { list.iter().map(|&t| shape.areas[t as usize]).sum() };
    let mut surface = region.surface.clone();
    let mut held = region.triangles.clone();
    // A face that was found from too small a patch fits better with all of it.
    for _ in 0..8 {
        let side = facing(shape, &held, &surface);
        let mut seen: std::collections::HashSet<u32> = held.iter().copied().collect();
        let mut all = held.clone();
        let mut next = 0;
        while next < all.len() {
            let t = all[next];
            next += 1;
            for slot in 0..3 {
                let u = shape.mesh.twin(t, slot);
                let turn = dot(shape.normals[t as usize], shape.normals[u as usize]);
                if turn >= shape.turn_cos
                    && !seen.contains(&u)
                    && shape.fits(u, &surface, twice, side)
                {
                    seen.insert(u);
                    all.push(u);
                }
            }
        }
        if area(&all) <= 1.2 * area(&held) {
            return false;
        }
        all.sort_unstable();
        let sample = corners_of(shape, &all);
        let Some(better) = surface.refine(&sample, shape.extent) else {
            return true;
        };
        let side = facing(shape, &all, &better);
        let fit: f64 = all
            .iter()
            .filter(|&&t| shape.fits(t, &better, limits, side))
            .map(|&t| shape.areas[t as usize])
            .sum();
        if fit < 0.95 * area(&all) {
            return true;
        }
        surface = better;
        held = all;
    }
    false
}

/// At most 2,000 of the distinct corners of these triangles, evenly spread.
pub(super) fn corners_of(shape: &Shape, triangles: &[u32]) -> Vec<V> {
    let mut ids: Vec<u32> = triangles
        .iter()
        .flat_map(|&t| shape.mesh.triangles()[t as usize])
        .collect();
    ids.sort_unstable();
    ids.dedup();
    let step = ids.len().div_ceil(2000).max(1);
    ids.iter()
        .step_by(step)
        .map(|&v| shape.points[v as usize])
        .collect()
}

/// A simple surface that holds all of these triangles, where there are enough of them for
/// that to be no chance.
pub(super) fn single(shape: &Shape, triangles: &[u32], limits: Limits) -> Option<FittedSurface> {
    const FACETS: usize = 200;
    let points = corners_of(shape, triangles);
    if points.len() < 12 {
        return None;
    }
    let step = triangles.len().div_ceil(FACETS).max(1);
    let facets: Vec<Facet> = triangles
        .iter()
        .step_by(step)
        .map(|&t| {
            let [a, b, c] = shape.corners(t);
            Facet {
                at: mul(add(add(a, b), c), 1.0 / 3.0),
                normal: shape.normals[t as usize],
                area: shape.areas[t as usize],
            }
        })
        .collect();
    let few: Vec<V> = {
        let step = points.len().div_ceil(FACETS).max(1);
        points.iter().step_by(step).copied().collect()
    };
    let curved = candidates(&few, &facets, shape.extent);
    std::iter::once(plane_of(shape, triangles))
        .chain(curved)
        .filter_map(|s| s.refine(&few, shape.extent)?.refine(&points, shape.extent))
        .find(|s| {
            let side = facing(shape, triangles, s);
            triangles.iter().all(|&t| shape.fits(t, s, limits, side))
        })
}

/// Gives free triangles to the curved regions beside them that hold them.
fn spread(
    shape: &Shape,
    regions: &mut [Region],
    left: &mut [bool],
    limits: Limits,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for region in regions {
        let side = facing(shape, &region.triangles, &region.surface);
        let mut next = 0;
        while next < region.triangles.len() {
            for slot in 0..3 {
                let u = shape.mesh.twin(region.triangles[next], slot);
                if left[u as usize] && shape.fits(u, &region.surface, limits, side) {
                    left[u as usize] = false;
                    region.triangles.push(u);
                }
            }
            next += 1;
        }
        dec.charge_work(region.triangles.len() as u64)?;
        region.triangles.sort_unstable();
    }
    Ok(())
}

/// How often a plane is grown anew from all that it reached. In a rough mesh one triangle
/// says little of the plane it is on.
pub(super) const PASSES: [usize; 2] = [2, 12];

/// Every triangle in one region: curved surfaces where the mesh supports them,
/// planes elsewhere.
pub(super) fn segment(
    shape: &Shape,
    limits: Limits,
    noisy: bool,
    passes: usize,
    dec: &mut Decider,
) -> Result<Vec<Region>, Refusal> {
    let pieces = flat_pieces(shape, limits, passes, dec)?;
    let count = pieces.triangles.len();
    let mut free = vec![true; count];
    let mut tried = vec![false; count];
    let mut order: Vec<u32> = (0..count as u32).collect();
    order.sort_by(|&a, &b| {
        pieces.areas[b as usize]
            .total_cmp(&pieces.areas[a as usize])
            .then(a.cmp(&b))
    });
    let mut regions = Vec::new();
    let mut misses = 0;
    for &seed in &order {
        if !free[seed as usize] || tried[seed as usize] {
            continue;
        }
        if misses >= MAX_MISSES {
            break;
        }
        tried[seed as usize] = true;
        // Breadth-first patch over smooth joins.
        let mut patch = vec![seed];
        let mut next = 0;
        while next < patch.len() && patch.len() < 33 {
            for &q in &pieces.smooth[patch[next] as usize] {
                if free[q as usize] && !patch.contains(&q) {
                    patch.push(q);
                }
            }
            next += 1;
        }
        let mut best: Option<Grown> = None;
        for size in [3, 5, 9, 17, 33] {
            if patch.len() < size {
                break;
            }
            let part = &patch[..size];
            let points = vertices(shape, &pieces, part, 200);
            let facets: Vec<Facet> = part
                .iter()
                .map(|&p| {
                    let FittedSurface::Plane { origin, normal } = pieces.planes[p as usize] else {
                        unreachable!("a flat piece has a plane")
                    };
                    Facet {
                        at: origin,
                        normal,
                        area: pieces.areas[p as usize],
                    }
                })
                .collect();
            dec.charge_work(64 * points.len() as u64)?;
            for start in candidates(&points, &facets, shape.extent) {
                let Some(surface) = start.refine(&points, shape.extent) else {
                    continue;
                };
                let Some(grown) = grow(shape, &pieces, &free, seed, surface, limits, dec)? else {
                    continue;
                };
                // Families come simplest first; a later one must cover more.
                if supported(shape, &pieces, &grown, noisy)
                    && best.as_ref().is_none_or(|b| grown.area > b.area * 1.0001)
                {
                    best = Some(grown);
                }
            }
        }
        match best {
            Some(grown) => {
                let mut triangles = Vec::new();
                for &p in &grown.members {
                    free[p as usize] = false;
                    triangles.extend(&pieces.triangles[p as usize]);
                }
                triangles.sort_unstable();
                regions.push(Region::new(triangles, grown.surface));
            }
            // Free-form areas would try every piece; its near neighbours see
            // almost the same patch.
            None if patch.len() >= 33 => {
                misses += usize::from(!pieces.sharp[seed as usize]);
                for &p in &patch[..5] {
                    tried[p as usize] = true;
                }
            }
            None => {}
        }
    }
    // A flat piece can straddle a smooth join when its triangles are thin, so
    // what is left goes to the curved faces beside it triangle by triangle.
    let mut left = vec![false; shape.normals.len()];
    for p in (0..count).filter(|&p| free[p]) {
        for &t in &pieces.triangles[p] {
            left[t as usize] = true;
        }
    }
    merge(shape, &mut regions, limits, dec)?;
    spread(shape, &mut regions, &mut left, limits, dec)?;
    merge(shape, &mut regions, limits, dec)?;
    for p in (0..count).filter(|&p| free[p]) {
        for &t in &pieces.triangles[p] {
            if !left[t as usize] {
                continue;
            }
            left[t as usize] = false;
            let mut triangles = vec![t];
            let mut next = 0;
            while next < triangles.len() {
                for slot in 0..3 {
                    let u = shape.mesh.twin(triangles[next], slot);
                    if left[u as usize] && pieces.of[u as usize] == p as u32 {
                        left[u as usize] = false;
                        triangles.push(u);
                    }
                }
                next += 1;
            }
            triangles.sort_unstable();
            let surface = plane_of(shape, &triangles);
            regions.push(Region::new(triangles, surface));
        }
    }
    regions.sort_by_key(|r| r.triangles[0]);
    Ok(regions)
}
