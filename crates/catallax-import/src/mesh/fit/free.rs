//! What the simple faces leave: the areas of a mesh that bend freely.
//!
//! Planes, cylinders, cones, spheres and tori are read first and stay. But in an area
//! that bends freely some of them hold a few rows of the mesh by chance: any two rings of
//! a vase lie on a cone. Those go back to the area. What tells them from real faces is
//! that the mesh runs on from one to the next as it would over one smooth face, and that
//! far fewer spline faces say the same.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use catallax_numbers::{Decider, Refusal};

use super::linalg::{V, add, cross, dot, eigen, mul, norm, perpendicular, solve, sub};
use super::pieces::{Areas, Turns};
use super::segment::{self, Limits, Region, Shape};
use super::surface::FittedSurface;
use super::{faceted_areas, flat};

/// The areas that get spline faces.
#[derive(Clone, Debug, Default)]
pub(super) struct Free {
    /// The regions that give way to them.
    pub gone: BTreeSet<usize>,
    /// Flat regions amid them that are faces of their own.
    pub kept: BTreeSet<usize>,
    pub triangles: Vec<u32>,
    /// Slivers amid them that belong to a flat region that stays, with that region.
    pub back: Vec<(u32, usize)>,
    /// Simple faces were asked about wherever they are.
    pub all: bool,
    /// Planes stayed planes.
    pub planes: bool,
    /// What the solid is held to, where that is less than the tolerance.
    pub within: Option<f64>,
}

/// Fewer triangles than this show no shape of their own.
const FEWEST: usize = 24;

/// So many simple faces for each spline face say that the area is not made of them.
const FOR_ONE: usize = 4;

/// The regions' shares of a mesh and how they meet.
struct Meeting<'a, 'm> {
    shape: &'a Shape<'m>,
    regions: &'a [Region],
    limits: Limits,
    of: Vec<u32>,
}

impl Meeting<'_, '_> {
    fn size(&self, r: usize) -> f64 {
        let own = &self.regions[r].triangles;
        own.iter().map(|&t| self.shape.areas[t as usize]).sum()
    }

    /// The edges of a region: its triangle, the one across and the edge's length.
    fn border(&self, r: usize) -> impl Iterator<Item = (u32, u32, f64)> {
        let own = self.regions[r].triangles.iter();
        own.flat_map(move |&t| {
            let corners = self.shape.corners(t);
            (0..3).filter_map(move |slot| {
                let u = self.shape.mesh.twin(t, slot);
                let long = norm(sub(corners[(slot + 1) % 3], corners[slot]));
                (self.of[u as usize] != r as u32).then_some((t, u, long))
            })
        })
    }

    /// Whether one smooth face could run over the edge between two triangles: it bulges
    /// over flat triangles by about an eighth of their width for a turn of one.
    fn runs_on(&self, t: u32, u: u32, long: f64) -> bool {
        let (n, m) = (
            self.shape.normals[t as usize],
            self.shape.normals[u as usize],
        );
        let turn = dot(n, m);
        let wide = 2.0 * self.shape.areas[t as usize].max(self.shape.areas[u as usize]) / long;
        turn >= self.shape.turn_cos && wide * norm(cross(n, m)) <= 8.0 * self.limits.whole
    }

    fn beside(&self, r: usize) -> Beside {
        const ROWS: usize = 2;
        let mesh = self.shape.mesh.triangles();
        let mut on = BTreeSet::new();
        let mut near: BTreeSet<u32> = BTreeSet::new();
        let (mut smooth, mut border) = (0.0, 0.0);
        for (t, u, long) in self.border(r) {
            border += long;
            if self.runs_on(t, u, long) {
                smooth += long;
                on.insert(self.of[u as usize]);
                let both = mesh[t as usize]
                    .into_iter()
                    .filter(|v| mesh[u as usize].contains(v));
                near.extend(both);
            }
        }
        for _ in 0..ROWS {
            let mut next = near.clone();
            for &t in &self.regions[r].triangles {
                let v = mesh[t as usize];
                if v.iter().any(|v| near.contains(v)) {
                    next.extend(v);
                }
            }
            near = next;
        }
        let own = &self.regions[r].triangles;
        let shallow = own
            .iter()
            .flat_map(|&t| mesh[t as usize])
            .all(|v| near.contains(&v));
        Beside {
            shallow: shallow && !on.is_empty(),
            amid: smooth > 0.5 * border,
            on,
        }
    }
}

/// What one region has about it.
struct Beside {
    /// The regions that it runs on into.
    on: BTreeSet<u32>,
    /// It is only a few rows of the mesh deep from those borders.
    shallow: bool,
    /// Most of its border is such.
    amid: bool,
}

/// How rough the mesh is in some of its triangles, as far as small patches of it tell:
/// the usual miss of a point from the smooth surface through the points about it. None
/// where there are too few points to say.
pub(super) fn roughness(shape: &Shape, triangles: &[u32]) -> Option<f64> {
    rough(shape, triangles, 0.0)
}

/// The same from patches with at least so many triangles for each point. One with no
/// point inside it has about one. Its points lie along a line, and a smooth surface
/// through a line can take up what noise they have.
fn rough(shape: &Shape, triangles: &[u32], least: f64) -> Option<f64> {
    const PATCHES: usize = 200;
    let mesh = shape.mesh.triangles();
    let step = triangles.len().div_ceil(PATCHES).max(1);
    let own: HashSet<u32> = triangles.iter().copied().collect();
    let mut found: Vec<f64> = triangles
        .iter()
        .step_by(step)
        .filter_map(|&start| {
            // Three rows of triangles about it.
            let mut patch = vec![start];
            let mut from = 0;
            for _ in 0..4 {
                let end = patch.len();
                for k in from..end {
                    for slot in 0..3 {
                        let u = shape.mesh.twin(patch[k], slot);
                        if own.contains(&u) && !patch.contains(&u) {
                            patch.push(u);
                        }
                    }
                }
                from = end;
            }
            let near: BTreeSet<u32> = patch.iter().flat_map(|&t| mesh[t as usize]).collect();
            let points: Vec<V> = near.iter().map(|&u| shape.points[u as usize]).collect();
            (patch.len() as f64 >= least * points.len() as f64).then(|| miss(&points))?
        })
        .collect();
    if found.len() < 5 {
        return None;
    }
    found.sort_by(f64::total_cmp);
    Some(found[found.len() / 2])
}

/// The usual miss of points from the best cubic height over their plane.
fn miss(points: &[V]) -> Option<f64> {
    const TERMS: usize = 10;
    if points.len() < TERMS + 4 {
        return None;
    }
    let share = 1.0 / points.len() as f64;
    let middle = points.iter().fold([0.0; 3], |s, p| add(s, mul(*p, share)));
    let mut spread = [[0.0; 3]; 3];
    let mut far: f64 = 0.0;
    for p in points {
        let d = sub(*p, middle);
        far = far.max(norm(d));
        for i in 0..3 {
            for j in 0..3 {
                spread[i][j] += d[i] * d[j];
            }
        }
    }
    let n = eigen(spread)[0].1;
    let e = perpendicular(n);
    let f = cross(n, e);
    let row = |p: V| {
        let d = mul(sub(p, middle), 1.0 / far);
        let (x, y) = (dot(d, e), dot(d, f));
        let (xx, xy, yy) = (x * x, x * y, y * y);
        (
            [1.0, x, y, xx, xy, yy, xx * x, xx * y, x * yy, yy * y],
            dot(d, n),
        )
    };
    let mut m = vec![vec![0.0; TERMS]; TERMS];
    let mut b = vec![0.0; TERMS];
    for &p in points {
        let (row, z) = row(p);
        for i in 0..TERMS {
            b[i] += row[i] * z;
            for j in 0..TERMS {
                m[i][j] += row[i] * row[j];
            }
        }
    }
    for (i, row) in m.iter_mut().enumerate() {
        row[i] += 1e-10;
    }
    let x = solve(m, b)?;
    let square: f64 = points
        .iter()
        .map(|&p| {
            let (row, z) = row(p);
            let fit: f64 = row.iter().zip(&x).map(|(a, b)| a * b).sum();
            (z - fit).powi(2)
        })
        .sum();
    Some(far * (square / (points.len() - TERMS) as f64).sqrt())
}

/// How far a smooth surface through the corners of these triangles usually lies from their
/// middles. One that runs halfway between the two is off by half of it.
pub(super) fn bulge(shape: &Shape, triangles: &[u32]) -> f64 {
    let own: HashSet<u32> = triangles.iter().copied().collect();
    let mut found = Vec::new();
    for &t in triangles {
        let corners = shape.corners(t);
        for slot in 0..3 {
            let u = shape.mesh.twin(t, slot);
            if u < t || !own.contains(&u) {
                continue;
            }
            let (n, m) = (shape.normals[t as usize], shape.normals[u as usize]);
            if dot(n, m) < shape.turn_cos {
                continue;
            }
            let long = norm(sub(corners[(slot + 1) % 3], corners[slot]));
            let wide = (shape.areas[t as usize] + shape.areas[u as usize]) / long;
            found.push(wide * norm(cross(n, m)) / 8.0);
        }
    }
    found.sort_by(f64::total_cmp);
    found.get(found.len() / 2).copied().unwrap_or(0.0)
}

/// Whether the misses of a region run on from corner to corner. Those of a real face are
/// noise, each of its own. A surface that holds an area by chance bends another way than
/// the area does, so its misses change slowly over it.
fn runs_through(shape: &Shape, region: &Region) -> bool {
    let sample = segment::corners_of(shape, &region.triangles);
    let Some(surface) = region.surface.clone().refine(&sample, shape.extent) else {
        return true;
    };
    let mut misses: BTreeMap<u32, f64> = BTreeMap::new();
    let (mut beside, mut sides) = (0.0, 0.0);
    for &t in &region.triangles {
        let v = shape.mesh.triangles()[t as usize];
        let d = v.map(|v| {
            *misses
                .entry(v)
                .or_insert_with(|| surface.distance(shape.points[v as usize]))
        });
        for i in 0..3 {
            beside += d[i] * d[(i + 1) % 3];
            sides += 1.0;
        }
    }
    let count = misses.len() as f64;
    let square = misses.values().map(|d| d * d).sum::<f64>() / count;
    let far = region
        .triangles
        .iter()
        .flat_map(|&t| shape.corners(t))
        .flatten()
        .fold(shape.extent, |m, x| m.max(x.abs()));
    // What is left below this is how the numbers were rounded.
    if count < 12.0 || square.sqrt() <= 1e-7 * far {
        return false;
    }
    beside / sides > square * (0.15 + 2.0 / f64::sqrt(sides))
}

/// Whether triangles miss a surface by more than the mesh is rough there.
fn off(shape: &Shape, triangles: &[u32], surface: &FittedSurface) -> bool {
    let mut ids: Vec<u32> = triangles
        .iter()
        .flat_map(|&t| shape.mesh.triangles()[t as usize])
        .collect();
    ids.sort_unstable();
    ids.dedup();
    let square: f64 = ids
        .iter()
        .map(|&v| surface.distance(shape.points[v as usize]).powi(2))
        .sum();
    let usual = (square / ids.len() as f64).sqrt();
    usual > 1e-6 * shape.extent
        && rough(
            shape,
            triangles,
            if matches!(surface, FittedSurface::Plane { .. }) {
                1.2
            } else {
                0.0
            },
        )
        .is_some_and(|rough| usual > 2.0 * rough + 1e-6 * shape.extent)
}

/// Whether the mesh shows nothing that a region's simple surface says and its neighbours
/// do not: it holds the region by chance.
pub(super) fn by_chance(shape: &Shape, regions: &[Region], r: usize, limits: Limits) -> bool {
    let of = super::solid::regions_of(shape, regions);
    let meeting = Meeting {
        shape,
        regions,
        limits,
        of,
    };
    segment::by_chance(shape, &regions[r], limits)
        || meeting.beside(r).shallow
        || runs_through(shape, &regions[r])
        || off(shape, &regions[r].triangles, &regions[r].surface)
}

/// Finds the areas that bend freely among the regions of a reading. With `all` every curved
/// region is asked whether it is there by chance, else only those beside such an area. With
/// `planes` a plane of more than one triangle that the reading found stays one, however
/// small.
pub(super) fn areas(
    shape: &Shape,
    regions: &[Region],
    limits: Limits,
    (all, planes): (bool, bool),
    dec: &mut Decider,
) -> Result<Free, Refusal> {
    dec.charge_work(shape.normals.len() as u64 / 4 + 1)?;
    let of = super::solid::regions_of(shape, regions);
    let meeting = Meeting {
        shape,
        regions,
        limits,
        of,
    };
    let (mut gone, mut kept) = (BTreeSet::new(), BTreeSet::new());
    for area in faceted_areas(shape, regions) {
        let whole: f64 = area.iter().map(|&r| meeting.size(r)).sum();
        // A flat face that the area runs out into is a face of its own.
        let usual = (25.0 * whole / area.len() as f64).max(0.003 * whole);
        for r in area {
            if meeting.size(r) <= usual
                || segment::by_chance(shape, &regions[r], limits)
                || meeting.beside(r).shallow
            {
                gone.insert(r);
            } else {
                kept.insert(r);
            }
        }
    }
    let loose: f64 = gone.iter().map(|&r| meeting.size(r)).sum();
    let chance = |r: usize| {
        segment::by_chance(shape, &regions[r], limits)
            || runs_through(shape, &regions[r])
            || off(shape, &regions[r].triangles, &regions[r].surface)
    };
    // A height this small says nothing of the way a triangle faces.
    let sliver = |r: usize| {
        flat(&regions[r])
            && regions[r].triangles.iter().all(|&t| {
                let [a, b, c] = shape.corners(t);
                let long = norm(sub(b, a)).max(norm(sub(c, b))).max(norm(sub(a, c)));
                shape.areas[t as usize]
                    <= (0.1 * limits.whole).max(limits.vertex).min(0.1 * long) * long
            })
    };
    if all {
        for (r, region) in regions.iter().enumerate().filter(|(_, r)| !flat(r)) {
            dec.charge_work(4 * region.triangles.len() as u64 + 64)?;
            if chance(r) {
                gone.insert(r);
            }
        }
    }
    let loose = loose.max(gone.iter().map(|&r| meeting.size(r)).sum());
    let usual = {
        let size: f64 = gone.iter().map(|&r| meeting.size(r)).sum();
        (25.0 * size / gone.len().max(1) as f64).max(0.003 * size)
    };
    // Curved regions that run on into a free area, or into each other.
    let mut chains: BTreeMap<usize, BTreeSet<u32>> = BTreeMap::new();
    let mut asked: BTreeSet<usize> = BTreeSet::new();
    for (r, region) in regions.iter().enumerate() {
        if flat(region) {
            continue;
        }
        dec.charge_work(region.triangles.len() as u64 / 4 + 1)?;
        let beside = meeting.beside(r);
        if beside.shallow {
            if all && beside.amid {
                gone.insert(r);
            }
            chains.insert(r, beside.on);
        }
    }
    let mut open: Vec<usize> = gone.iter().copied().collect();
    while let Some(r) = open.pop() {
        let beside: BTreeSet<u32> = meeting
            .border(r)
            .filter(|&(t, u, _)| {
                dot(shape.normals[t as usize], shape.normals[u as usize]) >= shape.turn_cos
                    || sliver(meeting.of[u as usize] as usize)
            })
            .map(|(_, u, _)| meeting.of[u as usize])
            .collect();
        for q in beside {
            let q = q as usize;
            if gone.contains(&q) || kept.contains(&q) || !asked.insert(q) {
                continue;
            }
            dec.charge_work(4 * regions[q].triangles.len() as u64 + 64)?;
            let small = if flat(&regions[q]) {
                // One triangle says no more than a flat facet does.
                (!planes || regions[q].triangles.len() == 1) && meeting.size(q) <= usual
            } else {
                chains.contains_key(&q) && meeting.size(q) <= 0.02 * loose
            };
            if small || !all && !flat(&regions[q]) && chance(q) {
                gone.insert(q);
                open.push(q);
            }
        }
    }
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    let mut turns = None;
    for &start in chains.keys() {
        if gone.contains(&start) || !seen.insert(start) {
            continue;
        }
        let mut chain = vec![start];
        let mut next = 0;
        while next < chain.len() {
            for &q in &chains[&chain[next]] {
                let q = q as usize;
                if chains.contains_key(&q) && !gone.contains(&q) && seen.insert(q) {
                    chain.push(q);
                }
            }
            next += 1;
        }
        if chain.len() < FOR_ONE {
            continue;
        }
        let triangles: Vec<u32> = chain
            .iter()
            .flat_map(|&r| regions[r].triangles.iter().copied())
            .collect();
        dec.charge_work(shape.normals.len() as u64)?;
        let turns = turns.get_or_insert_with(|| Turns::new(shape, limits.whole));
        let areas = Areas::new(shape, turns, triangles.into_iter());
        let mut count = 0;
        for members in areas.whole() {
            let pieces = areas.cut(&members, dec)?.len();
            count += if pieces == 0 { chain.len() } else { pieces };
        }
        if chain.len() >= FOR_ONE * count {
            gone.extend(chain);
        }
    }
    // A handful of triangles says too little of what lies between their corners.
    let triangles: Vec<u32> = gone
        .iter()
        .flat_map(|&r| regions[r].triangles.iter().copied())
        .collect();
    if triangles.is_empty() {
        return Ok(Free {
            all,
            planes,
            ..Free::default()
        });
    }
    let mut left: HashSet<u32> = HashSet::new();
    let inside: HashSet<u32> = triangles.iter().copied().collect();
    let mut seen: HashSet<u32> = HashSet::new();
    for &start in &triangles {
        if !seen.insert(start) {
            continue;
        }
        let mut members = vec![start];
        let mut next = 0;
        while next < members.len() {
            for slot in 0..3 {
                let u = shape.mesh.twin(members[next], slot);
                if inside.contains(&u) && seen.insert(u) {
                    members.push(u);
                }
            }
            next += 1;
        }
        if members.len() < if all { FEWEST / 6 } else { FEWEST } {
            left.extend(members);
        }
    }
    gone.retain(|&r| !left.contains(&regions[r].triangles[0]));
    let mut triangles: Vec<u32> = gone
        .iter()
        .flat_map(|&r| regions[r].triangles.iter().copied())
        .collect();
    triangles.sort_unstable();
    let back = if all {
        slivers(&meeting, &gone, &triangles)
    } else {
        Vec::new()
    };
    let given: HashSet<u32> = back.iter().map(|&(t, _)| t).collect();
    triangles.retain(|t| !given.contains(t));
    Ok(Free {
        gone,
        kept,
        triangles,
        back,
        all,
        planes,
        within: None,
    })
}

/// The slivers of the free areas that lie on a flat face beside them. Noise turns a thin
/// triangle any way, so a few along the border of a face are not read as part of it. They
/// face another way than the area they are left to. A curved face would take some of what
/// runs on from it smoothly too.
fn slivers(meeting: &Meeting, gone: &BTreeSet<usize>, free: &[u32]) -> Vec<(u32, usize)> {
    let (shape, limits) = (meeting.shape, meeting.limits);
    let mut left: HashSet<u32> = free
        .iter()
        .copied()
        .filter(|&t| shape.thin(t, limits.vertex))
        .collect();
    let mut out = Vec::new();
    for (r, region) in meeting.regions.iter().enumerate() {
        if region.facet || !flat(region) || gone.contains(&r) || region.triangles.len() < FEWEST {
            continue;
        }
        let surface = &region.surface;
        let facing = |t: u32| {
            let [a, b, c] = shape.corners(t);
            let middle = mul(add(add(a, b), c), 1.0 / 3.0);
            dot(shape.normals[t as usize], surface.gradient(middle))
        };
        let size = |&t: &u32| shape.areas[t as usize] * facing(t);
        let side = region.triangles.iter().map(size).sum::<f64>().signum();
        let mut open = region.triangles.clone();
        while let Some(t) = open.pop() {
            for slot in 0..3 {
                let u = shape.mesh.twin(t, slot);
                if left.contains(&u)
                    && side * facing(u) > 0.5
                    && shape.fits(u, surface, limits, side)
                {
                    left.remove(&u);
                    out.push((u, r));
                    open.push(u);
                }
            }
        }
    }
    out
}

/// A simple face that holds all of these triangles as well as the mesh is rough.
pub(super) fn single(shape: &Shape, triangles: &[u32], limits: Limits) -> Option<Region> {
    let surface = segment::single(shape, triangles, limits)?;
    (!off(shape, triangles, &surface)).then(|| Region::new(triangles.to_vec(), surface))
}
