//! Checks the fitted solid back against the mesh. The segmentation measures
//! from the mesh to each surface; this measures how far the solid's edges leave
//! the mesh between its vertices, and finds faces that pass through others.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Refusal};

use super::apart::{apart, nearest};
use super::flat;
use super::linalg::{V, add, dot, mul, norm, sub};
use super::segment::{Limits, Region, Shape, facing};
use super::solid::{Solid, regions_of};
use crate::mesh::bvh::Bvh;
use crate::mesh::{fast_triangle_distance_sq, outward_box};

/// What [`check`] found.
pub(super) struct Found {
    /// The largest distance between each region's face and the mesh, both ways.
    pub deviations: Vec<f64>,
    /// Regions that cannot keep their surface, with the reason.
    pub lost: BTreeMap<usize, String>,
}

pub(super) fn tree(shape: &Shape) -> Bvh {
    let boxes = (0..shape.normals.len() as u32).map(|t| {
        let [a, b, c] = shape.corners(t);
        outward_box([&a, &b, &c])
    });
    Bvh::new(boxes.collect())
}

struct Check<'a> {
    shape: &'a Shape<'a>,
    regions: &'a [Region],
    of: Vec<u32>,
    /// The regions that meet at each mesh vertex.
    at: Vec<Vec<u32>>,
    facing: Vec<f64>,
    deviations: Vec<f64>,
    most: f64,
}

impl Check<'_> {
    fn touches(&self, vertices: &[u32], region: u32) -> bool {
        vertices
            .iter()
            .any(|&v| self.at[v as usize].contains(&region))
    }

    /// The region whose face lies on the wrong side of `now`, a point of the
    /// solid that stands for the mesh's point `was` in the regions `own`.
    /// Faces that share a corner with `own` there meet it and do not count.
    fn passed(&self, was: V, now: V, own: &[u32], near: &[u32]) -> Option<u32> {
        let mut nearest: BTreeMap<u32, (f64, u32)> = BTreeMap::new();
        for &t in near {
            let [a, b, c] = self.shape.corners(t);
            let d = fast_triangle_distance_sq(was, a, b, c);
            let slot = nearest
                .entry(self.of[t as usize])
                .or_insert((f64::INFINITY, t));
            if d < slot.0 {
                *slot = (d, t);
            }
        }
        for (region, (square, t)) in nearest {
            let vertices = self.shape.mesh.triangles()[t as usize];
            if own.iter().any(|&r| self.touches(&vertices, r)) {
                continue;
            }
            let r = region as usize;
            let (gap, reach) = (square.sqrt(), norm(sub(now, was)) + self.deviations[r]);
            // Between the sampled points a surface moves by about 1/64 more.
            let margin = reach / 16.0 + 1e-9 * self.shape.extent;
            if gap > reach + margin {
                continue;
            }
            let height = dot(
                sub(was, self.shape.corners(t)[0]),
                self.shape.normals[t as usize],
            );
            // Beside the edge of a face there is no telling its sides apart.
            if height.abs() < 0.5 * gap {
                return Some(region);
            }
            let now = self.facing[r] * self.regions[r].surface.distance(now);
            if now * height.signum() <= margin {
                return Some(region);
            }
        }
        None
    }

    /// Triangles outside `own` that a point within `reach` of the box can meet.
    fn near(
        &self,
        tree: &Bvh,
        points: &[V],
        reach: f64,
        own: &[u32],
        vertices: &[u32],
    ) -> Vec<u32> {
        let reach = (reach + self.most) * 1.1 + 1e-9 * self.shape.extent;
        let lo = std::array::from_fn(|i| {
            points.iter().map(|p| p[i]).fold(f64::INFINITY, f64::min) - reach
        });
        let hi = std::array::from_fn(|i| {
            points
                .iter()
                .map(|p| p[i])
                .fold(f64::NEG_INFINITY, f64::max)
                + reach
        });
        let mut near = Vec::new();
        tree.query(&(lo, hi), |t| {
            let region = self.of[t as usize];
            if !own.contains(&region) && !self.touches(vertices, region) {
                near.push(t);
            }
            true
        });
        near
    }

    /// Of the regions in a crossing, the one that left the mesh farthest.
    fn blame(&self, regions: impl IntoIterator<Item = u32>) -> Option<usize> {
        regions
            .into_iter()
            .map(|r| r as usize)
            .filter(|&r| !self.regions[r].facet)
            .max_by(|&a, &b| self.deviations[a].total_cmp(&self.deviations[b]))
    }
}

pub(super) fn check(
    shape: &Shape,
    tree: &Bvh,
    regions: &[Region],
    solid: &Solid,
    limits: Limits,
    dec: &mut Decider,
) -> Result<Found, Refusal> {
    dec.charge_work(shape.normals.len() as u64)?;
    let mut deviations: Vec<f64> = regions.iter().map(|r| apart(shape, tree, r)).collect();
    // How far a region's edges leave the mesh, where that is too far.
    let mut left: BTreeMap<usize, f64> = BTreeMap::new();
    let area = |r: usize| -> f64 {
        let areas = regions[r]
            .triangles
            .iter()
            .map(|&t| shape.areas[t as usize]);
        areas.sum()
    };

    let rims = solid.rims(shape);
    dec.charge_work(rims.len() as u64)?;
    for rim in &rims {
        let sides = rim.sides.map(|r| r as usize);
        let known = deviations[sides[0]].min(deviations[sides[1]]);
        // The point of the mesh's edge is on the mesh, so it bounds the distance.
        if !rim.moved && norm(sub(rim.now, rim.was)) <= known {
            continue;
        }
        let (off, _) = nearest(shape, tree, rim.now, None);
        for r in sides {
            deviations[r] = deviations[r].max(off);
        }
        if off > limits.whole
            && let Some(r) = sides
                .into_iter()
                .filter(|&r| !flat(&regions[r]))
                .min_by(|&a, &b| area(a).total_cmp(&area(b)))
        {
            let most = left.entry(r).or_insert(off);
            *most = most.max(off);
        }
    }
    for (sides, p) in solid.along(shape) {
        dec.charge_work(1)?;
        let sides = sides.map(|r| r as usize);
        let (off, _) = nearest(shape, tree, p, None);
        for r in sides {
            deviations[r] = deviations[r].max(off);
        }
        if off > limits.whole
            && let Some(r) = sides.into_iter().find(|&r| !flat(&regions[r]))
        {
            let most = left.entry(r).or_insert(off);
            *most = most.max(off);
        }
    }
    let mut lost: BTreeMap<usize, String> = left
        .into_iter()
        .map(|(r, off)| {
            let kind = regions[r].surface.kind();
            let why = format!("its {kind} would leave the mesh by {off:.3} mm at its edge");
            (r, why)
        })
        .collect();
    if !lost.is_empty() {
        return Ok(Found { deviations, lost });
    }

    let of = regions_of(shape, regions);
    let mut at = vec![Vec::new(); shape.points.len()];
    for (t, corners) in shape.mesh.triangles().iter().enumerate() {
        for &v in corners {
            let list: &mut Vec<u32> = &mut at[v as usize];
            if !list.contains(&of[t]) {
                list.push(of[t]);
            }
        }
    }
    let most = deviations.iter().copied().fold(0.0, f64::max);
    let check = Check {
        shape,
        regions,
        of,
        at,
        facing: regions
            .iter()
            .map(|r| facing(shape, &r.triangles, &r.surface))
            .collect(),
        deviations,
        most,
    };
    let mut crossed: BTreeSet<(u32, u32)> = BTreeSet::new();
    for (r, region) in regions.iter().enumerate() {
        let id = r as u32;
        if region.facet || check.deviations[r] <= 1e-9 * shape.extent {
            continue;
        }
        'region: for &t in &region.triangles {
            let vertices = shape.mesh.triangles()[t as usize];
            let corners = shape.corners(t);
            let near = check.near(tree, &corners, check.deviations[r], &[id], &vertices);
            dec.charge_work(1 + near.len() as u64)?;
            if near.is_empty() {
                continue;
            }
            for was in shape.grid(t) {
                let off = region.surface.distance(was);
                let now = sub(was, mul(region.surface.gradient(was), off));
                if let Some(other) = check.passed(was, now, &[id], &near) {
                    crossed.insert((id, other));
                    break 'region;
                }
            }
        }
    }
    for rim in &rims {
        let points = [rim.was, rim.now];
        let near = check.near(tree, &points, 0.0, &rim.sides, &rim.ends);
        dec.charge_work(1 + near.len() as u64)?;
        if let Some(other) = check.passed(rim.was, rim.now, &rim.sides, &near) {
            let side = check.blame(rim.sides).map_or(rim.sides[0], |r| r as u32);
            crossed.insert((side, other));
        }
    }
    for (a, b) in crossed {
        let Some(r) = check.blame([a, b]) else {
            continue;
        };
        let other = if r as u32 == a { b } else { a };
        lost.entry(r).or_insert_with(|| {
            format!(
                "its {} would pass through a {} of the same part",
                regions[r].surface.kind(),
                regions[other as usize].surface.kind()
            )
        });
    }
    Ok(Found {
        deviations: check.deviations,
        lost,
    })
}

/// A point of the solid's edge between two mesh vertices.
pub(super) struct Rim {
    /// The regions either side.
    pub sides: [u32; 2],
    /// The mesh vertices either side.
    pub ends: [u32; 2],
    /// The point on the mesh's own edge.
    pub was: V,
    /// The point on the solid's edge beside it.
    pub now: V,
    /// The edge runs along the mesh, not beside the mesh's own edges, so how far
    /// it is from the mesh has to be measured.
    pub moved: bool,
}

/// Points along the segment from `a` to `b`, without its ends.
pub(super) fn between(a: V, b: V) -> impl Iterator<Item = V> {
    (1..8).map(move |k| add(a, mul(sub(b, a), f64::from(k) / 8.0)))
}
