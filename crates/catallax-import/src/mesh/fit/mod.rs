//! Fits planes, cylinders, cones, spheres and tori to a closed mesh, so an
//! imported mesh gets faces that can be measured, rounded and cut.
//!
//! [`fit_solid`] splits the mesh into regions on one surface each, works out
//! where neighbouring surfaces meet, and writes the result as a STEP solid.
//! The existing STEP admission then checks that solid as it checks any file,
//! so nothing here is a proof and no fitted face skips a check. A region that
//! fits no surface stays as flat facets and is reported with the reason.
//!
//! One tolerance covers the distance both ways: a face replaces its triangles
//! only while a grid of points on each of them lies within it, and while the
//! edges it gets stay as close to the mesh between the mesh's own vertices.

mod back;
mod curves;
mod linalg;
mod segment;
mod snap;
mod solid;
mod surface;

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::Pose;

use super::ClosedMesh;
use crate::step_text::admit;
use crate::tolerant::opened::OpenedStep;
use segment::{Limits, Region, Shape};
pub use surface::FittedSurface;

/// The most faces a fitted solid may have, fitted ones and flat facets
/// together. Checking a solid compares its faces pair by pair, and a mesh with
/// more is better kept whole.
pub const MAX_FACES: usize = 2_000;

/// How a mesh may be fitted.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FitOptions {
    /// The farthest the mesh and the faces that replace it may lie apart,
    /// measured both ways, in millimetres.
    pub tolerance_mm: f64,
    /// The largest turn between neighbouring facets of one curved face, in
    /// degrees. A coarser polygon is taken as meant.
    pub max_turn_deg: f64,
}

impl Default for FitOptions {
    fn default() -> Self {
        Self {
            tolerance_mm: 0.05,
            max_turn_deg: 31.0,
        }
    }
}

/// One face of the fitted solid.
#[derive(Clone, Debug)]
pub struct FittedFace {
    /// Its key in the imported solid: the `key` of its `imported` origin.
    pub key: String,
    /// Its surface, before [`FittedSolid::pose`].
    pub surface: FittedSurface,
    /// The mesh triangles it replaces.
    pub triangles: Vec<u32>,
    /// The largest distance found between the face and the mesh, both ways.
    pub deviation_mm: f64,
    /// Whether it is one of the flat facets of an area no surface fits.
    pub facet: bool,
}

/// An area that kept its flat facets.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Unfitted {
    /// Why, in plain words.
    pub reason: String,
    /// The mesh triangles in it.
    pub triangles: Vec<u32>,
}

/// A closed mesh with fitted faces.
#[derive(Debug)]
pub struct FittedSolid {
    /// The solid as a STEP file in millimetres, for an `import_step` step.
    pub step: Vec<u8>,
    /// Its SHA-256.
    pub sha256: String,
    /// Puts the solid back where the mesh is. A part that is turned in its file
    /// is fitted square to its own faces, and the turn is kept here for the
    /// import step, which applies it exactly.
    pub pose: Pose,
    /// The checked opening of `step`; every body in it is a solid.
    pub opened: OpenedStep,
    /// Whether an `import_step` step takes it, so that features can follow. It
    /// is set for one exact solid only; `catallax_app::scene` asks the importer
    /// about the others.
    pub takes_features: bool,
    /// Every face, in the file's order.
    pub faces: Vec<FittedFace>,
    /// The areas that kept flat facets.
    pub unfitted: Vec<Unfitted>,
    /// The largest distance found between the mesh and the solid: from a grid of
    /// points on every triangle to the solid, and from points along every edge
    /// of the solid to the mesh.
    pub deviation_mm: f64,
}

fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

/// Exactly flat pieces of a region that lost its surface.
fn flatten(shape: &Shape, triangles: &[u32], dec: &mut Decider) -> Result<Vec<Region>, Refusal> {
    let mut left: BTreeSet<u32> = triangles.iter().copied().collect();
    let mut out = Vec::new();
    while let Some(seed) = left.pop_first() {
        let mut members = vec![seed];
        let mut next = 0;
        while next < members.len() {
            for slot in 0..3 {
                let u = shape.mesh.twin(members[next], slot);
                if left.contains(&u) && shape.mesh.coplanar_across(members[next], slot, dec)? {
                    left.remove(&u);
                    members.push(u);
                }
            }
            next += 1;
        }
        members.sort_unstable();
        let largest = members
            .iter()
            .copied()
            .max_by(|&a, &b| shape.areas[a as usize].total_cmp(&shape.areas[b as usize]))
            .expect("a piece has a triangle");
        out.push(Region {
            surface: FittedSurface::Plane {
                origin: shape.corners(largest)[0],
                normal: shape.normals[largest as usize],
            },
            triangles: members,
            facet: true,
        });
    }
    Ok(out)
}

/// Areas of three or more flat regions that turn gently into each other: a
/// curved area that no surface fits. A chamfer or a coarse polygon is not one.
fn faceted_areas(shape: &Shape, regions: &[Region]) -> Vec<Vec<usize>> {
    let mut of = vec![0usize; shape.normals.len()];
    for (r, region) in regions.iter().enumerate() {
        for &t in &region.triangles {
            of[t as usize] = r;
        }
    }
    let normal = |r: usize| match regions[r].surface {
        FittedSurface::Plane { normal, .. } => Some(normal),
        _ => None,
    };
    let mut seen = vec![false; regions.len()];
    let mut areas = Vec::new();
    for start in 0..regions.len() {
        if seen[start] || !flat(&regions[start]) {
            continue;
        }
        seen[start] = true;
        let mut members = vec![start];
        let mut next = 0;
        while next < members.len() {
            let r = members[next];
            next += 1;
            for &t in &regions[r].triangles {
                for slot in 0..3 {
                    let q = of[shape.mesh.twin(t, slot) as usize];
                    if !seen[q]
                        && let (Some(a), Some(b)) = (normal(r), normal(q))
                        && linalg::dot(a, b) >= shape.turn_cos
                    {
                        seen[q] = true;
                        members.push(q);
                    }
                }
            }
        }
        if members.len() >= 3 {
            areas.push(members);
        }
    }
    areas
}

/// Fits faces to `mesh` and opens the result as a checked solid.
///
/// Refuses with `mesh-fit.tolerance` for a tolerance that is not positive,
/// `mesh-fit.no-curved-face` when only flat faces fit, in which case the plain
/// mesh import already gives the exact solid, `mesh-fit.free-form` when the
/// solid would have more than [`MAX_FACES`] faces, and `mesh-fit.not-solid` when
/// the fitted faces do not pass the checks. A deadline or a work allowance that
/// ends first refuses with the `numbers` code.
pub fn fit_solid(
    mesh: &ClosedMesh,
    options: &FitOptions,
    dec: &mut Decider,
) -> Result<FittedSolid, Refusal> {
    let tolerance = options.tolerance_mm;
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(refuse(
            "mesh-fit.tolerance",
            "the fitting tolerance must be a positive length",
        ));
    }
    let turn = options.max_turn_deg.clamp(1.0, 60.0).to_radians();
    let Some(shape) = Shape::new(mesh, turn) else {
        return Err(refuse("mesh-fit.no-curved-face", "the mesh is empty"));
    };
    let reach = shape
        .points
        .iter()
        .flatten()
        .fold(shape.extent, |m, x| m.max(x.abs()));
    // First read the mesh as written from a modelled part, whose vertices lie
    // on its surfaces to binary32. Only a mesh that fits badly that way is
    // read as noisy.
    let fine = Limits {
        vertex: (5e-7 * reach).min(tolerance / 2.0),
        whole: tolerance,
    };
    let coarse = Limits {
        vertex: tolerance / 2.0,
        whole: tolerance,
    };
    let whole: f64 = shape.areas.iter().sum();
    let mut readings = Vec::new();
    for (limits, noisy) in [(fine, false), (coarse, true)] {
        let regions = segment::segment(&shape, limits, noisy, dec)?;
        let loose: f64 = faceted_areas(&shape, &regions)
            .iter()
            .flatten()
            .flat_map(|&r| &regions[r].triangles)
            .map(|&t| shape.areas[t as usize])
            .sum();
        if !regions.iter().all(flat) {
            readings.push((loose, limits, noisy, regions));
        }
        if loose <= 0.05 * whole {
            break;
        }
    }
    readings.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut last = None;
    for (_, limits, noisy, regions) in readings {
        if let Some(refusal) = too_many(&regions) {
            last = last.or(Some(refusal));
            continue;
        }
        // A part turned in its file is fitted square to its own faces, so its
        // numbers come out round, and the turn goes into the pose.
        let solved = match own_frame(&shape, &regions, limits) {
            Some((pose, rows)) => {
                let turned = shape.turned(rows);
                let regions = segment::segment(&turned, limits, noisy, dec)?;
                assemble(&turned, regions, pose, limits, dec)?
            }
            None => assemble(&shape, regions, Pose::identity(), limits, dec)?,
        };
        match solved {
            Ok(solid) => return Ok(solid),
            Err(refusal) => last = last.or(Some(refusal)),
        }
    }
    Err(last.unwrap_or_else(|| {
        refuse(
            "mesh-fit.no-curved-face",
            format!("no cylinder, cone, sphere or torus fits the mesh within {tolerance} mm"),
        )
    }))
}

/// The turn that squares the part to its two main directions, unless it is
/// square to the coordinate axes already: the pose that puts the squared part
/// back, and the rows that square it.
fn own_frame(shape: &Shape, regions: &[Region], limits: Limits) -> Option<(Pose, [[f64; 3]; 3])> {
    use linalg::{cross, dot, mul, norm, perpendicular, sub, unit};
    let angle = 8.0 * limits.vertex / shape.extent;
    let mut found: Vec<([f64; 3], f64)> = Vec::new();
    for region in regions {
        let d = match region.surface {
            FittedSurface::Plane { normal, .. } => normal,
            s => match s.axis() {
                Some((_, axis)) => axis,
                None => continue,
            },
        };
        let area: f64 = region
            .triangles
            .iter()
            .map(|&t| shape.areas[t as usize])
            .sum();
        match found.iter_mut().find(|(k, _)| norm(cross(*k, d)) < 1e-4) {
            Some((_, sum)) => *sum += area,
            None => found.push((d, area)),
        }
    }
    found.sort_by(|a, b| b.1.total_cmp(&a.1));
    let square = |d: [f64; 3]| {
        (0..3).any(|i| {
            let mut e = [0.0; 3];
            e[i] = d[i].signum();
            norm(sub(d, e)) <= angle
        })
    };
    let main = found.first()?.0;
    let across: Vec<[f64; 3]> = found
        .iter()
        .map(|(d, _)| *d)
        .filter(|&d| dot(d, main).abs() < 1e-4)
        .collect();
    if square(main) && (across.is_empty() || across.iter().any(|&d| square(d))) {
        return None;
    }
    let second = across.first().copied().unwrap_or(perpendicular(main));
    let x = unit(sub(second, mul(main, dot(second, main))))?;
    let columns = [x, cross(main, x), main];
    let m = |i: usize, j: usize| columns[j][i];
    // The quaternion of the turn, from its largest component.
    let squares = [
        1.0 + m(0, 0) + m(1, 1) + m(2, 2),
        1.0 + m(0, 0) - m(1, 1) - m(2, 2),
        1.0 - m(0, 0) + m(1, 1) - m(2, 2),
        1.0 - m(0, 0) - m(1, 1) + m(2, 2),
    ];
    let k = (0..4).max_by(|&a, &b| squares[a].total_cmp(&squares[b]))?;
    let (a, b, c) = (m(2, 1) - m(1, 2), m(0, 2) - m(2, 0), m(1, 0) - m(0, 1));
    let (d, e, f) = (m(1, 0) + m(0, 1), m(0, 2) + m(2, 0), m(2, 1) + m(1, 2));
    let raw = match k {
        0 => [squares[0], a, b, c],
        1 => [a, squares[1], d, e],
        2 => [b, d, squares[2], f],
        _ => [c, e, f, squares[3]],
    };
    let rounded = raw.map(|x| format!("{:.12}", x / squares[k]));
    let q = rounded
        .each_ref()
        .map(|s| s.parse::<f64>().expect("a decimal"));
    let n: f64 = q.iter().map(|x| x * x).sum();
    let [w, x, y, z] = q;
    let turn = [
        [
            (w * w + x * x - y * y - z * z) / n,
            2.0 * (x * y + w * z) / n,
            2.0 * (x * z - w * y) / n,
        ],
        [
            2.0 * (x * y - w * z) / n,
            (w * w - x * x + y * y - z * z) / n,
            2.0 * (y * z + w * x) / n,
        ],
        [
            2.0 * (x * z + w * y) / n,
            2.0 * (y * z - w * x) / n,
            (w * w - x * x - y * y + z * z) / n,
        ],
    ];
    let pose = Pose {
        rotation: rounded.map(|s| Rational::parse(&s).expect("a decimal").into()),
        ..Pose::identity()
    };
    Some((pose, turn))
}

fn deviation(shape: &Shape, region: &Region) -> f64 {
    region
        .triangles
        .iter()
        .map(|&t| shape.triangle_deviation(t, &region.surface))
        .fold(0.0, f64::max)
}

fn flat(r: &Region) -> bool {
    matches!(r.surface, FittedSurface::Plane { .. })
}

fn too_many(regions: &[Region]) -> Option<Refusal> {
    let count = regions.len();
    (count > MAX_FACES).then(|| {
        refuse(
            "mesh-fit.free-form",
            format!(
                "it would have {count} faces, more than the {MAX_FACES} a fitted solid may have"
            ),
        )
    })
}

/// Takes a region's surface away and keeps its flat facets.
fn give_up(
    shape: &Shape,
    regions: &mut Vec<Region>,
    unfitted: &mut Vec<Unfitted>,
    (r, reason): (usize, String),
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let region = regions.remove(r);
    regions.extend(flatten(shape, &region.triangles, dec)?);
    unfitted.push(Unfitted {
        reason,
        triangles: region.triangles,
    });
    Ok(())
}

fn assemble(
    shape: &Shape,
    mut regions: Vec<Region>,
    pose: Pose,
    limits: Limits,
    dec: &mut Decider,
) -> Result<Result<FittedSolid, Refusal>, Refusal> {
    let mut unfitted: Vec<Unfitted> = Vec::new();
    let mut facets = Vec::new();
    let mut gone = vec![false; regions.len()];
    for area in faceted_areas(shape, &regions) {
        let mut triangles = Vec::new();
        for r in area {
            gone[r] = true;
            triangles.extend(&regions[r].triangles);
        }
        triangles.sort_unstable();
        facets.extend(flatten(shape, &triangles, dec)?);
        unfitted.push(Unfitted {
            reason: format!(
                "no plane, cylinder, cone, sphere or torus fits it within {} mm",
                limits.whole
            ),
            triangles,
        });
    }
    let mut index = 0;
    regions.retain(|_| {
        index += 1;
        !gone[index - 1]
    });
    regions.extend(facets);
    regions.sort_by_key(|r| r.triangles[0]);
    if let Some(refusal) = too_many(&regions) {
        return Ok(Err(refusal));
    }
    // Settling compares every region with the directions known so far.
    dec.charge_work((shape.normals.len() + regions.len().pow(2) / 64) as u64)?;
    snap::settle(shape, &mut regions, limits);
    let mut corners: BTreeSet<u32> = BTreeSet::new();
    let free_form = unfitted.len();
    let tree = back::tree(shape);
    // Settling may not cost the stated tolerance.
    for r in (0..regions.len()).rev() {
        let region = &regions[r];
        dec.charge_work(region.triangles.len() as u64)?;
        if !region.facet && deviation(shape, region) > limits.whole {
            let reason = format!("its {} is too far from the mesh", region.surface.kind());
            give_up(shape, &mut regions, &mut unfitted, (r, reason), dec)?;
        }
    }
    regions.sort_by_key(|r| r.triangles[0]);
    loop {
        dec.charge_work(shape.normals.len() as u64)?;
        if regions.iter().all(flat) {
            // Say what took the last curved faces.
            let why = unfitted[free_form..].last().map_or(
                "no curved face meets its neighbours where the mesh does",
                |u| u.reason.as_str(),
            );
            return Ok(Err(refuse("mesh-fit.no-curved-face", why)));
        }
        if let Some(refusal) = too_many(&regions) {
            return Ok(Err(refusal));
        }
        let topology = solid::topology(shape, &regions, &corners);
        let solid = match solid::build(shape, &regions, topology, limits, dec)? {
            Ok(solid) => solid,
            Err(problems) => {
                // Of two curved faces that do not meet, the smaller goes back
                // to facets.
                let area = |r: u32| -> f64 {
                    let region = &regions[r as usize];
                    region
                        .triangles
                        .iter()
                        .map(|&t| shape.areas[t as usize])
                        .sum()
                };
                let mut lost = BTreeMap::new();
                for problem in problems {
                    corners.extend(problem.corners);
                    let curved: Vec<u32> = problem
                        .regions
                        .into_iter()
                        .filter(|&r| !flat(&regions[r as usize]))
                        .collect();
                    if curved.iter().any(|&r| lost.contains_key(&(r as usize))) {
                        continue;
                    }
                    if let Some(r) = curved
                        .into_iter()
                        .min_by(|&a, &b| area(a).total_cmp(&area(b)))
                    {
                        lost.insert(r as usize, problem.reason);
                    }
                }
                for (r, reason) in lost.into_iter().rev() {
                    give_up(shape, &mut regions, &mut unfitted, (r, reason), dec)?;
                }
                regions.sort_by_key(|r| r.triangles[0]);
                continue;
            }
        };
        let back = back::check(shape, &tree, &regions, &solid, limits, dec)?;
        if !back.lost.is_empty() {
            for lost in back.lost.into_iter().rev() {
                give_up(shape, &mut regions, &mut unfitted, lost, dec)?;
            }
            regions.sort_by_key(|r| r.triangles[0]);
            continue;
        }
        let (step, keys) = solid.step(shape);
        let admitted = match admit(&step, dec)? {
            Ok(admitted) => admitted,
            Err(why) => return Ok(Err(refuse("mesh-fit.not-solid", why))),
        };
        let mut largest = solid.edge_deviation;
        let mut faces = Vec::new();
        for (r, region) in regions.iter().enumerate() {
            let worst = back.deviations[r];
            largest = largest.max(worst);
            faces.push(FittedFace {
                key: keys[r].clone(),
                surface: region.surface,
                triangles: region.triangles.clone(),
                deviation_mm: worst,
                facet: region.facet,
            });
        }
        return Ok(Ok(FittedSolid {
            step,
            sha256: admitted.sha256,
            pose,
            opened: admitted.opened,
            takes_features: admitted.takes_features,
            faces,
            unfitted,
            deviation_mm: largest,
        }));
    }
}
