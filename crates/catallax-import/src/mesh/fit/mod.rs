//! Fits planes, cylinders, cones, spheres and tori to a closed mesh, and spline
//! faces to the smooth areas that none of them fits, so an imported mesh gets faces
//! that can be measured, rounded and cut.
//!
//! [`fit_solid`] splits the mesh into regions on one surface each, works out
//! where neighbouring surfaces meet, and writes the result as a STEP solid.
//! The existing STEP admission then checks that solid as it checks any file,
//! so nothing here is a proof and no fitted face skips a check. A region that
//! no surface follows stays as flat facets and is reported with the reason.
//!
//! One tolerance covers the distance both ways: a face replaces its triangles
//! only while a grid of points on each of them lies within it, and while the
//! edges it gets stay as close to the mesh between the mesh's own vertices.

mod apart;
mod back;
mod curves;
mod free;
mod linalg;
mod patch;
mod pieces;
mod seams;
mod segment;
mod snap;
mod solid;
mod surface;

use std::collections::{BTreeMap, BTreeSet, HashMap};

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::Pose;

use super::ClosedMesh;
use super::bvh::Bvh;
use crate::step_text::admit;
use crate::tolerant::edit::weigh_opened;
use crate::tolerant::opened::OpenedStep;
use apart::apart;
use free::Free;
pub use patch::FreeFormSurface;
use pieces::{Areas, Turns};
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
    /// Whether areas that no plane, cylinder, cone, sphere or torus fits become
    /// spline faces. Otherwise they stay flat.
    pub free_form: bool,
}

impl Default for FitOptions {
    fn default() -> Self {
        Self {
            tolerance_mm: 0.05,
            max_turn_deg: 31.0,
            free_form: true,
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

/// Whether a triangle lies on another's plane. Coplanar ones of the mesh may not once its
/// noise is taken out.
fn level(shape: &Shape, seed: u32, t: u32) -> bool {
    let (from, normal) = (shape.corners(seed)[0], shape.normals[seed as usize]);
    let off = |p: [f64; 3]| linalg::dot(linalg::sub(p, from), normal).abs();
    shape
        .corners(t)
        .into_iter()
        .all(|p| off(p) <= 1e-6 * shape.extent)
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
                if left.contains(&u)
                    && shape.mesh.coplanar_across(members[next], slot, dec)?
                    && level(shape, seed, u)
                {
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
        let surface = FittedSurface::Plane {
            origin: shape.corners(largest)[0],
            normal: shape.normals[largest as usize],
        };
        out.push(Region {
            facet: true,
            ..Region::new(members, surface)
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
///
/// The mesh is read for planes, cylinders, cones, spheres and tori first. Only what that
/// leaves flat gets spline faces.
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
        let regions = segment::segment(&shape, limits, noisy, segment::PASSES[0], dec)?;
        let loose: Vec<u32> = faceted_areas(&shape, &regions)
            .into_iter()
            .flatten()
            .flat_map(|r| regions[r].triangles.iter().copied())
            .collect();
        let size: f64 = loose.iter().map(|&t| shape.areas[t as usize]).sum();
        readings.push(Reading {
            limits,
            noisy,
            regions,
            loose,
            size,
            tried: false,
        });
        if size <= 0.05 * whole {
            break;
        }
    }
    let mut last = None;
    let found = |r: &Reading| r.size <= 0.05 * whole;
    // One triangle read as a plane says no more than a flat facet does.
    let simple = |solid: &FittedSolid| -> f64 {
        let faces = solid.faces.iter().filter(|f| !f.facet);
        faces
            .filter(|f| !matches!(f.surface, FittedSurface::FreeForm(_)))
            .filter(|f| !matches!(f.surface, FittedSurface::Plane { .. }) || f.triangles.len() > 1)
            .flat_map(|f| &f.triangles)
            .map(|&t| shape.areas[t as usize])
            .sum()
    };
    // Where a smooth surface would bulge farther from the flat triangles than is allowed,
    // even halfway between them and their corners.
    let far_off = |free: &Free| {
        let within = free.within.unwrap_or(tolerance).min(tolerance);
        free::bulge(&shape, &free.triangles) > 2.0 * within
    };
    // A solid with spline faces may add to one of simple faces alone. It takes nothing that
    // those say, and its spline faces lie within half of the tolerance. The mesh is off the
    // real part too, by up to about as much, and both together stay within what was asked.
    let half = 0.5 * tolerance;
    let beside = |plain: &FittedSolid| plain.deviation_mm.max(half);
    let adds = |smooth: &FittedSolid, plain: &FittedSolid| {
        let mut splines = smooth
            .faces
            .iter()
            .filter(|f| matches!(f.surface, FittedSurface::FreeForm(_)))
            .peekable();
        simple(smooth) >= simple(plain) * (1.0 - 1e-9)
            && smooth.deviation_mm <= beside(plain)
            && splines.peek().is_some()
            && splines.all(|f| f.deviation_mm <= half)
    };
    // The solid of simple faces alone, where they say nearly all of the mesh. Spline faces
    // may add to them and not take from them.
    let mut plain = None;
    if let Some(reading) = readings
        .last_mut()
        .filter(|r| options.free_form && found(r))
    {
        let how = (reading.limits, reading.noisy);
        let free = free::areas(
            &shape,
            &reading.regions,
            reading.limits,
            (false, false),
            dec,
        )?;
        let none = free.triangles.is_empty();
        let given: f64 = free
            .triangles
            .iter()
            .map(|&t| shape.areas[t as usize])
            .sum();
        // Where much of it bends freely after all, the simple faces alone come last.
        let mut hopeless = false;
        if given <= 0.05 * whole && !reading.regions.iter().all(flat) {
            reading.tried = true;
            match placed(&shape, reading.regions.clone(), None, how, dec)? {
                Ok(solid) => plain = Some(solid),
                Err(unfit) => {
                    // So many faces are left where simple ones gave way, not where it
                    // bends freely.
                    hopeless = unfit.faces > MAX_FACES + free.triangles.len();
                    last = Some(unfit.refusal);
                }
            }
        }
        let mut free = if plain.is_some() && !none {
            free::areas(&shape, &reading.regions, reading.limits, (false, true), dec)?
        } else {
            free
        };
        let mut smooth = None;
        free.within = plain.as_ref().map(beside);
        let hopeless = hopeless || far_off(&free);
        if !reading.noisy && !none && !hopeless {
            match placed(&shape, reading.regions.clone(), Some(free), how, dec)? {
                Ok(solid) => smooth = Some(solid),
                Err(unfit) => last = Some(unfit.refusal),
            }
        }
        let better = match (&smooth, &plain) {
            (Some(smooth), Some(plain)) => adds(smooth, plain),
            (smooth, _) => smooth.is_some(),
        };
        if better {
            return Ok(smooth.expect("it is the better one"));
        }
        if none && let Some(solid) = plain {
            return Ok(solid);
        }
    }
    // The first reading can give a solid too where it says less of the mesh. One that it says
    // most of is as well described by it.
    if let Some(reading) = readings.first_mut().filter(|r| {
        options.free_form
            && plain.is_none()
            && !r.tried
            && !r.noisy
            && !r.regions.iter().all(flat)
            && too_many(&r.regions).is_none()
    }) {
        let how = (reading.limits, reading.noisy);
        match placed(&shape, reading.regions.clone(), None, how, dec)? {
            Ok(solid) => plain = Some(solid).filter(|s| simple(s) >= 0.5 * whole),
            Err(unfit) => {
                reading.tried = true;
                last = last.or(Some(unfit.refusal));
            }
        }
    }
    if let (true, Some(first)) = (options.free_form, readings.first())
        && (!found(first) || fine.vertex > 0.1 * tolerance)
    {
        // Simple faces that hold to the last digit are no chance. A mesh that is less rough
        // than a reading allows shows faces in it by chance, so it is read by how rough it
        // is.
        let all: Vec<u32> = (0..shape.normals.len() as u32).collect();
        let about = if first.loose.is_empty() {
            &all
        } else {
            &first.loose
        };
        let rough = 4.0 * free::roughness(&shape, about).unwrap_or(0.0);
        let noisy = rough > 0.1 * tolerance;
        let limits = Limits {
            vertex: if noisy { rough } else { 5e-7 * shape.extent }.min(coarse.vertex),
            whole: tolerance,
        };
        let regions = if !noisy && fine.vertex <= 0.1 * tolerance {
            first.regions.clone()
        } else {
            let passes = segment::PASSES[usize::from(noisy)];
            segment::segment(&shape, limits, noisy, passes, dec)?
        };
        let mut free = free::areas(&shape, &regions, limits, (true, plain.is_some()), dec)?;
        free.within = plain.as_ref().map(beside);
        if !free.triangles.is_empty() && !far_off(&free) {
            match placed(&shape, regions, Some(free), (limits, noisy), dec)? {
                Ok(solid) if plain.as_ref().is_none_or(|p| adds(&solid, p)) => {
                    return Ok(solid);
                }
                Ok(_) => {}
                Err(unfit) => last = last.or(Some(unfit.refusal)),
            }
        }
    }
    if let Some(solid) = plain {
        return Ok(solid);
    }
    // Spline faces help nowhere, so the simple ones alone are the answer.
    readings.retain(|r| !r.tried && !r.regions.iter().all(flat));
    readings.sort_by(|a, b| a.size.total_cmp(&b.size));
    for reading in readings {
        if let Some(unfit) = too_many(&reading.regions) {
            last = last.or(Some(unfit.refusal));
            continue;
        }
        let how = (reading.limits, reading.noisy);
        match placed(&shape, reading.regions, None, how, dec)? {
            Ok(solid) => return Ok(solid),
            Err(unfit) => last = last.or(Some(unfit.refusal)),
        }
    }
    Err(last.unwrap_or_else(|| {
        refuse(
            "mesh-fit.no-curved-face",
            format!("no cylinder, cone, sphere or torus fits the mesh within {tolerance} mm"),
        )
    }))
}

/// A mesh read for simple faces.
struct Reading {
    limits: Limits,
    noisy: bool,
    regions: Vec<Region>,
    /// The triangles of areas that no surface fits.
    loose: Vec<u32>,
    /// Their area.
    size: f64,
    /// Its simple faces alone did not make a solid.
    tried: bool,
}

/// Why regions make no solid.
struct Unfit {
    refusal: Refusal,
    /// How many faces it would have, where that is too many.
    faces: usize,
}

impl From<Refusal> for Unfit {
    fn from(refusal: Refusal) -> Self {
        Self { refusal, faces: 0 }
    }
}

/// Builds the solid of a reading, with spline faces for its free areas. A part turned in
/// its file is fitted square to its own faces, so its numbers come out round, and the turn
/// goes into the pose.
fn placed(
    shape: &Shape,
    regions: Vec<Region>,
    free: Option<Free>,
    (limits, noisy): (Limits, bool),
    dec: &mut Decider,
) -> Result<Result<FittedSolid, Unfit>, Refusal> {
    // Simple faces that are there by chance say nothing of how the part lies.
    let chance = free.as_ref().filter(|f| f.all).map(|f| &f.gone);
    let real = regions.iter().enumerate();
    let real: Vec<&Region> = real
        .filter(|(r, _)| !chance.is_some_and(|gone| gone.contains(r)))
        .map(|(_, region)| region)
        .collect();
    let Some((pose, rows)) = own_frame(shape, &real, limits) else {
        let free = free.unwrap_or_default();
        return assemble(shape, regions, free, Pose::identity(), limits, dec);
    };
    let turned = shape.turned(rows);
    let passes = segment::PASSES[usize::from(noisy && free.as_ref().is_some_and(|f| f.all))];
    let regions = segment::segment(&turned, limits, noisy, passes, dec)?;
    let free = match free {
        Some(before) => Free {
            within: before.within,
            ..free::areas(&turned, &regions, limits, (before.all, before.planes), dec)?
        },
        None => Free::default(),
    };
    assemble(&turned, regions, free, pose, limits, dec)
}

/// The turn that squares the part to its two main directions, unless it is
/// square to the coordinate axes already: the pose that puts the squared part
/// back, and the rows that square it.
fn own_frame(shape: &Shape, regions: &[&Region], limits: Limits) -> Option<(Pose, [[f64; 3]; 3])> {
    use linalg::{cross, dot, mul, norm, perpendicular, sub, unit};
    let angle = 8.0 * limits.vertex / shape.extent;
    const ONE: f64 = 1e-4;
    let mut found: Vec<([f64; 3], f64)> = Vec::new();
    // Where in `found` the directions of a cell are. A free-form part has as many
    // directions as triangles.
    let mut cells: HashMap<[i32; 3], Vec<usize>> = HashMap::new();
    let cell = |d: [f64; 3]| d.map(|x| (100.0 * x).floor() as i32);
    for region in regions {
        let d = match region.surface {
            FittedSurface::Plane { normal, .. } => normal,
            ref s => match s.axis() {
                Some((_, axis)) => axis,
                None => continue,
            },
        };
        let area: f64 = region
            .triangles
            .iter()
            .map(|&t| shape.areas[t as usize])
            .sum();
        let near = [-1.0, 1.0].into_iter().flat_map(|sign| {
            (0..8).map(move |k| {
                std::array::from_fn(|i| sign * d[i] + if k >> i & 1 == 0 { -ONE } else { ONE })
            })
        });
        let same = near
            .filter_map(|at| cells.get(&cell(at)))
            .flatten()
            .copied()
            .filter(|&k| norm(cross(found[k].0, d)) < ONE)
            .min();
        match same {
            Some(k) => found[k].1 += area,
            None => {
                cells.entry(cell(d)).or_default().push(found.len());
                found.push((d, area));
            }
        }
    }
    found.sort_by(|a, b| b.1.total_cmp(&a.1));
    let whole: f64 = shape.areas.iter().sum();
    if found.first()?.1 < 0.02 * whole {
        // Single triangles of a free-form part give it no frame of its own.
        return None;
    }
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
        .filter(|(_, area)| *area >= 0.02 * whole)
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

/// Why an opened solid is not to be handed on: nothing can follow a body whose side is not
/// sure, and one with spline faces, given how far they may lie from the mesh, has to weigh
/// what the mesh does.
fn unsound(
    shape: &Shape,
    opened: &OpenedStep,
    within: Option<f64>,
    dec: &mut Decider,
) -> Result<Option<String>, Refusal> {
    let bodies = 0..opened.bodies().len();
    if bodies.clone().any(|i| opened.unsure_side(i).is_some()) {
        return Ok(Some(
            "it is not sure which side of a face its material is".into(),
        ));
    }
    let Some(within) = within else {
        return Ok(None);
    };
    let middle = shape.corners(0)[0];
    let mesh: f64 = (0..shape.normals.len() as u32)
        .map(|t| {
            let [a, b, c] = shape.corners(t).map(|p| linalg::sub(p, middle));
            linalg::dot(a, linalg::cross(b, c)) / 6.0
        })
        .sum();
    let mut solid = 0.0;
    for i in bodies {
        match weigh_opened(opened, i, WEIGHED, dec) {
            Ok((weight, _)) => solid += weight.volume.value,
            Err(refusal) if refusal.code.starts_with("numbers.") => return Err(refusal),
            Err(refusal) => return Ok(Some(format!("it cannot be weighed: {}", refusal.detail))),
        }
    }
    let skin: f64 = shape.areas.iter().sum();
    let most = skin * within * 1.1 + 2.0 * WEIGHED * mesh.abs();
    Ok(((solid - mesh).abs() > most)
        .then(|| format!("it holds {solid:.3} mm3 and the mesh {mesh:.3} mm3")))
}

/// How closely a solid is weighed before it is handed on, as a share.
const WEIGHED: f64 = 1e-5;

fn flat(r: &Region) -> bool {
    matches!(r.surface, FittedSurface::Plane { .. })
}

fn too_many(regions: &[Region]) -> Option<Unfit> {
    let count = regions.len();
    (count > MAX_FACES).then(|| Unfit {
        refusal: refuse(
            "mesh-fit.free-form",
            format!(
                "it would have {count} faces, more than the {MAX_FACES} a fitted solid may have"
            ),
        ),
        faces: count,
    })
}

/// How often faces that do not fit are cut and the rest is put together again while there
/// are free-form faces. Of some 150 meshes that became solids none took more than 8 rounds.
/// The others went on for up to 600 and stayed flat.
const MAX_ROUNDS: usize = 12;

/// Where more than this share of many free-form faces fail at once, their halves do too.
const MOST_FAIL: f64 = 0.4;

const UNSETTLED: &str = "its free-form faces do not come to fit together";

/// How far the noise of a scan may be taken out before fitting, as a share of the
/// tolerance.
const CALMED: f64 = 0.35;

/// How often a piece is cut in two before its area stays flat.
const MAX_HALVED: u32 = 6;

/// The regions of a solid as they are settled, and what was given up on the way.
struct Draft<'a> {
    /// The mesh without its noise, which the free-form faces are fitted to.
    shape: &'a Shape<'a>,
    /// The mesh as it came.
    raw: &'a Shape<'a>,
    /// Its triangles by place.
    tree: &'a Bvh,
    turns: Turns,
    regions: Vec<Region>,
    unfitted: Vec<Unfitted>,
    limits: Limits,
    /// How many free-form areas there have been.
    areas: usize,
    /// Much of the mesh bends freely.
    all: bool,
    /// How far off a simple face may be that the reading missed.
    missed: f64,
}

impl Draft<'_> {
    /// Spline faces for triangles that no simple surface holds. A simple face that the
    /// reading missed comes before them, and a piece they cannot follow stays flat.
    fn set_free(
        &mut self,
        triangles: &[u32],
        reason: &str,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        dec.charge_work(self.shape.normals.len() as u64)?;
        let mut areas = Areas::new(self.shape, &self.turns, triangles.iter().copied());
        // A simple face that was missed is off by a little more than the others.
        let near = Limits {
            vertex: self.limits.vertex.max(self.missed),
            ..self.limits
        };
        for members in areas.whole() {
            self.areas += 1;
            dec.charge_work(4 * members.len() as u64 + 64)?;
            if let Some(region) = free::single(self.shape, &members, near) {
                self.regions.push(region);
                continue;
            }
            let mut pieces = areas.cut(&members, dec)?;
            if !self.all {
                // Of a part that is made of simple faces nearly everywhere.
                pieces.retain(|piece| {
                    let found = free::single(self.shape, &piece.triangles, near);
                    let none = found.is_none();
                    self.regions.extend(found);
                    none
                });
                if pieces.is_empty() {
                    continue;
                }
            }
            if pieces.is_empty() {
                self.flatten(&members, reason.into(), dec)?;
            } else {
                self.soften(&mut areas, pieces, 0, reason, dec)?;
            }
            if self.regions.len() > MAX_FACES {
                break;
            }
        }
        Ok(())
    }

    /// A spline face for each piece, or for the two halves of one that turns too
    /// unevenly for one face.
    fn soften(
        &mut self,
        areas: &mut Areas,
        pieces: Vec<pieces::Piece>,
        halved: u32,
        reason: &str,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let mut left = pieces;
        let mut halved = halved;
        while !left.is_empty() {
            let of = (self.areas, halved);
            let mut next = Vec::new();
            for piece in left {
                let whole = self.limits.whole;
                let off = match seams::soften(self.shape, areas, &piece, whole, of, dec)? {
                    Ok(region) => {
                        dec.charge_work(piece.triangles.len() as u64)?;
                        let off = apart(self.raw, self.tree, &region);
                        if off <= whole {
                            self.regions.push(region);
                            continue;
                        }
                        off
                    }
                    Err(off) => off,
                };
                let halves = if halved < MAX_HALVED && piece.triangles.len() >= 32 {
                    areas.halve(&piece.triangles, dec)?
                } else {
                    Vec::new()
                };
                if halves.len() < 2 {
                    let why = format!("{reason}, and a free-form face stays {off:.3} mm off");
                    self.flatten(&piece.triangles, why, dec)?;
                    continue;
                }
                next.extend(halves);
            }
            left = next;
            halved += 1;
        }
        Ok(())
    }

    fn flatten(
        &mut self,
        triangles: &[u32],
        reason: String,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        self.regions.extend(flatten(self.shape, triangles, dec)?);
        self.unfitted.push(Unfitted {
            reason,
            triangles: triangles.to_vec(),
        });
        Ok(())
    }

    /// Takes the surfaces of these regions away. A free-form face is cut in two
    /// first, and stays flat where that does not help.
    fn give_up(&mut self, lost: BTreeMap<usize, String>, dec: &mut Decider) -> Result<(), Refusal> {
        let chance: BTreeSet<usize> = lost
            .keys()
            .copied()
            .filter(|&r| self.by_chance(r))
            .collect();
        let mut gone: Vec<(Region, String, bool)> = Vec::new();
        for (r, reason) in lost.into_iter().rev() {
            gone.push((self.regions.remove(r), reason, chance.contains(&r)));
        }
        // Free-form areas take in the chance faces beside them that gave way.
        let mut pool: Vec<u32> = Vec::new();
        let mut joined: BTreeSet<usize> = BTreeSet::new();
        let mut why = String::new();
        gone.retain(|(region, reason, chance)| {
            if region.soft.is_some() || region.facet || !chance {
                return true;
            }
            let beside = self.free_beside(region);
            if beside.is_empty() {
                return true;
            }
            joined.extend(beside);
            pool.extend(&region.triangles);
            why.clone_from(reason);
            false
        });
        if !pool.is_empty() {
            let of = |r: &Region| r.soft.as_ref().is_some_and(|s| joined.contains(&s.area));
            gone.retain(|(region, ..)| {
                if of(region) {
                    pool.extend(&region.triangles);
                }
                !of(region)
            });
            self.regions.retain(|region| {
                if of(region) {
                    pool.extend(&region.triangles);
                }
                !of(region)
            });
            pool.sort_unstable();
            self.set_free(&pool, &why, dec)?;
        }
        for (region, reason, _) in gone {
            let halves = match &region.soft {
                Some(soft) if soft.halved < MAX_HALVED && region.triangles.len() >= 32 => {
                    let own = region.triangles.iter().copied();
                    let mut areas = Areas::new(self.shape, &self.turns, own);
                    let halves = areas.halve(&region.triangles, dec)?;
                    (halves.len() > 1).then_some((areas, halves, soft.area, soft.halved + 1))
                }
                _ => None,
            };
            let Some((mut areas, halves, area, halved)) = halves else {
                self.flatten(&region.triangles, reason, dec)?;
                continue;
            };
            let at = std::mem::replace(&mut self.areas, area);
            self.soften(&mut areas, halves, halved, &reason, dec)?;
            self.areas = at;
        }
        self.regions.sort_by_key(|r| r.triangles[0]);
        Ok(())
    }

    /// Whether the mesh holds a region's simple surface only by chance, beside an area
    /// that bends freely.
    fn by_chance(&self, r: usize) -> bool {
        let region = &self.regions[r];
        self.areas > 0
            && !flat(region)
            && region.soft.is_none()
            && !self.free_beside(region).is_empty()
            && free::by_chance(self.shape, &self.regions, r, self.limits)
    }

    /// The mesh's vertices on the borders between flat facets and free-form faces. Each
    /// side of a facet is an edge of its own there.
    fn facet_corners(&self) -> BTreeSet<u32> {
        let shape = self.shape;
        let mut soft = vec![false; shape.normals.len()];
        for region in self.regions.iter().filter(|r| r.soft.is_some()) {
            for &t in &region.triangles {
                soft[t as usize] = true;
            }
        }
        let facets = self.regions.iter().filter(|r| r.facet);
        facets
            .flat_map(|r| &r.triangles)
            .flat_map(|&t| (0..3).map(move |slot| (t, slot)))
            .filter(|&(t, slot)| soft[shape.mesh.twin(t, slot) as usize])
            .flat_map(|(t, slot)| {
                let v = shape.mesh.triangles()[t as usize];
                [v[slot], v[(slot + 1) % 3]]
            })
            .collect()
    }

    /// The free-form areas that a region runs on into.
    fn free_beside(&self, region: &Region) -> BTreeSet<usize> {
        let mut of: BTreeMap<u32, usize> = BTreeMap::new();
        for r in &self.regions {
            if let Some(soft) = &r.soft {
                of.extend(r.triangles.iter().map(|&t| (t, soft.area)));
            }
        }
        let shape = self.shape;
        region
            .triangles
            .iter()
            .flat_map(|&t| (0..3).map(move |slot| (t, shape.mesh.twin(t, slot))))
            .filter(|&(t, u)| {
                linalg::dot(shape.normals[t as usize], shape.normals[u as usize]) >= shape.turn_cos
            })
            .filter_map(|(_, u)| of.get(&u).copied())
            .collect()
    }

    /// Of faces that do not meet, the one to give up: one that the mesh holds by chance,
    /// or else a free-form one before any other curved face, and the smaller of two.
    fn weakest(&self, regions: Vec<u32>) -> Option<usize> {
        let area = |r: usize| -> f64 {
            let triangles = &self.regions[r].triangles;
            triangles
                .iter()
                .map(|&t| self.shape.areas[t as usize])
                .sum()
        };
        let regions: Vec<usize> = regions.into_iter().map(|r| r as usize).collect();
        if regions.iter().any(|&r| self.regions[r].soft.is_some())
            && let Some(r) = regions.iter().copied().find(|&r| self.by_chance(r))
        {
            return Some(r);
        }
        regions
            .into_iter()
            .filter(|&r| !flat(&self.regions[r]))
            .min_by(|&a, &b| {
                let hard = |r: usize| self.regions[r].soft.is_none();
                hard(a).cmp(&hard(b)).then(area(a).total_cmp(&area(b)))
            })
    }
}

fn assemble(
    shape: &Shape,
    mut regions: Vec<Region>,
    free: Free,
    pose: Pose,
    limits: Limits,
    dec: &mut Decider,
) -> Result<Result<FittedSolid, Unfit>, Refusal> {
    let why = format!(
        "no plane, cylinder, cone, sphere or torus fits it within {} mm",
        limits.whole
    );
    let missed = 0.02 * limits.whole;
    let limits = Limits {
        whole: limits.whole.min(free.within.unwrap_or(f64::INFINITY)),
        ..limits
    };
    let mut gone = vec![false; regions.len()];
    for &r in &free.gone {
        gone[r] = true;
    }
    let mut unfitted = Vec::new();
    let mut facets = Vec::new();
    for area in faceted_areas(shape, &regions) {
        let mut triangles = Vec::new();
        for r in area {
            if !gone[r] && !free.kept.contains(&r) {
                gone[r] = true;
                triangles.extend(&regions[r].triangles);
            }
        }
        if triangles.is_empty() {
            continue;
        }
        triangles.sort_unstable();
        facets.extend(flatten(shape, &triangles, dec)?);
        unfitted.push(Unfitted {
            reason: why.clone(),
            triangles,
        });
    }
    for &(t, r) in &free.back {
        regions[r].triangles.push(t);
    }
    for &r in free.back.iter().map(|(_, r)| r).collect::<BTreeSet<_>>() {
        regions[r].triangles.sort_unstable();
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
    // A scan's vertices lie a little in and out. That noise is taken out before the faces
    // are fitted. What is measured is how far they lie from the mesh as it came.
    // What a clean mesh has of it is how coarse the mesh is, and stays.
    let rough = free::roughness(shape, &free.triangles).unwrap_or(0.0);
    let calmed = (rough > 0.02 * limits.whole).then(|| {
        let mut inside = vec![false; shape.normals.len()];
        for &t in &free.triangles {
            inside[t as usize] = true;
        }
        let turns = Turns::new(shape, limits.whole);
        shape.calmed(&inside, &turns.sharp, CALMED * limits.whole)
    });
    // Less than a tenth of the tolerance is not worth what taking it out costs.
    let calmed = calmed.filter(|(_, noise)| *noise > 0.1 * limits.whole);
    let raw = shape;
    let shape = calmed.as_ref().map_or(raw, |(calm, _)| calm);
    let tree = back::tree(raw);
    let mut draft = Draft {
        shape,
        raw,
        tree: &tree,
        turns: Turns::new(shape, limits.whole),
        regions,
        unfitted,
        limits,
        areas: 0,
        all: free.all,
        missed,
    };
    if !free.triangles.is_empty() {
        // One area can run on into the next over an edge that is not sharp.
        draft.set_free(&free.triangles, &why, dec)?;
        if let Some(refusal) = too_many(&draft.regions) {
            return Ok(Err(refusal));
        }
        draft.regions.sort_by_key(|r| r.triangles[0]);
    }
    let areas_left = draft.unfitted.len();
    let mut corners: BTreeSet<u32> = BTreeSet::new();
    // Settling may not cost the stated tolerance.
    let mut lost = BTreeMap::new();
    for (r, region) in draft.regions.iter().enumerate() {
        dec.charge_work(region.triangles.len() as u64)?;
        if !region.facet && apart(raw, &tree, region) > limits.whole {
            let reason = format!("its {} is too far from the mesh", region.surface.kind());
            lost.insert(r, reason);
        }
    }
    draft.give_up(lost, dec)?;
    let mut refits = solid::Refits::default();
    let mut rounds = 0;
    loop {
        dec.charge_work(shape.normals.len() as u64)?;
        if draft.regions.iter().all(flat) {
            // Say what took the last curved faces.
            let why = draft.unfitted[areas_left..].last().map_or(
                "no curved face meets its neighbours where the mesh does",
                |u| u.reason.as_str(),
            );
            return Ok(Err(refuse("mesh-fit.no-curved-face", why).into()));
        }
        if let Some(refusal) = too_many(&draft.regions) {
            return Ok(Err(refusal));
        }
        rounds += usize::from(draft.regions.iter().any(|r| r.soft.is_some()));
        if rounds > MAX_ROUNDS {
            return Ok(Err(refuse("mesh-fit.free-form", UNSETTLED).into()));
        }
        corners.extend(draft.facet_corners());
        let topology = solid::topology(shape, &draft.regions, &corners);
        let solid = match solid::build(
            [shape, raw],
            (&tree, &mut refits),
            &draft.regions,
            topology,
            limits,
            dec,
        )? {
            Ok(solid) => solid,
            Err(problems) => {
                let mut lost: BTreeMap<usize, String> = BTreeMap::new();
                for problem in problems {
                    corners.extend(problem.corners);
                    if problem.regions.iter().any(|&r| {
                        !flat(&draft.regions[r as usize]) && lost.contains_key(&(r as usize))
                    }) {
                        continue;
                    }
                    if let Some(r) = draft.weakest(problem.regions) {
                        lost.insert(r, problem.reason);
                    }
                }
                let soft = draft.regions.iter().filter(|r| r.soft.is_some()).count();
                let fail = lost.keys().filter(|&&r| draft.regions[r].soft.is_some());
                let fail = fail.count();
                if soft >= 20 && fail as f64 > MOST_FAIL * soft as f64 {
                    return Ok(Err(refuse("mesh-fit.free-form", UNSETTLED).into()));
                }
                draft.give_up(lost, dec)?;
                continue;
            }
        };
        let back = back::check(raw, &tree, &solid.regions, &solid, limits, dec)?;
        if !back.lost.is_empty() {
            draft.give_up(back.lost, dec)?;
            continue;
        }
        let regions = &solid.regions;
        let unfitted = draft.unfitted;
        let (step, keys) = solid.step(shape);
        let admitted = match admit(&step, dec)? {
            Ok(admitted) => admitted,
            Err(why) => return Ok(Err(refuse("mesh-fit.not-solid", why).into())),
        };
        let soft = regions.iter().any(|r| r.soft.is_some());
        if let Some(why) = unsound(raw, &admitted.opened, soft.then_some(limits.whole), dec)? {
            return Ok(Err(refuse("mesh-fit.not-solid", why).into()));
        }
        let mut largest = solid.edge_deviation;
        let mut faces = Vec::new();
        for (r, region) in regions.iter().enumerate() {
            let worst = back.deviations[r];
            largest = largest.max(worst);
            faces.push(FittedFace {
                key: keys[r].clone(),
                surface: region.surface.clone(),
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
