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

mod back;
mod curves;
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
use crate::step_text::admit;
use crate::tolerant::opened::OpenedStep;
pub use patch::FreeFormSurface;
use pieces::Areas;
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
/// Spline faces take the small simple faces in that run on into them. Where that
/// leaves anything flat, the mesh is fitted without them too, and the solid with less
/// left flat is the one.
pub fn fit_solid(
    mesh: &ClosedMesh,
    options: &FitOptions,
    dec: &mut Decider,
) -> Result<FittedSolid, Refusal> {
    let first = fit(mesh, options, dec);
    let complete = match &first {
        Ok(solid) => solid.unfitted.is_empty(),
        Err(refusal) => !refusal.code.starts_with("mesh-fit."),
    };
    if complete || !options.free_form {
        return first;
    }
    let plain = FitOptions {
        free_form: false,
        ..*options
    };
    let left = |solid: &FittedSolid| -> usize {
        let areas = solid.unfitted.iter();
        areas.map(|area| area.triangles.len()).sum()
    };
    match (first, fit(mesh, &plain, dec)) {
        (Ok(first), Ok(plain)) if left(&plain) < left(&first) => Ok(plain),
        (Ok(first), _) => Ok(first),
        (Err(_), Ok(plain)) => Ok(plain),
        // Time that ran out is why, whatever else was wrong.
        (Err(_), Err(late)) if !late.code.starts_with("mesh-fit.") => Err(late),
        (Err(first), Err(_)) => Err(first),
    }
}

fn fit(mesh: &ClosedMesh, options: &FitOptions, dec: &mut Decider) -> Result<FittedSolid, Refusal> {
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
        let regions = segment::segment(&shape, limits, noisy, options.free_form, dec)?;
        let loose: f64 = faceted_areas(&shape, &regions)
            .iter()
            .flatten()
            .flat_map(|&r| &regions[r].triangles)
            .map(|&t| shape.areas[t as usize])
            .sum();
        if loose > 0.0 && options.free_form || !regions.iter().all(flat) {
            readings.push((loose, limits, noisy, regions));
        }
        if loose <= 0.05 * whole {
            break;
        }
    }
    readings.sort_by(|a, b| {
        // A loose reading finds a little more by chance in any free-form area.
        let less = |x: f64| {
            if options.free_form {
                (x / (0.05 * whole)).round()
            } else {
                x
            }
        };
        less(a.0).total_cmp(&less(b.0))
    });
    let mut last = None;
    for (_, limits, noisy, regions) in readings {
        if !options.free_form
            && let Some(refusal) = too_many(&regions)
        {
            last = last.or(Some(refusal));
            continue;
        }
        // A part turned in its file is fitted square to its own faces, so its
        // numbers come out round, and the turn goes into the pose.
        let solved = match own_frame(&shape, &regions, limits) {
            Some((pose, rows)) => {
                let turned = shape.turned(rows);
                let regions = segment::segment(&turned, limits, noisy, options.free_form, dec)?;
                assemble(&turned, regions, pose, limits, options.free_form, dec)?
            }
            None => assemble(
                &shape,
                regions,
                Pose::identity(),
                limits,
                options.free_form,
                dec,
            )?,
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

/// How far the noise of a scan may be taken out before fitting, as a share of the
/// tolerance.
const CALMED: f64 = 0.35;

/// How often a piece is cut in two before its area stays flat.
const MAX_HALVED: u32 = 6;

/// The regions of a solid as they are settled, and what was given up on the way.
struct Draft<'a> {
    shape: &'a Shape<'a>,
    regions: Vec<Region>,
    unfitted: Vec<Unfitted>,
    limits: Limits,
    free_form: bool,
    /// How many free-form areas there have been.
    areas: usize,
}

impl Draft<'_> {
    /// Spline faces for triangles that no simple surface holds. What they cannot
    /// follow stays flat.
    fn set_free(
        &mut self,
        triangles: &[u32],
        reason: &str,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        if !self.free_form {
            return self.flatten(triangles, reason.into(), dec);
        }
        dec.charge_work(self.shape.normals.len() as u64)?;
        let areas = Areas::new(self.shape, triangles.iter().copied(), self.limits.whole);
        for members in areas.whole() {
            self.areas += 1;
            let pieces = areas.cut(&members, 1, dec)?;
            match self.soften(&areas, pieces, 0, dec)? {
                Ok(faces) if !faces.is_empty() => self.regions.extend(faces),
                Ok(_) => self.flatten(&members, reason.into(), dec)?,
                Err(off) => {
                    let why = format!("{reason}, and a free-form face stays {off:.3} mm off");
                    self.flatten(&members, why, dec)?;
                }
            }
        }
        Ok(())
    }

    /// A spline face for each piece, or for the two halves of one that turns too
    /// unevenly for one face.
    fn soften(
        &self,
        areas: &Areas,
        pieces: Vec<pieces::Piece>,
        halved: u32,
        dec: &mut Decider,
    ) -> Result<Result<Vec<Region>, f64>, Refusal> {
        let mut left: Vec<(pieces::Piece, u32)> = pieces.into_iter().map(|p| (p, halved)).collect();
        let mut faces = Vec::new();
        while let Some((piece, halved)) = left.pop() {
            let of = (self.areas, halved);
            let off = match seams::soften(self.shape, areas, &piece, self.limits.whole, of, dec)? {
                Ok(region) => {
                    dec.charge_work(piece.triangles.len() as u64)?;
                    let off = deviation(self.shape, &region);
                    if off <= self.limits.whole {
                        faces.push(region);
                        continue;
                    }
                    off
                }
                Err(off) => off,
            };
            let halves = if halved < MAX_HALVED && piece.triangles.len() >= 32 {
                areas.cut(&piece.triangles, 2, dec)?
            } else {
                Vec::new()
            };
            if halves.len() < 2 {
                return Ok(Err(off));
            }
            left.extend(halves.into_iter().map(|p| (p, halved + 1)));
        }
        Ok(Ok(faces))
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
    /// first, and gives way with its whole area when that does not help.
    fn give_up(&mut self, lost: BTreeMap<usize, String>, dec: &mut Decider) -> Result<(), Refusal> {
        let mut gone: Vec<(Region, String)> = Vec::new();
        for (r, reason) in lost.into_iter().rev() {
            gone.push((self.regions.remove(r), reason));
        }
        let mut flat_areas: BTreeMap<usize, String> = BTreeMap::new();
        // Free-form areas take in the simple faces beside them that gave way.
        let mut pool: Vec<u32> = Vec::new();
        let mut joined: BTreeSet<usize> = BTreeSet::new();
        let mut why = String::new();
        gone.retain(|(region, reason)| {
            if region.soft.is_some() || region.facet {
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
            gone.retain(|(region, _)| {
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
        for (region, reason) in gone {
            let Some(soft) = &region.soft else {
                self.flatten(&region.triangles, reason, dec)?;
                continue;
            };
            let areas = Areas::new(
                self.shape,
                region.triangles.iter().copied(),
                self.limits.whole,
            );
            let halves = if soft.halved < MAX_HALVED && region.triangles.len() >= 32 {
                areas.cut(&region.triangles, 2, dec)?
            } else {
                Vec::new()
            };
            let faces = if halves.len() < 2 {
                None
            } else {
                let at = std::mem::replace(&mut self.areas, soft.area);
                let faces = self.soften(&areas, halves, soft.halved + 1, dec);
                self.areas = at;
                faces?.ok()
            };
            match faces {
                Some(faces) => self.regions.extend(faces),
                None => {
                    flat_areas.entry(soft.area).or_insert(reason);
                    self.regions.push(region);
                }
            }
        }
        for (area, reason) in flat_areas {
            let (own, rest): (Vec<Region>, Vec<Region>) = std::mem::take(&mut self.regions)
                .into_iter()
                .partition(|r| r.soft.as_ref().is_some_and(|s| s.area == area));
            self.regions = rest;
            let mut triangles: Vec<u32> = own.into_iter().flat_map(|r| r.triangles).collect();
            triangles.sort_unstable();
            self.flatten(&triangles, reason, dec)?;
        }
        self.regions.sort_by_key(|r| r.triangles[0]);
        Ok(())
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

    /// Of faces that do not meet, the one to give up: a small one that a free-form
    /// area can take in, or else a free-form one before any other curved face, and
    /// the smaller of two.
    fn weakest(&self, regions: Vec<u32>) -> Option<usize> {
        let area = |r: usize| -> f64 {
            let triangles = &self.regions[r].triangles;
            triangles
                .iter()
                .map(|&t| self.shape.areas[t as usize])
                .sum()
        };
        let regions: Vec<usize> = regions.into_iter().map(|r| r as usize).collect();
        let soft = |r: &usize| self.regions[*r].soft.is_some();
        if regions.iter().any(soft) {
            let all: f64 = (0..self.regions.len()).filter(soft).map(area).sum();
            let small = regions.iter().copied().filter(|&r| {
                let region = &self.regions[r];
                region.soft.is_none()
                    && !region.facet
                    && area(r) <= 0.02 * all
                    && !self.free_beside(region).is_empty()
            });
            let small = small.min_by(|&a, &b| area(a).total_cmp(&area(b)));
            if small.is_some() {
                return small;
            }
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

/// Small faces that run on into a free-form area, or into each other and so into
/// one: too little of the mesh to tell a cylinder from a bend.
fn swallowed(shape: &Shape, regions: &[Region], free: &[Vec<u32>], gone: &mut [bool]) -> Vec<u32> {
    const OUT: u32 = u32::MAX;
    let size = |list: &[u32]| -> f64 { list.iter().map(|&t| shape.areas[t as usize]).sum() };
    let all: f64 = free.iter().map(|list| size(list)).sum();
    // Zero inside an area, one more than its index in a small region.
    let mut of = vec![OUT; shape.normals.len()];
    for &t in free.iter().flatten() {
        of[t as usize] = 0;
    }
    let mut small: BTreeSet<usize> = BTreeSet::new();
    for (r, region) in regions.iter().enumerate() {
        if !gone[r] && size(&region.triangles) <= 0.02 * all {
            small.insert(r);
            for &t in &region.triangles {
                of[t as usize] = r as u32 + 1;
            }
        }
    }
    // How much of a region's border runs on into an area or a small region.
    let border = |r: usize, of: &[u32]| {
        let (mut smooth, mut whole) = (0.0, 0.0);
        let mut beside: BTreeSet<u32> = BTreeSet::new();
        for &t in &regions[r].triangles {
            let corners = shape.corners(t);
            for slot in 0..3 {
                let u = shape.mesh.twin(t, slot);
                let other = of[u as usize];
                if other == r as u32 + 1 {
                    continue;
                }
                let long = linalg::norm(linalg::sub(corners[(slot + 1) % 3], corners[slot]));
                whole += long;
                let turn = linalg::dot(shape.normals[t as usize], shape.normals[u as usize]);
                if other != OUT && turn >= shape.turn_cos {
                    smooth += long;
                    beside.insert(other);
                }
            }
        }
        (smooth > 0.6 * whole, beside)
    };
    loop {
        let held: Vec<usize> = small
            .iter()
            .copied()
            .filter(|&r| !border(r, &of).0)
            .collect();
        for &r in &held {
            small.remove(&r);
            for &t in &regions[r].triangles {
                of[t as usize] = OUT;
            }
        }
        if held.is_empty() {
            break;
        }
    }
    let mut out = Vec::new();
    loop {
        let next: Vec<usize> = small
            .iter()
            .copied()
            .filter(|&r| border(r, &of).1.contains(&0))
            .collect();
        if next.is_empty() {
            return out;
        }
        for r in next {
            small.remove(&r);
            gone[r] = true;
            for &t in &regions[r].triangles {
                of[t as usize] = 0;
            }
            out.extend(&regions[r].triangles);
        }
    }
}

fn assemble(
    shape: &Shape,
    mut regions: Vec<Region>,
    pose: Pose,
    limits: Limits,
    free_form: bool,
    dec: &mut Decider,
) -> Result<Result<FittedSolid, Refusal>, Refusal> {
    let mut gone = vec![false; regions.len()];
    let mut free: Vec<Vec<u32>> = Vec::new();
    for area in faceted_areas(shape, &regions) {
        let mut triangles = Vec::new();
        let size = |r: usize| -> f64 {
            let own = &regions[r].triangles;
            own.iter().map(|&t| shape.areas[t as usize]).sum()
        };
        let whole: f64 = area.iter().map(|&r| size(r)).sum();
        // A flat face that the area runs out into is a face of its own.
        let usual = (25.0 * whole / area.len() as f64).max(0.003 * whole);
        for r in area {
            if free_form && size(r) > usual && !segment::by_chance(shape, &regions[r], limits) {
                continue;
            }
            gone[r] = true;
            triangles.extend(&regions[r].triangles);
        }
        triangles.sort_unstable();
        free.push(triangles);
    }
    if free_form {
        free.push(swallowed(shape, &regions, &free, &mut gone));
    }
    let mut index = 0;
    regions.retain(|_| {
        index += 1;
        !gone[index - 1]
    });
    // Settling compares every region with the directions known so far.
    dec.charge_work((shape.normals.len() + regions.len().pow(2) / 64) as u64)?;
    snap::settle(shape, &mut regions, limits);
    // A scan's vertices lie a little in and out. That noise is taken out first, by
    // less than the tolerance, and the faces get what is left of it.
    let calmed = (free_form && free.iter().any(|f| !f.is_empty())).then(|| {
        let mut inside = vec![false; shape.normals.len()];
        for &t in free.iter().flatten() {
            inside[t as usize] = true;
        }
        let sharp = pieces::sharp_edges(shape, &pieces::steady(shape, limits.whole));
        shape.calmed(&inside, &sharp, CALMED * limits.whole)
    });
    let stated = limits;
    let (shape, limits, moved) = match &calmed {
        Some((calm, noise)) if *noise > 0.1 * limits.whole => {
            let whole = (1.0 - CALMED) * limits.whole;
            (calm, Limits { whole, ..limits }, CALMED * limits.whole)
        }
        _ => (shape, limits, 0.0),
    };
    let mut draft = Draft {
        shape,
        regions,
        unfitted: Vec::new(),
        limits,
        free_form,
        areas: 0,
    };
    let why = format!(
        "no plane, cylinder, cone, sphere or torus fits it within {} mm",
        stated.whole
    );
    if free_form {
        // One area can run on into the next over an edge that is not sharp.
        let mut all = free.concat();
        all.sort_unstable();
        draft.set_free(&all, &why, dec)?;
    } else {
        for triangles in free {
            draft.flatten(&triangles, why.clone(), dec)?;
        }
    }
    let areas_left = draft.unfitted.len();
    let mut corners: BTreeSet<u32> = BTreeSet::new();
    let tree = back::tree(shape);
    // Settling may not cost the stated tolerance.
    let mut lost = BTreeMap::new();
    for (r, region) in draft.regions.iter().enumerate() {
        dec.charge_work(region.triangles.len() as u64)?;
        if !region.facet && deviation(shape, region) > limits.whole {
            let reason = format!("its {} is too far from the mesh", region.surface.kind());
            lost.insert(r, reason);
        }
    }
    draft.give_up(lost, dec)?;
    loop {
        dec.charge_work(shape.normals.len() as u64)?;
        if draft.regions.iter().all(flat) {
            // Say what took the last curved faces.
            let why = draft.unfitted[areas_left..].last().map_or(
                "no curved face meets its neighbours where the mesh does",
                |u| u.reason.as_str(),
            );
            return Ok(Err(refuse("mesh-fit.no-curved-face", why)));
        }
        if let Some(refusal) = too_many(&draft.regions) {
            return Ok(Err(refusal));
        }
        let topology = solid::topology(shape, &draft.regions, &corners);
        let solid = match solid::build(shape, &draft.regions, topology, limits, dec)? {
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
                draft.give_up(lost, dec)?;
                continue;
            }
        };
        let back = back::check(shape, &tree, &solid.regions, &solid, limits, dec)?;
        if !back.lost.is_empty() {
            draft.give_up(back.lost, dec)?;
            continue;
        }
        let regions = &solid.regions;
        let unfitted = draft.unfitted;
        let (step, keys) = solid.step(shape);
        let admitted = match admit(&step, dec)? {
            Ok(admitted) => admitted,
            Err(why) => return Ok(Err(refuse("mesh-fit.not-solid", why))),
        };
        let mut largest = solid.edge_deviation + moved;
        let mut faces = Vec::new();
        for (r, region) in regions.iter().enumerate() {
            let worst = back.deviations[r] + if region.soft.is_some() { moved } else { 0.0 };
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
