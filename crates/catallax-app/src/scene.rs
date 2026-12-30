//! Checked solids from scene geometry: closed meshes and USD `BrepArray` data.
//!
//! The caller reads the scene file. These entries take plain arrays, in the
//! part's own frame, and answer with a file the recipe can import. Keep each
//! part's placement in the assembly; do not bake it into the arrays.
//!
//! Every step stops at the decider's deadline. Fitting, checking and asking the
//! importer share one work allowance, [`TARGET_BUILD_WORK`](crate::TARGET_BUILD_WORK)
//! unless the caller holds one. Reading a mesh has its own bound, the reader's
//! triangle limit, and counts against the allowance only when the caller holds
//! one: proving an ordinary scene mesh sound can take more than the rest.
//!
//! ```
//! use catallax_app::scene::{SceneMesh, solid_from_mesh};
//! use catallax_numbers::Decider;
//!
//! // A unit tetrahedron in metres.
//! let points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
//! let triangles = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
//! let mesh = SceneMesh { points: &points, triangles: &triangles, millimetres_per_unit: 1000.0 };
//! let solid = solid_from_mesh(&mesh, Some(&Default::default()), &mut Decider::default())?;
//! let step = solid.import("part");       // the recipe step
//! assert!(solid.takes_features);         // fillets and cuts can follow
//! assert_eq!(solid.sha256.len(), 64);    // pass `solid.file` in ImportFiles under this
//! # let _ = step;
//! # Ok::<(), catallax_numbers::Refusal>(())
//! ```

use std::collections::HashMap;

use catallax_features::{ImportFiles, evaluate_with_files};
pub use catallax_import::brep_array::{
    BrepArray, BrepSolid, CurveKind, Frames, SplineCurves, SplineSurfaces, SurfaceKind,
};
use catallax_import::mesh::ClosedMesh;
pub use catallax_import::mesh::fit::{FitOptions, FittedFace, FittedSurface, Unfitted};
use catallax_import::mesh::fit::{FittedSolid, fit_solid};
use catallax_import::mesh::skin::Skin;
use catallax_import::tolerant::opened::{BodyView, OpenedStep};
use catallax_measure::{Accuracy, volume};
use catallax_mesh::{PreviewMesh, preview_body, preview_mesh_body, preview_numerical_body};
use catallax_numbers::{
    Decider, Rational, Refusal, current_operation_work, operation_budget_active, refund_on_refusal,
    shared_attempt, with_operation_budget,
};
use catallax_recipe::{FileRef, Number, Operation, Pose, Recipe};

/// One mesh of a scene.
#[derive(Clone, Copy, Debug)]
pub struct SceneMesh<'a> {
    /// Vertex positions. Vertices at one position are one vertex, however many
    /// times the file repeats them for normals or textures.
    pub points: &'a [[f64; 3]],
    /// Triangles, counter-clockwise seen from outside.
    pub triangles: &'a [[u32; 3]],
    /// Millimetres per unit of `points`.
    pub millimetres_per_unit: f64,
}

/// How a recipe imports a solid's file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolidFile {
    /// STEP, through `import_step`.
    Step,
    /// OBJ, through `import_mesh`: the exact solid the mesh bounds, with flat faces.
    Mesh,
}

/// A checked solid made from a mesh.
#[derive(Clone, Debug)]
pub struct MeshSolid {
    /// The file to keep with the document.
    pub file: Vec<u8>,
    /// Its SHA-256.
    pub sha256: String,
    /// How the recipe reads it.
    pub kind: SolidFile,
    /// Where the solid goes in the mesh's frame. A part turned in its file is
    /// fitted square to its own faces.
    pub pose: Pose,
    /// Whether the recipe can import it, so that fillets and cuts can follow.
    /// When false the solid still opens through
    /// [`open_step_placed`](catallax_import::tolerant::opened::open_step_placed)
    /// with [`Self::pose`], which gives it display, measurement and direct
    /// edits where the mesh is. It is also false when the deadline or
    /// the work allowance ended before the recipe importer had answered.
    pub takes_features: bool,
    /// The faces, each with its import key, the triangles it replaces and its
    /// distance from them. A flat solid's faces are planes at no distance, and
    /// `facet` where fitting was asked for.
    pub faces: Vec<FittedFace>,
    /// The areas that kept flat facets, each with the reason.
    pub unfitted: Vec<Unfitted>,
    /// The largest distance found between the mesh and the solid, in
    /// millimetres, never above the stated tolerance: from a grid of points on
    /// every triangle to the solid, and from points along every edge of the
    /// solid to the mesh. Zero for [`SolidFile::Mesh`].
    pub deviation_mm: f64,
    /// Input triangles that repeat a corner. They have no area and bound
    /// nothing, so they are left out.
    pub empty_triangles: Vec<u32>,
}

impl MeshSolid {
    /// The recipe operation that imports the solid. Pass [`Self::file`] in
    /// `ImportFiles` under [`Self::sha256`].
    pub fn import(&self, name: &str) -> Operation {
        match self.kind {
            SolidFile::Step => step_import(name, &self.sha256, self.pose.clone()),
            SolidFile::Mesh => Operation::ImportMesh {
                file: FileRef {
                    name: format!("{name}.obj"),
                    sha256: self.sha256.clone(),
                },
                pose: self.pose.clone(),
                scale: Number::from(1),
            },
        }
    }
}

/// Runs one request under the caller's deadline and work allowance.
fn bounded<T>(dec: &mut Decider, run: impl FnOnce(&mut Decider) -> T) -> T {
    let deadline = dec.deadline();
    let run = || catallax_import::with_deadline(deadline, || run(dec));
    if operation_budget_active() {
        run()
    } else {
        // Each step says itself what it does when the allowance ends.
        with_operation_budget(crate::TARGET_BUILD_WORK, run).0
    }
}

/// Whether the recipe importer takes the file. It has to finish to say so: an
/// importer that runs out of time or work counts as a no.
fn recipe_takes(import: Operation, sha256: &str, file: &[u8], dec: &mut Decider) -> bool {
    if current_operation_work().exhausted {
        return false;
    }
    let Ok(mut step) = serde_json::to_value(import) else {
        return false;
    };
    step["id"] = "part".into();
    let text = serde_json::json!({"format": "catallax-recipe/5", "name": "part",
        "steps": [step], "result": "part"});
    let Ok(recipe) = Recipe::parse(&text.to_string()) else {
        return false;
    };
    let files = ImportFiles::from([(sha256.to_owned(), file)]);
    let (built, spent) = shared_attempt(u64::MAX, || evaluate_with_files(&recipe, &files, dec));
    built.is_ok() && spent.is_none() && dec.check_deadline_if_set().is_ok()
}

/// The recipe step that imports a STEP file.
fn step_import(name: &str, sha256: &str, pose: Pose) -> Operation {
    Operation::ImportStep {
        file: FileRef {
            name: format!("{name}.step"),
            sha256: sha256.to_owned(),
        },
        source_solid: None,
        pose,
    }
}

/// Fits a mesh and asks whether features can follow. A fit that gives up hands
/// its work back.
fn fitted(
    mesh: &ClosedMesh,
    options: &FitOptions,
    dec: &mut Decider,
) -> Result<FittedSolid, Refusal> {
    let mut solid = refund_on_refusal(|| fit_solid(mesh, options, dec))?;
    if !solid.takes_features {
        let import = step_import("part", &solid.sha256, solid.pose.clone());
        solid.takes_features = recipe_takes(import, &solid.sha256, &solid.step, dec);
    }
    Ok(solid)
}

/// The plane of a mesh triangle, facing out of the material.
fn plane_of(mesh: &ClosedMesh, triangle: u32) -> FittedSurface {
    let corners = mesh.triangles()[triangle as usize].map(|v| mesh.vertex(v));
    let side =
        |to: usize| -> [Rational; 3] { std::array::from_fn(|i| &corners[to][i] - &corners[0][i]) };
    let (u, v) = (side(1), side(2));
    let normal: [Rational; 3] = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &(&u[j] * &v[k]) - &(&u[k] * &v[j])
    });
    // Scaled first, so that a small triangle's normal does not vanish.
    let largest = normal.iter().map(Rational::abs).max().expect("three parts");
    let normal = normal.map(|x| {
        x.checked_div(&largest)
            .expect("a mesh triangle has an area")
            .to_f64_nearest()
    });
    let length = normal.iter().map(|x| x * x).sum::<f64>().sqrt();
    FittedSurface::Plane {
        origin: corners[0].each_ref().map(Rational::to_f64_nearest),
        normal: normal.map(|x| x / length),
    }
}

/// Turns a closed mesh into a checked solid.
///
/// With `fit`, planes, cylinders, cones, spheres and tori replace the
/// triangles they hold within its tolerance. An area none of them fits keeps
/// its flat facets and is listed in [`MeshSolid::unfitted`]. When no curved
/// face fits, too many faces would remain, or the deadline or work allowance
/// ends first, the whole mesh stays flat and the list says why. Without `fit`
/// it always stays flat. A face that would pass through another one goes back
/// to its facets.
///
/// Nothing is repaired. A mesh that does not bound a solid is refused with the
/// reader's reason: `import.mesh-open`, `import.mesh-orientation`,
/// `import.mesh-crossing`, `import.mesh-degenerate`, `import.mesh-winding`,
/// `import.mesh-nonmanifold-edge`, `import.mesh-pinched-vertex` or
/// `import.mesh-too-large`. `scene.mesh` refuses arrays that make no mesh.
pub fn solid_from_mesh(
    mesh: &SceneMesh,
    fit: Option<&FitOptions>,
    dec: &mut Decider,
) -> Result<MeshSolid, Refusal> {
    crate::measured(|| {
        let refuse = |detail: &str| Err(Refusal::new("scene.mesh", detail));
        let scale = mesh.millimetres_per_unit;
        if !(scale.is_finite() && scale > 0.0) {
            return refuse("the units must be a positive length");
        }
        dec.charge_work((mesh.points.len() + mesh.triangles.len()) as u64)?;
        let points: Vec<[f64; 3]> = mesh
            .points
            .iter()
            .map(|p| p.map(|x| x * scale + 0.0))
            .collect();
        if points.iter().flatten().any(|x| !x.is_finite()) {
            return refuse("a vertex position is not a finite number");
        }
        let count = points.len();
        if mesh
            .triangles
            .iter()
            .flatten()
            .any(|&v| v as usize >= count)
        {
            return refuse("a triangle names a vertex the mesh does not have");
        }
        let mut text = String::new();
        let mut ids: HashMap<[u64; 3], u32> = HashMap::new();
        let mut weld = |v: u32, text: &mut String| -> u32 {
            let p = points[v as usize];
            let next = ids.len() as u32;
            *ids.entry(p.map(f64::to_bits)).or_insert_with(|| {
                text.push_str(&format!("v {} {} {}\n", p[0], p[1], p[2]));
                next
            })
        };
        let mut faces = String::new();
        let mut kept = Vec::new();
        let mut empty_triangles = Vec::new();
        for (t, triangle) in mesh.triangles.iter().enumerate() {
            let [a, b, c] = triangle.map(|v| weld(v, &mut text) + 1);
            if a == b || b == c || c == a {
                empty_triangles.push(t as u32);
            } else {
                faces.push_str(&format!("f {a} {b} {c}\n"));
                kept.push(t as u32);
            }
        }
        if kept.is_empty() {
            return refuse("the mesh has no triangles");
        }
        text.push_str(&faces);
        let file = text.into_bytes();
        let closed = ClosedMesh::read(&file, &Rational::one(), dec)?;
        let original = |triangles: Vec<u32>| -> Vec<u32> {
            triangles.into_iter().map(|t| kept[t as usize]).collect()
        };
        // Read before fitting, which may use up the time or the allowance.
        let flat = closed.planar_faces(&[], dec)?;
        let mut unfitted = Vec::new();
        if let Some(options) = fit {
            match bounded(dec, |dec| fitted(&closed, options, dec)) {
                Ok(solid) => {
                    return Ok(MeshSolid {
                        file: solid.step,
                        sha256: solid.sha256,
                        kind: SolidFile::Step,
                        pose: solid.pose,
                        takes_features: solid.takes_features,
                        faces: solid
                            .faces
                            .into_iter()
                            .map(|f| FittedFace {
                                triangles: original(f.triangles),
                                ..f
                            })
                            .collect(),
                        unfitted: solid
                            .unfitted
                            .into_iter()
                            .map(|u| Unfitted {
                                triangles: original(u.triangles),
                                ..u
                            })
                            .collect(),
                        deviation_mm: solid.deviation_mm,
                        empty_triangles,
                    });
                }
                // The mesh is a sound solid either way; only its fit was refused.
                Err(refusal)
                    if matches!(
                        refusal.code,
                        "mesh-fit.free-form" | "mesh-fit.no-curved-face"
                    ) =>
                {
                    unfitted.push(Unfitted {
                        reason: refusal.detail.to_string(),
                        triangles: kept.clone(),
                    });
                }
                Err(refusal) if refusal.code == "mesh-fit.not-solid" => {
                    unfitted.push(Unfitted {
                        reason: "the fitted faces did not pass the solid checks".into(),
                        triangles: kept.clone(),
                    });
                }
                Err(refusal)
                    if matches!(
                        refusal.code,
                        "numbers.deadline" | "numbers.operation-budget"
                    ) =>
                {
                    unfitted.push(Unfitted {
                        reason: "fitting its faces took too long".into(),
                        triangles: kept.clone(),
                    });
                }
                Err(refusal) => return Err(refusal),
            }
        }
        Ok(MeshSolid {
            sha256: catallax_import::sha256_hex(&file),
            file,
            kind: SolidFile::Mesh,
            pose: Pose::identity(),
            takes_features: true,
            faces: flat
                .into_iter()
                .map(|face| FittedFace {
                    key: face.key(),
                    surface: plane_of(&closed, face.triangles[0]),
                    triangles: original(face.triangles),
                    deviation_mm: 0.0,
                    facet: fit.is_some(),
                })
                .collect(),
            unfitted,
            deviation_mm: 0.0,
            empty_triangles,
        })
    })
}

/// Turns the arrays of a USD `BrepArray` prim into checked solids, one answer
/// for each boundary representation it holds.
///
/// [`BrepSolid::step`] goes to an `import_step` step, and its faces are keyed
/// with their index in the prim, so per-face materials can follow. Arrays that
/// do not fit together refuse the whole prim. See
/// [`solids`](catallax_import::brep_array::solids) for the refusals. This entry
/// adds two: `brep-array.inside-out` also for a solid region that faces inwards
/// or cannot be shown to face outwards, and `brep-array.overlap` for solid
/// regions that share material. Solids that share only a face, an edge or a
/// corner open, without features.
pub fn solids_from_brep_array(
    array: &BrepArray,
    millimetres_per_unit: f64,
    dec: &mut Decider,
) -> Result<Vec<Result<BrepSolid, Refusal>>, Refusal> {
    crate::measured(|| {
        bounded(dec, |dec| {
            catallax_import::brep_array::solids(array, millimetres_per_unit, dec)?
                .into_iter()
                .map(|solid| match solid {
                    Ok(solid) => checked(solid, dec),
                    Err(refusal) => Ok(Err(refusal)),
                })
                .collect()
        })
    })
}

/// Checks which way each solid faces and that no two overlap, then asks whether
/// features can follow.
fn checked(mut solid: BrepSolid, dec: &mut Decider) -> Result<Result<BrepSolid, Refusal>, Refusal> {
    let mut skins: Vec<Skin> = Vec::new();
    for i in 0..solid.opened.bodies().len() {
        let refuse = |why: &str| {
            let detail = format!("solid {} {why}", i + 1);
            Ok(Err(Refusal::new("brep-array.inside-out", detail)))
        };
        // Opening turns what a file has the wrong way round. Data of a scene says it by
        // its arrays, and one that says it wrong is not taken.
        if !solid.opened.turned_faces(i).is_empty() {
            return refuse("faces inwards");
        }
        let proved = proved_outward(&solid.opened, i, dec)?;
        if proved == Some(false) {
            return refuse("faces inwards");
        }
        let skin = match skin(&solid.opened, i, dec) {
            Ok(skin) => skin,
            Err(refusal) if refusal.code.starts_with("numbers.") => return Err(refusal),
            Err(_) => None,
        };
        let Some(skin) = skin else {
            return refuse("could not be shown to face outwards");
        };
        match (skin.faces_out(), proved) {
            (Some(true), _) | (None, Some(true)) => {}
            (Some(false), _) => return refuse("faces inwards"),
            (None, _) => return refuse("could not be shown to face outwards"),
        }
        // The importer proves this for exact bodies only.
        let exact = matches!(solid.opened.body(i), Some(BodyView::Certified { .. }));
        if !exact && skin.crosses_itself(dec)? {
            return Ok(Err(Refusal::new(
                "brep-array.not-solid",
                "some of its faces pass through each other",
            )));
        }
        for (j, other) in skins.iter().enumerate() {
            if skin.overlaps(other, dec)? {
                return Ok(Err(Refusal::new(
                    "brep-array.overlap",
                    format!("solids {} and {} overlap", j + 1, i + 1),
                )));
            }
        }
        skins.push(skin);
    }
    if !solid.takes_features {
        let import = step_import("part", &solid.sha256, Pose::identity());
        solid.takes_features = recipe_takes(import, &solid.sha256, &solid.step, dec);
    }
    Ok(Ok(solid))
}

/// Whether an exact body's volume is proved positive, or proved negative.
/// `None` for other bodies and where the proof does not finish.
fn proved_outward(
    opened: &OpenedStep,
    index: usize,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let Some(BodyView::Certified { model, body }) = opened.body(index) else {
        return Ok(None);
    };
    // Only the sign counts.
    let accuracy = Accuracy {
        relative: Rational::from_ratio(1, 1000).expect("a nonzero denominator"),
        ..Accuracy::default()
    };
    let volume = refund_on_refusal(|| volume(model, body, &accuracy, dec));
    dec.check_deadline()?;
    Ok(volume.ok().and_then(|v| {
        if v.value.lo > Rational::zero() {
            Some(true)
        } else if v.value.hi < Rational::zero() {
            Some(false)
        } else {
            None
        }
    }))
}

/// The display triangles of one opened body.
fn skin(opened: &OpenedStep, index: usize, dec: &mut Decider) -> Result<Option<Skin>, Refusal> {
    fn read<F, E>(mesh: &PreviewMesh<F, E>) -> Option<Skin> {
        let triangles: Vec<_> = mesh
            .faces
            .iter()
            .enumerate()
            .flat_map(|(face, f)| {
                mesh.triangles[f.triangles.clone()]
                    .iter()
                    .map(move |t| (t.vertices, face))
            })
            .collect();
        Skin::new(&mesh.positions, &triangles)
    }
    let options = Default::default();
    Ok(match opened.body(index) {
        Some(BodyView::Certified { model, body }) => {
            read(&preview_mesh_body(model, body, &options, dec)?)
        }
        Some(BodyView::Numerical(body)) => read(&preview_numerical_body(body, &options, dec)?),
        Some(BodyView::Tolerant { import, body }) => {
            let filled = import.filled_to_draw(body, dec)?;
            read(&preview_body(&filled.model, filled.body, &options, dec)?)
        }
        Some(BodyView::Surfaces { .. }) | None => None,
    })
}
