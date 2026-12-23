//! Checked solids from scene geometry: closed meshes and USD `BrepArray` data.
//!
//! The caller reads the scene file. These entries take plain arrays, in the
//! part's own frame, and answer with a file the recipe can import. Keep each
//! part's placement in the assembly; do not bake it into the arrays.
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

use std::collections::{BTreeMap, HashMap};

pub use catallax_import::brep_array::{
    BrepArray, BrepSolid, CurveKind, Frames, SplineCurves, SplineSurfaces, SurfaceKind,
};
use catallax_import::mesh::ClosedMesh;
use catallax_import::mesh::fit::fit_solid;
pub use catallax_import::mesh::fit::{FitOptions, FittedFace, FittedSurface, Unfitted};
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::{FileRef, Number, Operation, Pose};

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
    /// [`open_step`](catallax_import::tolerant::opened::open_step), which gives
    /// it display, measurement and direct edits.
    pub takes_features: bool,
    /// The fitted faces, each with its import key, the triangles it replaces
    /// and its distance from them. Empty for [`SolidFile::Mesh`].
    pub faces: Vec<FittedFace>,
    /// The areas that kept flat facets, each with the reason.
    pub unfitted: Vec<Unfitted>,
    /// The largest distance found between the mesh and the solid, in
    /// millimetres, never above the stated tolerance: over a grid of points on
    /// every triangle, and over the vertices along every edge. Zero for
    /// [`SolidFile::Mesh`].
    pub deviation_mm: f64,
    /// Input triangles that repeat a corner. They have no area and bound
    /// nothing, so they are left out.
    pub empty_triangles: Vec<u32>,
}

impl MeshSolid {
    /// The recipe operation that imports the solid. Pass [`Self::file`] in
    /// `ImportFiles` under [`Self::sha256`].
    pub fn import(&self, name: &str) -> Operation {
        let file = |extension: &str| FileRef {
            name: format!("{name}.{extension}"),
            sha256: self.sha256.clone(),
        };
        match self.kind {
            SolidFile::Step => Operation::ImportStep {
                file: file("step"),
                source_solid: None,
                pose: self.pose.clone(),
                decisions: BTreeMap::new(),
            },
            SolidFile::Mesh => Operation::ImportMesh {
                file: file("obj"),
                pose: self.pose.clone(),
                scale: Number::from(1),
            },
        }
    }
}

/// Turns a closed mesh into a checked solid.
///
/// With `fit`, planes, cylinders, cones, spheres and tori replace the
/// triangles they hold within its tolerance. An area none of them fits keeps
/// its flat facets and is listed in [`MeshSolid::unfitted`]. When no curved
/// face fits, or too much of the mesh is free-form, the whole mesh stays flat
/// and the list says why. Without `fit` it always stays flat.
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
    let mut unfitted = Vec::new();
    if let Some(options) = fit {
        match fit_solid(&closed, options, dec) {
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
            Err(refusal) => return Err(refusal),
        }
    }
    Ok(MeshSolid {
        sha256: catallax_import::sha256_hex(&file),
        file,
        kind: SolidFile::Mesh,
        pose: Pose::identity(),
        takes_features: true,
        faces: Vec::new(),
        unfitted,
        deviation_mm: 0.0,
        empty_triangles,
    })
}

/// Turns the arrays of a USD `BrepArray` prim into checked solids, one answer
/// for each boundary representation it holds.
///
/// [`BrepSolid::step`] goes to an `import_step` step, and its faces are keyed
/// with their index in the prim, so per-face materials can follow. Arrays that
/// do not fit together refuse the whole prim. See
/// [`solids`](catallax_import::brep_array::solids) for the refusals.
pub fn solids_from_brep_array(
    array: &BrepArray,
    millimetres_per_unit: f64,
    dec: &mut Decider,
) -> Result<Vec<Result<BrepSolid, Refusal>>, Refusal> {
    catallax_import::brep_array::solids(array, millimetres_per_unit, dec)
}
