//! Unproved display meshes. None of these records carries a geometric certificate.

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Debug,
    ops::Range,
};

use catallax_import::tolerant::Filled;
use catallax_numbers::{Decider, Rational, Refusal, refund_on_refusal};
use catallax_topology::{BodyId, EdgeId, FaceId, Model};

use crate::{Mesh, MeshOptions, Triangle};

mod body;
mod breaks;
pub(crate) mod chart;
mod crease;
mod cut;
pub(crate) mod edges;
mod imported;
mod numerical;
mod places;
mod region;
mod shell;
mod sides;
#[cfg(test)]
mod table;
mod turning;
mod untie;
pub(crate) use body::mm;
pub use body::preview_body;
pub(crate) use region::optional;
pub(crate) mod strips;

/// Visual sampling targets, not promised deviation bounds.
#[derive(Clone, Debug)]
pub struct PreviewOptions {
    /// Target chord distance in millimetres. No whole-face bound is claimed.
    pub chord_tolerance: Rational,
    /// Target normal angle in radians. No whole-face bound is claimed.
    pub angular_deviation: Option<Rational>,
    /// Limit on generated vertices, including temporary periodic chart copies.
    /// Also caps candidate visits and added edge references during vertex-weld repair.
    pub max_vertices: usize,
}

impl Default for PreviewOptions {
    fn default() -> Self {
        Self::from(&MeshOptions::default())
    }
}

impl From<&MeshOptions> for PreviewOptions {
    fn from(options: &MeshOptions) -> Self {
        Self {
            chord_tolerance: options.chord_tolerance.clone(),
            angular_deviation: options.angular_deviation.clone(),
            max_vertices: options.max_vertices,
        }
    }
}

/// A face's pickable triangles, without accuracy or quality claims.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PreviewFace<F = FaceId> {
    /// The model's face, or its name in the file.
    pub face: F,
    /// Contiguous range in [`PreviewMesh::triangles`].
    pub triangles: Range<usize>,
}

/// A pickable B-rep edge, without a deviation claim.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PreviewEdge<E = EdgeId> {
    /// The model's edge, or its name in the file.
    pub edge: E,
    /// Polyline in edge direction. Closed edges repeat their first vertex.
    pub vertices: Vec<usize>,
}

/// A face or an edge missing from a body's display, with the reason.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PreviewOmission<F = FaceId, E = EdgeId> {
    /// A face with no triangles here.
    Face {
        /// Its handle or entity name.
        face: F,
        /// Why it was left out.
        reason: Refusal,
    },
    /// An edge with no polyline here.
    Edge {
        /// Its handle or entity name.
        edge: E,
        /// Why it was left out.
        reason: Refusal,
    },
}

impl<F, E> PreviewOmission<F, E> {
    /// Why it was left out.
    pub fn reason(&self) -> &Refusal {
        match self {
            Self::Face { reason, .. } | Self::Edge { reason, .. } => reason,
        }
    }
    pub(crate) fn into_reason(self) -> Refusal {
        match self {
            Self::Face { reason, .. } | Self::Edge { reason, .. } => reason,
        }
    }
}

/// Explicitly unproved display data. Not an `Answer<Mesh>` or an export mesh.
///
/// B-rep handles resolve through the retained model; source keys through its file. No
/// watertightness, deviation, angular, aspect, or export guarantee is made.
/// There is deliberately no conversion to [`crate::Mesh`] and no export writer.
#[derive(Clone, Debug, PartialEq)]
pub struct PreviewMesh<F = FaceId, E = EdgeId> {
    /// Binary64 millimetre coordinates.
    pub positions: Vec<[f64; 3]>,
    /// Face-labelled triangles following the input's stated surface sense.
    pub triangles: Vec<Triangle<F>>,
    /// Per-face picking ranges, with no bounds.
    pub faces: Vec<PreviewFace<F>>,
    /// Shared topological edge polylines, with no bounds.
    pub edges: Vec<PreviewEdge<E>>,
    /// What the body has and this display does not show. Empty for a whole one.
    pub omitted: Vec<PreviewOmission<F, E>>,
}

impl<F, E> Default for PreviewMesh<F, E> {
    fn default() -> Self {
        Self {
            positions: Vec::new(),
            triangles: Vec::new(),
            faces: Vec::new(),
            edges: Vec::new(),
            omitted: Vec::new(),
        }
    }
}

impl PreviewMesh {
    pub(crate) fn from_mesh(mesh: Mesh) -> Self {
        Self {
            positions: mesh.positions,
            triangles: mesh.triangles,
            faces: mesh
                .faces
                .into_iter()
                .map(|face| PreviewFace {
                    face: face.face,
                    triangles: face.triangles,
                })
                .collect(),
            edges: mesh
                .edges
                .into_iter()
                .map(|edge| PreviewEdge {
                    edge: edge.edge,
                    vertices: edge.vertices,
                })
                .collect(),
            omitted: Vec::new(),
        }
    }
}

impl PreviewMesh {
    /// The drawing of a body that was read from a file, by the names that its faces and
    /// edges have there.
    pub fn named(self, file: &Filled) -> PreviewMesh<String, String> {
        let faces: BTreeMap<FaceId, &String> = file
            .faces
            .iter()
            .map(|(name, face)| (*face, name))
            .collect();
        let edges: BTreeMap<EdgeId, &String> = (file.edges.iter())
            .filter_map(|(name, edge)| Some(((*edge)?, name)))
            .collect();
        let face = |face: FaceId| faces[&face].clone();
        let edge = |edge: EdgeId| edges[&edge].clone();
        PreviewMesh {
            positions: self.positions,
            triangles: (self.triangles.into_iter())
                .map(|triangle| Triangle {
                    vertices: triangle.vertices,
                    face: face(triangle.face),
                })
                .collect(),
            faces: (self.faces.into_iter())
                .map(|drawn| PreviewFace {
                    face: face(drawn.face),
                    triangles: drawn.triangles,
                })
                .collect(),
            edges: (self.edges.into_iter())
                .map(|drawn| PreviewEdge {
                    edge: edge(drawn.edge),
                    vertices: drawn.vertices,
                })
                .collect(),
            omitted: (self.omitted.into_iter())
                .map(|omission| match omission {
                    PreviewOmission::Face { face: at, reason } => PreviewOmission::Face {
                        face: face(at),
                        reason,
                    },
                    PreviewOmission::Edge { edge: at, reason } => PreviewOmission::Edge {
                        edge: edge(at),
                        reason,
                    },
                })
                .collect(),
        }
    }
}

impl<F: Clone + Ord + Debug, E> PreviewMesh<F, E> {
    /// Refuses a drawing that does not close into a solid, and names the faces that are
    /// missing or open. Ask before a drawing leaves as an STL, a 3MF or a 3D PDF.
    ///
    /// Every side of a triangle has another triangle on its other hand, which runs it the
    /// other way. Corners at one place are one, whichever face lists them. A face left out
    /// because it has no area leaves nothing open.
    pub fn closed(&self) -> Result<(), Refusal> {
        const NAMED: usize = 8;
        let mut places = BTreeMap::new();
        let place: Vec<usize> = self
            .positions
            .iter()
            .map(|point| {
                let next = places.len();
                *places
                    .entry(point.map(|value| (value + 0.0).to_bits()))
                    .or_insert(next)
            })
            .collect();
        let mut sides = Vec::with_capacity(self.triangles.len() * 3);
        for (index, triangle) in self.triangles.iter().enumerate() {
            let [a, b, c] = triangle.vertices.map(|at| place[at]);
            // One with two corners at one place draws nothing.
            if a == b || b == c || c == a {
                continue;
            }
            for (from, to) in [(a, b), (b, c), (c, a)] {
                sides.push((from.min(to), from.max(to), from < to, index));
            }
        }
        sides.sort_unstable();
        let mut open = 0usize;
        let mut faces = BTreeSet::new();
        for side in sides.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
            let forward = side.iter().filter(|side| side.2).count();
            if 2 * forward != side.len() {
                open += 1;
                faces.extend(side.iter().map(|side| self.triangles[side.3].face.clone()));
            }
        }
        if open == 0 && !sides.is_empty() {
            return Ok(());
        }
        let missing = self.omitted.iter().filter_map(|omission| match omission {
            PreviewOmission::Face { face, reason } if reason.code != WITHOUT_AREA => {
                Some(format!("{face:?} is missing ({})", reason.detail))
            }
            _ => None,
        });
        let beside = faces.iter().map(|face| format!("{face:?} is open"));
        let named: Vec<String> = missing.chain(beside).take(NAMED).collect();
        Err(Refusal::new(
            "mesh.preview-not-closed",
            format!(
                "the drawing has {open} open sides: face {}",
                named.join(", face ")
            ),
        ))
    }
}

/// Why a face without area is left out.
pub(crate) const WITHOUT_AREA: &str = "mesh.preview-face-without-area";

/// Refuses the drawing of a solid that holds less than nothing: every triangle looks into
/// it, so it is not the solid that it is given out for. A drawing with something left out
/// or an open side says nothing, and neither does one that is as thin as its chords.
/// `options` are those it was drawn with. An exact solid is measured with a proof instead.
fn looking_out<F, E>(
    mesh: PreviewMesh<F, E>,
    options: &PreviewOptions,
) -> Result<PreviewMesh<F, E>, Refusal> {
    let Some(origin) = mesh.positions.first().filter(|_| mesh.omitted.is_empty()) else {
        return Ok(mesh);
    };
    let sub = |a: [f64; 3], b: &[f64; 3]| -> [f64; 3] { std::array::from_fn(|i| a[i] - b[i]) };
    let (mut volume, mut area, mut open) = (0.0, 0.0, [0.0; 3]);
    for triangle in &mesh.triangles {
        let [a, b, c] = triangle.vertices.map(|at| sub(mesh.positions[at], origin));
        let ([p, q], mut normal) = ([sub(b, &a), sub(c, &a)], [0.0; 3]);
        for i in 0..3 {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            normal[i] = 0.5 * (p[j] * q[k] - p[k] * q[j]);
            open[i] += normal[i];
        }
        volume += (0..3).map(|i| a[i] * normal[i]).sum::<f64>() / 3.0;
        area += normal.iter().map(|x| x * x).sum::<f64>().sqrt();
    }
    let closed = open.iter().all(|x| x.abs() <= 1e-6 * area);
    if closed && volume < -area * options.chord_tolerance.to_f64_nearest() {
        return Err(Refusal::new(
            "mesh.preview-no-volume",
            format!(
                "the body holds {volume:.6} cubic millimetres as it is drawn: its faces look \
                 into it, so it is not a solid"
            ),
        ));
    }
    Ok(mesh)
}

fn validate(options: &PreviewOptions) -> Result<(), Refusal> {
    if options.chord_tolerance <= Rational::zero()
        || options.max_vertices < 4
        || options
            .angular_deviation
            .as_ref()
            .is_some_and(|v| *v <= Rational::zero())
    {
        return Err(Refusal::new(
            "mesh.preview-invalid-options",
            "visual targets must be positive and max_vertices at least four",
        ));
    }
    Ok(())
}

/// Samples the retained B-rep for display, without certifying its triangles.
/// Its topological edge polylines are sampled once for all incident faces.
///
/// A geometry or resource refusal at the requested detail selects a coarser
/// sampled grid. The call preserves cancellation and the caller's resource
/// limits, and refuses if even the coarsest preview will not fit.
pub fn preview_mesh_body(
    model: &Model,
    body: BodyId,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh, Refusal> {
    preview_checked(model, body, options, dec).map(PreviewMesh::joined)
}

/// What a refusal says where chords of two edges of one face cross.
pub(crate) const CROSSED: &str = "boundary polylines cross at this display accuracy";
/// How often the boundary is read four times finer where its chords cross.
const FINER: usize = 4;

pub(crate) fn preview_checked(
    model: &Model,
    body: BodyId,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh, Refusal> {
    validate(options)?;
    if let Some(preview) = crate::moved::preview(model, body, options, dec)? {
        return Ok(preview);
    }
    let draw = |options: &PreviewOptions, dec: &mut Decider| {
        refund_on_refusal(|| {
            if let Some(preview) =
                crate::triangulate::shared_spline_preview(model, body, options, dec)
            {
                return preview;
            }
            if crate::junction::present(model, body) {
                return crate::junction::preview(model, body, options, dec);
            }
            crate::triangulate::build_preview(model, body, options, None, dec)
        })
    };
    let mut direct = draw(options, dec);
    // Two edges closer to each other than their chords are to them may cross as
    // chords. A coarser grid only crosses them more.
    let mut finer = options.clone();
    for _ in 0..FINER {
        if !matches!(&direct, Err(refusal) if refusal.detail.contains(CROSSED)) {
            break;
        }
        finer.chord_tolerance = finer.chord_tolerance.mul_pow2(-2);
        direct = draw(&finer, dec);
    }
    if matches!(&direct, Err(refusal) if refusal.detail.contains(CROSSED)) {
        // Chords that never part belong to edges that touch.
        let touching = refund_on_refusal(|| numerical::of_exact(model, body, options, dec));
        if touching.is_ok() {
            return touching;
        }
    }
    direct.or_else(|direct_refusal| {
        coarsen(options, dec, |divisions, tolerance, dec| {
            crate::float::grid::build(model, body, options, divisions, tolerance, dec)
        })
        .map_err(|coarse_refusal| {
            // A fallback that cannot draw the body is not a new public
            // outcome. Cancellation or real exhaustion still takes priority.
            if coarse_refusal.code == "numbers.deadline"
                || catallax_numbers::current_operation_work().exhausted
            {
                coarse_refusal
            } else {
                direct_refusal
            }
        })
    })
}

/// Draws the retained numerical fit without claiming a bound to its source.
/// Face and edge keys belong to the numerical definition.
pub fn preview_numerical_body(
    body: &catallax_topology::numerical::NumericalBody,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh<String, String>, Refusal> {
    validate(options)?;
    numerical::preview(body, options, dec).map(PreviewMesh::joined)
}

fn coarsen<T>(
    options: &PreviewOptions,
    dec: &mut Decider,
    mut build: impl FnMut(u32, f64, &mut Decider) -> Result<T, Refusal>,
) -> Result<T, Refusal> {
    let chord = options
        .chord_tolerance
        .to_f64_nearest()
        .clamp(f64::MIN_POSITIVE, f64::MAX);
    for (divisions, scale) in [(16, 1.0), (8, 4.0), (4, 16.0), (2, 64.0)] {
        dec.check_deadline()?;
        if let Ok(preview) =
            refund_on_refusal(|| build(divisions, (chord * scale).min(f64::MAX), dec))
        {
            return Ok(preview);
        }
    }
    dec.check_deadline()?;
    build(1, f64::MAX, dec)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A corner of a cube of 10 mm drawn from outside, from inside, and with a side open.
    #[test]
    fn a_solid_drawn_from_inside_is_refused() {
        let drawn = |faces: &[[usize; 3]]| PreviewMesh::<String, String> {
            positions: vec![
                [5.0, 5.0, 5.0],
                [15.0, 5.0, 5.0],
                [5.0, 15.0, 5.0],
                [5.0, 5.0, 15.0],
            ],
            triangles: faces
                .iter()
                .map(|vertices| Triangle {
                    vertices: *vertices,
                    face: "face".to_owned(),
                })
                .collect(),
            ..PreviewMesh::default()
        };
        let options = PreviewOptions::default();
        let out = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
        let inside = out.map(|[a, b, c]| [a, c, b]);
        assert!(looking_out(drawn(&out), &options).is_ok());
        let refusal = looking_out(drawn(&inside), &options).unwrap_err();
        assert_eq!(refusal.code, "mesh.preview-no-volume");
        assert!(looking_out(drawn(&inside[..3]), &options).is_ok());
    }
}
