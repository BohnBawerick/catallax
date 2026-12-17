//! The source-keyed intermediate of an IGES file's trimmed (144) and bounded
//! (143) surfaces, read before anything is chained or sewn.
//!
//! Strict reading converts each [`SourcePatch`] at once and refuses as it
//! always has. The repair route keeps them: every piece keeps its directory
//! entry and written direction, every boundary its trim preference and both
//! curve spaces, so a repair can name exactly what it would move and leave the
//! rest as written. Entity keys are scoped to the source's SHA-256.

use crate::ImportRefusal;
use crate::iges_revolution::{RawRevolution, ReadSurface};
use crate::iges_sew::Piece;

/// A trimmed or bounded surface as written.
#[derive(Clone, Debug)]
pub(crate) struct SourcePatch {
    /// The face key: the surface entity's directory entry followed by the
    /// instances it is read through, such as `"D13"` or `"D13/D41"`.
    pub key: String,
    /// The 143 or 144 directory entry.
    pub entity: usize,
    /// 143 or 144.
    pub kind: u32,
    /// The support surface's directory entry.
    pub support: usize,
    /// The support read exactly, or strict reading's refusal of it.
    pub surface: Result<ReadSurface, ImportRefusal>,
    /// A surface of revolution's data as written, which the repair route
    /// reconciles when strict reading refuses them.
    pub revolution: Option<RawRevolution>,
    /// Whether an outer boundary is written. Otherwise the support's own
    /// domain bounds the face.
    pub outer_given: bool,
    /// Boundaries in written order, the outer one first when it is written.
    pub boundaries: Vec<SourceBoundary>,
}

/// One boundary entity of a patch.
#[derive(Clone, Debug)]
pub(crate) struct SourceBoundary {
    /// The 141 or 142 directory entry.
    pub entity: usize,
    /// What it holds, or strict reading's refusal of it.
    pub read: Result<BoundaryRead, ImportRefusal>,
}

/// A boundary's curves as written.
#[derive(Clone, Debug)]
pub(crate) struct BoundaryRead {
    /// The written trim preference (142 PREF, 141 PREF): 0 unspecified, 1
    /// parameter space, 2 model space, 3 either. Reading uses model space.
    pub preference: Option<usize>,
    /// Model-space curve entries, in written order.
    pub model_curves: Vec<usize>,
    /// Parameter-space curve entries, kept as written and not read.
    pub parameter_curves: Vec<usize>,
    /// Model-space pieces in written order, composite curves flattened and
    /// zero-length lines left out, each in its own written direction.
    pub pieces: Vec<Piece>,
}
