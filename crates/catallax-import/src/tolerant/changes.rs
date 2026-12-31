//! What was changed of a body when it was opened.

use serde::{Deserialize, Serialize};

/// A repair that a body needed when it was opened. The file is never changed.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Change {
    /// Two finite free edges were matched by geometry and endpoint identity.
    EdgesSewn {
        /// Source body.
        body: String,
        /// Retained EDGE_CURVE.
        retained: String,
        /// Replaced EDGE_CURVE; original geometry remains in the source.
        replaced: String,
        /// Whether the replaced edge's uses change direction.
        reversed: bool,
        /// Source endpoint correspondence distances, in millimetres.
        endpoint_distance_upper_mm: [String; 2],
        /// Which finite-geometry checks established this correspondence.
        checks: Vec<String>,
    },
    /// A source endpoint now uses a shared retained vertex.
    VerticesJoined {
        /// Source body.
        body: String,
        /// Replaced vertex.
        source: String,
        /// Retained vertex.
        retained: String,
        /// Actual point displacement enclosure, in millimetres.
        distance_upper_mm: String,
    },
    /// A corner off its flats was put where they meet, or one that lay past its
    /// neighbour where its edges meet.
    CornerPlaced {
        /// Source body.
        body: String,
        /// Its vertex.
        vertex: String,
        /// How far it moved at most, in millimetres.
        distance_upper_mm: String,
    },
    /// A loop was reordered without removing a source edge use.
    WireReordered {
        /// Source body.
        body: String,
        /// Source face.
        face: String,
        /// Bound index in source order.
        boundary: usize,
        /// Original use indices in their new order.
        order: Vec<usize>,
        /// Original use indices whose traversal was reversed.
        reversed_use_indices: Vec<usize>,
    },
    /// An oriented boundary was reversed.
    BoundaryReversed {
        /// Source body.
        body: String,
        /// Source face.
        face: String,
        /// Bound index.
        boundary: usize,
    },
    /// A face and all its bounds were reversed together.
    FaceReversed {
        /// Source body.
        body: String,
        /// Source face.
        face: String,
        /// Shell consistency or whole-solid outward orientation.
        cause: String,
    },
    /// A source edge no longer than the initial uncertainty was removed: a
    /// finite line, or a curve that gets no farther from its start.
    SmallLineRemoved {
        /// Source body.
        body: String,
        /// Removed source edge; it is not rebound to a different edge.
        edge: String,
        /// Retained endpoint representing the removed edge.
        retained_vertex: String,
        /// Upper bound of the line's length, or of how far the curve gets from
        /// its start, in millimetres.
        source_length_upper_mm: String,
    },
    /// Source surface shells joined by sampled finite-edge correspondences.
    ShellsSewn {
        /// Source body.
        body: String,
        /// Original shell names in this connected component.
        source_shells: Vec<String>,
        /// Shell name the rebuilt body keeps.
        retained_shell: String,
    },
    /// One declared shell whose faces close into several that share no edge.
    ShellsSeparated {
        /// Source body.
        body: String,
        /// The declared shell, whose name the first of them keeps.
        source_shell: String,
        /// The names of all of them.
        shells: Vec<String>,
    },
    /// Faces were left out: those on a surface of a kind nothing here reads,
    /// without which a solid is a sheet, or those no closed part of a solid's
    /// shell can hold, such as a wall drawn inside it.
    FacesLeftOut {
        /// Source body.
        body: String,
        /// The faces.
        faces: Vec<LeftOutFace>,
    },
}

/// A face that a body opened without.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct LeftOutFace {
    /// Its STEP entity.
    pub face: String,
    /// Why.
    pub why: String,
}

impl Change {
    /// Source body owning this repair, including derived boundary entities.
    pub fn body(&self) -> &str {
        match self {
            Self::EdgesSewn { body, .. }
            | Self::VerticesJoined { body, .. }
            | Self::CornerPlaced { body, .. }
            | Self::WireReordered { body, .. }
            | Self::BoundaryReversed { body, .. }
            | Self::FaceReversed { body, .. }
            | Self::SmallLineRemoved { body, .. }
            | Self::ShellsSewn { body, .. }
            | Self::ShellsSeparated { body, .. }
            | Self::FacesLeftOut { body, .. } => body,
        }
    }
}
