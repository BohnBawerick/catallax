//! How a cage of flat four-sided faces is written.

use serde::{Deserialize, Serialize};

use crate::number::Point3;

/// The control cage of a smooth form. `docs/RECIPE.md` section 4.28 gives the
/// format and what makes a cage legal.
#[derive(Clone, PartialEq, Eq, Hash, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Cage {
    /// The version of the format and of the rule that makes the surface.
    pub form: u32,
    /// The points, in millimetres.
    pub points: Vec<Point3>,
    /// The lasting number of each point.
    pub point_ids: Vec<u64>,
    /// The faces, as positions in `points`: four different points,
    /// counter-clockwise seen from outside. The first two set the face's u
    /// direction. A list, so that a face with too few or too many points is
    /// refused by its number like every other fault of a cage.
    pub faces: Vec<Vec<usize>>,
    /// The lasting number of each face.
    pub face_ids: Vec<u64>,
    /// Greater than every number in use. A number is never used again.
    pub next_id: u64,
    /// The planes through the origin that the cage is symmetric about.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mirror: Vec<CageMirror>,
}

/// One mirror plane of a cage.
#[derive(Clone, PartialEq, Eq, Hash, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CageMirror {
    /// The axis square to the plane.
    pub axis: CageAxis,
    /// Each point with its image, once. A point on the plane is its own.
    pub points: Vec<[usize; 2]>,
}

/// An axis of the part.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CageAxis {
    /// The x axis.
    X,
    /// The y axis.
    Y,
    /// The z axis.
    Z,
}

impl Cage {
    /// The version this kernel reads.
    pub const VERSION: u32 = 1;
}
