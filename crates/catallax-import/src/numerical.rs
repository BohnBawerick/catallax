//! Numerical bodies sewn from constructed surfaces, as direct edits make them. No
//! file opens as one. Exact bodies never receive a numerical cast, and numerical
//! bodies expose no exact model.

use std::collections::BTreeMap;

use catallax_numbers::{
    Decider, Rational, Real, Refusal, Sign, operation_budget_active, with_operation_budget,
};
use catallax_shapes::{Curve, Line, Plane, RPoint3, RVector3, Surface};
use catallax_topology::{Sense, numerical as n};

use crate::{ImportRefusal, Solid, Vec3};

mod analytic;
mod cones;

pub(crate) use analytic::constructed::sew_with_reconstruction;
pub use analytic::constructed::{SewnSurfaceBody, sew_constructed_surfaces};

/// The pairs of one source solid that need no record of their own.
#[derive(Clone, Debug, serde::Serialize)]
pub struct NumericalSourcePairSummary {
    /// Stable source solid name.
    pub solid: String,
    /// Pairs whose sound face boxes are strictly apart. Such faces cannot
    /// cross, and no exact work was needed.
    pub apart_pairs: u64,
    /// Faces whose tolerated incidence prerequisite refused, in the order of
    /// their first pair. Every pair using such a face is unresolved.
    pub unresolved_faces: Vec<NumericalUnresolvedFace>,
    /// Curved pairs the collective proof allowance did not reach. They are
    /// unresolved; `optional_exact_work_reserved` bounds the proofs that ran.
    pub unattempted_pairs: u64,
}

/// A face whose incidence refusal leaves each of its pairs unresolved. A pair
/// of two such faces is counted once, under the face earlier in source order.
#[derive(Clone, Debug, serde::Serialize)]
pub struct NumericalUnresolvedFace {
    /// Stable source face name.
    pub face: String,
    /// The face's typed incidence refusal.
    pub refusal: Box<ImportRefusal>,
    /// How many pairs this face leaves unresolved.
    pub pairs: u64,
}

/// A derived cylinder seam joins two retained noncontractible source rims.
/// Its two coedges share one new 3D line and differ by one UV period.
#[derive(Clone, Debug, serde::Serialize)]
pub struct NumericalTopologyRepair {
    /// Source solid name.
    pub solid: String,
    /// Source cylindrical face name.
    pub face: String,
    /// Original complete circular rim edge names, in joined boundary order.
    pub source_rim_edges: [String; 2],
    /// Original rim anchor vertex names; no new vertex positions are introduced.
    pub source_vertices: [String; 2],
    /// Derived edge key, distinct from source entity names.
    pub derived_seam_edge: String,
    /// The two former one-edge loops become one bounded parameter cell.
    pub method: String,
}

/// Source intersection coverage retained separately from numerical samples.
#[derive(Clone, Debug, serde::Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum NumericalSourcePairCheck {
    /// The source checker passed this pair under its existing permitted contact
    /// rules. This does not assert separated boundaries.
    CheckedNoCrossing {
        /// Stable source solid name.
        solid: String,
        /// Stable source face names, in source order.
        faces: [String; 2],
        /// Work used by this pair check; shared preparation is recorded separately.
        exact_attempt_work_used: u64,
    },
    /// The source pair could not be checked exactly. This grants no separation.
    Unresolved {
        /// Stable source solid name.
        solid: String,
        /// Stable source face names, in source order.
        faces: [String; 2],
        /// The actual typed incidence prerequisite or undecided pair refusal.
        refusal: Box<ImportRefusal>,
        /// Work used by this pair check, or zero when no attempt completed.
        exact_attempt_work_used: u64,
    },
}

/// A source refusal or a numerical admission refusal. Neither contains partial geometry.
#[derive(Clone, Debug)]
pub enum ImportError {
    /// Recognition, source limits, repair or certified construction refused.
    Source(ImportRefusal),
    /// Numerical definition, tolerance or checked admission refused.
    Numerical(Refusal),
}

impl ImportError {
    /// Stable code for programs, without parsing the explanation.
    pub fn code(&self) -> &'static str {
        match self {
            Self::Source(error) => error.code(),
            Self::Numerical(refusal) => refusal.code,
        }
    }
}
impl From<ImportRefusal> for ImportError {
    fn from(value: ImportRefusal) -> Self {
        Self::Source(value)
    }
}
impl From<Refusal> for ImportError {
    fn from(value: Refusal) -> Self {
        Self::Numerical(value)
    }
}
impl From<ImportError> for Refusal {
    fn from(value: ImportError) -> Self {
        match value {
            ImportError::Numerical(refusal) => refusal,
            ImportError::Source(ImportRefusal::ResourceLimit) => Self::new(
                "numbers.operation-budget",
                "the work allowed ran out while the body was read",
            ),
            ImportError::Source(source) => Self::new("tolerant.admission", format!("{source:?}")),
        }
    }
}

fn unsupported(detail: &str) -> ImportError {
    Refusal::new("import.numerical-unsupported-family", detail).into()
}

fn point(value: &Vec3) -> catallax_shapes::Point3 {
    RPoint3::new(value[0].clone(), value[1].clone(), value[2].clone()).to_real()
}
fn vector(value: &Vec3) -> catallax_shapes::Vector3 {
    RVector3::new(value[0].clone(), value[1].clone(), value[2].clone()).to_real()
}

#[cfg(test)]
/// Listed checks plus the pairs a summary counts.
pub(crate) fn pair_count(
    checks: &[NumericalSourcePairCheck],
    summary: &[NumericalSourcePairSummary],
) -> u64 {
    checks.len() as u64
        + summary
            .iter()
            .map(|solid| {
                solid.apart_pairs
                    + solid.unattempted_pairs
                    + solid
                        .unresolved_faces
                        .iter()
                        .map(|face| face.pairs)
                        .sum::<u64>()
            })
            .sum::<u64>()
}
