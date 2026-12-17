//! The explicit repair policy of an IGES import (RECIPE.md section 4.18.2).
//!
//! The policy is data: what a caller allows the IGES repair route to change,
//! saved with the import step and in the repair record. `catallax_import`
//! checks its limits against the tolerance rules and applies it.

use serde::{Deserialize, Serialize};

/// Format tag of [`IgesRepairPolicy`].
pub const IGES_REPAIR_POLICY_FORMAT: &str = "catallax-iges-repair-policy/1";

/// A repair a caller may select. None is applied unless the policy names it.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IgesRepairOperation {
    /// Make rounded, redundant constraints of one surface definition agree,
    /// such as a surface of revolution's generating arc and its sweep, by the
    /// smallest change that keeps every other written value.
    ReconcileConstraints,
    /// Close gaps between trim curves by extending or shortening pieces on
    /// their unchanged supports, updating every use of a shared piece.
    CloseTrimGaps,
}

/// What a caller allows the repair route to change. It is saved with the
/// record, and it is the only way a repair is ever enabled: nothing is
/// inferred from a file's extension, a refusal or the STEP defaults.
#[derive(Clone, PartialEq, Eq, Hash, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IgesRepairPolicy {
    /// [`IGES_REPAIR_POLICY_FORMAT`].
    pub format: String,
    /// Selected operations, each at most once. Empty is strict reading.
    pub operations: Vec<IgesRepairOperation>,
    /// Largest movement of any source point, curve or surface against the
    /// original source, in millimetres, as an exact decimal. Above rule T3's
    /// automatic 0.01 mm it is also the caller's tolerance opt-in, which may
    /// not exceed 0.1 mm.
    pub source_displacement_mm: String,
    /// Largest admitted error of the derived representation against its
    /// repaired definition, in millimetres, as an exact decimal.
    pub representation_error_mm: String,
    /// Whether a movement may exceed the resolution the file states. Without
    /// it, any movement above that resolution, or any movement at all when the
    /// file states none, is refused.
    pub beyond_resolution: bool,
    /// Who approved this policy. Required when an operation is selected.
    pub approver: String,
}

impl IgesRepairPolicy {
    /// Strict reading: no operation, so nothing can move.
    pub fn strict() -> Self {
        Self {
            format: IGES_REPAIR_POLICY_FORMAT.into(),
            operations: Vec::new(),
            source_displacement_mm: "0".into(),
            representation_error_mm: "0".into(),
            beyond_resolution: false,
            approver: String::new(),
        }
    }

    /// A policy selecting `operations` with a source displacement limit, exact
    /// representations only and movement within the file's resolution.
    pub fn new(
        operations: &[IgesRepairOperation],
        source_displacement_mm: &str,
        approver: &str,
    ) -> Self {
        Self {
            format: IGES_REPAIR_POLICY_FORMAT.into(),
            operations: operations.to_vec(),
            source_displacement_mm: source_displacement_mm.into(),
            representation_error_mm: "0".into(),
            beyond_resolution: false,
            approver: approver.into(),
        }
    }

    /// The same policy allowing movement beyond the file's stated resolution.
    pub fn beyond_resolution(mut self) -> Self {
        self.beyond_resolution = true;
        self
    }

    /// Whether the policy selects any repair. A policy that selects none is
    /// strict reading.
    pub fn repairs(&self) -> bool {
        !self.operations.is_empty()
    }
}
