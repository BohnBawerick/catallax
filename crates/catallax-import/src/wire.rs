use serde::{Deserialize, Serialize};

/// Format tag of [`RepairRecord`].
pub const REPAIR_FORMAT: &str = "catallax-import-repair/2";

/// Source reference of a record.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct SourceRef {
    /// File name.
    pub name: String,
    /// Lowercase hex SHA-256 of the immutable source bytes.
    pub sha256: String,
}

/// Derivative reference of a record.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct DerivativeRef {
    /// Lowercase hex SHA-256 of the derivative's canonical bytes.
    pub sha256: String,
}

/// A whole trimmed-face distance enclosure against the retained source definition.
/// It covers a face the fit of its solid moved and a cone built through its rims.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct FaceTolerance {
    /// Source solid entity.
    pub solid: String,
    /// Source face entity, also the imported origin key.
    pub face: String,
    /// Certified lower bound on the whole-face Hausdorff deviation, in mm.
    pub deviation_lower_mm: String,
    /// Proven Hausdorff upper bound in millimetres, retained as local tolerance.
    pub deviation_upper_mm: String,
    /// File approval limit, separate from the attained deviation.
    pub approved_tolerance_mm: String,
    /// Conservative nearest-feature size squared, an exact rational in mm².
    pub feature_size_squared_mm2: String,
}

/// The persisted change record. Stored beside the recipe and rebuilt into the
/// derivative from the source and this record alone.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct RepairRecord {
    /// [`REPAIR_FORMAT`] or [`crate::iges_repair::IGES_REPAIR_FORMAT`].
    pub format: String,
    /// The immutable source.
    pub source: SourceRef,
    /// The derivative an IGES repair built from the source.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub derivative: Option<DerivativeRef>,
    /// Nonzero whole-face exceptions against source geometry, not output error.
    /// Empty for clean sources.
    pub face_tolerances: Vec<FaceTolerance>,
    /// The one solid that was imported, where the rest of the file was not read
    /// ([`crate::apply_solid`]). Absent for a whole file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solid: Option<String>,
    /// The IGES repair route's record, present only in records of format
    /// [`crate::iges_repair::IGES_REPAIR_FORMAT`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub iges_repair: Option<Box<crate::IgesRepairRecord>>,
}

/// Typed refusals of an import. None of these is an impossible-geometry claim
/// unless named so.
#[derive(Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "code", rename_all = "snake_case")]
pub enum ImportRefusal {
    /// Not a readable Part 21 file.
    Malformed {
        /// What failed to parse.
        detail: String,
    },
    /// An entity outside the supported first path.
    Unsupported {
        /// Entity name, such as `"#40"`.
        entity: String,
        /// STEP type name, such as `"B_SPLINE_SURFACE_WITH_KNOTS"`.
        type_name: String,
        /// The detailed refusal that produced this one, kept in process.
        #[serde(skip)]
        refusal: Option<Box<catallax_numbers::Refusal>>,
    },
    /// Length unit missing or not one of millimetre, inch, metre.
    UnknownUnit {
        /// The unit text found, if any.
        found: String,
    },
    /// Supplied bytes do not match the recipe hash. A recipe error.
    HashMismatch {
        /// Hash in the recipe.
        expected: String,
        /// Hash of the bytes.
        actual: String,
    },
    /// The faces do not bound one closed solid. Geometry.
    NotSolid {
        /// Why.
        detail: String,
        /// The detailed refusal that produced this one, kept in process.
        #[serde(skip)]
        refusal: Option<Box<catallax_numbers::Refusal>>,
    },
    /// The repair policy the request gives is not valid.
    InvalidDecision {
        /// Which part of the request.
        id: String,
        /// Why.
        detail: String,
    },
    /// The result failed its closed, non-self-intersecting, oriented or movement
    /// checks, or a rebuild does not give what was recorded.
    ValidationFailed {
        /// What was checked, where it has a name.
        id: String,
        /// Which check.
        detail: String,
    },
    /// Two faces of one solid pass through each other. Geometry.
    SelfIntersecting {
        /// Solid entity name.
        solid: String,
        /// Entity names of the first pair of faces whose interiors intersect.
        faces: [String; 2],
    },
    /// A pair of faces could not be decided, so the solid is not verified. Never a pass.
    SelfIntersectionNotVerified {
        /// Solid entity name.
        solid: String,
        /// Entity names of the first pair of faces that could not be decided.
        faces: [String; 2],
        /// Why the engine could not decide, as `code: detail`.
        reason: String,
        /// The engine's refusal: a `numbers.*` code that keeps the undecided
        /// decision and its bound when a decision ran out of work or
        /// precision, `import.pair-undecided` when the pair is outside what
        /// the check covers. Kept in process; on the wire only as `reason`.
        #[serde(skip)]
        refusal: Option<Box<catallax_numbers::Refusal>>,
    },
    /// The work allowance ended first. Incomplete, not impossible.
    ResourceLimit,
}

impl std::fmt::Debug for ImportRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Malformed { detail } => {
                f.debug_struct("Malformed").field("detail", detail).finish()
            }
            Self::Unsupported {
                entity, type_name, ..
            } => f
                .debug_struct("Unsupported")
                .field("entity", entity)
                .field("type_name", type_name)
                .finish(),
            Self::UnknownUnit { found } => {
                f.debug_struct("UnknownUnit").field("found", found).finish()
            }
            Self::HashMismatch { expected, actual } => f
                .debug_struct("HashMismatch")
                .field("expected", expected)
                .field("actual", actual)
                .finish(),
            Self::NotSolid { detail, .. } => {
                f.debug_struct("NotSolid").field("detail", detail).finish()
            }
            Self::InvalidDecision { id, detail } => f
                .debug_struct("InvalidDecision")
                .field("id", id)
                .field("detail", detail)
                .finish(),
            Self::ValidationFailed { id, detail } => f
                .debug_struct("ValidationFailed")
                .field("id", id)
                .field("detail", detail)
                .finish(),
            Self::SelfIntersecting { solid, faces } => f
                .debug_struct("SelfIntersecting")
                .field("solid", solid)
                .field("faces", faces)
                .finish(),
            Self::SelfIntersectionNotVerified {
                solid,
                faces,
                reason,
                ..
            } => f
                .debug_struct("SelfIntersectionNotVerified")
                .field("solid", solid)
                .field("faces", faces)
                .field("reason", reason)
                .finish(),
            Self::ResourceLimit => f.write_str("ResourceLimit"),
        }
    }
}

impl ImportRefusal {
    /// The detailed refusal carried by this import refusal, where one was
    /// wrapped; its code and explanation stay available without parsing text.
    pub fn refusal(&self) -> Option<&catallax_numbers::Refusal> {
        match self {
            Self::Unsupported { refusal, .. }
            | Self::NotSolid { refusal, .. }
            | Self::SelfIntersectionNotVerified { refusal, .. } => refusal.as_deref(),
            _ => None,
        }
    }

    /// Stable code for programs. The human message carries only the detail.
    pub fn code(&self) -> &'static str {
        match self {
            Self::Malformed { .. } => "import.malformed",
            Self::Unsupported { .. } => "import.unsupported",
            Self::UnknownUnit { .. } => "import.unknown-unit",
            Self::HashMismatch { .. } => "import.hash-mismatch",
            Self::NotSolid { .. } => "import.not-solid",
            Self::InvalidDecision { .. } => "import.invalid-decision",
            Self::ValidationFailed { .. } => "import.validation-failed",
            Self::SelfIntersecting { .. } => "import.self-intersecting",
            Self::SelfIntersectionNotVerified { .. } => "import.self-intersection-not-verified",
            Self::ResourceLimit => "import.resource-limit",
        }
    }
}
