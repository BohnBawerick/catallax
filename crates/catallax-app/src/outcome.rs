//! Immutable application retention, separate from geometry construction.

use crate::EvaluatedApplicationBody;
use std::sync::Arc;

/// Exact evaluation or a body that states a tolerance.
///
/// Only an exact result has a reusable exact checkpoint.
#[derive(Clone, Debug)]
pub enum EvaluatedApplicationOutcome {
    /// Checked exact geometry and its continuation checkpoint.
    Exact(EvaluatedApplicationBody),
    /// A recipe on an imported part that is not exact, with its stated
    /// tolerance. Its body is an opened file, read as any import is.
    Tolerant(Arc<catallax_features::TolerantEvaluation>),
    /// A fitted body stored as one body of the model.
    Model(Arc<catallax_features::model_body::ModelBody>),
}
