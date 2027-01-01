//! Immutable application retention, separate from geometry construction.

use catallax_features::model_body::ModelBody;
use std::sync::Arc;

/// What a build gives: one body of a model, exact or within a stated tolerance.
#[derive(Clone, Debug)]
pub enum EvaluatedApplicationOutcome {
    /// The body. An exact one keeps the checkpoint that later builds go on from.
    Model(Arc<ModelBody>),
}
