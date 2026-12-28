use std::sync::atomic::AtomicBool;

use catallax_topology::Tolerance;
pub use catallax_topology::numerical::edge_proof::{
    EdgeProof, EdgeProofFailure, EdgeProofKey, EdgeProofOutcome, EdgeProofReport,
};
use catallax_topology::numerical::edge_proof::{prove_exact_edges, prove_numerical_edges};

use crate::EvaluatedApplicationOutcome;
use catallax_import::tolerant::opened::BodyView;

/// Requests one whole-edge gap certificate per edge of a retained part.
///
/// A certificate bounds the maximum distance to all of the edge's face copies
/// and is no greater than `limit`. `work_cap` counts face uses on an exact part
/// and interval visits or projected endpoints on a numerical part. Completed
/// edges keep their certificates on cancellation; the rest report why they
/// could not be proved. Run this synchronous, read-only operation on a worker
/// thread when interactive. No request or report is retained by the kernel.
pub fn prove_edge_gaps(
    part: &EvaluatedApplicationOutcome,
    limit: &Tolerance,
    work_cap: u64,
    cancel: &AtomicBool,
) -> EdgeProofReport {
    match part {
        EvaluatedApplicationOutcome::Exact(body) => {
            let built = body.checkpoint.built();
            prove_exact_edges(&built.model, built.result, work_cap, cancel)
        }
        EvaluatedApplicationOutcome::Numerical(body) => {
            prove_numerical_edges(body.body(), limit, work_cap, cancel)
        }
        // Each body as it is held. A body with stored tolerances has its
        // edges measured at samples, so none of them has a whole-edge bound.
        // An import that no step changed may hold bodies that opened exact
        // or numerical, and those are proved as they are anywhere else. A
        // row says which body of the opened file its edge is in: each exact
        // body has a model of its own, and the handles of two may be equal.
        EvaluatedApplicationOutcome::Tolerant(part) => {
            let mut report = EdgeProofReport {
                edges: Vec::new(),
                work: 0,
            };
            let opened = part.opened();
            for index in 0..opened.bodies().len() {
                let Some(view) = opened.body(index) else {
                    continue;
                };
                let left = work_cap.saturating_sub(report.work);
                let own = match view {
                    BodyView::Certified { model, body } => {
                        prove_exact_edges(model, body, left, cancel)
                    }
                    BodyView::Numerical(body) => prove_numerical_edges(body, limit, left, cancel),
                    BodyView::Tolerant { import, body } => EdgeProofReport {
                        edges: import.bodies()[body]
                            .definition()
                            .edges()
                            .iter()
                            .map(|edge| EdgeProof {
                                body: index,
                                edge: EdgeProofKey::Numerical(edge.name.clone()),
                                outcome: EdgeProofOutcome::CouldNotProve(
                                    EdgeProofFailure::Unsupported,
                                ),
                            })
                            .collect(),
                        work: 0,
                    },
                    BodyView::Surfaces { .. } => continue,
                };
                report.edges.extend(
                    own.edges
                        .into_iter()
                        .map(|row| EdgeProof { body: index, ..row }),
                );
                report.work += own.work;
            }
            report
        }
    }
}
