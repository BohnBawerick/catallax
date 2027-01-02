//! Bodies within a tolerance: how closely their edges, corners and faces meet.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{
    Ball, Decider, NumericalRepair, Rational, Refusal, Sign, operation_budget_active,
    with_operation_budget,
};
use catallax_shapes::{Curve, CurveId, Point3, SplineSupport, Surface, SurfaceId};

use crate::{BodyId, Model, Sense, Tolerance, VertexId};

mod atlas;
mod edge_gap;
/// Whole-edge distance certificates, independent of sampled admission.
pub mod edge_proof;
/// The edge-gap checker: the largest distance between an edge's two copies.
pub mod gap;
mod joined;
mod measure;
pub use measure::{
    FittedBody, MeasuredBody, TraceAudit, audit_traces, measured_body, measured_carried_body,
    measured_proved_body,
};
mod retighten;
mod sewing;
pub use joined::joined_by_edges;
pub use sewing::sewn;
/// Spline faces moved along their normals, one at a time or as a whole skin.
pub mod surface;
/// Tolerance rules T0 to T8 (decision Q7, section 4.3, and the rule along a curve).
pub mod tolerance;

#[cfg(test)]
mod known_answers;
#[cfg(test)]
mod model_tests;
/// The quarter cylinder of the tests under `tests/`.
#[cfg(test)]
#[path = "../tests/common/analytic.rs"]
mod test_fixture;

/// Shared default work limit for a numerical build or continuation.
pub const DEFAULT_WORK: u64 = 20_000_000;
const BITS: u32 = 128;

/// What the face copy of an edge use was made from (decision Q8, section 4.4
/// of the Checkpoint 2 decisions).
///
/// Every edge use has two copies of its curve: the 3D curve and the face
/// copy, which is the curve of the edge in the face's u/v. The tag says which
/// one is authoritative. The measurement reads the gap of an independent copy
/// and takes the bound of a derived one.
///
/// A model keeps the tag of each copy when it is saved ([`crate::Trace`]).
#[derive(Clone, Debug, Default, PartialEq, Eq, catallax_numbers::Transfer)]
pub enum CopyTag {
    /// The two copies were made separately: fitted, traced, projected, read
    /// from a file, or edited on one side.
    #[default]
    Independent,
    /// A native face copy fitted by projecting a source edge onto a cylinder.
    /// Its gap is measured like an independent copy. Its unwrapped chart also
    /// has to satisfy the fitter's single-sheet check.
    FittedCylinder,
    /// One copy was made from the other by a rule whose gap has a known
    /// bound.
    Derived {
        /// The copy the other one was made from.
        from: CopySource,
        /// The rule that made it.
        rule: CopyRule,
        /// The largest distance between the two copies that the rule allows,
        /// in millimetres. Zero for a rule that is exact.
        bound: Rational,
    },
}

/// The authoritative copy of a derived edge use.
#[derive(Clone, Copy, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub enum CopySource {
    /// The 3D curve. The face copy was computed from it.
    Edge3d,
    /// The face's surface. The 3D curve is a curve of that surface, and the
    /// face copy names it.
    Carrier,
    /// Neither copy: both were made, each from its own copy, from one use
    /// of a source body.
    SourceUse,
}

/// The rule that made a derived copy.
///
/// A line or a circle of an analytic surface, embedded by the surface's
/// chart, has no rule here: its u/v ends are rounded, so it is
/// [`CopyTag::Independent`] and admission measures it by closed form (owner
/// ruling of 20 November 2026 on section 4.4).
#[derive(Clone, Copy, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub enum CopyRule {
    /// The 3D curve is a row of the blend surface's control net, and the
    /// face copy is that row's parameter line.
    BlendRow,
    /// A u/v curve composed exactly from another copy.
    ExactComposition,
    /// The 3D curve and the surface are refits of a source edge and a source
    /// face through one space map, each proved within a bound over its whole
    /// range, and the face copy is the source use's. The stated bound is
    /// the two refit bounds plus the source use's proved gap times the
    /// map's largest stretch (bend and twist, RECIPE.md section 4.20).
    WarpRefit,
}

/// Stated controls, fixed before a numerical build starts.
#[derive(Clone, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub struct NumericalOptions {
    /// The largest tolerance an edge use may store, and the largest distance
    /// accepted at every other checked location, in millimetres. An edge use
    /// stores 1.1 times its measured gap (rule T4 of the tolerance rules).
    /// This is not a promised global deviation bound.
    pub tolerance_mm: Rational,
    /// The largest distance from an edge end to its vertex, where the class
    /// gives vertices their own cap: rule T3's 0.02 mm for imported vertices
    /// ([`tolerance::import_cap_for`]). `None`: vertices share
    /// `tolerance_mm`.
    pub vertex_tolerance_mm: Option<Rational>,
}

impl Default for NumericalOptions {
    fn default() -> Self {
        Self {
            tolerance_mm: Rational::parse("0.01").expect("constant"),
            vertex_tolerance_mm: None,
        }
    }
}

impl NumericalOptions {
    /// The cap of an edge end's distance to its vertex.
    pub fn vertex_cap_mm(&self) -> &Rational {
        self.vertex_tolerance_mm
            .as_ref()
            .unwrap_or(&self.tolerance_mm)
    }
}

/// The refusal of a stored tolerance over the body's cap.
const TOLERANCE_EXCEEDED: &str = "numbers.numerical-tolerance-exceeded";

fn guarded<T>(run: impl FnOnce() -> Result<T, Refusal>) -> Result<T, Refusal> {
    if operation_budget_active() {
        return run();
    }
    let (result, work) = with_operation_budget(DEFAULT_WORK, run);
    if work.exhausted {
        Err(Refusal::new(
            "numbers.operation-budget",
            "numerical build exhausted its work allowance",
        ))
    } else {
        result
    }
}
fn bad(code: &'static str, detail: impl Into<String>) -> Refusal {
    let code = match code {
        "definition" => "numerical.invalid-definition",
        "unsupported" => "numerical.unsupported-carrier",
        "trim" => "numerical.invalid-trim",
        "repair-tolerance-exceeded" => "numerical.repair-tolerance-exceeded",
        _ => unreachable!(),
    };
    Refusal::new(code, detail)
}
fn precision_allowed(dec: &Decider) -> Result<(), Refusal> {
    if dec.policy().max_precision_bits < BITS {
        return Err(Refusal::new(
            "numbers.precision-limit",
            "numerical admission requires 128-bit point enclosures",
        ));
    }
    Ok(())
}
// Rational sample addresses stay exact even when their binary enclosure
// extends beyond a finite spline endpoint.
fn curve_at(
    curve: &Curve,
    parameter: &Rational,
    dec: &Decider,
) -> Result<Option<[Ball; 3]>, Refusal> {
    curve.sample(parameter, BITS, dec)
}

fn point_box(p: &[Rational; 3]) -> [Ball; 3] {
    p.each_ref().map(|x| Ball::from_rational(x, BITS))
}
/// Where a vertex of the model is.
fn vertex_box(model: &Model, vertex: VertexId, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    let at = model.geom().position(model.vertex(vertex).point);
    let at = dec.enclose_all_at(&[&at.x, &at.y, &at.z], BITS)?;
    Ok(at.try_into().expect("three coordinates"))
}
fn distance(a: &[Ball; 3], b: &[Ball; 3]) -> Rational {
    let d = std::array::from_fn::<_, 3, _>(|i| &a[i] - &b[i]);
    (d[0].square() + d[1].square() + d[2].square())
        .sqrt()
        .expect("sum of squares")
        .hi()
}
