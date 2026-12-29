//! STEP assemblies in the shape an assembly document holds.
//!
//! [`open`] answers a file's definitions, each part or assembly once, and the
//! components that place them by a translation in millimetres and a unit
//! quaternion. Each part comes with a STEP file of its own, opened by the
//! ordinary STEP import, so an application keeps it as it keeps any imported
//! part. [`write`] takes the same structure back.
//!
//! The contract is `docs/pieces/09-step-assemblies.md`.

use std::collections::BTreeMap;

use catallax_import::ImportRefusal;
use catallax_import::sha256_hex;
use catallax_import::tolerant::healing::HealingChange;
use catallax_import::tolerant::opened::{self, BodyView, OpenedStep};
use catallax_import::tolerant::{self, ToleranceOptions};
use catallax_numbers::{Decider, Refusal, operation_budget_active, with_operation_budget};
use catallax_recipe::StepId;

pub use catallax_import::assembly::{
    StepAssembly, StepComponent, StepContent, StepDefinition, StepProblem,
};

/// A STEP file's structure and its opened parts.
#[derive(Debug)]
pub struct OpenedStepAssembly {
    /// Definitions and placements. Its problems also name parts that did not
    /// open.
    pub assembly: StepAssembly,
    /// Each part definition's opening, by definition index.
    pub parts: BTreeMap<usize, Result<OpenedStep, tolerant::Error>>,
}

/// Opens a STEP file as an assembly.
///
/// The file is refused only when its structure cannot be read at all. A part
/// that does not open, or opens only in part, stays in the structure and is
/// named in [`StepAssembly::problems`]; the other parts still open. Parts are
/// opened as [`opened::open_step`] opens any file, under the step id
/// `import`, each with the default build allowance unless the caller holds one.
pub fn open(bytes: &[u8], decider: &mut Decider) -> Result<OpenedStepAssembly, ImportRefusal> {
    let mut assembly =
        catallax_numbers::guard(|| catallax_import::assembly::split_step_assembly(bytes, decider))
            .unwrap_or_else(|fault| {
                Err(ImportRefusal::Malformed {
                    detail: fault.to_string(),
                })
            })?;
    let id = StepId::new("import").expect("a valid step id");
    let mut parts = BTreeMap::new();
    for (index, definition) in assembly.definitions.iter().enumerate() {
        let StepContent::Part { step, .. } = &definition.content else {
            continue;
        };
        let mut run = || {
            opened::open_step(
                step,
                &sha256_hex(step),
                &id,
                ToleranceOptions::default(),
                decider,
            )
        };
        let part = if operation_budget_active() {
            run()
        } else {
            with_operation_budget(crate::DEFAULT_BUILD_WORK, run).0
        };
        let reason = match &part {
            Ok(opened) => {
                let read = |body: &usize| {
                    !matches!(opened.body(*body), None | Some(BodyView::Surfaces { .. }))
                };
                let whole = |body: &usize| {
                    let mut changes = opened.bodies()[*body].changes().iter();
                    !changes.any(|change| matches!(change, HealingChange::FacesLeftOut { .. }))
                };
                let bodies = 0..opened.bodies().len();
                if !bodies.is_empty() && !bodies.clone().any(|body| read(&body)) {
                    Some("this part could not be read")
                } else if !bodies.clone().all(|body| read(&body)) {
                    Some("some of this part could not be read")
                } else if !bodies.clone().all(|body| whole(&body)) {
                    Some("this part opened without some of its faces")
                } else {
                    None
                }
            }
            Err(_) => Some("this part could not be read"),
        };
        if let Some(reason) = reason {
            assembly.problems.push(StepProblem {
                name: definition.name.clone(),
                reason: reason.into(),
            });
        }
        parts.insert(index, part);
    }
    Ok(OpenedStepAssembly { assembly, parts })
}

/// Writes a structure as one AP242 file, with one copy of each part.
///
/// Every part supplies a single-part STEP file: the one [`open`] answered, or
/// the application's ordinary STEP export of a part it built or edited.
pub fn write(assembly: &StepAssembly, decider: &mut Decider) -> Result<Vec<u8>, Refusal> {
    crate::measured(|| catallax_import::assembly::compose_step_assembly(assembly, decider))
}
