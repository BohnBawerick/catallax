//! M24 import edits. Correspondence is supplied editorial intent, never inferred
//! from entity numbers or geometric proximity. No input recipe is mutated.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{FileRef, Operation, Recipe, StepId};
use catallax_topology::{BodyId, BodyKind, Model};
use serde_json::Value;

use crate::{Built, ImportFiles, evaluate_with_files};

/// One source body's membership after applying the recipe placement.
#[derive(Clone, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub struct ImportedSolid {
    /// Source entity key in the immutable file: STEP `#...` or IGES `D...`.
    pub entity: String,
    /// Placed topology lumps, in source order; never an inferred union.
    pub lumps: Vec<catallax_topology::LumpId>,
}

/// An explicit, hash-bound replacement proposal for one import step.
#[derive(Clone, Debug)]
pub struct StepReplacement {
    /// Import step whose origin identity is retained.
    pub step: StepId,
    /// Expected old source digest; stale edits fail.
    pub old_sha256: String,
    /// New immutable source. Its bytes must be present in `ImportFiles`.
    pub file: FileRef,
    /// Newly resolved decisions. Old decisions are never copied implicitly.
    pub decisions: BTreeMap<String, String>,
    /// A new IGES repair policy for the new bytes. An old policy is never
    /// copied implicitly, and a STEP import takes none.
    pub repair: Option<catallax_recipe::IgesRepairPolicy>,
    /// Explicit relation between face entity keys in the two hash-fixed files.
    /// This bounded entry accepts singleton targets only. Splits and deletion
    /// need an explicit selection edit, not an arbitrary chosen target.
    pub faces: BTreeMap<String, Vec<String>>,
}

pub(crate) fn import_decisions(
    sha256: &str,
    choices: &BTreeMap<String, String>,
) -> Result<Vec<catallax_import::Decision>, Refusal> {
    let digest = sha256
        .get(..12)
        .ok_or_else(|| Refusal::new("import.invalid-decision", "invalid source digest"))?;
    let prefix = format!("repair:{digest}:");
    choices
        .iter()
        .map(|(question, value)| {
            let id = question.strip_prefix(&prefix).filter(|id| {
                id.strip_prefix('g')
                    .or_else(|| id.strip_prefix('p'))
                    .is_some_and(|index| {
                        !index.is_empty() && index.bytes().all(|c| c.is_ascii_digit())
                    })
            });
            match (id, value.as_str()) {
                (Some(id), "decline") => Ok(catallax_import::Decision::Decline {
                    id: id.to_string(),
                }),
                (Some(id), value) if value.starts_with("accept:") => {
                    let (tolerance, approver) = value["accept:".len()..]
                        .split_once(':')
                        .ok_or_else(|| {
                            Refusal::new(
                                "import.invalid-decision",
                                format!("question {question}: acceptance needs a tolerance and approver"),
                            )
                        })?;
                    Ok(catallax_import::Decision::Accept {
                        id: id.to_string(),
                        tolerance_mm: tolerance.to_string(),
                        approver: approver.to_string(),
                    })
                }
                _ => Err(Refusal::new(
                    "import.invalid-decision",
                    format!("question {question}: expected decline or accept:<tolerance-mm>:<approver> for these bytes"),
                )),
            }
        })
        .collect()
}

fn refusal(kind: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(kind, detail)
}

/// Validate and rebuild a replacement as one transaction. The returned build's
/// `recipe()` is the complete new saved revision. The caller can atomically swap
/// that revision into its document while retaining the old recipe and bytes for
/// undo. On any failure no document, model or source bytes have been changed.
///
/// All structured origins, including nested copies, offsets, edge/vertex names
/// and touching selectors, are visited through the recipe's own wire schema.
/// Re-parsing restores canonical name order and rejects collapsed names. A full
/// rebuild then validates downstream selections and compatibility. This does not
/// certify geometric equivalence of the editorial correspondence.
pub fn replace_step(
    recipe: &Recipe,
    edit: &StepReplacement,
    files: &ImportFiles<'_>,
    dec: &mut Decider,
) -> Result<Built, Refusal> {
    recipe
        .check()
        .map_err(|e| refusal("import.replace-recipe", e.to_string()))?;
    let step = recipe
        .steps
        .iter()
        .find(|s| s.id == edit.step)
        .ok_or_else(|| refusal("import.replace-step", "the import step does not exist"))?;
    let (file, format, source_solid) = match &step.op {
        Operation::ImportStep {
            file, source_solid, ..
        } => (file, catallax_import::SourceFormat::Step, source_solid),
        Operation::ImportIges {
            file, source_solid, ..
        } => (file, catallax_import::SourceFormat::Iges, source_solid),
        _ => {
            return Err(refusal(
                "import.replace-step",
                "the selected step is not a STEP or IGES import",
            ));
        }
    };
    if file.sha256 != edit.old_sha256 {
        return Err(refusal(
            "import.replace-stale",
            "the old source hash no longer matches the recipe",
        ));
    }
    // Entity keys identify solids only within one immutable source file.
    if source_solid.is_some() && file.sha256 != edit.file.sha256 {
        return Err(refusal(
            "import.replace-source-solid",
            "replacing a selected import's source needs an explicit new solid selection",
        ));
    }
    let keys = |hash: &str| -> Result<BTreeSet<String>, Refusal> {
        let bytes = files.get(hash).ok_or_else(|| {
            refusal(
                "import.replace-missing-source",
                format!("missing bytes for sha256 {hash}"),
            )
        })?;
        if catallax_import::sha256_hex(bytes) != hash {
            return Err(refusal(
                "import.replace-hash",
                format!("bytes do not match sha256 {hash}"),
            ));
        }
        let source = format
            .read(bytes)
            .map_err(|e| refusal("import.replace-source", format!("{e:?}")))?;
        Ok(source
            .named_faces()
            .map(|(_, face)| face.name.clone())
            .collect())
    };
    let old = keys(&edit.old_sha256)?;
    let new = keys(&edit.file.sha256)?;
    for (key, targets) in &edit.faces {
        if !old.contains(key) {
            return Err(refusal(
                "import.replace-key",
                format!("{key} is not a face in the old file"),
            ));
        }
        if targets.len() != 1 {
            return Err(refusal(
                "import.replace-selection",
                format!("{key} needs an explicit split or deletion selection edit"),
            ));
        }
        if !new.contains(&targets[0]) {
            return Err(refusal(
                "import.replace-key",
                format!("{} is not a face in the new file", targets[0]),
            ));
        }
    }
    let mut value = serde_json::to_value(recipe).expect("recipe serializes");
    rewrite(&mut value, edit)?;
    let mut candidate = Recipe::parse(&value.to_string())
        .map_err(|e| refusal("import.replace-reference", e.to_string()))?;
    let step = candidate
        .steps
        .iter_mut()
        .find(|s| s.id == edit.step)
        .expect("checked step");
    match &mut step.op {
        Operation::ImportStep {
            file, decisions, ..
        } => {
            if edit.repair.is_some() {
                return Err(refusal(
                    "import.replace-repair",
                    "a repair policy applies only to an IGES import",
                ));
            }
            *file = edit.file.clone();
            *decisions = edit.decisions.clone();
        }
        Operation::ImportIges {
            file,
            decisions,
            repair,
            ..
        } => {
            *file = edit.file.clone();
            *decisions = edit.decisions.clone();
            *repair = edit.repair.clone();
        }
        _ => unreachable!(),
    }
    evaluate_with_files(&candidate, files, dec)
        .map_err(|e| refusal("import.replace-build", e.to_string()))
}

fn rewrite(value: &mut Value, edit: &StepReplacement) -> Result<(), Refusal> {
    match value {
        Value::Object(object) => {
            if object.get("step").and_then(Value::as_str) == Some(edit.step.as_str()) {
                let key = object
                    .get_mut("role")
                    .and_then(|r| r.get_mut("imported"))
                    .and_then(|r| r.get_mut("key"))
                    .ok_or_else(|| {
                        refusal(
                            "import.replace-selection",
                            "an import wildcard requires an explicit selection edit",
                        )
                    })?;
                let old = key.as_str().ok_or_else(|| {
                    refusal("import.replace-reference", "invalid imported face key")
                })?;
                let targets = edit.faces.get(old).ok_or_else(|| {
                    refusal(
                        "import.replace-unmapped",
                        format!("no confirmed replacement for {old}"),
                    )
                })?;
                *key = Value::String(targets[0].clone());
            }
            for v in object.values_mut() {
                rewrite(v, edit)?;
            }
            // EdgeRef is not an EdgeName: reject merged endpoints explicitly,
            // even when parsing a selector would otherwise permit them.
            if let Some(Value::Array(pair)) = object.get("between")
                && pair.len() == 2
                && pair[0] == pair[1]
            {
                return Err(refusal(
                    "import.replace-reference",
                    "replacement collapses an edge's two origins",
                ));
            }
        }
        Value::Array(values) => {
            for v in values {
                rewrite(v, edit)?;
            }
        }
        _ => {}
    }
    Ok(())
}

/// Collects source boundaries. A collection containing surfaces asserts no material.
/// Collections of solids require separation before their material can be combined.
pub(crate) fn collect_solids(
    model: &mut Model,
    bodies: &[(String, BodyId)],
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let Some((_, first)) = bodies.first() else {
        return Err(Refusal::new(
            "import.not-solid",
            "no supported body was imported",
        ));
    };
    if bodies.len() == 1 {
        return Ok(*first);
    }
    let surfaces = bodies
        .iter()
        .any(|(_, body)| model.body(*body).kind == BodyKind::Surface);
    let mut boxes: Vec<catallax_measure::BoundingBox> = Vec::new();
    if !surfaces {
        for (index, (name, id)) in bodies.iter().enumerate() {
            let bounds = catallax_measure::bounding_box(model, *id, &Default::default(), dec)?
                .value
                .ok_or_else(|| Refusal::new("import.not-solid", format!("{name} has no bounds")))?;
            for (other, b) in boxes.iter().enumerate() {
                if !(0..3)
                    .any(|axis| bounds.max[axis] < b.min[axis] || b.max[axis] < bounds.min[axis])
                {
                    prove_separate(model, bodies[other].1, *id, dec).map_err(|error| {
                        separation_refusal(
                            error,
                            &format!("{} and {}", bodies[other].0, bodies[index].0),
                        )
                    })?;
                }
            }
            boxes.push(bounds);
        }
    }
    let mut result = model.body(*first).clone();
    if surfaces {
        result.kind = BodyKind::Surface;
    }
    for (_, id) in &bodies[1..] {
        result.lumps.extend_from_slice(&model.body(*id).lumps);
        result.marks.extend(&model.body(*id).marks);
    }
    Ok(model.add_body(result))
}

// No boundary meetings plus an outside witness on every connected shell, in
// both directions, excludes crossings and containment, including cavity solids.
fn prove_separate(
    model: &mut Model,
    a: BodyId,
    b: BodyId,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    use catallax_boolean::{classify_point, face_point, intersect};

    let graph = intersect(model, a, b, dec)?;
    if !graph.marks.is_empty()
        || !graph.value.edges().is_empty()
        || !graph.value.points().is_empty()
    {
        return Err(Refusal::new(
            "import.multisolid-separation",
            format!(
                "boundary separation unproved: {} section edges, {} isolated points, {} marks",
                graph.value.edges().len(),
                graph.value.points().len(),
                graph.marks.len(),
            ),
        ));
    }
    for (body, other) in [(a, b), (b, a)] {
        let shells = model
            .body(body)
            .lumps
            .iter()
            .flat_map(|lump| model.lump(*lump).shells.iter().copied())
            .collect::<Vec<_>>();
        if shells.is_empty() {
            return Err(Refusal::new(
                "import.multisolid-separation",
                "solid has no shells",
            ));
        }
        for shell in shells {
            let face = *model.shell(shell).faces.first().ok_or_else(|| {
                Refusal::new("import.multisolid-separation", "shell has no faces")
            })?;
            let witness = face_point(model, face, dec)?;
            if !witness.marks.is_empty() {
                return Err(Refusal::new(
                    "import.multisolid-separation",
                    "shell witness carries bounded decisions",
                ));
            }
            outside_shell(classify_point(model, other, &witness.value, dec))?;
        }
    }
    Ok(())
}

fn separation_refusal(mut error: Refusal, context: &str) -> Refusal {
    error.detail = format!("{context}: {error}");
    error.with_code("import.multisolid-separation")
}

fn outside_shell(
    outcome: catallax_numbers::Outcome<catallax_boolean::Containment>,
) -> Result<(), Refusal> {
    use catallax_boolean::Containment;
    use catallax_numbers::Outcome;
    if matches!(outcome, Outcome::Proven(Containment::Outside)) {
        return Ok(());
    }
    let detail = format!("0 boundary meetings; shell witness is not proved outside: {outcome:?}");
    let mut error = match outcome {
        Outcome::NotExact(decision) => Refusal::from(decision),
        Outcome::Refused(error) => error,
        _ => Refusal::new("import.multisolid-separation", ""),
    };
    error.detail = detail;
    Err(error)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn edit() -> StepReplacement {
        StepReplacement {
            step: StepId::new("import").unwrap(),
            old_sha256: "a".repeat(64),
            file: FileRef {
                name: "new.step".into(),
                sha256: "b".repeat(64),
            },
            decisions: BTreeMap::new(),
            faces: BTreeMap::from([
                ("#1".into(), vec!["#10".into()]),
                ("#2".into(), vec!["#20".into()]),
            ]),
            repair: None,
        }
    }

    #[test]
    fn visits_nested_origins_touching_edges_vertices_and_preserves_other_imports() {
        let origin = |key| json!({"step":"import","role":{"imported":{"key":key}}});
        let a = origin("#1");
        let b = origin("#2");
        let mut references = json!({
            "face": {"step":"copy","role":{"copy":{"instance":1,"of":a}}},
            "touching":[b], "edge":{"between":[a,b]}, "vertex":{"faces":[a,b]},
            "inner":{"step":"shell","role":{"inner":{"of":a}}},
            "other":{"step":"other","role":{"imported":{"key":"#1"}}}
        });
        rewrite(&mut references, &edit()).unwrap();
        assert_eq!(references["face"]["role"]["copy"]["of"], origin("#10"));
        assert_eq!(references["touching"][0], origin("#20"));
        assert_eq!(
            references["edge"]["between"],
            json!([origin("#10"), origin("#20")])
        );
        assert_eq!(
            references["vertex"]["faces"],
            json!([origin("#10"), origin("#20")])
        );
        assert_eq!(references["inner"]["role"]["inner"]["of"], origin("#10"));
        assert_eq!(references["other"]["role"]["imported"]["key"], "#1");
    }

    #[test]
    fn wildcard_and_merged_edge_require_explicit_edits() {
        let mut wildcard = json!({"step":"import"});
        assert_eq!(
            rewrite(&mut wildcard, &edit()).unwrap_err().code,
            "import.replace-selection"
        );
        let mut edit = edit();
        edit.faces.insert("#2".into(), vec!["#10".into()]);
        let mut edge = json!({"between":[
            {"step":"import","role":{"imported":{"key":"#1"}}},
            {"step":"import","role":{"imported":{"key":"#2"}}}
        ]});
        assert_eq!(
            rewrite(&mut edge, &edit).unwrap_err().code,
            "import.replace-reference"
        );
    }

    fn undecided() -> catallax_numbers::NotExact {
        use catallax_numbers::{BudgetPolicy, Outcome, Real};
        let mut dec = Decider::new(BudgetPolicy {
            max_precision_bits: 64,
            max_work: 0,
        });
        match dec.sign(&Real::from(2).sqrt()) {
            Outcome::NotExact(decision) => decision,
            other => panic!("starved numeric decision expected: {other:?}"),
        }
    }

    #[test]
    fn separation_refusal_retains_the_undecided_decision() {
        let decision = undecided();
        let error = Refusal::from(decision.clone());
        let refusal = separation_refusal(error, "first and second");
        assert_eq!(refusal.code, "import.multisolid-separation");
        assert_eq!(refusal.undecided(), Some(&decision));
    }

    #[test]
    fn shell_outcomes_retain_direct_and_wrapped_undecided_evidence() {
        use catallax_numbers::Outcome;
        let decision = undecided();
        for outcome in [
            Outcome::NotExact(decision.clone()),
            Outcome::Refused(Refusal::from(decision.clone())),
        ] {
            let refusal = outside_shell(outcome).unwrap_err();
            assert_eq!(refusal.undecided(), Some(&decision));
        }
    }
}
