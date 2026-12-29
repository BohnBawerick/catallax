//! STEP files as recipe steps: what builds, what is recorded and what is refused.
use catallax_app::{Error, build_incremental_with_files};
use catallax_features::{BuildError, ImportFiles};
use catallax_import::{RepairRecord, apply, rebuild, sha256_hex};
use catallax_measure::{Accuracy, volume};
use catallax_mesh::MeshOptions;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{Origin, Recipe, Role, StepId};
use catallax_step::{StepOptions, write_step};
use catallax_topology::Model;
use serde_json::json;

const BLOCK: &[u8] = include_bytes!("fixtures/block.step");
/// The same block with its top face 0.004 mm above the walls.
const GAPPED: &[u8] = include_bytes!("fixtures/block-seam-4um.step");
const TWO_BLOCKS: &[u8] = include_bytes!("fixtures/two-blocks-5um.step");

fn recipe(source: &[u8]) -> Recipe {
    Recipe::parse(
        &json!({
            "format": "catallax-recipe/3",
            "name": "import",
            "steps": [{
                "id": "block", "op": "import_step",
                "file": {"name": "source.step", "sha256": sha256_hex(source)},
                "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}
            }],
            "result": "block"
        })
        .to_string(),
    )
    .unwrap()
}

fn build(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
) -> Result<catallax_app::IncrementalApplicationBody, Error> {
    build_incremental_with_files(
        recipe,
        None,
        files,
        &MeshOptions::default(),
        &mut Decider::default(),
    )
}

#[test]
fn an_import_builds_its_exact_volume_and_names_faces_by_the_file() {
    let files = ImportFiles::from([(sha256_hex(BLOCK), BLOCK)]);
    let body = build(&recipe(BLOCK), &files).unwrap();
    let built = body.checkpoint.built();
    let measured = volume(
        &built.model,
        built.result,
        &Accuracy::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert_eq!(measured.lo, Rational::from_i64(10000));
    assert_eq!(measured.hi, Rational::from_i64(10000));
    let mut origins = body
        .names
        .faces
        .values()
        .map(|origins| {
            assert_eq!(origins.len(), 1);
            origins[0].clone()
        })
        .collect::<Vec<_>>();
    origins.sort();
    let mut expected = ["#40", "#80", "#102", "#124", "#136", "#176"].map(|key| Origin {
        step: StepId::new("block").unwrap(),
        role: Role::Imported { key: key.into() },
    });
    expected.sort();
    assert_eq!(origins, expected);
}

/// The exact import takes no gap. An opened file goes on within its tolerance.
#[test]
fn a_file_with_a_gap_is_no_exact_part() {
    let files = ImportFiles::from([(sha256_hex(GAPPED), GAPPED)]);
    let error = build(&recipe(GAPPED), &files).unwrap_err();
    assert_eq!(error.code(), "import.not-solid", "{error:?}");
    let Error::Build(BuildError::Geometry { step, .. }) = error else {
        panic!("a refusal of the step")
    };
    assert_eq!(step.as_str(), "block");
}

#[test]
fn multiple_solids_build_and_unavailable_or_changed_source_refuse() {
    let files = ImportFiles::from([(sha256_hex(TWO_BLOCKS), TWO_BLOCKS)]);
    let built = build(&recipe(TWO_BLOCKS), &files).unwrap();
    assert_eq!(
        built
            .checkpoint
            .built()
            .model
            .body(built.checkpoint.built().result)
            .lumps
            .len(),
        2
    );
    let step = StepId::new("block").unwrap();
    let membership = built
        .checkpoint
        .built()
        .import_solids(&step)
        .unwrap()
        .to_vec();
    assert_eq!(
        membership
            .iter()
            .map(|s| s.entity.as_str())
            .collect::<Vec<_>>(),
        ["#150", "#300"]
    );
    let rebuilt = build_incremental_with_files(
        &recipe(TWO_BLOCKS),
        Some(built.checkpoint),
        &files,
        &MeshOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(
        rebuilt.checkpoint.built().import_solids(&step).unwrap(),
        membership
    );
    let recipe = recipe(BLOCK);
    let mut changed = BLOCK.to_vec();
    changed.push(b'\n');
    for files in [
        ImportFiles::new(),
        ImportFiles::from([(sha256_hex(BLOCK), changed.as_slice())]),
    ] {
        let error = build(&recipe, &files).unwrap_err();
        assert!(
            matches!(error, Error::Build(BuildError::Recipe(_))),
            "{error:?}"
        );
        assert!(error.code().starts_with("recipe."));
        assert!(error.to_string().contains("sha256"));
    }
}

/// A cone. No file states its angle exactly, so the import says how far its wall
/// is from what the file says.
#[test]
fn what_an_import_moved_survives_saving_reopening_display_and_export() {
    let drawn = Recipe::parse(
        &json!({"format": "catallax-recipe/3", "name": "cone", "result": "cone", "steps": [{
            "id": "cone", "op": "cone", "base_radius": "10", "top_radius": "4", "height": "7",
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}]})
        .to_string(),
    )
    .unwrap();
    let drawn = build(&drawn, &ImportFiles::new()).unwrap();
    let mut source = Vec::new();
    write_step(
        &drawn.checkpoint.built().model,
        &[drawn.checkpoint.built().result],
        &StepOptions::default(),
        &mut Decider::default(),
        &mut source,
    )
    .unwrap();
    let source = source.as_slice();
    let imported = apply(&mut Model::new(), source, "source.step", None).unwrap();
    let record: RepairRecord =
        serde_json::from_slice(&serde_json::to_vec(&imported.record).unwrap()).unwrap();
    assert!(!record.face_tolerances.is_empty());
    let reopened = rebuild(&mut Model::new(), source, &record, None).unwrap();
    assert_eq!(reopened.record, record);

    let saved = Recipe::parse(&recipe(source).to_text()).unwrap();
    let files = ImportFiles::from([(sha256_hex(source), source)]);
    let app = build(&saved, &files).unwrap();
    let step = StepId::new("block").unwrap();
    let built = app.checkpoint.built();
    assert_eq!(built.import_record(&step).unwrap(), &record);
    assert!(built.model.check(built.result).is_empty());
    // A display-only checkpoint reuse must retain the source-relative evidence.
    let remeshed = build_incremental_with_files(
        &saved,
        Some(app.checkpoint.clone()),
        &files,
        &MeshOptions {
            chord_tolerance: Rational::parse("0.005").unwrap(),
            ..Default::default()
        },
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(
        remeshed.checkpoint.built().import_record(&step).unwrap(),
        &record
    );
    let mut placed: serde_json::Value = serde_json::from_str(&saved.to_text()).unwrap();
    placed["steps"][0]["pose"] = json!({
        "rotation": ["0", "0", "0", "1"], "translation": ["7", "-3", "2"]
    });
    let placed = build(&Recipe::parse(&placed.to_string()).unwrap(), &files).unwrap();
    assert_eq!(
        placed.checkpoint.built().import_record(&step).unwrap(),
        &record
    );

    let mut output = Vec::new();
    write_step(
        &built.model,
        &[built.result],
        &StepOptions::default(),
        &mut Decider::default(),
        &mut output,
    )
    .unwrap();
    let back = apply(&mut Model::new(), &output, "export.step", None).unwrap();
    assert_eq!(back.bodies.len(), 1);
}
