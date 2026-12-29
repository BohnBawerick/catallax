//! `import_iges` recipe steps: IGES solids enter a recipe as STEP files do,
//! with the same face names, selections, field compilation and replacement.

use std::collections::BTreeMap;

use catallax_features::{
    ImportFiles, evaluate_with_files,
    import_edit::{StepReplacement, replace_step},
};
use catallax_iges::{IgesOptions, write_iges};
use catallax_import::{Surface, read_iges, sha256_hex};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{FileRef, Recipe, Role, StepId};
use catallax_shapes::Pose;
use catallax_topology::{Model, block};
use serde_json::{Value, json};

fn r(n: i64) -> Rational {
    Rational::from_i64(n)
}

/// A 2 by 3 by 5 block written by Catallax's IGES writer.
fn catallax_box() -> Vec<u8> {
    let mut model = Model::new();
    let body = block(&mut model, [2, 3, 5].map(r), &Pose::identity()).unwrap();
    let mut bytes = Vec::new();
    write_iges(
        &model,
        &[body],
        &IgesOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    bytes
}

/// The same block written by OpenCASCADE 8.0 in B-rep mode.
fn occt_box() -> Vec<u8> {
    include_bytes!("../../catallax-import/tests/fixtures/iges/occt-box.igs").to_vec()
}

fn recipe(bytes: &[u8], extra: Vec<Value>, result: &str) -> Recipe {
    let mut steps = vec![json!({"id": "source", "op": "import_iges",
        "file": {"name": "part.igs", "sha256": sha256_hex(bytes)},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["7", "-2", "3"]}})];
    steps.extend(extra);
    Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "IGES import", "steps": steps,
            "result": result})
        .to_string(),
    )
    .unwrap()
}

/// The face key of the face whose outward normal is `+z`.
fn top_key(bytes: &[u8]) -> String {
    read_iges(bytes).unwrap().solids[0]
        .faces
        .iter()
        .find(|f| match &f.surface {
            Surface::Plane(p) => {
                let up = p.axis[2].sign() == catallax_numbers::Sign::Positive;
                p.axis[0].is_zero() && p.axis[1].is_zero() && (up == f.same_sense)
            }
            _ => false,
        })
        .unwrap()
        .name
        .clone()
}

fn shelled(bytes: &[u8]) -> Recipe {
    let key = top_key(bytes);
    recipe(
        bytes,
        vec![
            json!({"id": "hollow", "op": "shell", "body": "source", "thickness": "1/2",
            "open": [{"face": {"step": "source", "role": {"imported": {"key": key}}}}]}),
        ],
        "hollow",
    )
}

fn measured(built: &catallax_features::Built) -> (Rational, Rational) {
    let v = volume(
        &built.model,
        built.result,
        &Accuracy::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    (v.lo, v.hi)
}

#[test]
fn an_iges_block_builds_placed_with_its_directory_names() {
    for bytes in [catallax_box(), occt_box()] {
        let files = ImportFiles::from([(sha256_hex(&bytes), &bytes[..])]);
        let built = evaluate_with_files(
            &recipe(&bytes, vec![], "source"),
            &files,
            &mut Decider::default(),
        )
        .unwrap();
        assert_eq!(measured(&built), (r(30), r(30)));
        let source = read_iges(&bytes).unwrap();
        let faces = built.model.faces_of_body(built.result);
        assert_eq!(faces.len(), 6);
        for face in faces {
            let Role::Imported { key } = &built.model.face_origins(face)[0].role else {
                panic!("an imported face")
            };
            assert!(key.starts_with('D'));
            assert!(source.solids[0].faces.iter().any(|f| &f.name == key));
        }
        // A downstream selection names an imported face by its key.
        let hollow =
            evaluate_with_files(&shelled(&bytes), &files, &mut Decider::default()).unwrap();
        assert!(measured(&hollow).1 < r(30));
    }
}

#[test]
fn the_field_compiles_an_iges_import() {
    let bytes = catallax_box();
    let files = ImportFiles::from([(sha256_hex(&bytes), &bytes[..])]);
    catallax_field::Plan::compile_with_files_checked(
        &recipe(&bytes, vec![], "source"),
        &files,
        &mut Decider::default(),
    )
    .unwrap();
}

#[test]
fn the_field_shells_an_import_with_other_files_available() {
    let (stock, later) = (catallax_box(), occt_box());
    let unrelated = b"unrelated import data";
    let files = ImportFiles::from([
        (sha256_hex(&stock), stock.as_slice()),
        (sha256_hex(&later), later.as_slice()),
        (sha256_hex(unrelated), unrelated.as_slice()),
    ]);
    let mut wall = shelled(&stock);
    let mut next = recipe(&later, vec![], "source").steps.remove(0);
    next.id = StepId::new("later").unwrap();
    wall.steps.push(next);
    let plan = catallax_field::Plan::compile_with_files(&wall, &files).unwrap();
    let mut storage = catallax_field::Workspace::default();
    let probe = |x: &str| {
        catallax_shapes::RPoint3::new(
            Rational::parse(x).unwrap(),
            Rational::parse("-1/2").unwrap(),
            r(6),
        )
    };
    assert_eq!(
        plan.proven(&probe("8"), &mut storage).location,
        catallax_field::Location::Outside
    );
    assert_eq!(
        plan.proven(&probe("29/4"), &mut storage).location,
        catallax_field::Location::Inside
    );
}

#[test]
fn replacing_an_iges_file_rewrites_every_reference() {
    let (old, new) = (catallax_box(), occt_box());
    let recipe = shelled(&old);
    // Pair faces by outward normal: the editorial relation, stated explicitly.
    let normals = |bytes: &[u8]| -> BTreeMap<String, String> {
        read_iges(bytes).unwrap().solids[0]
            .faces
            .iter()
            .map(|f| {
                let Surface::Plane(p) = &f.surface else {
                    unreachable!()
                };
                let sign = if f.same_sense { 1 } else { -1 };
                let n = p.axis.clone().map(|c| {
                    let unit = match c.sign() {
                        catallax_numbers::Sign::Positive => 1,
                        catallax_numbers::Sign::Negative => -1,
                        _ => 0,
                    };
                    (unit * sign).to_string()
                });
                (n.join(","), f.name.clone())
            })
            .collect()
    };
    let (before, after) = (normals(&old), normals(&new));
    let faces = before
        .iter()
        .map(|(normal, key)| (key.clone(), vec![after[normal].clone()]))
        .collect();
    let edit = StepReplacement {
        step: StepId::new("source").unwrap(),
        old_sha256: sha256_hex(&old),
        file: FileRef {
            name: "replacement.igs".into(),
            sha256: sha256_hex(&new),
        },
        faces,
        repair: None,
    };
    let files = ImportFiles::from([(sha256_hex(&old), &old[..]), (sha256_hex(&new), &new[..])]);
    let previous = recipe.to_text();
    let built = replace_step(&recipe, &edit, &files, &mut Decider::default()).unwrap();
    assert_eq!(recipe.to_text(), previous);
    let text = built.recipe().to_text();
    assert!(text.contains(&sha256_hex(&new)));
    assert!(text.contains(&format!("\"{}\"", top_key(&new))));
    assert!(text.contains("import_iges"));
    let original = evaluate_with_files(&recipe, &files, &mut Decider::default()).unwrap();
    assert_eq!(measured(&built), measured(&original));
    // An unmapped key fails loudly.
    let mut partial = edit.clone();
    partial.faces.remove(&top_key(&old));
    let error = replace_step(&recipe, &partial, &files, &mut Decider::default()).unwrap_err();
    assert_eq!(error.code, "import.replace-unmapped");
}

/// Case 3845: a box whose shared segment stops 0.01 mm short of its corner.
fn gapped_box() -> Vec<u8> {
    include_bytes!(
        "../../catallax-import/tests/fixtures/iges/exchange/3845-iges-trim-pieces-miss-by-a-gap.igs"
    )
    .to_vec()
}

/// An import of `bytes` with `repair` added to the step.
fn repaired(bytes: &[u8], repair: Value) -> Result<Recipe, String> {
    let step = json!({"id": "source", "op": "import_iges",
        "file": {"name": "box.igs", "sha256": sha256_hex(bytes)},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
        "repair": repair});
    Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "IGES repair", "steps": [step],
            "result": "source"})
        .to_string(),
    )
    .map_err(|e| e.to_string())
}

fn policy(operations: Value) -> Value {
    json!({"format": "catallax-iges-repair-policy/1", "operations": operations,
        "source_displacement_mm": "0.02", "representation_error_mm": "0",
        "beyond_resolution": true, "approver": "test"})
}

#[test]
fn an_import_step_repairs_only_under_its_saved_policy() {
    let bytes = gapped_box();
    let files = ImportFiles::from([(sha256_hex(&bytes), &bytes[..])]);
    let id = StepId::new("source").unwrap();
    let recipe = repaired(&bytes, policy(json!(["close_trim_gaps"]))).unwrap();
    // The policy is saved with the step and survives the recipe's text.
    assert_eq!(Recipe::parse(&recipe.to_text()).unwrap(), recipe);
    let built = evaluate_with_files(&recipe, &files, &mut Decider::default())
        .unwrap_or_else(|e| panic!("{e}"));
    let (lo, hi) = measured(&built);
    assert!(lo <= r(6000) && r(6000) <= hi);
    assert_eq!(built.model.faces_of_body(built.result).len(), 6);
    let record = built.import_record(&id).expect("an import record");
    assert_eq!(record.format, catallax_import::IGES_REPAIR_FORMAT);
    let iges = record.iges_repair.as_ref().expect("the IGES record");
    assert_eq!(iges.components.len(), 1);
    assert_eq!(iges.policy.approver, "test");
    // Without the policy, or with one that selects nothing, the file refuses.
    let strict = repaired(&bytes, policy(json!([]))).unwrap();
    assert!(evaluate_with_files(&strict, &files, &mut Decider::default()).is_err());
    let plain = recipe_without_repair(&bytes);
    assert!(evaluate_with_files(&plain, &files, &mut Decider::default()).is_err());
}

fn recipe_without_repair(bytes: &[u8]) -> Recipe {
    Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "IGES", "steps": [
            {"id": "source", "op": "import_iges",
             "file": {"name": "box.igs", "sha256": sha256_hex(bytes)},
             "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}],
            "result": "source"})
        .to_string(),
    )
    .unwrap()
}

#[test]
fn a_repair_policy_is_checked() {
    let bytes = gapped_box();
    let files = ImportFiles::from([(sha256_hex(&bytes), &bytes[..])]);
    // An unknown policy format is a recipe error, before any geometry.
    let mut wrong = policy(json!(["close_trim_gaps"]));
    wrong["format"] = json!("catallax-iges-repair-policy/0");
    let unknown = repaired(&bytes, wrong);
    let checked = unknown.and_then(|recipe| recipe.check().map_err(|e| e.to_string()));
    assert!(checked.is_err());
    // A limit above rule T3's largest opt-in is the importer's refusal.
    let mut wide = policy(json!(["close_trim_gaps"]));
    wide["source_displacement_mm"] = json!("0.2");
    let recipe = repaired(&bytes, wide).unwrap();
    assert!(evaluate_with_files(&recipe, &files, &mut Decider::default()).is_err());
}

/// Cylinder faces with the outlines a part can give them, and solids with
/// hollows, go out as IGES and come back as the same exact solid.
#[test]
fn outlines_and_hollows_come_back_from_iges() {
    let pose = |at: [i32; 3]| json!({"rotation": ["1", "0", "0", "0"], "translation": at.map(|x| x.to_string())});
    let rod = json!({"id": "part", "op": "cylinder", "radius": "5", "height": "10",
        "pose": pose([0, 0, 0])});
    let block = |id: &str, at: [i32; 3], size: [u32; 3]| json!({"id": id, "op": "block", "size": size.map(|x| x.to_string()), "pose": pose(at)});
    let cut = |id: &str, target: &str, tool: &str| json!({"id": id, "op": "boolean", "kind": "subtract", "target": target, "tool": tool});
    // What a plane 3 mm from the axis cuts off a circle of radius 5.
    let segment = 25.0 * 0.6_f64.acos() - 12.0;
    let pi = std::f64::consts::PI;
    let cases = [
        // A rim with a notch, so a face whose seam has to find its corner,
        // above a whole ring that has to meet it there.
        (
            vec![
                rod.clone(),
                block("notch", [3, -6, 6], [8, 12, 6]),
                cut("out", "part", "notch"),
            ],
            250.0 * pi - 4.0 * segment,
            1,
        ),
        // A window: a hole in the unrolled face.
        (
            vec![
                rod.clone(),
                block("window", [3, -6, 3], [8, 12, 4]),
                cut("out", "part", "window"),
            ],
            250.0 * pi - 4.0 * segment,
            1,
        ),
        // Notches at both ends whose corners share no generator.
        (
            vec![
                rod.clone(),
                block("top", [3, -6, 6], [8, 12, 6]),
                cut("one", "part", "top"),
                block("bottom", [-11, -6, -2], [8, 12, 6]),
                cut("out", "one", "bottom"),
            ],
            250.0 * pi - 8.0 * segment,
            1,
        ),
        // A sealed hollow, and a ball shut in a block.
        (
            vec![
                block("part", [0, 0, 0], [20, 16, 6]),
                block("core", [1, 1, 1], [18, 14, 4]),
                cut("out", "part", "core"),
            ],
            912.0,
            2,
        ),
        (
            vec![
                block("part", [-10, -8, -4], [20, 16, 8]),
                json!({"id": "ball", "op": "sphere", "radius": "3", "pose": pose([0, 0, 0])}),
                cut("out", "part", "ball"),
            ],
            2560.0 - 36.0 * pi,
            2,
        ),
    ];
    for (case, (steps, expected, shells)) in cases.into_iter().enumerate() {
        let made = Recipe::parse(
            &json!({"format": "catallax-recipe/5", "name": "outline", "steps": steps,
                "result": "out"})
            .to_string(),
        )
        .unwrap();
        let made = catallax_features::evaluate(&made, &mut Decider::default()).unwrap();
        let mut bytes = Vec::new();
        write_iges(
            &made.model,
            &[made.result],
            &IgesOptions::default(),
            &mut Decider::default(),
            &mut bytes,
        )
        .unwrap_or_else(|e| panic!("{case}: {e}"));
        let files = ImportFiles::from([(sha256_hex(&bytes), &bytes[..])]);
        let back = evaluate_with_files(
            &recipe(&bytes, vec![], "source"),
            &files,
            &mut Decider::default(),
        )
        .unwrap_or_else(|e| panic!("{case}: {e}"));
        for built in [&made, &back] {
            let body = built.model.body(built.result);
            assert_eq!(body.lumps.len(), 1, "{case}");
            assert_eq!(
                built.model.lump(body.lumps[0]).shells.len(),
                shells,
                "{case}"
            );
            let (low, high) = measured(built);
            let [low, high] = [low, high].map(|x| x.to_f64_nearest());
            assert!(
                (low - expected).abs() < 1e-8 && (high - expected).abs() < 1e-8,
                "{case}: {low} {high} {expected}"
            );
        }
        assert_eq!(
            back.model.faces_of_body(back.result).len(),
            made.model.faces_of_body(made.result).len(),
            "{case}"
        );
        if let Ok(out) = std::env::var("ZZ") {
            std::fs::write(format!("{out}/case{case}.igs"), &bytes).unwrap();
        }
    }
}
