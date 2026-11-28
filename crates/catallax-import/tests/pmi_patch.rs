//! PMI-only edits of a STEP file's own records: no edit gives the same bytes,
//! an edit changes only the item's magnitude records, and
//! an edit that cannot be proven safe is refused before anything is written.

use std::collections::BTreeSet;

use catallax_import::assembly::read_step_assembly;
use catallax_import::{PmiEdit, patch_step_pmi, read_step_pmi};
use catallax_numbers::{Decider, Rational};
use catallax_shapes::{Pose, RVector3, Rotation, Surface};
use catallax_step::{
    StepOptions,
    assembly::{Assembly, Occurrence, Part, Product, ProductContent, write_step_assembly},
    pmi::{
        Camera, Characteristic, Datum, GeometricTolerance, Item, ItemKind, PartNotes, Pmi, Process,
        SavedView, Size, SizeKind, SurfaceTexture,
    },
};
use catallax_topology::{Model, block, cylinder};

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

fn tolerance(
    characteristic: Characteristic,
    value: &str,
    datums: &[&str],
    face: catallax_topology::FaceId,
) -> ItemKind<catallax_topology::FaceId> {
    ItemKind::Tolerance(GeometricTolerance {
        characteristic,
        value: q(value),
        diameter_zone: false,
        material: None,
        datums: datums.iter().map(|letter| (*letter).to_owned()).collect(),
        features: vec![vec![face]],
    })
}

/// A two-part assembly with colours and PMI: a base block with datum A, a
/// flatness, a parallelism shown in a saved view and a note, and a shaft with
/// a diameter. Then records no PMI reader interprets are added: a document
/// reference on the base product, a property, and a group that names the
/// parallelism tolerance.
fn source() -> String {
    assembly_source(false, true)
}

fn assembly_source(repeat_items: bool, with_presentation: bool) -> String {
    let mut model = Model::new();
    let base = block(&mut model, [q("6"), q("8"), q("3")], &Pose::identity()).unwrap();
    let shaft = cylinder(&mut model, q("1"), q("5"), &Pose::identity()).unwrap();
    let faces = model.faces_of_body(base);
    let mut base_pmi = Pmi {
        items: vec![
            Item {
                id: "Base datum".into(),
                kind: ItemKind::Datum(Datum {
                    letter: "A".into(),
                    feature: vec![faces[0]],
                }),
            },
            Item {
                id: "Base flatness".into(),
                kind: tolerance(Characteristic::Flatness, "0.05", &[], faces[2]),
            },
            Item {
                id: "Base parallelism".into(),
                kind: tolerance(Characteristic::Parallelism, "0.01", &["A"], faces[1]),
            },
            Item {
                id: "Base position".into(),
                kind: tolerance(Characteristic::Position, "0.2", &[], faces[3]),
            },
            Item {
                id: "Base note".into(),
                kind: ItemKind::FaceNote {
                    text: "Mask before painting".into(),
                    feature: vec![faces[4]],
                },
            },
        ],
        part: PartNotes::default(),
        views: Vec::new(),
    };
    if with_presentation {
        base_pmi.items.push(Item {
            id: "Base finish".into(),
            kind: ItemKind::Texture(SurfaceTexture {
                parameter: "Ra".into(),
                value: q("3.2"),
                process: Process::Any,
                feature: vec![faces[5]],
            }),
        });
        base_pmi.views.push(SavedView {
            name: "Profile".into(),
            camera: Camera {
                eye: [q("3"), q("-50"), q("1.5")],
                direction: [q("0"), q("1"), q("0")],
                up: [q("0"), q("0"), q("1")],
                distance: q("54"),
                window: [q("20"), q("12")],
                perspective: false,
            },
            items: vec!["Base position".into()],
        });
    }
    let barrel = model
        .faces_of_body(shaft)
        .into_iter()
        .find(|&face| {
            matches!(
                model.geom().surface(model.face(face).surface),
                Surface::Cylinder(_)
            )
        })
        .unwrap();
    let mut shaft_pmi = Pmi {
        items: vec![Item {
            id: "Shaft diameter".into(),
            kind: ItemKind::Size(Size {
                kind: SizeKind::Diameter,
                features: vec![vec![barrel]],
                limits: None,
                through: false,
                thread: None,
                nominal: None,
            }),
        }],
        part: PartNotes::default(),
        views: Vec::new(),
    };
    if repeat_items {
        let caps: Vec<_> = model
            .faces_of_body(shaft)
            .into_iter()
            .filter(|face| *face != barrel)
            .collect();
        shaft_pmi.items.extend([
            Item {
                id: "Base datum".into(),
                kind: ItemKind::Datum(Datum {
                    letter: "A".into(),
                    feature: vec![caps[0]],
                }),
            },
            Item {
                id: "Base parallelism".into(),
                kind: tolerance(Characteristic::Parallelism, "0.04", &["A"], caps[1]),
            },
        ]);
    }
    let at =
        |x: &str| Pose::from_rational(Rotation::identity(), RVector3::new(q(x), q("0"), q("0")));
    let products = vec![
        Product {
            name: "Fixture".into(),
            content: ProductContent::Assembly(vec![
                Occurrence {
                    name: "Base".into(),
                    product: 1,
                    pose: at("0"),
                },
                Occurrence {
                    name: "Pin".into(),
                    product: 2,
                    pose: at("10"),
                },
            ]),
        },
        Product {
            name: "Base".into(),
            content: ProductContent::Part(Part {
                model: &model,
                body: base,
                colour: Some([q("0.125"), q("0.25"), q("0.5")]),
                pmi: Some(&base_pmi),
            }),
        },
        Product {
            name: "Pin".into(),
            content: ProductContent::Part(Part {
                model: &model,
                body: shaft,
                colour: Some([q("0.75"), q("0.25"), q("0")]),
                pmi: Some(&shaft_pmi),
            }),
        },
    ];
    let mut bytes = Vec::new();
    write_step_assembly(
        &Assembly { root: 0, products },
        &StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let file = String::from_utf8(bytes).unwrap();
    let highest: u64 = file
        .lines()
        .filter_map(|line| line.strip_prefix('#')?.split('=').next()?.parse().ok())
        .max()
        .unwrap();
    let product = file
        .lines()
        .find(|line| line.contains("=PRODUCT_DEFINITION('design'"))
        .and_then(|line| line.split('=').next())
        .unwrap()
        .to_owned();
    let (a, b, c, d) = (highest + 1, highest + 2, highest + 3, highest + 4);
    let opaque = format!(
        "#{a}=DOCUMENT('DRW-7','Inspection drawing','',#{b});\n\
         #{b}=DOCUMENT_TYPE('configuration controlled document version');\n\
         #{c}=APPLIED_DOCUMENT_REFERENCE(#{a},'review',({product}));\n\
         #{d}=APPLIED_GROUP_ASSIGNMENT(#{}, ({product}));\n\
         #{}=GROUP('Supplier review','kept as written');\n",
        highest + 5,
        highest + 5,
    );
    file.replacen("ENDSEC;\nEND-ISO", &format!("{opaque}ENDSEC;\nEND-ISO"), 1)
}

fn lines(file: &str) -> BTreeSet<&str> {
    file.lines().collect()
}

#[test]
fn no_edit_gives_the_same_bytes() {
    let file = source();
    assert_eq!(
        patch_step_pmi(file.as_bytes(), None).unwrap(),
        file.as_bytes()
    );
}

#[test]
fn a_flatness_patch_stays_with_its_datum_feature() {
    let file = include_str!("../../catallax-step/tests/fixtures/p1-bracket-pmi.step");
    let mut expected = read_step_pmi(file.as_bytes()).unwrap();
    let flatness_edit = PmiEdit::ToleranceValue {
        source: expected.sources["Flatness of A"].clone(),
        value: q("0.02"),
    };
    let flatness = expected
        .pmi
        .items
        .iter_mut()
        .find(|item| item.id == "Flatness of A")
        .unwrap();
    let ItemKind::Tolerance(flatness) = &mut flatness.kind else {
        panic!("expected the flatness tolerance");
    };
    assert_eq!(flatness.value, q("0.05"));
    assert_eq!(flatness.features, [vec!["#23"]]);
    flatness.value = q("0.02");
    let bore = expected
        .pmi
        .items
        .iter()
        .find(|item| item.id == "Bore position")
        .unwrap();
    let ItemKind::Tolerance(bore) = &bore.kind else {
        panic!("expected the bore position tolerance");
    };
    assert_eq!(bore.value, q("0.05"));
    assert_eq!(bore.features, [vec!["#603"]]);

    let out = patch_step_pmi(file.as_bytes(), Some(&flatness_edit)).unwrap();
    assert_eq!(read_step_pmi(&out).unwrap(), expected);

    let bore_edit = PmiEdit::ToleranceValue {
        source: expected.sources["Bore position"].clone(),
        value: q("0.02"),
    };
    let refusal = patch_step_pmi(file.as_bytes(), Some(&bore_edit)).unwrap_err();
    assert!(
        refusal.detail.contains("DRAUGHTING_MODEL_ITEM_ASSOCIATION"),
        "{refusal:?}"
    );

    let stale_datum = file.replacen("DTM\\\\wA", "DTM\\\\wA 0.05 mm", 1);
    let refusal = patch_step_pmi(stale_datum.as_bytes(), Some(&flatness_edit)).unwrap_err();
    assert!(
        refusal
            .detail
            .contains("#787 (DESCRIPTIVE_REPRESENTATION_ITEM)"),
        "{refusal:?}"
    );
}

#[test]
fn a_tolerance_value_changes_its_own_records_only() {
    // Before any edit, the assembly exporter fails definitional_representation.WR1 and
    // valid_product_and_manufacturing_information_view_contexts.WR10 and WR11.
    // The splice test pins a source corrected by hand for those rules. The exporter is unchanged.
    let file = include_str!("fixtures/pmi-patch-assembly.step");
    let before = read_step_pmi(file.as_bytes()).unwrap();
    assert_eq!(before.skipped, Vec::new());
    let out = patch_step_pmi(
        file.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone(),
            value: q("0.02"),
        }),
    )
    .unwrap();
    let out = String::from_utf8(out).unwrap();
    for artifact in [file, out.as_str()] {
        assert!(!artifact.lines().any(|line| {
            line.split_once('=')
                .is_some_and(|(_, entity)| entity.starts_with("DRAUGHTING_MODEL("))
        }));
    }
    if let Ok(directory) = std::env::var("CATALLAX_PMI_OUT") {
        let directory = std::path::Path::new(&directory);
        std::fs::write(directory.join("c4d-source.step"), file).unwrap();
        std::fs::write(directory.join("c4d-flatness-0.02.step"), &out).unwrap();
    }

    // Exactly the tolerance record changed, its old value went and a new value
    // came under a fresh number.
    let (old, new) = (lines(file), lines(&out));
    let gone: Vec<&&str> = old.difference(&new).collect();
    let came: Vec<&&str> = new.difference(&old).collect();
    assert_eq!(gone.len(), 2, "{gone:?}");
    assert_eq!(came.len(), 2, "{came:?}");
    assert!(
        gone.iter()
            .any(|line| line.contains("FLATNESS_TOLERANCE('Base flatness'"))
    );
    assert!(
        gone.iter()
            .any(|line| line.contains("LENGTH_MEASURE(0.05)"))
    );
    assert!(
        came.iter()
            .any(|line| line.contains("LENGTH_MEASURE(0.02)"))
    );
    let highest_before: u64 = file
        .lines()
        .filter_map(|line| line.strip_prefix('#')?.split('=').next()?.parse().ok())
        .max()
        .unwrap();
    assert!(
        came.iter()
            .any(|line| line.starts_with(&format!("#{}=", highest_before + 1)))
    );

    // The PMI reads back edited, the rest as before.
    let after = read_step_pmi(out.as_bytes()).unwrap();
    let mut expected = before.pmi.clone();
    for item in &mut expected.items {
        if let (true, ItemKind::Tolerance(tolerance)) = (item.id == "Base flatness", &mut item.kind)
        {
            tolerance.value = q("0.02");
        }
    }
    assert_eq!(after.pmi, expected);
    assert_eq!(after.skipped, before.skipped);

    // The assembly, its names, colours and per-part PMI read as before.
    let mut dec = Decider::default();
    let original = read_step_assembly(file.as_bytes(), &mut dec).unwrap();
    let patched = read_step_assembly(out.as_bytes(), &mut dec).unwrap();
    assert_eq!(original.products.len(), patched.products.len());
    for (a, b) in original.products.iter().zip(&patched.products) {
        assert_eq!(a.name, b.name);
        match (&a.content, &b.content) {
            (ProductContent::Part(a), ProductContent::Part(b)) => {
                assert_eq!(a.colour, b.colour);
                assert_eq!(a.pmi.pmi.items.len(), b.pmi.pmi.items.len());
            }
            (ProductContent::Assembly(a), ProductContent::Assembly(b)) => {
                assert_eq!(a.len(), b.len());
            }
            _ => panic!("{} changed kind", a.name),
        }
    }
    for line in file.lines().filter(|line| {
        [
            "DOCUMENT(",
            "DOCUMENT_TYPE(",
            "APPLIED_DOCUMENT_REFERENCE(",
            "APPLIED_GROUP_ASSIGNMENT(",
            "GROUP(",
            "COLOUR_RGB(",
        ]
        .iter()
        .any(|kind| line.contains(kind))
    }) {
        assert!(out.contains(line), "{line}");
    }
}

#[test]
fn an_unsafe_edit_is_refused_before_writing() {
    let file = source();
    for (edit, reason) in [
        (
            PmiEdit::ToleranceValue {
                source: read_step_pmi(file.as_bytes()).unwrap().sources["Base position"].clone(),
                value: q("0.1"),
            },
            "(DRAUGHTING_MODEL_ITEM_ASSOCIATION) may still depend on the old value",
        ),
        (
            PmiEdit::ToleranceValue {
                source: read_step_pmi(file.as_bytes()).unwrap().sources["Shaft diameter"].clone(),
                value: q("2"),
            },
            "only a geometric tolerance's value is patched",
        ),
        (
            PmiEdit::ToleranceValue {
                source: read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone(),
                value: q("1/3"),
            },
            "not a decimal",
        ),
        (
            PmiEdit::ToleranceValue {
                source: "#900001".into(),
                value: q("2"),
            },
            "no item on one part was read",
        ),
    ] {
        let refusal = patch_step_pmi(file.as_bytes(), Some(&edit)).unwrap_err();
        assert!(
            refusal.detail.contains(reason),
            "{} lacks {reason}",
            refusal.detail
        );
    }
    let parallelism = &read_step_pmi(file.as_bytes()).unwrap().sources["Base parallelism"];
    let group = file
        .lines()
        .find(|line| line.contains("=APPLIED_GROUP_ASSIGNMENT("))
        .unwrap();
    let (assignment, _) = group.rsplit_once(", (").unwrap();
    let unsafe_group = file.replacen(group, &format!("{assignment}, ({parallelism}));"), 1);
    let refusal = patch_step_pmi(
        unsafe_group.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: parallelism.clone(),
            value: q("0.03"),
        }),
    )
    .unwrap_err();
    assert!(refusal.detail.contains("APPLIED_GROUP_ASSIGNMENT"));
}

#[test]
fn an_edit_refuses_a_callout_linked_to_the_controlled_feature() {
    let file = source();
    let read = read_step_pmi(file.as_bytes()).unwrap();
    let root = &read.sources["Base position"];
    let tolerance = file
        .lines()
        .find(|line| line.starts_with(&format!("{root}=")))
        .unwrap();
    let target = tolerance.split(',').nth(3).unwrap().trim_end_matches(");");
    let association = file
        .lines()
        .find(|line| {
            line.contains("=DRAUGHTING_MODEL_ITEM_ASSOCIATION(")
                && line.contains(&format!(",{root},"))
        })
        .unwrap();
    let attached = file.replacen(
        association,
        &association.replace(&format!(",{root},"), &format!(",{target},")),
        1,
    );
    let Err(refusal) = patch_step_pmi(
        attached.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: root.clone(),
            value: q("0.1"),
        }),
    ) else {
        panic!("patched a tolerance that still has a feature-linked callout");
    };
    assert!(
        refusal.detail.contains("DRAUGHTING_MODEL_ITEM_ASSOCIATION"),
        "{refusal:?}"
    );
}

#[test]
fn a_tolerance_patch_refuses_a_drawing_linked_via_a_validation_property() {
    let file = source();
    let read = read_step_pmi(file.as_bytes()).unwrap();
    let root = &read.sources["Base position"];
    let tolerance = file
        .lines()
        .find(|line| line.starts_with(&format!("{root}=")))
        .unwrap();
    let aspect = tolerance.rsplit(',').next().unwrap().trim_end_matches(");");
    let association = file
        .lines()
        .find(|line| {
            line.contains("=DRAUGHTING_MODEL_ITEM_ASSOCIATION(")
                && line.contains(&format!(",{root},"))
        })
        .unwrap();
    let profile = file
        .lines()
        .find(|line| line.contains("=DRAUGHTING_MODEL('Profile',"))
        .unwrap();
    let (model, _) = profile.split_once('=').unwrap();
    let context = profile.rsplit(',').next().unwrap().trim_end_matches(");");
    let detached = file.replacen(&format!("{association}\n"), "", 1);
    let edit = PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q("0.1"),
    };
    patch_step_pmi(detached.as_bytes(), Some(&edit)).unwrap();

    for (representation, relationship) in [
        (model, String::new()),
        (
            "#900001",
            format!("#900004=REPRESENTATION_RELATIONSHIP('','',#900001,{model});\n"),
        ),
        (
            "#900001",
            format!("#900004=REPRESENTATION_RELATIONSHIP('','',{model},#900001);\n"),
        ),
        (
            "#900005",
            format!(
                "#900004=MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP('','MAX 0.2 mm',{model},#900005);\n\
                 #900005=DRAUGHTING_MODEL('',(#900002),{context});\n"
            ),
        ),
    ] {
        let property = format!(
            "#900000=PROPERTY_DEFINITION('pmi validation property','',{aspect});\n\
             #900001=REPRESENTATION('',(#900002),{context});\n\
             #900002=DESCRIPTIVE_REPRESENTATION_ITEM('note','checked');\n\
             #900003=PROPERTY_DEFINITION_REPRESENTATION(#900000,{representation});\n\
             {relationship}"
        );
        let linked = detached.replacen(
            "ENDSEC;\nEND-ISO",
            &format!("{property}ENDSEC;\nEND-ISO"),
            1,
        );
        let read = read_step_pmi(linked.as_bytes()).unwrap();
        let callout = read
            .graphics
            .iter()
            .find(|graphic| graphic.name == "Base position")
            .unwrap();
        assert_eq!(callout.views, ["Profile"]);
        assert!(callout.text.as_deref().unwrap().contains("0.2"));
        assert!(!callout.polylines_mm.is_empty());
        let Err(refusal) = patch_step_pmi(linked.as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance while its linked drawing still shows 0.2 mm");
        };
        assert!(
            refusal.detail.contains("may still depend on the old value"),
            "{refusal:?}"
        );
        if representation == "#900005" {
            assert!(
                refusal
                    .detail
                    .contains("#900004 (MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP)"),
                "{refusal:?}"
            );
        }
    }
}

#[test]
fn a_tolerance_patch_refuses_nested_callouts_and_direct_curve_occurrences() {
    let file = source();
    let read = read_step_pmi(file.as_bytes()).unwrap();
    let root = &read.sources["Base position"];
    let record = |id: &str| {
        file.lines()
            .find(|line| line.starts_with(&format!("{id}=")))
            .unwrap()
    };
    let last = |line: &str| {
        line.rsplit(',')
            .next()
            .unwrap()
            .trim_end_matches(");")
            .to_owned()
    };
    let aspect = last(record(root));
    let association = file
        .lines()
        .find(|line| {
            line.contains("=DRAUGHTING_MODEL_ITEM_ASSOCIATION(")
                && line.contains(&format!(",{root},"))
        })
        .unwrap();
    let callout = last(association);
    let occurrence = last(record(&callout)).trim_matches(['(', ')']).to_owned();
    let model = association.rsplit(',').nth(1).unwrap();
    let context = last(record(model));
    let detached = file.replacen(&format!("{association}\n"), "", 1);
    let edit = PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q("0.1"),
    };
    patch_step_pmi(detached.as_bytes(), Some(&edit)).unwrap();
    for (member, compound, dependent) in [
        (
            "#900004",
            format!(
                "#900004=COMPOUND_REPRESENTATION_ITEM('',LIST_REPRESENTATION_ITEM((#900005)));\n\
                 #900005=COMPOUND_REPRESENTATION_ITEM('',LIST_REPRESENTATION_ITEM(({callout})));\n"
            ),
            format!("{callout} (DRAUGHTING_CALLOUT)"),
        ),
        (
            occurrence.as_str(),
            String::new(),
            format!("{occurrence} (ANNOTATION_CURVE_OCCURRENCE)"),
        ),
    ] {
        let linked = detached.replacen(
            "ENDSEC;\nEND-ISO",
            &format!(
                "#900000=PROPERTY_DEFINITION('pmi validation property','',{aspect});\n\
                 #900001=REPRESENTATION('',({member}),{context});\n\
                 #900002=PROPERTY_DEFINITION_REPRESENTATION(#900000,#900001);\n\
                 {compound}ENDSEC;\nEND-ISO"
            ),
            1,
        );
        let Err(refusal) = patch_step_pmi(linked.as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance whose drawing retains {dependent}");
        };
        assert!(refusal.detail.contains(&dependent), "{refusal:?}");
    }
}

#[test]
fn tolerance_patch_preserves_literals() {
    let file = source();
    let before = read_step_pmi(file.as_bytes()).unwrap();
    let flatness = &before.sources["Base flatness"];
    let flatness_record = file
        .lines()
        .find(|line| line.starts_with(&format!("{flatness}=")))
        .unwrap();
    let value = flatness_record.split(',').nth(2).unwrap();
    let description = format!("'Audit refers to {value}'");
    let annotated = flatness_record.replacen("''", &description, 1);
    let annotated =
        annotated.replacen(&format!(",{value},"), &format!(",/* {value} */{value},"), 1);
    let annotated_file = file.replacen(flatness_record, &annotated, 1);
    let edit = PmiEdit::ToleranceValue {
        source: read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone(),
        value: q("0.02"),
    };
    let patched =
        String::from_utf8(patch_step_pmi(annotated_file.as_bytes(), Some(&edit)).unwrap()).unwrap();
    assert!(patched.contains(&description));
    assert!(patched.contains(&format!("/* {value} */#")));
}

#[test]
fn tolerance_patch_scans_after_literal_entity_ids() {
    let file = source();
    let read = read_step_pmi(file.as_bytes()).unwrap();
    let edit = PmiEdit::ToleranceValue {
        source: read.sources["Base flatness"].clone(),
        value: q("0.02"),
    };
    let file = file.replacen("LENGTH_MEASURE(0.05)", "LENGTH_MEASURE(5.)", 1);
    let with = |description| {
        file.replacen(
            "FLATNESS_TOLERANCE('Base flatness','',",
            &format!("FLATNESS_TOLERANCE('Base flatness','{description}',"),
            1,
        )
    };
    let independent = with("See #5. 4 mm maximum");
    patch_step_pmi(independent.as_bytes(), Some(&edit)).unwrap();
    for description in ["See #48. 5 mm maximum", "See #48, 5 mm maximum"] {
        let refusal = patch_step_pmi(with(description).as_bytes(), Some(&edit)).unwrap_err();
        assert!(
            refusal.detail.contains("(FLATNESS_TOLERANCE)"),
            "{refusal:?}"
        );
    }
}

#[test]
fn tolerance_patch_checks_decimal_and_separator_readings_of_a_comma() {
    let file = source();
    let before = read_step_pmi(file.as_bytes()).unwrap();
    let edit = PmiEdit::ToleranceValue {
        source: before.sources["Base flatness"].clone(),
        value: q("0.02"),
    };
    let with = |description| {
        file.replacen(
            "FLATNESS_TOLERANCE('Base flatness','',",
            &format!("FLATNESS_TOLERANCE('Base flatness','{description}',"),
            1,
        )
    };
    for description in [
        "At station 100, 50 µm maximum flatness.",
        "At station 100,50 µm maximum flatness.",
        "At station 100, 5e1 µm maximum flatness.",
        "At station 100, 0.05 mm maximum flatness.",
        "At station 100.0,50 µm maximum flatness.",
        "Maximum flatness 0 , 05 mm.",
    ] {
        let Err(refusal) = patch_step_pmi(with(description).as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance whose description still states {description}");
        };
        assert!(
            refusal.detail.contains(&format!(
                "{} (FLATNESS_TOLERANCE)",
                before.sources["Base flatness"]
            )),
            "{description}: {refusal:?}"
        );
    }
    patch_step_pmi(
        with("At station 100, 40 µm maximum flatness.").as_bytes(),
        Some(&edit),
    )
    .unwrap();
}

#[test]
fn tolerance_patch_reads_spaced_exponents_and_uncertain_units() {
    let file = source();
    let before = read_step_pmi(file.as_bytes()).unwrap();
    let root = &before.sources["Base flatness"];
    let edit = PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q("0.02"),
    };
    let with = |description| {
        file.replacen(
            "FLATNESS_TOLERANCE('Base flatness','',",
            &format!("FLATNESS_TOLERANCE('Base flatness','{description}',"),
            1,
        )
    };
    for description in [
        "Maximum flatness 5 E-2 mm",
        "Maximum flatness 5 e - 2 mm",
        "At station 100, 5 E1 µm maximum flatness",
        "Maximum flatness 50 [µm]",
        "Maximum flatness 50 ''µm''",
        "Maximum flatness 50000 unspecified",
        "Maximum flatness 50",
        "Maximum flatness 1.9685 [mil]",
        "Maximum flatness 50 E-2 µm for one setting",
    ] {
        let Err(refusal) = patch_step_pmi(with(description).as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance whose description still states {description}");
        };
        assert!(
            refusal
                .detail
                .contains(&format!("{root} (FLATNESS_TOLERANCE)")),
            "{description}: {refusal:?}"
        );
    }
    let independent = with("Probe offset Z = -60 [µm]");
    let patched = patch_step_pmi(independent.as_bytes(), Some(&edit)).unwrap();
    assert_eq!(patched, flatness_splice(&independent, "\n").as_bytes());
}

#[test]
fn tolerance_patch_converts_text_in_declared_and_microinch_units() {
    let file = source();
    let root = read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone();
    let edit = |value: &str| PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q(value),
    };
    // A flatness of 0.00127 mm is 50 microinches, or half of a tenth (0.0001
    // inch), a unit that only a declaration in the file explains.
    let fine = patch_step_pmi(file.as_bytes(), Some(&edit("0.00127"))).unwrap();
    let fine = String::from_utf8(fine).unwrap();
    let record = |id: &str| {
        fine.lines()
            .find(|line| line.starts_with(&format!("{id}=")))
            .unwrap()
    };
    let measure = record(&root).split(',').nth(2).unwrap();
    let millimetre = record(measure)
        .rsplit(',')
        .next()
        .unwrap()
        .trim_end_matches(");");
    let tenth = format!(
        "#900000=(CONVERSION_BASED_UNIT('TENTH',#900001)LENGTH_UNIT()NAMED_UNIT(#900002));\n\
         #900001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00254),{millimetre});\n\
         #900002=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n"
    );
    let with = |units: &str, description: &str| {
        let noted = fine.replacen(
            "FLATNESS_TOLERANCE('Base flatness','',",
            &format!("FLATNESS_TOLERANCE('Base flatness','{description}',"),
            1,
        );
        assert_ne!(noted, fine);
        noted.replacen("ENDSEC;\nEND-ISO", &format!("{units}ENDSEC;\nEND-ISO"), 1)
    };
    for (units, description) in [
        // The file declares the unit the text names, in either number.
        (tenth.as_str(), "Maximum flatness 0.5 tenths"),
        (tenth.as_str(), "Maximum flatness 0.5 TENTH"),
        // The unit cannot be read from the text: every unit is tried, the
        // declared one included.
        (tenth.as_str(), "Maximum flatness 0.5 [T]"),
        // Microinches need no declaration.
        ("", "Maximum flatness 50 microinches"),
        ("", "Maximum flatness 50 µin"),
        ("", "Maximum flatness 50 micro-inch"),
    ] {
        let Err(refusal) =
            patch_step_pmi(with(units, description).as_bytes(), Some(&edit("0.002")))
        else {
            panic!("patched a tolerance whose description still states {description}");
        };
        assert!(
            refusal
                .detail
                .contains(&format!("{root} (FLATNESS_TOLERANCE)")),
            "{description}: {refusal:?}"
        );
    }
    // Without its declaration a tenth is unknown and no known unit gives the
    // old value. Another magnitude in the declared unit is independent.
    for (units, description) in [
        ("", "Maximum flatness 0.5 tenths"),
        (tenth.as_str(), "Maximum flatness 0.7 tenths"),
    ] {
        let patched =
            patch_step_pmi(with(units, description).as_bytes(), Some(&edit("0.002"))).unwrap();
        let text = String::from_utf8(patched).unwrap();
        assert!(text.contains(description), "{description}");
        let read = read_step_pmi(text.as_bytes()).unwrap();
        assert!(read.pmi.items.iter().any(|item| {
            item.id == "Base flatness"
                && matches!(&item.kind, ItemKind::Tolerance(tolerance) if tolerance.value == q("0.002"))
        }));
    }
}

#[test]
fn tolerance_patch_checks_limits_after_text_separators() {
    let file = source();
    let root = &read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"];
    let edit = PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q("0.02"),
    };
    for (old, description) in [
        ("0.05", "Maximum flatness, 50 µm"),
        ("0.05", "Maximum flatness,50 µm"),
        ("0.05", "Audit point 5. 50 µm maximum"),
        ("0.05", "Audit point 5 .50 µm maximum"),
        ("2.", "Station 5E - 2 mm maximum"),
        ("2.", "Station 5E- 2 mm maximum"),
        ("2.", "Station 5E -2 mm maximum"),
    ] {
        let input = file
            .replacen("LENGTH_MEASURE(0.05)", &format!("LENGTH_MEASURE({old})"), 1)
            .replacen(
                "FLATNESS_TOLERANCE('Base flatness','',",
                &format!("FLATNESS_TOLERANCE('Base flatness','{description}',"),
                1,
            );
        let Err(refusal) = patch_step_pmi(input.as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance whose description still states {description}");
        };
        assert!(
            refusal
                .detail
                .contains(&format!("{root} (FLATNESS_TOLERANCE)")),
            "{description}: {refusal:?}"
        );
    }
}

#[test]
fn tolerance_patch_ignores_the_sign_of_text_values() {
    let file = source();
    let read = read_step_pmi(file.as_bytes()).unwrap();
    let edit = PmiEdit::ToleranceValue {
        source: read.sources["Base flatness"].clone(),
        value: q("0.02"),
    };
    let with = |text: &str| {
        file.replacen(
            "FLATNESS_TOLERANCE('Base flatness','',",
            &format!("FLATNESS_TOLERANCE('Base flatness','{text}',"),
            1,
        )
    };
    // The old magnitude is stale whatever sign, range or plus-minus stands
    // before it. A signed offset of the same size is refused too.
    for text in [
        "Probe offset Z = -0.05 mm",
        "Probe offset Z = -5e-2 mm",
        "Probe offset Z = - .05 mm",
        "Probe offset Z = −0,05 mm",
        "Limit +0.05 mm",
        "Allowed flatness 0-0.05 mm",
        "Flatness +/-0.05 mm",
        "Flatness ±0.05 mm",
        "Flatness ±50 µm",
    ] {
        let Err(refusal) = patch_step_pmi(with(text).as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance whose description still states {text}");
        };
        assert!(
            refusal.detail.contains(&format!(
                "{} (FLATNESS_TOLERANCE)",
                read.sources["Base flatness"]
            )),
            "{text}: {refusal:?}"
        );
    }
    // Another magnitude stays independent, signed or not.
    for text in ["Probe offset Z = -0.06 mm", "Allowed range 0-0.5 mm"] {
        let patched = patch_step_pmi(with(text).as_bytes(), Some(&edit)).unwrap();
        let read = read_step_pmi(&patched).unwrap();
        assert!(read.pmi.items.iter().any(|item| {
            item.id == "Base flatness"
                && matches!(&item.kind, ItemKind::Tolerance(tolerance) if tolerance.value == q("0.02"))
        }));
        assert!(String::from_utf8(patched).unwrap().contains(text));
    }
}

#[test]
fn tolerance_patch_refuses_retained_magnitude_text() {
    let file = source();
    let original = read_step_pmi(file.as_bytes()).unwrap();
    for (name, carrier, magnitude) in [
        ("Base flatness", "FLATNESS_TOLERANCE", "0.05"),
        ("Base parallelism", "GEOMETRIC_TOLERANCE", "0.01"),
    ] {
        let source = &original.sources[name];
        let plain = file
            .lines()
            .find(|line| line.starts_with(&format!("{source}=")))
            .unwrap();
        let line = if carrier == "GEOMETRIC_TOLERANCE" {
            let (attrs, datums) = plain
                .strip_prefix(&format!("{source}=PARALLELISM_TOLERANCE("))
                .and_then(|rest| rest.strip_suffix(");"))
                .and_then(|rest| rest.rsplit_once(",("))
                .unwrap();
            format!(
                "{source}=(GEOMETRIC_TOLERANCE({attrs})GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE(({datums})PARALLELISM_TOLERANCE());"
            )
        } else {
            plain.to_owned()
        };
        let edit = PmiEdit::ToleranceValue {
            source: source.clone(),
            value: q("0.02"),
        };
        let baseline = file.replacen(plain, &line, 1);
        patch_step_pmi(baseline.as_bytes(), Some(&edit)).unwrap();
        let base = format!("{carrier}('{name}','',");
        for text in [
            format!(
                "{carrier}('{name}','MAX {} mm',",
                magnitude.replace('.', ",")
            ),
            format!(
                "{carrier}('{name}','MAX {} mm',",
                magnitude.replace('.', " , ")
            ),
            format!("{carrier}('{name}','MAX \"{magnitude}\"',"),
            format!("{carrier}('{name}','MAX ''{magnitude}''',"),
            format!("{carrier}('{name} {magnitude} mm','',"),
            format!("{carrier}('{name}','{magnitude} mm maximum',"),
            format!("{carrier}('{name}','MAX{magnitude}mm',"),
            format!(
                "{carrier}('{name}','{}0mm',",
                magnitude.trim_start_matches('0')
            ),
            format!(
                "{carrier}('{name}','{} um',",
                (&q(magnitude) * &q("1000")).to_decimal_exact().unwrap()
            ),
            format!(
                "{carrier}('{name}','{} nm',",
                (&q(magnitude) * &q("1000000")).to_decimal_exact().unwrap()
            ),
            format!(
                "{carrier}('{name}','{} micrometres',",
                (&q(magnitude) * &q("1000")).to_decimal_exact().unwrap()
            ),
            format!(
                "{carrier}('{name}','{} MICROMETERS',",
                (&q(magnitude) * &q("1000")).to_decimal_exact().unwrap()
            ),
        ] {
            let changed = line.replace(&base, &text);
            assert_ne!(changed, line);
            let changed = baseline.replacen(&line, &changed, 1);
            let refusal = patch_step_pmi(changed.as_bytes(), Some(&edit)).unwrap_err();
            assert!(
                refusal.detail.contains(&format!("{source} (")),
                "{refusal:?}"
            );
        }
    }
    let source = &original.sources["Base flatness"];
    let named = file.replacen(
        "FLATNESS_TOLERANCE('Base flatness','',",
        "FLATNESS_TOLERANCE('','',",
        1,
    );
    let named = named.replacen(
        "ENDSEC;\nEND-ISO",
        &format!("#900000=ID_ATTRIBUTE('MAX0.05mm',{source});\nENDSEC;\nEND-ISO"),
        1,
    );
    let read = read_step_pmi(named.as_bytes()).unwrap();
    assert_eq!(&read.sources["MAX0.05mm"], source);
    let error = patch_step_pmi(
        named.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: source.clone(),
            value: q("0.02"),
        }),
    )
    .unwrap_err();
    assert!(error.detail.contains("#900000 (ID_ATTRIBUTE)"), "{error:?}");
}

#[test]
fn tolerance_patch_checks_its_feature_usage_text() {
    let file = source();
    let read = read_step_pmi(file.as_bytes()).unwrap();
    let source = &read.sources["Base flatness"];
    let target = file
        .lines()
        .find(|line| line.starts_with(&format!("{source}=")))
        .unwrap()
        .rsplit_once(',')
        .unwrap()
        .1
        .trim_end_matches(");");
    let usage = file
        .lines()
        .find(|line| {
            line.contains("=GEOMETRIC_ITEM_SPECIFIC_USAGE(")
                && line.contains(&format!(",{target},"))
        })
        .unwrap();
    let id = usage.split_once('=').unwrap().0;
    let fields = usage.split_once("','',").unwrap().1;
    let edit = PmiEdit::ToleranceValue {
        source: source.clone(),
        value: q("0.02"),
    };
    for carrier in [
        "GEOMETRIC_ITEM_SPECIFIC_USAGE",
        "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
    ] {
        let safe = file.replacen(usage, &format!("{id}={carrier}('','Reviewed',{fields}"), 1);
        patch_step_pmi(safe.as_bytes(), Some(&edit)).unwrap();
        let stale = file.replacen(
            usage,
            &format!("{id}={carrier}('','MAX 0.05 mm',{fields}"),
            1,
        );
        let refusal = patch_step_pmi(stale.as_bytes(), Some(&edit)).unwrap_err();
        assert!(
            refusal.detail.contains(&format!("{id} ({carrier})")),
            "{refusal:?}"
        );
    }
}

#[test]
fn tolerance_patch_checks_attached_length_measures_in_their_units() {
    let file = source();
    let original = read_step_pmi(file.as_bytes()).unwrap();
    let source = &original.sources["Base flatness"];
    let record = |id: &str| {
        file.lines()
            .find(|line| line.starts_with(&format!("{id}=")))
            .unwrap()
    };
    let tolerance = record(source);
    let aspect = tolerance.rsplit(',').next().unwrap().trim_end_matches(");");
    let old_measure = tolerance.split(',').nth(2).unwrap();
    let unit = record(old_measure)
        .rsplit(',')
        .next()
        .unwrap()
        .trim_end_matches(");");
    let representation = file
        .lines()
        .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION("))
        .unwrap();
    let context = representation
        .rsplit(',')
        .next()
        .unwrap()
        .trim_end_matches(");");
    let edit = PmiEdit::ToleranceValue {
        source: source.clone(),
        value: q("0.02"),
    };
    let context_record = record(context);
    let mut precise_context = context_record.to_owned();
    if let Some(start) = precise_context.find("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(") {
        let end = start + precise_context[start..].find("))").unwrap() + 2;
        precise_context.replace_range(start..end, "");
    }
    precise_context = precise_context.replacen(
        "GLOBAL_UNIT_ASSIGNED_CONTEXT",
        "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#900005))GLOBAL_UNIT_ASSIGNED_CONTEXT",
        1,
    );
    let file = file.replacen(context_record, &precise_context, 1);
    for (value, measure_unit, measure_type) in [
        ("0.05", unit, "POSITIVE_LENGTH_MEASURE"),
        ("0.00005", "#900004", "POSITIVE_LENGTH_MEASURE"),
        ("0.050001", unit, "POSITIVE_LENGTH_MEASURE"),
        ("-0.05", unit, "LENGTH_MEASURE"),
        ("-0.00005", "#900004", "LENGTH_MEASURE"),
    ] {
        let changes = format!(
            "#900000=PROPERTY_DEFINITION('pmi validation property','',{aspect});\n             #900001=REPRESENTATION('',(#900002),{context});\n             #900002=MEASURE_REPRESENTATION_ITEM('limit',{measure_type}({value}),{measure_unit});\n             #900003=PROPERTY_DEFINITION_REPRESENTATION(#900000,#900001);\n             #900004=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n\
             #900005=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00001),{unit},'distance_accuracy_value','');\n"
        );
        let changed = file.replacen("ENDSEC;\nEND-ISO", &format!("{changes}ENDSEC;\nEND-ISO"), 1);
        let Err(refusal) = patch_step_pmi(changed.as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance while its validation measure retains {value}");
        };
        assert!(
            refusal
                .detail
                .contains("#900002 (MEASURE_REPRESENTATION_ITEM)"),
            "{refusal:?}"
        );
        let independent = changed.replace(
            &format!("{measure_type}({value}),{measure_unit}"),
            &format!("{measure_type}(0.02),{measure_unit}"),
        );
        patch_step_pmi(independent.as_bytes(), Some(&edit)).unwrap();
    }
}

#[test]
fn tolerance_patch_refuses_untyped_validation_scalars() {
    let file = source();
    let root = &read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"];
    let aspect = file
        .lines()
        .find_map(|line| line.strip_prefix(&format!("{root}=FLATNESS_TOLERANCE(")))
        .unwrap()
        .rsplit(',')
        .next()
        .unwrap()
        .trim_end_matches(");");
    let context = file
        .lines()
        .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION("))
        .unwrap()
        .rsplit(',')
        .next()
        .unwrap()
        .trim_end_matches(");");
    let edit = PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q("0.02"),
    };
    for (kind, value) in [
        ("REAL_REPRESENTATION_ITEM", "0.05"),
        ("INTEGER_REPRESENTATION_ITEM", "50."),
    ] {
        for member in ["#900002", "#900004"] {
            let extra = format!(
                "#900000=PROPERTY_DEFINITION('pmi validation property','',{aspect});\n\
                 #900001=REPRESENTATION('',({member}),{context});\n\
                 #900002={kind}('Maximum flatness',{value});\n\
                 #900003=PROPERTY_DEFINITION_REPRESENTATION(#900000,#900001);\n\
                 #900004=COMPOUND_REPRESENTATION_ITEM('',LIST_REPRESENTATION_ITEM((#900002)));\n"
            );
            let input = file.replacen("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"), 1);
            let Err(error) = patch_step_pmi(input.as_bytes(), Some(&edit)) else {
                panic!("patched while retaining the unchecked {kind}");
            };
            assert!(
                error.detail.contains(&format!("#900002 ({kind})")),
                "{error:?}"
            );
        }
    }
}

#[test]
fn tolerance_patch_refuses_linked_value_representation_items() {
    fn last_field(record: &str) -> &str {
        record.rsplit(',').next().unwrap().trim_end_matches(");")
    }

    let file = source();
    let root = &read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"];
    let record = |id: &str| {
        file.lines()
            .find(|line| line.starts_with(&format!("{id}=")))
            .unwrap()
    };
    let tolerance = record(root);
    let aspect = last_field(tolerance);
    let unit = last_field(record(tolerance.split(',').nth(2).unwrap()));
    let context = last_field(
        file.lines()
            .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION("))
            .unwrap(),
    );
    let edit = PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q("0.02"),
    };
    let extra = format!(
        "#900000=PROPERTY_DEFINITION('pmi validation property','',{aspect});\n\
         #900001=REPRESENTATION('',(#900002),{context});\n\
         #900002=MEASURE_REPRESENTATION_ITEM('Checked flatness',LENGTH_MEASURE(0.04),{unit});\n\
         #900003=PROPERTY_DEFINITION_REPRESENTATION(#900000,#900001);\n\
         #900004=REPRESENTATION('',(#900005),{context});\n\
         #900005=VALUE_REPRESENTATION_ITEM('Maximum flatness',LENGTH_MEASURE(0.05));\n"
    );
    let data_end = "ENDSEC;\nEND-ISO";
    let unlinked = file.replacen(data_end, &format!("{extra}{data_end}"), 1);
    assert_eq!(
        patch_step_pmi(unlinked.as_bytes(), Some(&edit)).unwrap(),
        flatness_splice(&unlinked, "\n").as_bytes()
    );
    for (relating, related) in [(900002, 900005), (900005, 900002)] {
        let linked = unlinked.replacen(
            data_end,
            &format!(
                "#900006=REPRESENTATION_ITEM_RELATIONSHIP('',$,#{relating},#{related});\n{data_end}"
            ),
            1,
        );
        let Err(refusal) = patch_step_pmi(linked.as_bytes(), Some(&edit)) else {
            panic!("patched while retaining the linked 0.05 mm limit");
        };
        assert!(
            refusal
                .detail
                .contains("#900005 (VALUE_REPRESENTATION_ITEM)"),
            "{refusal:?}"
        );
    }
}

#[test]
fn tolerance_patch_refuses_unknown_representation_and_relationship_subtypes() {
    let file = source();
    let before = read_step_pmi(file.as_bytes()).unwrap();
    let root = &before.sources["Base flatness"];
    let aspect = file
        .lines()
        .find_map(|line| line.strip_prefix(&format!("{root}=FLATNESS_TOLERANCE(")))
        .unwrap()
        .rsplit(',')
        .next()
        .unwrap()
        .trim_end_matches(");");
    let shape = file
        .lines()
        .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION("))
        .unwrap();
    let (shape_id, _) = shape.split_once('=').unwrap();
    let context = shape.rsplit(',').next().unwrap().trim_end_matches(");");
    let edit = PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q("0.02"),
    };
    let unrelated = file.replacen(
        "ENDSEC;\nEND-ISO",
        &format!(
            "#900001=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#900002),{context});\n\
             #900002=CARTESIAN_POINT('',(1.,2.,3.));\n\
             #900004=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',{shape_id},#900001);\n\
             ENDSEC;\nEND-ISO"
        ),
        1,
    );
    let patched = patch_step_pmi(unrelated.as_bytes(), Some(&edit)).unwrap();
    assert_eq!(patched, flatness_splice(&unrelated, "\n").as_bytes());
    for (representation, expected) in [
        (
            shape_id,
            "#900004 (CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP)",
        ),
        ("#900001", "#900001 (CONSTRUCTIVE_GEOMETRY_REPRESENTATION)"),
    ] {
        let input = file.replacen(
            "ENDSEC;\nEND-ISO",
            &format!(
                "#900000=PROPERTY_DEFINITION('pmi validation property','',{aspect});\n\
                 #900001=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#900002),{context});\n\
                 #900002=CARTESIAN_POINT('',(1.,2.,3.));\n\
                 #900003=PROPERTY_DEFINITION_REPRESENTATION(#900000,{representation});\n\
                 #900004=CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP('','',{shape_id},#900001);\n\
                 ENDSEC;\nEND-ISO"
            ),
            1,
        );
        let original = input.as_bytes().to_vec();
        let Err(refusal) = patch_step_pmi(input.as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance linked to unsupported {expected}");
        };
        assert!(refusal.detail.contains(expected), "{refusal:?}");
        assert_eq!(input.as_bytes(), original);
    }
}

#[test]
fn tolerance_patch_checks_properties_on_explicitly_linked_representations() {
    let file = assembly_source(false, false);
    let root = &read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"];
    let aspect = file
        .lines()
        .find_map(|line| line.strip_prefix(&format!("{root}=FLATNESS_TOLERANCE(")))
        .unwrap()
        .rsplit(',')
        .next()
        .unwrap()
        .trim_end_matches(");");
    let shape = file
        .lines()
        .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION("))
        .unwrap();
    let (shape_id, _) = shape.split_once('=').unwrap();
    let context = shape.rsplit(',').next().unwrap().trim_end_matches(");");
    let owner = file
        .lines()
        .filter_map(|line| line.split_once("=SHAPE_DEFINITION_REPRESENTATION("))
        .find_map(|(_, fields)| fields.strip_suffix(&format!(",{shape_id});")))
        .unwrap();
    let edit = PmiEdit::ToleranceValue {
        source: root.clone(),
        value: q("0.02"),
    };
    let with = |link: &str| {
        let records = format!(
            "#900000=PROPERTY_DEFINITION('pmi validation property','MAX 0.05 mm',{owner});\n\
             #900001=PROPERTY_DEFINITION_REPRESENTATION(#900000,{shape_id});\n\
             #900002=PROPERTY_DEFINITION('pmi validation property','',{aspect});\n\
             #900003=REPRESENTATION('',(#900004),{context});\n\
             #900004=DESCRIPTIVE_REPRESENTATION_ITEM('note','checked');\n\
             {link}"
        );
        file.replacen("ENDSEC;\nEND-ISO", &format!("{records}ENDSEC;\nEND-ISO"), 1)
    };
    let unlinked = with("");
    let patched = patch_step_pmi(unlinked.as_bytes(), Some(&edit)).unwrap();
    assert_eq!(patched, flatness_splice(&unlinked, "\n").as_bytes());
    for link in [
        format!("#900005=PROPERTY_DEFINITION_REPRESENTATION(#900002,{shape_id});\n"),
        format!(
            "#900005=PROPERTY_DEFINITION_REPRESENTATION(#900002,#900003);\n#900006=REPRESENTATION_RELATIONSHIP('','',#900003,{shape_id});\n"
        ),
        format!(
            "#900005=PROPERTY_DEFINITION_REPRESENTATION(#900002,#900003);\n#900006=REPRESENTATION_RELATIONSHIP('','',{shape_id},#900003);\n"
        ),
    ] {
        let Err(refusal) = patch_step_pmi(with(&link).as_bytes(), Some(&edit)) else {
            panic!("patched a tolerance while its linked representation retains an old limit");
        };
        assert!(
            refusal.detail.contains("#900000 (PROPERTY_DEFINITION)"),
            "{refusal:?}"
        );
    }
}

#[test]
fn tolerance_patch_follows_related_representations() {
    let file = source();
    let original = read_step_pmi(file.as_bytes()).unwrap();
    let source = &original.sources["Base flatness"];
    let record = |id: &str| {
        file.lines()
            .find(|line| line.starts_with(&format!("{id}=")))
            .unwrap()
    };
    let last = |line: &str| {
        line.rsplit(',')
            .next()
            .unwrap()
            .trim_end_matches(");")
            .to_owned()
    };
    let tolerance = record(source);
    let aspect = last(tolerance);
    let unit = last(record(tolerance.split(',').nth(2).unwrap()));
    let context = last(
        file.lines()
            .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION("))
            .unwrap(),
    );
    let edit = PmiEdit::ToleranceValue {
        source: source.clone(),
        value: q("0.02"),
    };
    // A validation property on the controlled face. Its own representation
    // holds no old value and is tied to a second representation.
    let with = |relationship: &str, item: &str| {
        let added = format!(
            "#900000=PROPERTY_DEFINITION('pmi validation property','',{aspect});\n\
             #900001=REPRESENTATION('',(#900002),{context});\n\
             #900002=MEASURE_REPRESENTATION_ITEM('limit',POSITIVE_LENGTH_MEASURE(0.02),{unit});\n\
             #900003=PROPERTY_DEFINITION_REPRESENTATION(#900000,#900001);\n\
             #900004=REPRESENTATION('',(#900005),{context});\n\
             #900005={item};\n\
             #900006={relationship};\n\
             #900007=ITEM_DEFINED_TRANSFORMATION('','',#900002,#900002);\n"
        );
        file.replacen("ENDSEC;\nEND-ISO", &format!("{added}ENDSEC;\nEND-ISO"), 1)
    };
    let note = "DESCRIPTIVE_REPRESENTATION_ITEM('note','checked')";
    let stale_measure =
        format!("MEASURE_REPRESENTATION_ITEM('limit',POSITIVE_LENGTH_MEASURE(0.05),{unit})");
    let independent = with(
        "REPRESENTATION_RELATIONSHIP('','reviewed',#900001,#900004)",
        note,
    );
    let patched = patch_step_pmi(independent.as_bytes(), Some(&edit)).unwrap();
    assert!(
        String::from_utf8(patched)
            .unwrap()
            .contains("#900006=REPRESENTATION_RELATIONSHIP('','reviewed',#900001,#900004);")
    );
    for (relationship, item, dependent) in [
        (
            "REPRESENTATION_RELATIONSHIP('','MAX 0.05 mm',#900001,#900004)",
            note,
            "#900006 (REPRESENTATION_RELATIONSHIP)",
        ),
        (
            "REPRESENTATION_RELATIONSHIP('','MAX 0.05 mm',#900004,#900001)",
            note,
            "#900006 (REPRESENTATION_RELATIONSHIP)",
        ),
        (
            "(REPRESENTATION_RELATIONSHIP('MAX 0.05 mm','',#900001,#900004)SHAPE_REPRESENTATION_RELATIONSHIP())",
            note,
            "#900006 (REPRESENTATION_RELATIONSHIP)",
        ),
        (
            "REPRESENTATION_RELATIONSHIP('','',#900001,#900004)",
            stale_measure.as_str(),
            "#900005 (MEASURE_REPRESENTATION_ITEM)",
        ),
        (
            "REPRESENTATION_RELATIONSHIP('','',#900004,#900001)",
            "DESCRIPTIVE_REPRESENTATION_ITEM('note','MAX 0.05 mm')",
            "#900005 (DESCRIPTIVE_REPRESENTATION_ITEM)",
        ),
        (
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('','MAX 0.05 mm',#900001,#900004,#900007)",
            note,
            "#900006 (REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION)",
        ),
        (
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('','',#900004,#900001,#900007)",
            stale_measure.as_str(),
            "#900005 (MEASURE_REPRESENTATION_ITEM)",
        ),
        // A relationship whose other end cannot be read.
        (
            "REPRESENTATION_RELATIONSHIP('','',#900001,$)",
            note,
            "#900006 (REPRESENTATION_RELATIONSHIP)",
        ),
    ] {
        let changed = with(relationship, item);
        let refusal = patch_step_pmi(changed.as_bytes(), Some(&edit)).unwrap_err();
        assert!(
            refusal.detail.contains(dependent),
            "{relationship}: {refusal:?}"
        );
    }
    for relationship in [
        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION('','',#900001,#900004,#900007)",
        "(REPRESENTATION_RELATIONSHIP('','',#900004,#900001)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#900007))",
    ] {
        let clean = with(relationship, note);
        patch_step_pmi(clean.as_bytes(), Some(&edit)).unwrap();
        let stale = clean.replacen(
            "ITEM_DEFINED_TRANSFORMATION('','',#900002",
            "ITEM_DEFINED_TRANSFORMATION('','MAX 0.05 mm',#900002",
            1,
        );
        let refusal = patch_step_pmi(stale.as_bytes(), Some(&edit)).unwrap_err();
        assert!(
            refusal
                .detail
                .contains("#900007 (ITEM_DEFINED_TRANSFORMATION)"),
            "{refusal:?}"
        );
    }
    let base = with("REPRESENTATION_RELATIONSHIP('','',#900001,#900004)", note);
    for linked in [
        base.replace(
            "PROPERTY_DEFINITION_REPRESENTATION(#900000,#900001)",
            "PROPERTY_DEFINITION_REPRESENTATION(#900000,#900004)",
        ),
        base.clone(),
        with("REPRESENTATION_RELATIONSHIP('','',#900004,#900001)", note),
    ] {
        for member in ["#900005", "#900002"] {
            let with_property = |representation| {
                let property = format!(
                    "#900010=REPRESENTATION('Independent limit 0.05 mm',({member}),{context});\n\
                 #900011=CHARACTERIZED_ITEM_WITHIN_REPRESENTATION('','',{member},{representation});\n\
                 #900012=PROPERTY_DEFINITION('pmi validation property','',#900011);\n\
                 #900013=PROPERTY_DEFINITION_REPRESENTATION(#900012,#900014);\n\
                 #900014=REPRESENTATION('',(#900015),{context});\n\
                 #900015=DESCRIPTIVE_REPRESENTATION_ITEM('note','MAX 0.05 mm');\n"
                );
                linked
                    .replace(
                        "#900004=REPRESENTATION('',(#900005)",
                        &format!("#900004=REPRESENTATION('',({member})"),
                    )
                    .replacen(
                        "ENDSEC;\nEND-ISO",
                        &format!("{property}ENDSEC;\nEND-ISO"),
                        1,
                    )
            };
            patch_step_pmi(with_property("#900010").as_bytes(), Some(&edit)).unwrap();
            let Err(refusal) = patch_step_pmi(with_property("#900004").as_bytes(), Some(&edit))
            else {
                panic!("patched a tolerance with stale validation on a representation member");
            };
            assert!(
                refusal
                    .detail
                    .contains("#900015 (DESCRIPTIVE_REPRESENTATION_ITEM)"),
                "{refusal:?}"
            );
        }
    }
    // The same property on an item nested in a compound member: in scope when
    // it names this representation, refused when its scope cannot be read.
    for linked in [
        base.replace(
            "PROPERTY_DEFINITION_REPRESENTATION(#900000,#900001)",
            "PROPERTY_DEFINITION_REPRESENTATION(#900000,#900004)",
        ),
        base.clone(),
        with("REPRESENTATION_RELATIONSHIP('','',#900004,#900001)", note),
    ] {
        let nested = |scope: &str| {
            let property = format!(
                "#900016=COMPOUND_REPRESENTATION_ITEM('pair',LIST_REPRESENTATION_ITEM((#900005)));\n\
                 #900010=REPRESENTATION('Independent limit 0.05 mm',(#900005),{context});\n\
                 #900011=CHARACTERIZED_ITEM_WITHIN_REPRESENTATION('','',#900005,{scope});\n\
                 #900012=PROPERTY_DEFINITION('pmi validation property','',#900011);\n\
                 #900013=PROPERTY_DEFINITION_REPRESENTATION(#900012,#900014);\n\
                 #900014=REPRESENTATION('',(#900015),{context});\n\
                 #900015=DESCRIPTIVE_REPRESENTATION_ITEM('note','MAX 0.05 mm');\n"
            );
            let changed = linked.replace(
                "#900004=REPRESENTATION('',(#900005)",
                "#900004=REPRESENTATION('',(#900016)",
            );
            assert_ne!(changed, linked);
            changed.replacen(
                "ENDSEC;\nEND-ISO",
                &format!("{property}ENDSEC;\nEND-ISO"),
                1,
            )
        };
        patch_step_pmi(nested("#900010").as_bytes(), Some(&edit)).unwrap();
        for (scope, dependent) in [
            ("#900004", "#900015 (DESCRIPTIVE_REPRESENTATION_ITEM)"),
            ("$", "#900011 (CHARACTERIZED_ITEM_WITHIN_REPRESENTATION)"),
        ] {
            let Err(refusal) = patch_step_pmi(nested(scope).as_bytes(), Some(&edit)) else {
                panic!("patched a tolerance with stale validation on a nested member ({scope})");
            };
            assert!(refusal.detail.contains(dependent), "{scope}: {refusal:?}");
        }
    }
    let shape = file
        .lines()
        .find(|line| line.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION("))
        .unwrap();
    let placement = shape.split_once(",(").unwrap().1.split(',').next().unwrap();
    let model = format!("#900010=DRAUGHTING_MODEL('Inspection',({placement}),{context});");
    for (kind, representation) in [
        ("ADVANCED_BREP_SHAPE_REPRESENTATION", shape),
        ("DRAUGHTING_MODEL", model.as_str()),
    ] {
        let (id, _) = representation.split_once('=').unwrap();
        let (_, fields) = representation.split_once("',").unwrap();
        let stale_name = format!("{id}={kind}('MAX 0.05 mm',{fields}");
        for linked in [
            base.replace(
                "PROPERTY_DEFINITION_REPRESENTATION(#900000,#900001)",
                &format!("PROPERTY_DEFINITION_REPRESENTATION(#900000,{id})"),
            ),
            with(
                &format!("REPRESENTATION_RELATIONSHIP('','',#900001,{id})"),
                note,
            ),
            with(
                &format!("REPRESENTATION_RELATIONSHIP('','',{id},#900001)"),
                note,
            ),
        ] {
            let linked =
                linked.replacen("ENDSEC;\nEND-ISO", &format!("{model}\nENDSEC;\nEND-ISO"), 1);
            patch_step_pmi(linked.as_bytes(), Some(&edit)).unwrap();
            let stale = linked.replacen(representation, &stale_name, 1);
            let refusal = patch_step_pmi(stale.as_bytes(), Some(&edit)).unwrap_err();
            assert!(
                refusal.detail.contains(&format!("{id} ({kind})")),
                "{refusal:?}"
            );
            let member = record(placement);
            let (name, fields) = member.split_once("',").unwrap();
            let renamed = linked.replacen(member, &format!("{name} MAX 0.05 mm',{fields}"), 1);
            let refusal = patch_step_pmi(renamed.as_bytes(), Some(&edit)).unwrap_err();
            assert!(
                refusal
                    .detail
                    .contains(&format!("{placement} (AXIS2_PLACEMENT_3D)")),
                "{refusal:?}"
            );
            for (item, expected) in [
                (
                    "DESCRIPTIVE_REPRESENTATION_ITEM('note','MAX 0.05 mm')",
                    "DESCRIPTIVE_REPRESENTATION_ITEM",
                ),
                (stale_measure.as_str(), "MEASURE_REPRESENTATION_ITEM"),
            ] {
                let property = format!(
                    "#900011=CHARACTERIZED_ITEM_WITHIN_REPRESENTATION('','',{placement},{id});\n\
                     #900012=PROPERTY_DEFINITION('pmi validation property','',#900011);\n\
                     #900013=PROPERTY_DEFINITION_REPRESENTATION(#900012,#900014);\n\
                     #900014=REPRESENTATION('',(#900015),{context});\n\
                     #900015={item};\n"
                );
                let stale = linked.replacen(
                    "ENDSEC;\nEND-ISO",
                    &format!("{property}ENDSEC;\nEND-ISO"),
                    1,
                );
                let refusal = patch_step_pmi(stale.as_bytes(), Some(&edit)).unwrap_err();
                assert!(
                    refusal.detail.contains(&format!("#900015 ({expected})")),
                    "{refusal:?}"
                );
            }
        }
    }
    let unrelated = base.replace(
        "GROUP('Supplier review','kept as written')",
        "GROUP('Supplier review','MAX 0.05 mm')",
    );
    let patched = patch_step_pmi(unrelated.as_bytes(), Some(&edit)).unwrap();
    assert!(
        String::from_utf8(patched)
            .unwrap()
            .contains("GROUP('Supplier review','MAX 0.05 mm')")
    );
    for (extra, expected) in [
        (
            "#900008=GENERAL_PROPERTY_ASSOCIATION('','MAX 0.05 mm',#900009,#900000);\n#900009=GENERAL_PROPERTY('Inspection','Notes','');",
            "#900008 (GENERAL_PROPERTY_ASSOCIATION)",
        ),
        (
            "#900008=GENERAL_PROPERTY_ASSOCIATION('','',#900009,#900000);\n#900009=GENERAL_PROPERTY('Inspection','Notes','MAX 0.05 mm');",
            "#900009 (GENERAL_PROPERTY)",
        ),
        (
            "#900008=MEASURE_QUALIFICATION('','MAX 0.05 mm',#900002,(#900009));\n#900009=TYPE_QUALIFIER('maximum');",
            "#900008 (MEASURE_QUALIFICATION)",
        ),
        (
            "#900008=MEASURE_QUALIFICATION('','',#900002,(#900009));\n#900009=TYPE_QUALIFIER('MAX 0.05 mm');",
            "#900009 (TYPE_QUALIFIER)",
        ),
    ] {
        let with_extra =
            base.replacen("ENDSEC;\nEND-ISO", &format!("{extra}\nENDSEC;\nEND-ISO"), 1);
        let independent = with_extra.replace("MAX 0.05 mm", "MAX 0.04 mm");
        patch_step_pmi(independent.as_bytes(), Some(&edit)).unwrap();
        let refusal = patch_step_pmi(with_extra.as_bytes(), Some(&edit)).unwrap_err();
        assert!(refusal.detail.contains(expected), "{refusal:?}");
    }
    let embedded = base.replacen(
        &format!("#900002=MEASURE_REPRESENTATION_ITEM('limit',POSITIVE_LENGTH_MEASURE(0.02),{unit});"),
        &format!("#900002=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(POSITIVE_LENGTH_MEASURE(0.02),{unit})QUALIFIED_REPRESENTATION_ITEM((#900009))REPRESENTATION_ITEM('limit'));\n#900009=TYPE_QUALIFIER('MAX 0.05 mm');"),
        1,
    );
    let independent = embedded.replace("MAX 0.05 mm", "MAX 0.04 mm");
    patch_step_pmi(independent.as_bytes(), Some(&edit)).unwrap();
    let refusal = patch_step_pmi(embedded.as_bytes(), Some(&edit)).unwrap_err();
    assert!(
        refusal.detail.contains("#900009 (TYPE_QUALIFIER)"),
        "{refusal:?}"
    );
}

#[test]
fn tolerance_patch_refuses_zone_properties() {
    let file = source();
    let before = read_step_pmi(file.as_bytes()).unwrap();
    let flatness = &before.sources["Base flatness"];
    let aspect = file
        .lines()
        .find_map(|line| line.strip_prefix(&format!("{flatness}=FLATNESS_TOLERANCE(")))
        .unwrap()
        .trim_end_matches(");")
        .rsplit(',')
        .next()
        .unwrap();
    let part = file
        .lines()
        .find_map(|line| line.strip_prefix(&format!("{aspect}=SHAPE_ASPECT(")))
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap();
    let dependent = format!(
        "#900000=PROPERTY_DEFINITION('zone validation','',#900001);\n\
         #900001=TOLERANCE_ZONE('','',{part},.F.,({flatness}),#900002);\n\
         #900002=TOLERANCE_ZONE_FORM('between two parallel planes');\n"
    );
    let with_dependency = file.replacen(
        "ENDSEC;\nEND-ISO",
        &format!("{dependent}ENDSEC;\nEND-ISO"),
        1,
    );
    let Err(refusal) = patch_step_pmi(
        with_dependency.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone(),
            value: q("0.02"),
        }),
    ) else {
        panic!("a property using the tolerance zone must prevent the edit");
    };
    assert!(refusal.detail.contains("#900000"), "{}", refusal.detail);
    let zone_without_property = with_dependency.replace(
        "#900000=PROPERTY_DEFINITION('zone validation','',#900001);\n",
        "",
    );
    let stale_form = zone_without_property.replace(
        "TOLERANCE_ZONE_FORM('between two parallel planes')",
        "TOLERANCE_ZONE_FORM('0.05 mm maximum')",
    );
    let refused = patch_step_pmi(
        stale_form.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: flatness.clone(),
            value: q("0.02"),
        }),
    )
    .unwrap_err();
    assert!(refused.detail.contains("#900002"), "{refused:?}");
    let described =
        zone_without_property.replace("TOLERANCE_ZONE('','',", "TOLERANCE_ZONE('','0.05 mm',");
    let Err(refusal) = patch_step_pmi(
        described.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: flatness.clone(),
            value: q("0.02"),
        }),
    ) else {
        panic!("the patch retained the old value in a zone description");
    };
    assert!(refusal.detail.contains("#900001"), "{refusal:?}");
}

#[test]
fn nonempty_patches_refuse_unindexed_exchange_sections() {
    let file = source();
    let edit = PmiEdit::ToleranceValue {
        source: read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone(),
        value: q("0.02"),
    };
    for (marker, section) in [
        (
            "ENDSEC;\nDATA;",
            "ENDSEC;\nANCHOR;\n<old-value>=#1;\nENDSEC;\nDATA;",
        ),
        (
            "ENDSEC;\nDATA;",
            "ENDSEC;\nREFERENCE;\n#900000=<ref.stp#target>;\nENDSEC;\nDATA;",
        ),
        (
            "END-ISO-10303-21;",
            "END-ISO-10303-21;\nSIGNATURE;\nYWJj\nENDSEC;",
        ),
    ] {
        let outstanding = file.replacen(marker, section, 1);
        assert_eq!(
            patch_step_pmi(outstanding.as_bytes(), None).unwrap(),
            outstanding.as_bytes()
        );
        assert!(
            patch_step_pmi(outstanding.as_bytes(), Some(&edit)).is_err(),
            "{section}"
        );
    }
}

#[test]
fn a_source_id_selects_the_second_parts_same_named_tolerance() {
    let file = assembly_source(true, true);
    let mut dec = Decider::default();
    let read = |bytes: &[u8], dec: &mut Decider| {
        let assembly = read_step_assembly(bytes, dec).unwrap();
        assembly
            .products
            .into_iter()
            .filter_map(|product| match product.content {
                ProductContent::Part(part) => Some((product.name, part.pmi)),
                ProductContent::Assembly(_) => None,
            })
            .collect::<std::collections::BTreeMap<_, _>>()
    };
    let original = read(file.as_bytes(), &mut dec);
    let base = &original["Base"];
    let pin = &original["Pin"];
    let name = "Base parallelism";
    assert_ne!(pin.sources[name], base.sources[name]);
    assert!(
        base.skipped
            .iter()
            .any(|item| item.reason.contains("assembly saved-view"))
    );
    assert!(
        base.skipped
            .iter()
            .any(|item| item.reason.contains("assembly graphical"))
    );
    assert!(pin.skipped.is_empty(), "{:?}", pin.skipped);
    let changed = patch_step_pmi(
        file.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: pin.sources[name].clone(),
            value: q("0.06"),
        }),
    )
    .unwrap();
    let after = read(&changed, &mut dec);
    assert_eq!(after["Base"], *base);
    let mut expected = pin.clone();
    let item = expected
        .pmi
        .items
        .iter_mut()
        .find(|item| item.id == name)
        .unwrap();
    let ItemKind::Tolerance(tol) = &mut item.kind else {
        panic!("expected a tolerance")
    };
    assert_eq!(tol.value, q("0.04"));
    tol.value = q("0.06");
    assert_eq!(after["Pin"], expected);
}

#[test]
fn a_qualified_magnitude_cannot_be_replaced() {
    let file = source();
    let original = read_step_pmi(file.as_bytes()).unwrap();
    let id = &original.sources["Base flatness"];
    let magnitude = file
        .lines()
        .find(|line| line.starts_with(&format!("{id}=")))
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap();
    let qualified = file.replacen("ENDSEC;\nEND-ISO", &format!(
        "#900000=MEASURE_QUALIFICATION('', '', {magnitude}, (#900001));\n#900001=TYPE_QUALIFIER('maximum');\nENDSEC;\nEND-ISO"
    ), 1);
    let result = patch_step_pmi(
        qualified.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: id.clone(),
            value: q("0.02"),
        }),
    );
    assert!(result.is_err(), "a replacement detached the qualification");
    assert!(result.unwrap_err().detail.contains("MEASURE_QUALIFICATION"));
}

#[test]
fn an_unrelated_assembly_dimension_and_id_comments_survive_a_leaf_edit() {
    let file = assembly_source(true, true);
    let assembly = read_step_assembly(file.as_bytes(), &mut Decider::default()).unwrap();
    let ProductContent::Part(base) = &assembly
        .products
        .iter()
        .find(|p| p.name == "Base")
        .unwrap()
        .content
    else {
        panic!("expected Base part");
    };
    let source = base.pmi.sources["Base flatness"].clone();
    let refs = |text: &str| -> Vec<String> {
        text.split('#')
            .skip(1)
            .map(|tail| {
                format!(
                    "#{}",
                    tail.chars()
                        .take_while(char::is_ascii_digit)
                        .collect::<String>()
                )
            })
            .collect()
    };
    let named = |kind: &str| {
        file.lines()
            .filter(|line| line.contains(kind))
            .collect::<Vec<_>>()
    };
    let occurrences = named("=NEXT_ASSEMBLY_USAGE_OCCURRENCE(");
    let occurrences: Vec<_> = occurrences.iter().map(|record| refs(record)).collect();
    let root_product = &occurrences[0][1];
    let shape = named("=PRODUCT_DEFINITION_SHAPE(")
        .into_iter()
        .map(refs)
        .find(|ids| &ids[1] == root_product)
        .unwrap()[0]
        .clone();
    let datum_features = named("=DATUM_FEATURE(");
    let base_feature = refs(datum_features[0])[0].clone();
    let shaft_feature = refs(datum_features[1])[0].clone();
    let dimension = format!(
        "#900000=COMPONENT_PATH_SHAPE_ASPECT('','',{shape},.T.,{},{base_feature});
         #900001=COMPONENT_PATH_SHAPE_ASPECT('','',{shape},.T.,{},{shaft_feature});
         #900002=DIMENSIONAL_LOCATION('linear distance','',#900000,#900001);
",
        occurrences[0][0], occurrences[1][0]
    );
    let extended = file.replacen(
        "ENDSEC;\nEND-ISO",
        &format!("{dimension}ENDSEC;\nEND-ISO"),
        1,
    );
    let colour = file
        .lines()
        .find(|line| line.contains("=COLOUR_RGB("))
        .unwrap();
    let commented = colour.replacen('=', "/* supplier colour */=", 1);
    let extended = extended.replacen(colour, &commented, 1);
    let out = patch_step_pmi(
        extended.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source,
            value: q("0.02"),
        }),
    )
    .unwrap();
    let out = String::from_utf8(out).unwrap();
    assert!(out.contains(&dimension));
    assert!(out.contains(&commented));
    let read = read_step_pmi(out.as_bytes()).unwrap();
    assert!(read.pmi.items.iter().any(|item| item.id == "Base flatness"
        && matches!(&item.kind, ItemKind::Tolerance(tolerance) if tolerance.value == q("0.02"))));
}

#[test]
fn new_patch_ids_leave_existing_dangling_references_unbound() {
    let file = source();
    let id = read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone();
    let qualification = "#900000=MEASURE_QUALIFICATION('','',#900001,(#900002));";
    let extended = file.replacen(
        "ENDSEC;\nEND-ISO",
        &format!("{qualification}\nENDSEC;\nEND-ISO"),
        1,
    );
    let out = patch_step_pmi(
        extended.as_bytes(),
        Some(&PmiEdit::ToleranceValue {
            source: id,
            value: q("0.02"),
        }),
    )
    .unwrap();
    let out = String::from_utf8(out).unwrap();
    assert!(out.lines().any(|record| record == qualification));
    assert!(!out.lines().any(|record| record.starts_with("#900001=")));
    assert!(!out.lines().any(|record| record.starts_with("#900002=")));
    let read = read_step_pmi(out.as_bytes()).unwrap();
    assert!(read.pmi.items.iter().any(|item| item.id == "Base flatness"
        && matches!(&item.kind, ItemKind::Tolerance(tolerance) if tolerance.value == q("0.02"))));
}

#[test]
fn a_patch_refuses_a_length_with_a_derived_si_prefix() {
    let file = source();
    let id = read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone();
    let malformed = file.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT(*,.METRE.)");
    assert_ne!(malformed, file);
    let report = read_step_pmi(malformed.as_bytes()).unwrap();
    assert!(!report.sources.contains_key("Base flatness"));
    assert!(
        patch_step_pmi(
            malformed.as_bytes(),
            Some(&PmiEdit::ToleranceValue {
                source: id,
                value: q("0.02"),
            })
        )
        .is_err()
    );
}

/// The flatness edit spelled out on the source bytes alone: the tolerance's
/// value reference moves to a fresh record numbered one above the file's
/// highest, the old measure goes when nothing else names it, and the new
/// measure goes in just before the data section ends. Every other byte,
/// including record order and line ends, stays.
fn flatness_splice(file: &str, newline: &str) -> String {
    let record_start = |id: &str| {
        file.find(&format!("{newline}{id}="))
            .map(|at| at + newline.len())
            .unwrap()
    };
    let line_end = |start: usize| start + file[start..].find(newline).unwrap() + newline.len();
    let tolerance_at = file.find("FLATNESS_TOLERANCE('Base flatness'").unwrap();
    let tolerance_start = file[..tolerance_at].rfind(newline).unwrap() + newline.len();
    let tolerance_end = line_end(tolerance_start);
    let tolerance = &file[tolerance_start..tolerance_end];
    // FLATNESS_TOLERANCE(name, description, magnitude, toleranced shape)
    let magnitude = tolerance
        .split("FLATNESS_TOLERANCE(")
        .nth(1)
        .unwrap()
        .split(',')
        .nth(2)
        .unwrap()
        .to_owned();
    let measure_start = record_start(&magnitude);
    let measure_end = line_end(measure_start);
    let measure = &file[measure_start..measure_end];
    let unit = measure
        .rsplit_once(',')
        .unwrap()
        .1
        .trim_end_matches(&[')', ';', '\r', '\n'][..]);
    let highest: u64 = file
        .split(newline)
        .filter_map(|line| line.strip_prefix('#')?.split('=').next()?.parse().ok())
        .max()
        .unwrap();
    let fresh = format!("#{}", highest + 1);
    let named_elsewhere = file
        .split(newline)
        .filter(|line| !line.starts_with(&format!("{magnitude}=")))
        .filter(|line| {
            line.match_indices(magnitude.as_str()).any(|(at, _)| {
                !line[at + magnitude.len()..].starts_with(|c: char| c.is_ascii_digit())
            })
        })
        .count();
    assert_eq!(named_elsewhere, 1, "only the tolerance names {magnitude}");
    let rewritten = tolerance.replacen(&format!(",{magnitude},"), &format!(",{fresh},"), 1);
    let end = file.rfind(&format!("ENDSEC;{newline}END-ISO")).unwrap();
    let mut out = String::new();
    let (first, second) = if tolerance_start < measure_start {
        (
            (tolerance_start, tolerance_end),
            (measure_start, measure_end),
        )
    } else {
        (
            (measure_start, measure_end),
            (tolerance_start, tolerance_end),
        )
    };
    let piece = |range: (usize, usize)| {
        if range.0 == tolerance_start {
            rewritten.as_str()
        } else {
            ""
        }
    };
    out.push_str(&file[..first.0]);
    out.push_str(piece(first));
    out.push_str(&file[first.1..second.0]);
    out.push_str(piece(second));
    out.push_str(&file[second.1..end]);
    out.push_str(&format!(
        "{fresh}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.02),{unit});{newline}"
    ));
    out.push_str(&file[end..]);
    out
}

#[test]
fn the_flatness_edit_is_exactly_its_byte_splice() {
    for newline in ["\n", "\r\n"] {
        let file = source().replace('\n', newline);
        let edit = PmiEdit::ToleranceValue {
            source: read_step_pmi(file.as_bytes()).unwrap().sources["Base flatness"].clone(),
            value: q("0.02"),
        };
        let out = String::from_utf8(patch_step_pmi(file.as_bytes(), Some(&edit)).unwrap()).unwrap();
        let expected = flatness_splice(&file, newline);
        assert!(
            out == expected,
            "line end {newline:?}: the patch differs from the splice at byte {}",
            out.bytes()
                .zip(expected.bytes())
                .position(|(a, b)| a != b)
                .unwrap_or(out.len().min(expected.len()))
        );
    }
}

#[test]
fn a_face_usage_names_only_its_own_parts_faces() {
    let file = source();
    let field = |record: &str, index: usize| -> String {
        let body = record.split_once('(').unwrap().1;
        body.split(',')
            .nth(index)
            .unwrap()
            .trim_end_matches([')', ';'])
            .to_owned()
    };
    let line = |id: &str| -> String {
        file.lines()
            .find(|line| line.starts_with(&format!("{id}=")))
            .unwrap()
            .to_owned()
    };
    let usage_of = |aspect: &str| -> String {
        file.lines()
            .find(|line| {
                line.contains("=GEOMETRIC_ITEM_SPECIFIC_USAGE(")
                    && line.contains(&format!(",{aspect},"))
            })
            .unwrap()
            .to_owned()
    };
    let flatness = file
        .lines()
        .find(|line| line.contains("FLATNESS_TOLERANCE('Base flatness'"))
        .unwrap();
    let base_aspect = field(flatness, 3);
    let base_usage = usage_of(&base_aspect);
    let size = file
        .lines()
        .find(|line| line.contains("=DIMENSIONAL_SIZE("))
        .unwrap();
    let pin_aspect = field(size, 0);
    let pin_usage = usage_of(&pin_aspect);
    // GEOMETRIC_ITEM_SPECIFIC_USAGE(name, description, aspect, representation, face)
    let (base_rep, base_face) = (field(&base_usage, 3), field(&base_usage, 4));
    let (pin_rep, pin_face) = (field(&pin_usage, 3), field(&pin_usage, 4));
    assert_ne!(base_rep, pin_rep);
    let _ = line(&pin_face);

    let mut dec = Decider::default();
    let original = read_step_assembly(file.as_bytes(), &mut dec).unwrap();
    let base_items = |assembly: &Assembly<catallax_import::assembly::Part>| {
        assembly
            .products
            .iter()
            .find(|product| product.name == "Base")
            .and_then(|product| match &product.content {
                ProductContent::Part(part) => Some(part.pmi.clone()),
                _ => None,
            })
            .unwrap()
    };
    let before = base_items(&original);
    for (changed, reason, linked) in [
        // The pin's face through the pin's representation.
        (
            base_usage.replace(
                &format!(",{base_rep},{base_face})"),
                &format!(",{pin_rep},{pin_face})"),
            ),
            "which is not of the aspect's part",
            false,
        ),
        (
            base_usage.replace(
                &format!(",{base_rep},{base_face})"),
                &format!(",{pin_rep},{pin_face})"),
            ),
            "which is not of the aspect's part",
            true,
        ),
        // The pin's face through the base's own representation.
        (
            base_usage.replace(&format!(",{base_face})"), &format!(",{pin_face})")),
            "does not hold",
            false,
        ),
    ] {
        let mut broken = file.replacen(&base_usage, &changed, 1);
        if linked {
            broken = broken.replacen("ENDSEC;\nEND-ISO", &format!(
                "#900999=SHAPE_REPRESENTATION_RELATIONSHIP('','',{base_rep},{pin_rep});\nENDSEC;\nEND-ISO"
            ), 1);
        }
        let assembly = read_step_assembly(broken.as_bytes(), &mut dec)
            .unwrap_or_else(|error| panic!("the assembly was refused: {error:?}"));
        let after = base_items(&assembly);
        let names = |pmi: &catallax_import::StepPmi| {
            pmi.pmi
                .items
                .iter()
                .map(|item| item.id.clone())
                .collect::<Vec<_>>()
        };
        let mut expected = names(&before);
        expected.retain(|id| id != "Base flatness");
        assert_eq!(names(&after), expected);
        assert!(
            after
                .skipped
                .iter()
                .any(|item| item.reason.contains(reason)),
            "{:?}",
            after.skipped
        );
    }
}
