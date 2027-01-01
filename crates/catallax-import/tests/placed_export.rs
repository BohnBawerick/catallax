//! A file with an assembly is written with its names, its parts and their places, and each
//! part once.

mod common;

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_import::assembly::{
    PartFace, StepAssembly, StepComponent, StepContent, StepDefinition, compose_step_assembly,
    compose_step_assembly_with_notes, split_step_assembly,
};
use catallax_import::tolerant::{edit::EditSolid, opened};
use catallax_import::{read_step_pmi, read_step_pmi_of, sha256_hex};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use catallax_shapes::Pose;
use catallax_step::pmi::{
    Anchor, At, Characteristic, Datum, DimensioningStandard, GeometricTolerance, Item, ItemKind,
    Limits, Location, PartNotes, Pmi, Size, SizeKind,
};
use catallax_step::{StepOptions, write_step};
use catallax_topology::{BodyId, Model, block, cylinder};
use common::r;

fn file(make: impl FnOnce(&mut Model) -> BodyId) -> Vec<u8> {
    let mut model = Model::new();
    let body = make(&mut model);
    let mut bytes = Vec::new();
    let options = StepOptions::default();
    write_step(
        &model,
        &[body],
        &options,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    bytes
}

fn part(name: &str, number: &str, step: Vec<u8>) -> StepDefinition {
    StepDefinition {
        product: None,
        name: name.into(),
        part_number: number.into(),
        content: StepContent::Part { step, colour: None },
    }
}

fn assembly(name: &str, number: &str, components: Vec<StepComponent>) -> StepDefinition {
    StepDefinition {
        product: None,
        name: name.into(),
        part_number: number.into(),
        content: StepContent::Assembly(components),
    }
}

fn placed(name: &str, definition: usize, at: [f64; 3], turn: [f64; 4]) -> StepComponent {
    StepComponent {
        name: name.into(),
        definition,
        translation_mm: at,
        rotation: turn,
    }
}

const STILL: [f64; 4] = [0.0, 0.0, 0.0, 1.0];

/// A plate, a pin in it twice and once more in a group that is itself placed twice, once
/// turned off every axis.
fn product() -> StepAssembly {
    let plate = file(|model| block(model, [r("40"), r("30"), r("5")], &Pose::identity()).unwrap());
    let pin = file(|model| cylinder(model, r("3"), r("12"), &Pose::identity()).unwrap());
    let quarter = [0.0, 0.0, 0.5f64.sqrt(), 0.5f64.sqrt()];
    // A turn by the quaternion (1, 2, 4, 10) / 11.
    let skew = [1.0, 2.0, 4.0, 10.0].map(|c| c / 11.0);
    StepAssembly {
        root: 0,
        definitions: vec![
            assembly(
                "Fixture",
                "FX-1",
                vec![
                    placed("base", 1, [100.0, -20.0, 7.5], STILL),
                    placed("left pin", 2, [110.0, -10.0, 12.5], STILL),
                    placed("group one", 3, [0.0, 0.0, 200.0], quarter),
                    placed("group two", 3, [-300.0, 50.0, 25.0], skew),
                ],
            ),
            part("Plate", "PL-7", plate),
            part("Pin", "PN-3", pin),
            assembly(
                "Pair",
                "PR-2",
                vec![
                    placed("lying pin", 2, [0.0, 15.0, 0.0], [0.5, 0.5, 0.5, 0.5]),
                    placed("under", 1, [5.0, 0.0, -9.0], STILL),
                ],
            ),
        ],
        problems: Vec::new(),
    }
}

fn open(source: &[u8]) -> Arc<opened::OpenedStep> {
    let step = StepId::new("file").unwrap();
    let dec = &mut Decider::default();
    let options = Default::default();
    Arc::new(opened::open_step(source, &sha256_hex(source), &step, options, dec).unwrap())
}

/// The volume and the centroid of each body, in the order of the file's places.
fn weights(opened: &opened::OpenedStep) -> Vec<[f64; 4]> {
    let step = StepId::new("read").unwrap();
    let dec = &mut Decider::default();
    let one = |index: usize| {
        let name = opened.source().bodies()[index].name();
        let solid = EditSolid::of_opened(opened, &step, Some(name), dec).unwrap();
        let weight = solid.weigh(1e-9, dec).unwrap();
        let [x, y, z] = weight.centroid.map(|c| c.value);
        [weight.volume.value, x, y, z]
    };
    (0..opened.bodies().len()).map(one).collect()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

/// The structure without the parts' files, which are written anew.
fn assert_same_structure(found: &StepAssembly, wanted: &StepAssembly) {
    assert_eq!(found.problems, []);
    assert_eq!(found.definitions.len(), wanted.definitions.len());
    // The definitions may be in another order.
    let mut pairs = vec![(found.root, wanted.root)];
    while let Some((a, b)) = pairs.pop() {
        let [a, b] = [&found.definitions[a], &wanted.definitions[b]];
        assert_eq!((&a.name, &a.part_number), (&b.name, &b.part_number));
        match (&a.content, &b.content) {
            (StepContent::Part { .. }, StepContent::Part { .. }) => {}
            (StepContent::Assembly(a), StepContent::Assembly(b)) => {
                assert_eq!(a.len(), b.len());
                for (a, b) in a.iter().zip(b) {
                    assert_eq!(a.name, b.name);
                    let moved = a.translation_mm.iter().zip(&b.translation_mm);
                    assert!(moved.clone().all(|(a, b)| near(*a, *b)), "{a:?} {b:?}");
                    let same: f64 = a.rotation.iter().zip(&b.rotation).map(|(a, b)| a * b).sum();
                    assert!(near(same.abs(), 1.0), "{a:?} {b:?}");
                    pairs.push((a.definition, b.definition));
                }
            }
            _ => panic!("{} is a part on one side only", b.name),
        }
    }
}

#[test]
fn an_assembly_keeps_its_names_and_places_when_it_is_written() {
    let wanted = product();
    let source = compose_step_assembly(&wanted, &mut Decider::default()).unwrap();
    let first = open(&source);
    let bodies = weights(&first);
    assert_eq!(bodies.len(), 6);
    let mut bytes = source;
    // Written again, the file is still the same assembly.
    for _ in 0..2 {
        let written = open(&bytes)
            .export_step_document(&mut Decider::default())
            .unwrap();
        // A record for each occurrence, in the order the bodies are opened in.
        assert_eq!(written.bodies().len(), 6);
        for (index, body) in written.bodies().iter().enumerate() {
            assert_eq!(body.source_index, index);
        }
        bytes = written.bytes().to_vec();
        let text = String::from_utf8(bytes.clone()).unwrap();
        // Two parts, each once.
        assert_eq!(text.matches("MANIFOLD_SOLID_BREP(").count(), 2);
        assert_same_structure(
            &split_step_assembly(&bytes, &mut Decider::default()).unwrap(),
            &wanted,
        );
        let again = weights(&open(&bytes));
        assert_eq!(again.len(), bodies.len());
        for (a, b) in again.iter().zip(&bodies) {
            assert!(a.iter().zip(b).all(|(a, b)| near(*a, *b)), "{a:?} {b:?}");
        }
    }
    if let Some(out) = std::env::var_os("CATALLAX_TOLERANT_BOOLEAN_STEP_DIR") {
        std::fs::write(std::path::Path::new(&out).join("assembly.step"), bytes).unwrap();
    }
}

/// The `ADVANCED_FACE` entities of a part's file on a surface of one kind.
fn faces_on(step: &[u8], surface: &str) -> Vec<u64> {
    let records: BTreeMap<u64, &str> = std::str::from_utf8(step)
        .unwrap()
        .lines()
        .filter_map(|line| {
            let (id, record) = line.strip_prefix('#')?.split_once('=')?;
            Some((id.parse().ok()?, record))
        })
        .collect();
    records
        .iter()
        .filter(|(_, record)| record.starts_with("ADVANCED_FACE("))
        .filter(|(_, record)| {
            let on = record
                .rsplit(',')
                .nth(1)
                .unwrap()
                .strip_prefix('#')
                .unwrap();
            records[&on.parse().unwrap()].starts_with(surface)
        })
        .map(|(&id, _)| id)
        .collect()
}

fn exact(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

#[test]
fn the_notes_of_a_product_that_places_others_are_written_and_read_again() {
    let product = product();
    let part_file = |definition: usize| match &product.definitions[definition].content {
        StepContent::Part { step, .. } => step.clone(),
        StepContent::Assembly(_) => panic!("not a part"),
    };
    let flat = faces_on(&part_file(1), "PLANE");
    let round = faces_on(&part_file(2), "CYLINDRICAL_SURFACE");
    let plate = |face: usize| {
        vec![PartFace {
            definition: 1,
            face: flat[face],
        }]
    };
    let pin: Vec<_> = round
        .iter()
        .map(|&face| PartFace {
            definition: 2,
            face,
        })
        .collect();
    let item = |id: &str, kind| Item {
        id: id.to_owned(),
        kind,
    };
    let diameter = || {
        ItemKind::Size(Size {
            kind: SizeKind::Diameter,
            features: vec![pin.clone()],
            limits: Some(Limits::Deviations {
                upper: exact("0.127"),
                lower: exact("-0.05"),
            }),
            through: false,
            thread: None,
            nominal: Some(exact("6.35")),
        })
    };
    let items = vec![
        item(
            "A",
            ItemKind::Datum(Datum {
                letter: "A".into(),
                feature: plate(0),
            }),
        ),
        // Two equal dimensions are two.
        item("D1", diameter()),
        item("D2", diameter()),
        item(
            "L1",
            ItemKind::Location(Location {
                from: Anchor {
                    feature: plate(0),
                    at: At::Feature,
                },
                to: Anchor {
                    feature: plate(1),
                    at: At::Feature,
                },
                limits: None,
                nominal: Some(exact("12.7")),
            }),
        ),
        item(
            "T1",
            ItemKind::Tolerance(GeometricTolerance {
                characteristic: Characteristic::Perpendicularity,
                value: exact("0.254"),
                diameter_zone: true,
                material: None,
                datums: vec!["A".into()],
                features: vec![pin.clone()],
            }),
        ),
    ];
    let root = Pmi {
        items,
        part: PartNotes {
            standard: Some(DimensioningStandard::AsmeY14_5_2018),
            general_tolerance: Some("ISO 2768-mK".into()),
            material: None,
            notes: vec!["Torque 9 N\u{b7}m, tilt 2\u{b0}".into()],
        },
        views: Vec::new(),
    };
    let pair = Pmi {
        items: Vec::new(),
        part: PartNotes {
            notes: vec!["Grease the pins".into()],
            ..PartNotes::default()
        },
        views: Vec::new(),
    };
    let notes = BTreeMap::from([(0, root.clone()), (3, pair.clone())]);
    let written =
        compose_step_assembly_with_notes(&product, &notes, &mut Decider::default()).unwrap();

    let read = split_step_assembly(&written, &mut Decider::default()).unwrap();
    let definition = |name: &str| {
        let found = read.definitions.iter().find(|d| d.name == name).unwrap();
        found.product.unwrap()
    };
    let back = read_step_pmi_of(&written, &[definition("Fixture"), definition("Pair")]).unwrap();
    assert_eq!(back[0].skipped, []);
    let unnamed = |pmi: &Pmi<PartFace>| pmi.try_map(|_, _| Ok::<_, ()>(())).unwrap();
    let found = back[0].pmi.try_map(|_, _| Ok::<_, ()>(())).unwrap();
    assert_eq!(found, unnamed(&root));
    assert_eq!(back[1].pmi.items, []);
    assert_eq!(back[1].pmi.part, pair.part);
    // The parts keep their own files, without what the assembly says.
    for found in &read.definitions {
        if let StepContent::Part { step, .. } = &found.content {
            assert_eq!(read_step_pmi(step).unwrap().pmi.items, []);
        }
    }
}
