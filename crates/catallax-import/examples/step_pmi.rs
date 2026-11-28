//! Prints the manufacturing information of STEP files: what was read, by
//! kind, and every item that was left out with the reason.
//!
//! ```sh
//! cargo run -p catallax-import --example step_pmi -- part.step
//! ```

use catallax_import::{StepPmi, read_step_pmi};
use catallax_step::pmi::ItemKind;

fn summary(read: &StepPmi) -> String {
    let count = |wanted: fn(&ItemKind<String>) -> bool| {
        read.pmi
            .items
            .iter()
            .filter(|item| wanted(&item.kind))
            .count()
    };
    format!(
        "{} datums, {} sizes, {} distances, {} basic angles, {} tolerances, {} textures, {} skipped",
        count(|kind| matches!(kind, ItemKind::Datum(_))),
        count(|kind| matches!(
            kind,
            ItemKind::Size(_)
                | ItemKind::Width { .. }
                | ItemKind::Chamfer { .. }
                | ItemKind::EdgeBreak { .. }
        )),
        count(|kind| matches!(kind, ItemKind::Location(_))),
        count(|kind| matches!(kind, ItemKind::BasicAngle { .. })),
        count(|kind| matches!(kind, ItemKind::Tolerance(_) | ItemKind::Position(_))),
        count(|kind| matches!(kind, ItemKind::Texture(_))),
        read.skipped.len(),
    )
}

fn retained_graphics_summary(read: &StepPmi) -> String {
    format!("{} retained graphical callouts", read.graphics.len())
}

fn main() {
    let paths: Vec<String> = std::env::args().skip(1).collect();
    if paths.is_empty() {
        eprintln!("usage: step_pmi <file.step>...");
        std::process::exit(2);
    }
    for path in paths {
        let bytes = match std::fs::read(&path) {
            Ok(bytes) => bytes,
            Err(error) => {
                println!("{path}: {error}");
                continue;
            }
        };
        let read = match read_step_pmi(&bytes) {
            Ok(read) => read,
            Err(refusal) => {
                println!("{path}: not read: {refusal:?}");
                continue;
            }
        };
        println!("{path}: {}", summary(&read));
        let part = &read.pmi.part;
        for (name, value) in [
            ("general tolerance", &part.general_tolerance),
            ("material", &part.material),
        ] {
            if let Some(value) = value {
                println!("  {name}: {value}");
            }
        }
        for note in &part.notes {
            println!("  note: {note}");
        }
        for item in &read.pmi.items {
            println!("  {}: {:?}", item.id, item.kind);
        }
        for view in &read.pmi.views {
            println!(
                "  view {}: {} items, eye {:?}, looking {:?}",
                view.name,
                view.items.len(),
                view.camera
                    .eye
                    .iter()
                    .map(|value| value.to_string())
                    .collect::<Vec<_>>(),
                view.camera
                    .direction
                    .iter()
                    .map(|value| value.to_string())
                    .collect::<Vec<_>>()
            );
        }
        println!("  {}", retained_graphics_summary(&read));
        for graphic in &read.graphics {
            println!(
                "  graphic {} {:?} ({}): {:?}, presents {:?}, in {:?}",
                graphic.entity,
                graphic.name,
                graphic.kind,
                graphic.text,
                graphic.presents,
                graphic.views
            );
        }
        for skipped in &read.skipped {
            println!(
                "  skipped {} {}: {}",
                skipped.entity, skipped.kind, skipped.reason
            );
        }
    }
}

#[cfg(test)]
#[test]
fn summary_labels_mixed_callouts_as_retained_graphics() {
    let source = include_str!("../../catallax-step/tests/fixtures/c4c-bore-view.step")
        .replace("#809=DIMENSIONAL_SIZE(#807,'diameter')", "#809=DIMENSIONAL_SIZE(#807,'girth')")
        .replace(
            "ENDSEC;\nEND-ISO",
            "#900000=DRAUGHTING_MODEL_ITEM_ASSOCIATION('PMI representation to presentation link','',#780,#1055,#1095);\nENDSEC;\nEND-ISO",
        );
    let read = read_step_pmi(source.as_bytes()).unwrap();
    assert!(read.pmi.views[0].items.iter().any(|item| item == "Datum A"));
    let [graphic] = read.graphics.as_slice() else {
        panic!("expected the mixed callout");
    };
    assert_eq!(graphic.presents, ["#809"]);
    assert_eq!(graphic.views, ["Bore"]);
    assert_eq!(
        retained_graphics_summary(&read),
        "1 retained graphical callouts"
    );
}

#[cfg(test)]
#[test]
fn summary_counts_each_position_frame_once() {
    use catallax_numbers::Rational;
    use catallax_step::pmi::{
        DatumRef, Item, PositionControl, PositionFrame, PositionSegment, ProjectedZone,
    };

    let segment = PositionSegment {
        value_mm: Rational::one(),
        diameter_zone: true,
        material: None,
        datums: vec![DatumRef::new("A")],
    };
    let mut read = StepPmi::default();
    for (id, frame) in [
        (
            "Composite",
            PositionFrame::Composite {
                upper: segment.clone(),
                lower: segment.clone(),
            },
        ),
        (
            "Projected",
            PositionFrame::Single {
                segment,
                projected_zone: Some(ProjectedZone {
                    height_mm: Rational::from_i64(5),
                    direction: [Rational::zero(), Rational::zero(), Rational::one()],
                    entry_faces: vec!["#2".into()],
                }),
            },
        ),
    ] {
        read.pmi.items.push(Item {
            id: id.into(),
            kind: ItemKind::Position(PositionControl {
                features: vec![vec!["#1".into()]],
                frame,
            }),
        });
    }
    assert_eq!(
        summary(&read),
        "0 datums, 0 sizes, 0 distances, 0 basic angles, 2 tolerances, 0 textures, 0 skipped"
    );
}
