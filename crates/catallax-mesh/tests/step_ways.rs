//! The volume of a solid drawn from each legal way STEP has of writing it. A
//! face drawn on the wrong part of its surface, or turned over, shows here.
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;
#[path = "../../catallax-import/tests/common/step_parts.rs"]
mod step_parts;
#[path = "../../catallax-import/tests/common/step_ways.rs"]
mod step_ways;

use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::{self, BodyView, OpenedStep};
use catallax_mesh::{PreviewMesh, PreviewOptions, preview_tolerant_body};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use step_ways::{Way, ways};

/// Opens with no work left for a proof, so what opens is the tolerant solid.
fn open(source: &[u8]) -> OpenedStep {
    let under = |allowance: u64| {
        with_operation_budget(allowance, || {
            opened::open_step(
                source,
                &sha256_hex(source),
                &StepId::new("way").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap()
        })
        .0
    };
    let whole = under(1_000_000);
    under(whole.read_work_used() + whole.native_admission_work_used() + 50)
}

fn volume(preview: &PreviewMesh<String, String>) -> f64 {
    preview
        .triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|index| preview.positions[index]);
            (a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

/// The volume drawn, and the solid written back.
fn drawn(way: &Way) -> Result<(f64, Vec<u8>), String> {
    let opened = open(&way.source);
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        return Err(format!("{:?}", opened.first_refusal()));
    };
    let mut dec = Decider::default();
    import
        .compile_carriers(body, &mut dec)
        .map_err(|refusal| format!("{refusal:?}"))?;
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.005").unwrap(),
        angular_deviation: None,
        max_vertices: 100_000,
    };
    let preview = preview_tolerant_body(import, body, &options, &mut dec)
        .map_err(|refusal| format!("{refusal:?}"))?;
    if !preview.omitted.is_empty() {
        return Err(format!("left out {:?}", preview.omitted));
    }
    let written = import
        .export_body(body, &mut dec)
        .map_err(|refusal| format!("{refusal:?}"))?;
    Ok((volume(&preview), written.into_bytes()))
}

/// With `CATALLAX_STEP_WAYS` naming a folder, the files and what is written
/// back of them go there with their volumes, for another kernel to read.
#[test]
fn every_way_of_writing_a_form_is_drawn_as_its_true_solid() {
    let mut wrong = Vec::new();
    let mut list = String::new();
    let folder = std::env::var("CATALLAX_STEP_WAYS").map(std::path::PathBuf::from);
    for (index, way) in ways().iter().enumerate() {
        let found = drawn(way);
        if let Ok(folder) = &folder {
            std::fs::write(folder.join(format!("{index:03}.step")), &way.source).unwrap();
            if let Ok((_, written)) = &found {
                std::fs::write(folder.join(format!("{index:03}.written.step")), written).unwrap();
            }
            list.push_str(&format!("{index:03}\t{}\t{}\n", way.volume, way.name));
            std::fs::write(folder.join("ways.tsv"), &list).unwrap();
        }
        match found.map(|(volume, _)| volume) {
            // Sixteen straight steps round a rim leave out 2.6 % of its disc.
            Ok(volume) if (volume - way.volume).abs() < 0.03 * way.volume => {}
            found => wrong.push(format!("{}: {found:?}, not {}", way.name, way.volume)),
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
