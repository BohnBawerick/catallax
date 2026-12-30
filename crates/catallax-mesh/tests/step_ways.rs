//! The volume of a solid drawn from each legal way STEP has of writing it. A
//! face drawn on the wrong part of its surface, or turned over, shows here.
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;
#[path = "../../catallax-import/tests/common/step_parts.rs"]
mod step_parts;
#[path = "../../catallax-import/tests/common/step_ways.rs"]
mod step_ways;

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::write_opened;
use catallax_import::tolerant::opened::{self, BodyView, OpenedStep};
use catallax_mesh::{PreviewMesh, PreviewOptions, preview_step, preview_tolerant_body};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Number, Pose, StepId};
use step_file::{DOWN, File, X, Z};
use step_parts::{drum_with, plate_with};
use step_ways::ways;

/// Opens in `pose` with no work left for a proof, so what opens is the
/// tolerant solid.
fn open(source: &[u8], pose: &Pose) -> OpenedStep {
    let under = |allowance: u64| {
        with_operation_budget(allowance, || {
            opened::open_step_placed(
                source,
                &sha256_hex(source),
                &StepId::new("way").unwrap(),
                Default::default(),
                pose,
                &mut Decider::default(),
            )
            .unwrap()
        })
        .0
    };
    let whole = under(1_000_000);
    under(whole.read_work_used() + whole.native_admission_work_used() + 50)
}

/// A volume and its centroid.
type Bulk = (f64, [f64; 3]);

/// The volume and the centroid of what is drawn.
fn solid(preview: &PreviewMesh<String, String>) -> Bulk {
    let (mut volume, mut moment) = (0.0, [0.0; 3]);
    for triangle in &preview.triangles {
        let [a, b, c] = triangle.vertices.map(|index| preview.positions[index]);
        let part = (a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))
            / 6.0;
        volume += part;
        for i in 0..3 {
            moment[i] += part * (a[i] + b[i] + c[i]) / 4.0;
        }
    }
    (volume, moment.map(|m| m / volume))
}

/// The volume and centroid drawn, and the solid written back.
fn drawn(source: &[u8], pose: &Pose) -> Result<(Bulk, Vec<u8>), String> {
    let opened = open(source, pose);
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
    let written = write_opened(&opened, 0, &mut dec).map_err(|refusal| format!("{refusal:?}"))?;
    Ok((solid(&preview), written.bytes))
}

/// With `CATALLAX_STEP_WAYS` naming a folder, the files and what is written
/// back of them go there with their volumes, for another kernel to read.
#[test]
fn every_way_of_writing_a_form_is_drawn_as_its_true_solid() {
    let mut wrong = Vec::new();
    let mut list = String::new();
    let folder = std::env::var("CATALLAX_STEP_WAYS").map(std::path::PathBuf::from);
    for (index, way) in ways().iter().enumerate() {
        let found = drawn(&way.source, &Pose::identity());
        if let Ok(folder) = &folder {
            std::fs::write(folder.join(format!("{index:03}.step")), &way.source).unwrap();
            if let Ok((_, written)) = &found {
                std::fs::write(folder.join(format!("{index:03}.written.step")), written).unwrap();
            }
            list.push_str(&format!("{index:03}\t{}\t{}\n", way.volume, way.name));
            std::fs::write(folder.join("ways.tsv"), &list).unwrap();
        }
        match found.map(|((volume, _), _)| volume) {
            // Sixteen straight steps round a rim leave out 2.6 % of its disc.
            Ok(volume) if (volume - way.volume).abs() < 0.03 * way.volume => {}
            found => wrong.push(format!("{}: {found:?}, not {}", way.name, way.volume)),
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The picture made of the file's own faces, before any solid is proved. It may
/// refuse a form it does not read, but never draws another shape. Arcs and rims
/// on plain circles it always draws, whichever way the circle turns and wherever
/// it starts.
#[test]
fn a_file_is_drawn_from_its_own_faces_as_its_true_solid() {
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.005").unwrap(),
        angular_deviation: None,
        max_vertices: 100_000,
    };
    let half = 0.8_f64.asin();
    let segment = 6.25 * half - 3.0;
    let mut plain = Vec::new();
    for along in [true, false] {
        let axis = if along { Z } else { DOWN };
        // One start is clear of the arc, the other in its middle.
        for (place, start) in [("clear of", [0.0, 1.0, 0.0]), ("over", [0.0, -1.0, 0.0])] {
            let source = plate_with(
                |f: &mut File, z| (f.on("CIRCLE", [[2.0, 1.5, z], axis, start], "2.5"), along),
                |f, _| {
                    let frame = [[2.0, 1.5, 0.0], Z, X];
                    (f.on("CYLINDRICAL_SURFACE", frame, "2.5"), true)
                },
            );
            let name = format!("arc {place} its circle's start, along it: {along}");
            plain.push((name, source, 12.0 + segment));
        }
        let source = drum_with(
            1.5,
            [2.0; 2],
            |f, z, radius| {
                let at = f.vertex([radius, 0.0, z]);
                let circle = f.on("CIRCLE", [[0.0, 0.0, z], axis, X], &format!("{radius:?}"));
                f.edge_along(at, at, circle, along)
            },
            |f| (f.on("CYLINDRICAL_SURFACE", [[0.0; 3], Z, X], "2."), true),
        );
        let volume = 12.0 * std::f64::consts::PI;
        plain.push((format!("rim along its circle: {along}"), source, volume));
    }
    let drawn = |source: &[u8]| {
        preview_step(source, &options, &mut Decider::default()).map(|found| solid(&found.mesh).0)
    };
    let mut wrong = Vec::new();
    for (name, source, volume) in &plain {
        let found = drawn(source);
        if !matches!(found, Ok(found) if (found - volume).abs() < 0.03 * volume) {
            wrong.push(format!("{name}: {found:?}, not {volume}"));
        }
    }
    for way in ways() {
        if let Ok(found) = drawn(&way.source)
            && (found - way.volume).abs() >= 0.03 * way.volume
        {
            wrong.push(format!("{}: {found}, not {}", way.name, way.volume));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A pose no decimal holds, and where it puts a point.
fn turned() -> (Pose, impl Fn([f64; 3]) -> [f64; 3]) {
    let number = |text: &str| Number::parse(text).unwrap();
    let mut pose = Pose::identity();
    pose.rotation = ["5", "1", "-2", "3"].map(number);
    pose.translation.0 = ["1/3", "-20.5", "7"].map(number);
    let place = |[x, y, z]: [f64; 3]| {
        let [w, a, b, c] = [5.0, 1.0, -2.0, 3.0];
        let n = w * w + a * a + b * b + c * c;
        let rows = [
            [
                w * w + a * a - b * b - c * c,
                2.0 * (a * b - w * c),
                2.0 * (a * c + w * b),
            ],
            [
                2.0 * (a * b + w * c),
                w * w - a * a + b * b - c * c,
                2.0 * (b * c - w * a),
            ],
            [
                2.0 * (a * c - w * b),
                2.0 * (b * c + w * a),
                w * w - a * a - b * b + c * c,
            ],
        ];
        let shift = [1.0 / 3.0, -20.5, 7.0];
        std::array::from_fn(|i| (rows[i][0] * x + rows[i][1] * y + rows[i][2] * z) / n + shift[i])
    };
    (pose, place)
}

/// The same forms, each opened in a turned pose: what is drawn and what is
/// written back is the solid moved, whichever way the file says it.
#[test]
fn every_way_of_writing_a_form_moves_with_its_pose() {
    let (pose, place) = turned();
    let mut wrong = Vec::new();
    for way in ways() {
        let measured = drawn(&way.source, &Pose::identity()).and_then(|((volume, centre), _)| {
            let (moved, written) = drawn(&way.source, &pose)?;
            let (again, _) = drawn(&written, &Pose::identity())?;
            Ok(((volume, place(centre)), moved, again))
        });
        let near = |a: Bulk, b: Bulk| {
            // The three are cut into triangles separately, 0.005 mm off at most.
            (a.0 - b.0).abs() < 0.01 * a.0 && (0..3).all(|i| (a.1[i] - b.1[i]).abs() < 0.02)
        };
        match measured {
            Ok((want, moved, again)) if near(want, moved) && near(want, again) => {}
            found => wrong.push(format!("{}: {found:?}", way.name)),
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
