//! Rebuilding an import from its source and persisted record.

mod common;

use catallax_import::{
    FaceTolerance, ImportRefusal, Imported, RepairRecord, SourceFormat, apply, apply_source,
    rebuild, rebuild_source,
};
use catallax_numbers::Rational;
use catallax_topology::Model;
use common::*;

/// A box with one flat that leans by a trace, so that its corners are placed.
fn leaning() -> String {
    box_with_placement(5, Some(["0.0000000001", "0", "1"]), Some(["1", "0", "0"]))
}

fn first(text: &str) -> Result<Imported, ImportRefusal> {
    apply(&mut Model::new(), text.as_bytes(), "p.step", None)
}

fn reopen(record: &RepairRecord) -> RepairRecord {
    serde_json::from_str(&serde_json::to_string(record).unwrap()).unwrap()
}

fn again(text: &str, record: &RepairRecord) -> Result<Imported, ImportRefusal> {
    rebuild(&mut Model::new(), text.as_bytes(), record, None)
}

#[test]
fn a_saved_record_gives_the_same_import() {
    let source = leaning();
    let done = first(&source).unwrap();
    let record = reopen(&done.record);
    assert_eq!(record, done.record);
    let rebuilt = again(&source, &record).unwrap();
    assert_eq!(rebuilt.record, done.record);
    assert_eq!(rebuilt.bodies.len(), 1);
}

#[test]
fn other_bytes_or_a_forged_record_are_refused_and_change_no_model() {
    let source = leaning();
    let record = first(&source).unwrap().record;
    let other = source.replace("'box'", "'bax'");
    assert!(matches!(
        again(&other, &record).unwrap_err(),
        ImportRefusal::HashMismatch { .. }
    ));
    let mut forged = record.clone();
    forged.face_tolerances.push(FaceTolerance {
        solid: "#1".into(),
        face: "#2".into(),
        deviation_lower_mm: "0".into(),
        deviation_upper_mm: "0".into(),
        approved_tolerance_mm: "0.01".into(),
        feature_size_squared_mm2: "1".into(),
    });
    let mut model = Model::new();
    let before = format!("{model:?}");
    let refused = rebuild(&mut model, source.as_bytes(), &forged, None).unwrap_err();
    assert!(matches!(refused, ImportRefusal::ValidationFailed { .. }));
    assert_eq!(format!("{model:?}"), before);
    let mut format = record;
    format.format = "catallax-import-repair/9".into();
    assert!(matches!(
        again(&source, &format).unwrap_err(),
        ImportRefusal::Malformed { .. }
    ));
}

/// A gap is no exact solid, however small. Opening the file sews it and says how
/// wide it was.
#[test]
fn a_solid_with_a_gap_is_not_imported_exactly() {
    for by in ["0.000001", "0.004", "0.02"] {
        let mut gapped = BoxFixture::new(["10", "12", "14"]);
        gapped.shift = Some((1, [r(by), Rational::zero(), Rational::zero()]));
        let refused = first(&box_step(gapped)).unwrap_err();
        assert!(matches!(refused, ImportRefusal::NotSolid { .. }), "{by}");
    }
}

/// A hand-made IGES unit cube. The x=1 face owns copies of its four vertices
/// and edges, translated by `by` in x; the other five faces share one vertex list and one edge list, as a
/// closed cube's do.
fn cube_iges(by: &str) -> Vec<u8> {
    const CORNERS: [[&str; 3]; 8] = [
        ["0", "0", "0"],
        ["1", "0", "0"],
        ["1", "1", "0"],
        ["0", "1", "0"],
        ["0", "0", "1"],
        ["1", "0", "1"],
        ["1", "1", "1"],
        ["0", "1", "1"],
    ];
    const FACES: [([usize; 4], [&str; 3]); 6] = [
        ([0, 3, 2, 1], ["0", "0", "-1"]),
        ([4, 5, 6, 7], ["0", "0", "1"]),
        ([0, 1, 5, 4], ["0", "-1", "0"]),
        ([1, 2, 6, 5], ["1", "0", "0"]),
        ([2, 3, 7, 6], ["0", "1", "0"]),
        ([3, 0, 4, 7], ["-1", "0", "0"]),
    ];
    // The x=1 face moves outward along its own normal, so its four seams open
    // without any face crossing another.
    const SHIFTED: usize = 3;

    struct Writer {
        entities: Vec<(u32, u32, String)>,
    }
    impl Writer {
        fn add(&mut self, kind: u32, form: u32, params: String) -> usize {
            self.entities.push((kind, form, params));
            2 * self.entities.len() - 1
        }
        fn bytes(&self) -> Vec<u8> {
            let record = |out: &mut String, text: &str, section: char, n: usize| {
                out.push_str(&format!("{text:<72}{section}{n:>7}\n"));
            };
            let mut out = String::new();
            record(&mut out, "hand-made fixture", 'S', 1);
            let global = "1H,,1H;,4Htest,7Hfixture,4Htest,4Htest,32,38,6,308,15,4Htest,1.0,2,2HMM,1,1.0,15H19700101.000000,1.0E-9,1.0E3,0H,0H,11,0,15H19700101.000000;";
            let global: Vec<char> = global.chars().collect();
            let g = global.chunks(72).count();
            for (i, chunk) in global.chunks(72).enumerate() {
                record(&mut out, &chunk.iter().collect::<String>(), 'G', i + 1);
            }
            let mut directory = String::new();
            let mut parameters = String::new();
            let mut line = 1;
            for (i, (kind, form, params)) in self.entities.iter().enumerate() {
                let sequence = 2 * i + 1;
                let transform = 0usize;
                let text: Vec<char> = format!("{kind},{params};").chars().collect();
                let lines = text.chunks(64).count();
                directory.push_str(&format!(
                    "{kind:>8}{line:>8}{:>8}{:>8}{:>8}{:>8}{transform:>8}{:>8}{:>8}D{sequence:>7}\n",
                    0, 0, 0, 0, 0, "00000000"
                ));
                directory.push_str(&format!(
                    "{kind:>8}{:>8}{:>8}{lines:>8}{form:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}\n",
                    0,
                    0,
                    "",
                    "",
                    "",
                    0,
                    sequence + 1
                ));
                for chunk in text.chunks(64) {
                    let chunk: String = chunk.iter().collect();
                    parameters.push_str(&format!("{chunk:<64} {sequence:>7}P{line:>7}\n"));
                    line += 1;
                }
            }
            out.push_str(&directory);
            out.push_str(&parameters);
            let d = 2 * self.entities.len();
            record(
                &mut out,
                &format!("S{:>7}G{g:>7}D{d:>7}P{:>7}", 1, line - 1),
                'T',
                1,
            );
            out.into_bytes()
        }
    }

    let mut w = Writer {
        entities: Vec::new(),
    };
    let dec = |v: &Rational| v.to_decimal_exact().expect("decimal");
    let coords: Vec<String> = CORNERS
        .iter()
        .map(|c| {
            c.iter()
                .map(|v| dec(&Rational::parse(v).unwrap()))
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect();
    let vertices = w.add(502, 1, format!("8,{}", coords.join(",")));
    let shift = Rational::parse(by).unwrap();
    let shifted = |c: usize| -> String {
        CORNERS[c]
            .iter()
            .enumerate()
            .map(|(i, v)| {
                let p = Rational::parse(v).unwrap();
                dec(&if i == 0 { &p + &shift } else { p })
            })
            .collect::<Vec<_>>()
            .join(",")
    };
    // The five closed faces share their straight edges.
    let mut shared: Vec<(usize, usize, usize)> = Vec::new();
    for (index, (cycle, _)) in FACES.iter().enumerate() {
        if index == SHIFTED {
            continue;
        }
        for k in 0..4 {
            let (a, b) = (cycle[k], cycle[(k + 1) % 4]);
            let key = (a.min(b), a.max(b));
            if !shared.iter().any(|e| (e.0, e.1) == key) {
                let line = w.add(110, 0, format!("{},{}", coords[key.0], coords[key.1]));
                shared.push((key.0, key.1, line));
            }
        }
    }
    let rows: Vec<String> = shared
        .iter()
        .map(|(a, b, line)| format!("{line},{vertices},{},{vertices},{}", a + 1, b + 1))
        .collect();
    let shared_edges = w.add(504, 1, format!("{},{}", shared.len(), rows.join(",")));
    let mut shell = Vec::new();
    for (index, (cycle, normal)) in FACES.iter().enumerate() {
        let at = if index == SHIFTED {
            shifted(cycle[0])
        } else {
            coords[cycle[0]].clone()
        };
        let point = w.add(116, 0, at);
        let direction = w.add(123, 0, format!("{},{},{}", normal[0], normal[1], normal[2]));
        let plane = w.add(190, 0, format!("{point},{direction}"));
        let (list, uses) = if index == SHIFTED {
            let own: Vec<String> = cycle.iter().map(|&c| shifted(c)).collect();
            let vp = w.add(502, 1, format!("4,{}", own.join(",")));
            let mut rows = Vec::new();
            for k in 0..4 {
                let line = w.add(110, 0, format!("{},{}", own[k], own[(k + 1) % 4]));
                rows.push(format!("{line},{vp},{},{vp},{}", k + 1, (k + 1) % 4 + 1));
            }
            let el = w.add(504, 1, format!("4,{}", rows.join(",")));
            (el, (0..4).map(|k| (k, 1)).collect::<Vec<_>>())
        } else {
            let uses = (0..4)
                .map(|k| {
                    let (a, b) = (cycle[k], cycle[(k + 1) % 4]);
                    let index = shared
                        .iter()
                        .position(|e| (e.0, e.1) == (a.min(b), a.max(b)))
                        .expect("shared edge");
                    (index, usize::from(a < b))
                })
                .collect::<Vec<_>>();
            (shared_edges, uses)
        };
        let list_text = uses
            .iter()
            .map(|(i, f)| format!("0,{list},{},{f},0", i + 1))
            .collect::<Vec<_>>()
            .join(",");
        let lp = w.add(508, 1, format!("4,{list_text}"));
        let face = w.add(510, 1, format!("{plane},1,1,{lp}"));
        shell.push(format!("{face},1"));
    }
    let shell = w.add(514, 1, format!("6,{}", shell.join(",")));
    w.add(186, 0, format!("{shell},1,0"));
    w.bytes()
}

#[test]
fn iges_sources_rebuild_from_their_records() {
    let bytes = cube_iges("0");
    let import = |bytes: &[u8]| {
        let mut model = Model::new();
        apply_source(&mut model, SourceFormat::Iges, bytes, "cube.igs", None)
    };
    let done = import(&bytes).unwrap();
    let rebuilt = rebuild_source(
        &mut Model::new(),
        SourceFormat::Iges,
        &bytes,
        &reopen(&done.record),
        None,
    )
    .unwrap();
    assert_eq!(rebuilt.record, done.record);
    assert_eq!(rebuilt.bodies.len(), 1);
    assert!(import(&cube_iges("0.004")).is_err());
}
