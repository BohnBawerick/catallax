//! The tolerance a Catallax numerical export records in its file.
//!
//! Check once (roadmap item 3.0A, step 5; Checkpoint 2 decisions, section
//! 4.1 item 5): "Reopening trusts the tolerance recorded at export." A
//! numerical STEP export writes two strings in its header's
//! `FILE_DESCRIPTION`. The first is the stamp: `catallax numerical
//! approximate` and a list of `key=value` fields. The second is the record:
//! `catallax recorded tolerance` and two numbers the writer formats. This
//! module reads the tolerance from the record.
//!
//! Nothing is read from the stamp: it is for a person, and a file with the
//! stamp alone is measured.
//!
//! A third string may follow: how far repair moved a corner of the part from where its
//! first file had it. That is no gap between an edge and its faces, which meet as closely
//! as the record says. It is what the whole shape is known to, so the weight's error and
//! the tolerance that is told hold it, and nothing else reads it.
//!
//! Nothing binds the record to the geometry under it: the file is trusted as
//! Parasolid trusts the edge and vertex tolerances of an XT file.

use catallax_numbers::{Rational, Sign};
use catallax_step::{MOVED, RECORD, STAMP};

/// What a header records, in the file's length unit.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct WrittenTolerance {
    tolerance: Option<Rational>,
    moved: Option<Rational>,
}

impl WrittenTolerance {
    /// The tolerance in millimetres, in a file whose length unit is
    /// `mm_per_unit` millimetres.
    pub(crate) fn in_millimetres(&self, mm_per_unit: &Rational) -> Option<Rational> {
        let tolerance_mm = self.tolerance.as_ref()? * mm_per_unit;
        (tolerance_mm.sign() == Sign::Positive).then_some(tolerance_mm)
    }
    /// How far repair had moved a corner of the part, in millimetres.
    pub(crate) fn moved_in_millimetres(&self, mm_per_unit: &Rational) -> Option<Rational> {
        let moved_mm = self.moved.as_ref()? * mm_per_unit;
        (moved_mm.sign() == Sign::Positive).then_some(moved_mm)
    }
}

fn moved_field(note: &str) -> Option<Rational> {
    let value = note.strip_prefix(MOVED)?.strip_prefix(";moved_mm=")?;
    Rational::parse(value)
        .ok()
        .filter(|moved| moved.sign() == Sign::Positive)
}

/// The record's tolerance: every field of the string is one of the writer's
/// two, each once, and each a number.
fn record_field(record: &str) -> Option<Rational> {
    record_fields(record).map(|[_, tolerance]| tolerance)
}

/// The record's two numbers: the rounding and the tolerance.
fn record_fields(record: &str) -> Option<[Rational; 2]> {
    let mut fields = record.split(';');
    if fields.next()? != RECORD {
        return None;
    }
    let (mut rounding, mut tolerance) = (None, None);
    for field in fields {
        let (key, value) = field.split_once('=')?;
        let slot = match key {
            "rounding_error_mm" => &mut rounding,
            "recorded_tolerance_mm" => &mut tolerance,
            _ => return None,
        };
        if slot.replace(Rational::parse(value).ok()?).is_some() {
            return None;
        }
    }
    Some([rounding?, tolerance?])
}

/// The notes of a file's header with what they record.
pub(crate) struct Header {
    notes: Vec<String>,
    written: Option<WrittenTolerance>,
    rounding: Option<Rational>,
}

impl Header {
    pub fn of(bytes: &[u8]) -> Self {
        let notes = crate::part21::header_description(bytes);
        let rounding = notes.iter().find_map(|note| record_fields(note));
        Self {
            written: written_tolerance(bytes),
            rounding: rounding.map(|[rounding, _]| rounding),
            notes,
        }
    }

    /// The notes of a file that has the bodies of all of these: the widest of what each
    /// records, or what they say where none of them records anything.
    pub fn joined(all: &[Self]) -> Vec<String> {
        fn widest<'a>(found: impl Iterator<Item = Option<&'a Rational>>) -> Option<f64> {
            found.flatten().max().map(Rational::to_f64_nearest)
        }
        let written = || all.iter().map(|own| own.written.as_ref());
        let moved = widest(written().map(|own| own?.moved.as_ref()));
        let mut notes = Vec::new();
        if let Some(tolerance) = widest(written().map(|own| own?.tolerance.as_ref())) {
            let rounding = widest(all.iter().map(|own| own.rounding.as_ref())).unwrap_or(0.0);
            notes.extend([
                format!(
                    "{STAMP};source=part;source_tolerance_mm={tolerance:?};complete_body_bound=unestablished"
                ),
                format!(
                    "{RECORD};rounding_error_mm={rounding:?};recorded_tolerance_mm={tolerance:?}"
                ),
            ]);
        } else {
            for note in all.iter().flat_map(|own| &own.notes) {
                if !note.starts_with(MOVED) && !notes.contains(note) {
                    notes.push(note.clone());
                }
            }
        }
        notes.extend(moved.map(catallax_step::moved_note));
        notes
    }
}

/// What a file's header records, in the file's length unit, or
/// none: a file another system wrote, a header this reader cannot take as
/// one writer's, or a tolerance that is not positive.
///
/// Only the header is read. Every caller here has charged the file's bytes
/// before it asks.
pub(crate) fn written_tolerance(bytes: &[u8]) -> Option<WrittenTolerance> {
    let mut description = crate::part21::header_description(bytes);
    let moved = description.last().and_then(|note| moved_field(note));
    if moved.is_some() {
        description.pop();
    }
    let tolerance = match description.as_slice() {
        [stamp, record] if stamp.split(';').next() == Some(STAMP) => {
            record_field(record).filter(|value| value.sign() == Sign::Positive)
        }
        _ => None,
    };
    (tolerance.is_some() || moved.is_some()).then_some(WrittenTolerance { tolerance, moved })
}

/// The tolerance recorded in a file, in millimetres as a reader takes the
/// file's lengths, or none: a file another system wrote, a header without a
/// record this reader can take, or a file with no single length unit. Such a
/// file is measured as every import is (rule T3).
///
/// The header gives the written value and the file's own length unit gives
/// its size, so this parses the file. A caller that has the unit from its own
/// reading of the file uses that.
pub fn recorded_tolerance(bytes: &[u8]) -> Option<Rational> {
    let written = written_tolerance(bytes)?;
    let graph = crate::part21::parse(bytes).ok()?;
    let mm_per_unit =
        crate::recognize::source_length_scale(&graph, &crate::request::decider()).ok()?;
    written.in_millimetres(&mm_per_unit)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A file with the given description strings and length unit prefix.
    fn file_in(description: &str, prefix: &str) -> Vec<u8> {
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(({description}),'2;1');\nFILE_NAME('a.step','',(''),(''),'','','');\nFILE_SCHEMA(('X'));\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\n#10=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT({prefix},.METRE.));\n#14=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#10))REPRESENTATION_CONTEXT('',''));\nENDSEC;\nEND-ISO-10303-21;\n"
        )
        .into_bytes()
    }

    fn file(description: &str) -> Vec<u8> {
        file_in(description, ".MILLI.")
    }

    fn q(text: &str) -> Rational {
        Rational::parse(text).unwrap()
    }

    #[test]
    fn a_numerical_export_records_its_tolerance() {
        let read = recorded_tolerance(&file(
            "'catallax numerical approximate;source=part;source_tolerance_mm=1/100','catallax recorded tolerance;rounding_error_mm=2e-15;recorded_tolerance_mm=1.1000000000000003e-7'",
        ))
        .unwrap();
        assert_eq!(read, q("1.1000000000000003e-7"));
    }

    /// The scale is the file's length unit. The stamp's note of a scaled
    /// export is for a person, and a file is read the same with or without
    /// it.
    #[test]
    fn the_scale_is_the_files_length_unit_and_never_the_stamps_text() {
        let record = "'catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=2e-6'";
        for (prefix, factor) in [
            (".MILLI.", "1"),
            (".CENTI.", "10"),
            (".DECI.", "100"),
            ("$", "1000"),
        ] {
            for note in [
                "",
                ";scaled_export=x1000;written_values=millimetres",
                ";scaled_export=x7",
            ] {
                let stamp = format!("'catallax numerical approximate;source=part{note}'");
                let read = recorded_tolerance(&file_in(&format!("{stamp},{record}"), prefix))
                    .unwrap_or_else(|| panic!("{prefix} {note}"));
                assert_eq!(read, q("2e-6") * q(factor), "{prefix} {note}");
            }
        }
    }

    /// A body's name and a receiver's name are a caller's text in the stamp.
    /// Whatever they hold, the record is read from its own string.
    #[test]
    fn a_name_in_the_stamp_cannot_stand_in_for_the_record() {
        let record =
            "'catallax recorded tolerance;rounding_error_mm=1e-12;recorded_tolerance_mm=3e-7'";
        for stamp in [
            "'catallax numerical approximate;source=a;recorded_tolerance_mm=5;source_tolerance_mm=1/100'",
            "'catallax numerical approximate;source=a;scaled_export=x1000;source_tolerance_mm=1/100'",
            "'catallax numerical approximate;source=a;source_tolerance_mm=1/100;receiver=NX;recorded_tolerance_mm=9;scaled_export=x10;receiver_tolerance_mm=1/100'",
            "'catallax numerical approximate;source=catallax recorded tolerance;recorded_tolerance_mm=4;source_tolerance_mm=1/100'",
        ] {
            let read = recorded_tolerance(&file(&format!("{stamp},{record}"))).expect(stamp);
            assert_eq!(read, q("3e-7"), "{stamp}");
        }
    }

    /// How far repair moved a corner stands beside the record or alone, in the file's
    /// length unit.
    #[test]
    fn a_moved_corner_is_read_beside_the_record_and_without_one() {
        let record = "'catallax numerical approximate;source=part','catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=2e-6'";
        let note = catallax_step::moved_note(0.003);
        for (description, tolerance) in [
            (format!("{record},'{note}'"), Some(q("2e-6"))),
            (format!("'another writer','{note}'"), None),
            (format!("'{note}'"), None),
        ] {
            let bytes = file(&description);
            let written = written_tolerance(&bytes).expect("a note");
            assert_eq!(written.moved_in_millimetres(&q("10")), Some(q("0.03")));
            assert_eq!(recorded_tolerance(&bytes), tolerance, "{description}");
        }
        for wrong in ["moved_mm=0", "moved_mm=-1", "moved_mm=far", "moved=1"] {
            let bytes = file(&format!("'catallax moved corners;{wrong}'"));
            assert_eq!(written_tolerance(&bytes), None, "{wrong}");
        }
    }

    #[test]
    fn other_files_record_nothing() {
        let record = "'catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=1e-6'";
        let stamp = "'catallax numerical approximate;source=part'";
        for description in [
            "'display'".to_owned(),
            "'catallax export'".to_owned(),
            stamp.to_owned(),
            // Another system's stamp, with or without a record.
            format!("'not;catallax numerical approximate',{record}"),
            record.to_owned(),
            // A record that is not the writer's two fields, each once.
            format!(
                "{stamp},'catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=0'"
            ),
            format!(
                "{stamp},'catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=wide'"
            ),
            format!("{stamp},'catallax recorded tolerance;recorded_tolerance_mm=1e-6'"),
            format!("{stamp},'catallax recorded tolerance;rounding_error_mm=0'"),
            format!(
                "{stamp},'catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=1e-6;recorded_tolerance_mm=2e-6'"
            ),
            format!(
                "{stamp},'catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=1e-6;scale=10'"
            ),
            format!(
                "{stamp},'catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=1e-6;note'"
            ),
            format!("{stamp},'another record;recorded_tolerance_mm=1e-6'"),
            // A third string is no file of this writer's.
            format!("{stamp},{record},'more'"),
            // The limit in the stamp is no record, alone or beside another
            // string.
            "'catallax numerical approximate;source=part;source_tolerance_mm=1/100'".to_owned(),
            "'catallax numerical approximate;source=part;source_tolerance_mm=1/100','more'"
                .to_owned(),
        ] {
            assert_eq!(
                recorded_tolerance(&file(&description)),
                None,
                "{description}"
            );
        }
        assert_eq!(
            recorded_tolerance(b"ISO-10303-21;\nHEADER;\nENDSEC;\n"),
            None
        );
        // A file with no length unit has no size for its record.
        let unitless = String::from_utf8(file(&format!("{stamp},{record}")))
            .unwrap()
            .replace("GLOBAL_UNIT_ASSIGNED_CONTEXT((#10))", "");
        assert_eq!(recorded_tolerance(unitless.as_bytes()), None);
        // A string that looks like the start of the data section is a string.
        let read = recorded_tolerance(&file(&format!(
            "'catallax numerical approximate;source=DATA;ENDSEC;x',{record}"
        )))
        .unwrap();
        assert_eq!(read, q("1e-6"));
    }
}
