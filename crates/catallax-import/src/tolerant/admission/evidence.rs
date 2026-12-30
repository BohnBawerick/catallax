//! What a saved file says of how its bodies were read: a body-local derivative must
//! not disclose siblings.
//!
//! The traces of the edges are left out. The file holds each of them as a curve on
//! its face, and whoever reads the file measures it there again. Their samples, some
//! seventeen for each side of an edge, took three quarters of a saved body.
use serde::{Serialize, Serializer, ser::SerializeStruct};

use super::TolerantEvidence;

pub(super) struct Scope<'a> {
    evidence: &'a TolerantEvidence,
    /// The rows of one body in each list, or every row.
    rows: Option<&'a [Vec<usize>; 9]>,
}

impl<'a> Scope<'a> {
    pub(super) fn whole(evidence: &'a TolerantEvidence) -> Self {
        Self {
            evidence,
            rows: None,
        }
    }
    pub(super) fn of(evidence: &'a TolerantEvidence, rows: &'a [Vec<usize>; 9]) -> Self {
        Self {
            evidence,
            rows: Some(rows),
        }
    }
}

struct Selected<'a, T> {
    records: &'a [T],
    rows: Option<&'a [usize]>,
}

impl<T: Serialize> Serialize for Selected<'_, T> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match self.rows {
            Some(rows) => serializer.collect_seq(rows.iter().map(|&row| &self.records[row])),
            None => serializer.collect_seq(self.records),
        }
    }
}

impl Serialize for Scope<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let evidence = self.evidence;
        let gaps = match self.rows {
            Some(rows) => !rows[8].is_empty(),
            None => !evidence.import_gaps.is_empty(),
        };
        let mut result =
            serializer.serialize_struct("TolerantEvidence", if gaps { 11 } else { 10 })?;
        result.serialize_field("method", &evidence.method)?;
        result.serialize_field("source_sha256", &evidence.source_sha256)?;
        result.serialize_field("authority", &evidence.authority)?;
        macro_rules! field {
            ($name:literal, $list:ident, $at:literal) => {
                result.serialize_field(
                    $name,
                    &Selected {
                        records: &evidence.$list,
                        rows: self.rows.map(|rows| &rows[$at][..]),
                    },
                )?;
            };
        }
        field!("tolerances", tolerances, 0);
        field!("sampled_checks", sampled_checks, 1);
        field!("repairs", repairs, 2);
        field!("topology_checks", topology_checks, 3);
        field!("topology_measurements", topology_measurements, 4);
        field!("warnings", warnings, 5);
        field!("native_domains", native_domains, 7);
        if gaps {
            field!("import_gaps", import_gaps, 8);
        }
        result.end()
    }
}
