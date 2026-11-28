//! Narrow edits of a STEP file's PMI records that keep every other record as
//! it was written.
//!
//! [`Records`] splits the data section of a Part 21 file into its records
//! by their exact bytes. A [`Splice`] replaces one owned tolerance magnitude
//! under a fresh number above the file's highest. Everything else,
//! including the header, comments, spacing and line ends, is copied byte for
//! byte.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use catallax_numbers::{Rational, Refusal};

fn refuse(what: impl std::fmt::Display) -> Refusal {
    Refusal::new("step.pmi-patch", what.to_string())
}

/// One record of the data section.
#[derive(Clone, Debug)]
pub(super) struct Record {
    /// The entity number.
    pub id: u64,
    /// The record's bytes from its `#` to its `;` and the line end after it.
    pub span: Range<usize>,
    /// The bytes after `=` and before `;`.
    pub body: Range<usize>,
    /// The entities it refers to, in order, without repeats.
    pub refs: Vec<u64>,
    reference_spans: Vec<(u64, Range<usize>)>,
}

/// The records of a Part 21 file.
pub(super) struct Records<'a> {
    text: &'a str,
    records: Vec<Record>,
    index: BTreeMap<u64, usize>,
    users: BTreeMap<u64, Vec<u64>>,
    /// Where new records go: the start of the data section's `ENDSEC;`.
    end: usize,
    newline: &'static str,
}

/// Skips a string or comment at `at`, returning the byte after it.
fn skip(bytes: &[u8], at: usize) -> Option<usize> {
    match bytes[at] {
        b'\'' => {
            let mut i = at + 1;
            loop {
                match bytes.get(i)? {
                    b'\'' if bytes.get(i + 1) == Some(&b'\'') => i += 2,
                    b'\'' => return Some(i + 1),
                    _ => i += 1,
                }
            }
        }
        b'/' if bytes.get(at + 1) == Some(&b'*') => {
            let mut i = at + 2;
            while bytes.get(i..i + 2)? != b"*/" {
                i += 1;
            }
            Some(i + 2)
        }
        _ => None,
    }
}

fn layout(bytes: &[u8], mut at: usize) -> usize {
    while let Some(byte) = bytes.get(at) {
        if byte.is_ascii_whitespace() {
            at += 1;
        } else if *byte == b'/'
            && let Some(next) = skip(bytes, at)
        {
            at = next;
        } else {
            break;
        }
    }
    at
}

fn token(bytes: &[u8], at: usize, word: &[u8]) -> Option<usize> {
    let tail = bytes.get(at..)?.strip_prefix(word)?;
    let end = layout(bytes, bytes.len() - tail.len());
    (bytes.get(end) == Some(&b';')).then_some(end + 1)
}

impl<'a> Records<'a> {
    /// Splits a file into records. Refuses text that is not UTF-8, a file
    /// with other than one data section, and a record that does not close.
    pub(super) fn parse(bytes: &'a [u8]) -> Result<Self, Refusal> {
        let text = std::str::from_utf8(bytes).map_err(|_| refuse("the file is not UTF-8 text"))?;
        let newline = if text.contains("\r\n") { "\r\n" } else { "\n" };
        let start = token(bytes, layout(bytes, 0), b"ISO-10303-21")
            .and_then(|at| token(bytes, layout(bytes, at), b"HEADER"))
            .ok_or_else(|| refuse("the Part 21 header is missing"))?;
        let mut cursor = start;
        let start = loop {
            cursor = layout(bytes, cursor);
            if cursor >= bytes.len() {
                return Err(refuse("the Part 21 header does not end"));
            }
            if let Some(end) = token(bytes, cursor, b"ENDSEC") {
                break token(bytes, layout(bytes, end), b"DATA")
                    .ok_or_else(|| refuse("unsupported exchange section before DATA"))?;
            }
            loop {
                if cursor >= bytes.len() {
                    return Err(refuse("a header record does not close"));
                }
                if let Some(next) = skip(bytes, cursor) {
                    cursor = next;
                } else if bytes[cursor] == b';' {
                    cursor += 1;
                    break;
                } else {
                    cursor += 1;
                }
            }
        };
        let mut records = Vec::new();
        let mut i = start;
        let end = loop {
            i = layout(bytes, i);
            if i >= bytes.len() {
                return Err(refuse("the data section does not end"));
            }
            if let Some(after_data) = token(bytes, i, b"ENDSEC") {
                let end = token(bytes, layout(bytes, after_data), b"END-ISO-10303-21")
                    .ok_or_else(|| refuse("unsupported exchange section after DATA"))?;
                if layout(bytes, end) != bytes.len() {
                    return Err(refuse(
                        "unsupported exchange section after the closing token",
                    ));
                }
                break i;
            }
            if bytes[i] != b'#' {
                return Err(refuse(format!("unexpected text at byte {i}")));
            }
            let first = i;
            let mut j = i + 1;
            while bytes.get(j).is_some_and(u8::is_ascii_digit) {
                j += 1;
            }
            let id: u64 = text[i + 1..j]
                .parse()
                .map_err(|_| refuse(format!("a record at byte {i} has no number")))?;
            j = layout(bytes, j);
            if bytes.get(j) != Some(&b'=') {
                return Err(refuse(format!("record #{id} has no `=`")));
            }
            let body_start = j + 1;
            let mut refs = Vec::new();
            let mut seen_refs = BTreeSet::new();
            let mut reference_spans = Vec::new();
            let mut k = body_start;
            let body_end = loop {
                let Some(&c) = bytes.get(k) else {
                    return Err(refuse(format!("record #{id} does not close")));
                };
                if let Some(next) = skip(bytes, k) {
                    k = next;
                    continue;
                }
                match c {
                    b';' => break k,
                    b'#' => {
                        let mut m = k + 1;
                        while bytes.get(m).is_some_and(u8::is_ascii_digit) {
                            m += 1;
                        }
                        if let Ok(target) = text[k + 1..m].parse::<u64>() {
                            reference_spans.push((target, k..m));
                            if seen_refs.insert(target) {
                                refs.push(target);
                            }
                        }
                        k = m;
                    }
                    _ => k += 1,
                }
            };
            let mut span_end = body_end + 1;
            if bytes[span_end..].starts_with(b"\r\n") {
                span_end += 2;
            } else if bytes.get(span_end) == Some(&b'\n') {
                span_end += 1;
            }
            records.push(Record {
                id,
                span: first..span_end,
                body: body_start..body_end,
                refs,
                reference_spans,
            });
            i = span_end;
        };
        let mut index = BTreeMap::new();
        let mut users: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        for (position, record) in records.iter().enumerate() {
            if index.insert(record.id, position).is_some() {
                return Err(refuse(format!("record #{} is numbered twice", record.id)));
            }
            for target in &record.refs {
                users.entry(*target).or_default().push(record.id);
            }
        }
        Ok(Self {
            text,
            records,
            index,
            users,
            end,
            newline,
        })
    }

    /// The record numbered `id`.
    pub(super) fn get(&self, id: u64) -> Option<&Record> {
        self.index.get(&id).map(|position| &self.records[*position])
    }

    /// A record's full text from `#` to and with its line end.
    pub(super) fn text(&self, id: u64) -> Option<&'a str> {
        self.get(id).map(|record| &self.text[record.span.clone()])
    }

    /// The records that refer to `id`.
    pub(super) fn users(&self, id: u64) -> &[u64] {
        self.users.get(&id).map_or(&[][..], Vec::as_slice)
    }

    /// Every record, in file order.
    pub(super) fn all(&self) -> &[Record] {
        &self.records
    }

    /// One checked replacement of a validated tolerance's unshared length
    /// measure: the owner refers to a new measure under a fresh number above
    /// the file's highest. The new value is in the source measure's unit.
    pub(super) fn replace_owned_magnitude(
        &self,
        owner: u64,
        magnitude: u64,
        kind: &str,
        value: &Rational,
        unit: u64,
    ) -> Result<Splice, Refusal> {
        let (Some(holder), Some(record)) = (self.get(owner), self.get(magnitude)) else {
            return Err(refuse(format!(
                "#{owner} or its magnitude #{magnitude} is missing"
            )));
        };
        let bytes = self.text.as_bytes();
        let start = layout(bytes, record.body.start);
        let plain_length = bytes[start..record.body.end]
            .strip_prefix(b"LENGTH_MEASURE_WITH_UNIT")
            .is_some_and(|tail| {
                bytes.get(layout(bytes, record.body.end - tail.len())) == Some(&b'(')
            });
        let mut uses = holder
            .reference_spans
            .iter()
            .filter(|(target, _)| *target == magnitude);
        let (true, true, Some((_, reference)), None) = (
            plain_length,
            self.users(magnitude) == [owner],
            uses.next(),
            uses.next(),
        ) else {
            return Err(refuse(format!(
                "#{magnitude} is not a length magnitude owned once by #{owner}"
            )));
        };
        if !matches!(
            kind,
            "LENGTH_MEASURE" | "POSITIVE_LENGTH_MEASURE" | "NON_NEGATIVE_LENGTH_MEASURE"
        ) || value <= &Rational::zero()
        {
            return Err(refuse("the replacement needs a positive length"));
        }
        let mut value = value
            .to_decimal_exact()
            .ok_or_else(|| refuse("the value is not a decimal in the file's unit"))?;
        if !value.contains('.') {
            value.push('.');
        }
        let fresh = self
            .records
            .iter()
            .flat_map(|record| std::iter::once(record.id).chain(record.refs.iter().copied()))
            .max()
            .and_then(|highest| highest.checked_add(1))
            .ok_or_else(|| refuse("no fresh record number is available"))?;
        Ok(Splice {
            ids: [owner, magnitude],
            removed: record.span.clone(),
            reference: reference.clone(),
            fresh,
            measure: format!("LENGTH_MEASURE_WITH_UNIT({kind}({value}),#{unit})"),
        })
    }

    /// The file with `splice` applied. Every byte outside the old measure's
    /// record and the owner's reference to it is copied; the new measure goes
    /// just before the data section's `ENDSEC;`.
    pub(super) fn apply(&self, splice: &Splice) -> Vec<u8> {
        let text = self.text;
        let fresh = format!("#{}", splice.fresh);
        let mut cuts = [(&splice.removed, ""), (&splice.reference, fresh.as_str())];
        cuts.sort_by_key(|(range, _)| range.start);
        let mut out = String::with_capacity(text.len() + splice.measure.len() + 32);
        let mut at = 0;
        for (range, replacement) in cuts {
            out.push_str(&text[at..range.start]);
            out.push_str(replacement);
            at = range.end;
        }
        out.push_str(&text[at..self.end]);
        out.push_str(&format!("{fresh}={};{}", splice.measure, self.newline));
        out.push_str(&text[self.end..]);
        out.into_bytes()
    }
}

/// One owned magnitude replacement, from
/// [`Records::replace_owned_magnitude`].
pub(super) struct Splice {
    /// The owner and the measure it used.
    ids: [u64; 2],
    /// The old measure's record.
    removed: Range<usize>,
    /// The owner's reference to the old measure.
    reference: Range<usize>,
    pub(super) fresh: u64,
    measure: String,
}

impl Splice {
    /// Whether the splice removes or rewrites record `id`.
    pub(super) fn touches(&self, id: u64) -> bool {
        self.ids.contains(&id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FILE: &str = "ISO-10303-21;\r\nHEADER;\r\nFILE_NAME('DATA; #9=X;','',(''),(''),'','','');\r\nENDSEC;\r\nDATA;\r\n#1=A('a;b',#2);\r\n/* #7=GHOST(); */\r\n#2=(B(#3)C());\r\n#3=D('it''s',#1,#2);\r\nENDSEC;\r\nEND-ISO-10303-21;\r\n";

    #[test]
    fn records_split_by_their_exact_bytes() {
        let records = Records::parse(FILE.as_bytes()).unwrap();
        let ids: Vec<u64> = records.all().iter().map(|record| record.id).collect();
        assert_eq!(ids, [1, 2, 3]);
        assert_eq!(records.get(3).unwrap().refs, [1, 2]);
        assert_eq!(records.users(2), [1, 3]);
        assert_eq!(records.text(1), Some("#1=A('a;b',#2);\r\n"));
    }

    #[test]
    fn a_splice_changes_only_its_records() {
        let two = Rational::from_i64(2);
        let file = FILE.replace(
            "#2=(B(#3)C());",
            "#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#1);",
        );
        // #3 shares the measure.
        let records = Records::parse(file.as_bytes()).unwrap();
        assert!(
            records
                .replace_owned_magnitude(1, 2, "LENGTH_MEASURE", &two, 1)
                .is_err()
        );
        let file = file.replace("#3=D('it''s',#1,#2);", "#3=D('it''s',#1);");
        let records = Records::parse(file.as_bytes()).unwrap();
        let splice = records
            .replace_owned_magnitude(1, 2, "LENGTH_MEASURE", &two, 1)
            .unwrap();
        assert!(splice.touches(1) && splice.touches(2) && !splice.touches(3));
        let expected = file
            .replace(
                "#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#1);\r\n",
                "",
            )
            .replace("#1=A('a;b',#2);", "#1=A('a;b',#4);")
            .replace(
                "ENDSEC;\r\nEND",
                "#4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#1);\r\nENDSEC;\r\nEND",
            );
        assert_eq!(String::from_utf8(records.apply(&splice)).unwrap(), expected);
        // The same splice when the measure is written ahead of its owner.
        let swapped = file.replace(
            "#1=A('a;b',#2);\r\n/* #7=GHOST(); */\r\n#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#1);\r\n",
            "#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#1);\r\n/* #7=GHOST(); */\r\n#1=A('a;b',#2);\r\n",
        );
        assert_ne!(swapped, file);
        let records = Records::parse(swapped.as_bytes()).unwrap();
        let splice = records
            .replace_owned_magnitude(1, 2, "LENGTH_MEASURE", &two, 1)
            .unwrap();
        assert_eq!(
            String::from_utf8(records.apply(&splice)).unwrap(),
            swapped
                .replace(
                    "#2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#1);\r\n",
                    ""
                )
                .replace("#1=A('a;b',#2);", "#1=A('a;b',#4);")
                .replace(
                    "ENDSEC;\r\nEND",
                    "#4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#1);\r\nENDSEC;\r\nEND",
                )
        );
        // An owner that names the measure twice is refused.
        let twice = file.replace("#1=A('a;b',#2);", "#1=A('a;b',#2,#2);");
        let records = Records::parse(twice.as_bytes()).unwrap();
        assert!(
            records
                .replace_owned_magnitude(1, 2, "LENGTH_MEASURE", &two, 1)
                .is_err()
        );
        assert!(Records::parse(b"DATA;\n#1=A(;\n").is_err());
    }
}
