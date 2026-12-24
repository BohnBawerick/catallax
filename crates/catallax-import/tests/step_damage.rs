//! Broken files. Random damage to real STEP text may cost a file its bodies and
//! never the process: no panic, no endless search and no spent stack, on the
//! two megabytes a test's thread has.
#[path = "common/step_file.rs"]
mod step_file;
#[path = "common/step_parts.rs"]
mod step_parts;
#[path = "common/step_ways.rs"]
mod step_ways;

use std::time::{Duration, Instant};

use catallax_import::sha256_hex;
use catallax_import::tolerant::opened;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;

/// What one damaged file may spend: enough for every pass to reach it.
const ALLOWANCE: u64 = 2_000_000;
/// Far over what that takes, so that only a search without an end meets it.
const LONGEST: Duration = Duration::from_secs(120);

/// SplitMix64 (Steele, Lea and Flood 2014): the same damage on every run.
struct Random(u64);
impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut mixed = self.0;
        mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        mixed ^ (mixed >> 31)
    }
    fn below(&mut self, limit: usize) -> usize {
        (self.next() % limit.max(1) as u64) as usize
    }
    fn pick<'a, T>(&mut self, from: &'a [T]) -> &'a T {
        &from[self.below(from.len())]
    }
}

/// The numbers, references, flags and names of the data section.
fn tokens(text: &str) -> Vec<std::ops::Range<usize>> {
    let bytes = text.as_bytes();
    let mut found = Vec::new();
    let mut at = text.find("DATA;").map_or(0, |at| at + 5);
    while at < bytes.len() {
        let part = |byte: u8| {
            byte.is_ascii_alphanumeric() || matches!(byte, b'.' | b'_' | b'#' | b'-' | b'+' | b'$')
        };
        let from = at;
        while at < bytes.len() && part(bytes[at]) {
            at += 1;
        }
        if at > from {
            found.push(from..at);
        } else {
            at += 1;
        }
    }
    found
}

/// The text with one thing in it broken.
fn damaged(text: &str, random: &mut Random) -> String {
    let tokens = tokens(text);
    let at = random.pick(&tokens).clone();
    let kind = |token: &str| match token.as_bytes()[0] {
        b'#' => 0,
        b'0'..=b'9' | b'-' | b'+' => 1,
        b'.' => 2,
        _ => 3,
    };
    let own = kind(&text[at.clone()]);
    let with = match random.below(6) {
        // Another of its kind from the same file: a reference to what holds
        // it, a wrong sense, a wrong entity.
        0..=2 => {
            let alike: Vec<_> = tokens
                .iter()
                .filter(|token| kind(&text[(*token).clone()]) == own)
                .collect();
            text[(*random.pick(&alike)).clone()].to_owned()
        }
        3 => (*random.pick(&[
            "0.",
            "-1.",
            "1.E300",
            "-1.E300",
            "1.E-300",
            "1.E999",
            "6.283185307179586",
            "$",
            "*",
            "#0",
            "#999999999",
            ".F.",
            ".T.",
            ".U.",
            "9999999999999999999999",
            "()",
            "''",
        ]))
        .to_owned(),
        4 => String::new(),
        _ => {
            // A stretch of the file gone.
            let to = (at.end + random.below(200)).min(text.len());
            let to = (to..=text.len())
                .find(|&to| text.is_char_boundary(to))
                .unwrap();
            return format!("{}{}", &text[..at.start], &text[to..]);
        }
    };
    format!("{}{with}{}", &text[..at.start], &text[at.end..])
}

fn survives(name: &str, sources: &[String], rounds: usize, seed: u64) {
    let mut random = Random(seed);
    for round in 0..rounds {
        let mut text = random.pick(sources).clone();
        for _ in 0..=random.below(3) {
            text = damaged(&text, &mut random);
        }
        let started = Instant::now();
        let bytes = text.as_bytes();
        // A file that is broken is refused or opened. Either is an answer.
        let _ = with_operation_budget(ALLOWANCE, || {
            opened::open_step(
                bytes,
                &sha256_hex(bytes),
                &StepId::new("damage").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
            .map(|opened| opened.bodies().len())
        });
        let took = started.elapsed();
        assert!(took < LONGEST, "{name} {round}: {took:?}\n{text}");
    }
}

/// A list in a list in a list goes as deep as a file likes.
#[test]
fn lists_nested_without_end_are_refused() {
    let part = String::from_utf8(step_ways::ways().swap_remove(0).source).unwrap();
    let deep = format!(
        "DATA;\n#900000=X({}{});",
        "(".repeat(300_000),
        ")".repeat(300_000)
    );
    let bytes = part.replace("DATA;", &deep).into_bytes();
    let read = catallax_import::geometry_source::ParsedStep::read(&bytes, &mut Decider::default());
    assert!(read.is_err());
}

#[test]
fn damaged_files_are_answered() {
    let files: Vec<String> = [
        include_str!("fixtures/m27-loft-occt.step"),
        include_str!("fixtures/spline-roof.step"),
        include_str!("fixtures/offset-spline-ridge.step"),
        include_str!("fixtures/half-sphere-missing-poles.step"),
        include_str!("fixtures/tube-band-rim-off-its-axis.step"),
        include_str!("fixtures/rounded/swept-dome-off-its-axis.step"),
    ]
    .map(str::to_owned)
    .to_vec();
    survives("files", &files, 4_000, 1);
}

#[test]
fn damaged_files_of_every_form_are_answered() {
    let written: Vec<String> = step_ways::ways()
        .into_iter()
        .map(|way| String::from_utf8(way.source).unwrap())
        .chain(
            step_ways::endless()
                .into_iter()
                .map(|(_, source)| String::from_utf8(source).unwrap()),
        )
        .collect();
    survives("forms", &written, 12_000, 2);
}
