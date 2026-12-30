//! Bodies the pair rule or the shell rule refuse, judged by the model check.
//! The result is one JSON object per line. A refusal is recorded, not asserted.

use std::collections::BTreeSet;
use std::panic::AssertUnwindSafe;

use catallax_numbers::{Decider, MarkLog, Rational};
use catallax_shapes::{Pose, RPoint3, RVector3};

use super::tolerance::{BodyFrame, EntityKind, EntityTolerance};
use super::{NumericalDefinition, NumericalOptions};
use crate::{Body, BodyId, BodyKind, Lump, Model};

fn q(text: &str) -> Rational {
    Rational::parse(text).expect("a decimal")
}

fn ratio(numerator: i64, denominator: i64) -> Rational {
    Rational::from_ratio(numerator, denominator).expect("a ratio")
}

fn options(mm: &str) -> NumericalOptions {
    NumericalOptions {
        tolerance_mm: q(mm),
        vertex_tolerance_mm: None,
    }
}

fn row(name: &str, old: &str, check: &str, measured: &str) -> String {
    format!(
        "{{\"name\":\"{name}\",\"old\":\"{old}\",\"check\":\"{check}\",\"measured\":\"{measured}\"}}"
    )
}

fn budget<T>(limit: u64, run: impl FnOnce() -> T) -> T {
    catallax_numbers::with_operation_budget(limit, run).0
}

fn cube(size: [Rational; 3]) -> Result<NumericalDefinition, &'static str> {
    let mut model = Model::default();
    let body = crate::build::block(&mut model, size, &Pose::identity()).map_err(|error| error.code)?;
    let mut dec = Decider::default();
    super::definition_from_model(&model, body, "cube".into(), &mut dec).map_err(|error| error.code)
}

fn old_build(definition: NumericalDefinition) -> String {
    let mut dec = Decider::default();
    match super::build(definition, options("0.01"), &mut dec) {
        Ok(_) => "admitted".to_owned(),
        Err(error) => error.code.to_owned(),
    }
}

fn assigned_pair(definition: &NumericalDefinition, mm: &str) -> String {
    let mut dec = Decider::default();
    let frame = match BodyFrame::of(definition, &mut dec) {
        Ok(frame) => frame,
        Err(error) => return format!("frame:{}", error.code),
    };
    let tolerance_mm = q(mm);
    let tolerances: Vec<EntityTolerance> = definition
        .vertices
        .iter()
        .map(|vertex| EntityTolerance {
            kind: EntityKind::Vertex,
            key: vertex.key.clone(),
            tolerance_mm: tolerance_mm.clone(),
        })
        .chain(definition.edges.iter().map(|edge| EntityTolerance {
            kind: EntityKind::Edge,
            key: edge.key.clone(),
            tolerance_mm: tolerance_mm.clone(),
        }))
        .collect();
    let sampled = BTreeSet::new();
    let bindings: &[super::NumericalNativeTrim] = &[];
    let native = match super::ProbeIndex::new(definition, bindings, &sampled, &mut dec) {
        Ok(native) => native,
        Err(error) => return format!("index:{}", error.code),
    };
    match super::probe_pair_rule(definition, &native, &tolerances, &frame.centre, &mut dec) {
        Ok(warnings) => format!("warnings:{}", warnings.len()),
        Err(error) => error.code.to_owned(),
    }
}

fn check_of(model: &mut Model, body: BodyId, dec: &mut Decider) -> String {
    match model.check_tolerances(body, dec) {
        Err(error) => format!("refusal:{}", error.code),
        Ok(check) if check.passed() => "passed".to_owned(),
        Ok(check) => {
            let mut codes: Vec<&str> = check.faults.iter().map(|fault| fault.code).collect();
            codes.sort_unstable();
            codes.dedup();
            format!("faults:{};unread:{}", codes.join(","), check.unread.len())
        }
    }
}

fn measured_of(model: &mut Model, body: BodyId, cap: &str, dec: &mut Decider) -> String {
    let cap = q(cap);
    match super::measure::measured_body(model, body, &cap, &cap, dec) {
        Ok(_) => "ok".to_owned(),
        Err(error) => error.code.to_owned(),
    }
}

fn plain() -> String {
    budget(80_000_000, || {
        let mut model = Model::default();
        let body = match crate::build::block(
            &mut model,
            [q("10"), q("10"), q("10")],
            &Pose::identity(),
        ) {
            Ok(body) => body,
            Err(error) => return row("plain-cube", error.code, "setup", "setup"),
        };
        let mut dec = Decider::default();
        let definition = match super::definition_from_model(&model, body, "cube".into(), &mut dec) {
            Ok(definition) => definition,
            Err(error) => return row("plain-cube", error.code, "setup", "setup"),
        };
        let old = old_build(definition);
        let check = check_of(&mut model, body, &mut dec);
        let measured = measured_of(&mut model, body, "0.01", &mut dec);
        row("plain-cube", &old, &check, &measured)
    })
}

/// A 20 mm cube whose every vertex and edge is given 6 mm. Skew edges are
/// 20 mm apart, so 6 + 6 is more than half that distance.
fn wide() -> String {
    budget(80_000_000, || {
        let definition = match cube([q("20"), q("20"), q("20")]) {
            Ok(definition) => definition,
            Err(code) => return row("wide-6mm", code, "setup", "setup"),
        };
        let old = assigned_pair(&definition, "6");
        let mut dec = Decider::default();
        match super::admit_recorded(
            BodyKind::Solid,
            definition,
            Vec::new(),
            options("6"),
            &q("6"),
            &mut dec,
        ) {
            Err(error) => row("wide-6mm", &old, &format!("admit:{}", error.code), "not-run"),
            Ok(mut body) => {
                let check = check_of(&mut body.model, body.body, &mut dec);
                let measured = measured_of(&mut body.model, body.body, "8", &mut dec);
                row("wide-6mm", &old, &check, &measured)
            }
        }
    })
}

/// A 4 mm square, 1.5e-7 mm thick. Floor tolerances of 1e-7 mm add up to more
/// than half that thickness for the top and bottom edges.
fn thin() -> String {
    budget(80_000_000, || {
        let definition = match cube([q("4"), q("4"), ratio(3, 20_000_000)]) {
            Ok(definition) => definition,
            Err(code) => return row("thin-web", code, "setup", "setup"),
        };
        let old = old_build(definition.clone());
        let mut dec = Decider::default();
        match super::admit_recorded(
            BodyKind::Solid,
            definition,
            Vec::new(),
            options("0.01"),
            &q("1/10000000"),
            &mut dec,
        ) {
            Err(error) => row("thin-web", &old, &format!("admit:{}", error.code), "not-run"),
            Ok(mut body) => {
                let check = check_of(&mut body.model, body.body, &mut dec);
                let measured = measured_of(&mut body.model, body.body, "0.01", &mut dec);
                row("thin-web", &old, &check, &measured)
            }
        }
    })
}

/// Two boxes in one solid. `x` is 60 when they are apart and 35 when the
/// smaller box crosses the larger one's face.
fn shells(name: &str, x: &str) -> String {
    budget(200_000_000, || {
        let mut model = Model::default();
        let outer = match crate::build::block(&mut model, [q("40"), q("40"), q("40")], &Pose::identity())
        {
            Ok(body) => body,
            Err(error) => return row(name, error.code, "setup", "setup"),
        };
        let corner = RPoint3::new(q(x), q("10"), q("10"));
        let edges = [
            RVector3::new(q("10"), q("0"), q("0")),
            RVector3::new(q("0"), q("10"), q("0")),
            RVector3::new(q("0"), q("0"), q("10")),
        ];
        let inner = match crate::build::block_in_frame(&mut model, &corner, &edges) {
            Ok(body) => body,
            Err(error) => return row(name, error.code, "setup", "setup"),
        };
        let outer_shell = model.lump(model.body(outer).lumps[0]).shells[0];
        let inner_shell = model.lump(model.body(inner).lumps[0]).shells[0];
        let lump = model.add_lump(Lump {
            shells: vec![outer_shell, inner_shell],
        });
        let body = model.add_body(Body {
            kind: BodyKind::Solid,
            lumps: vec![lump],
            wires: Vec::new(),
            marks: MarkLog::new(),
        });
        let mut dec = Decider::default();
        let definition = match super::definition_from_model(&model, body, name.into(), &mut dec) {
            Ok(definition) => definition,
            Err(error) => return row(name, &format!("source:{}", error.code), "setup", "setup"),
        };
        let old = old_build(definition);
        let check = check_of(&mut model, body, &mut dec);
        let measured = measured_of(&mut model, body, "0.01", &mut dec);
        row(name, &old, &check, &measured)
    })
}

fn guard(name: &str, run: impl FnOnce() -> String) -> String {
    match std::panic::catch_unwind(AssertUnwindSafe(run)) {
        Ok(line) => line,
        Err(_) => row(name, "panic", "panic", "panic"),
    }
}

#[test]
fn pair_and_shell_against_the_model_check() {
    let rows = [
        guard("plain-cube", plain),
        guard("wide-6mm", wide),
        guard("thin-web", thin),
        guard("shells-apart", || shells("shells-apart", "60")),
        guard("shells-nested", || shells("shells-nested", "10")),
        guard("shells-cross", || shells("shells-cross", "35")),
    ];
    let text = rows.join("\n") + "\n";
    eprintln!("{text}");
    let path = std::env::var("RULE_OUT").unwrap_or_else(|_| "rule-probe.json".to_owned());
    std::fs::write(&path, text).expect("the result file");
}
