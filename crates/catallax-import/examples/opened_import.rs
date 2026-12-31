//! Frozen-census observer for the tier consumer, not another admission policy.
//! Usage: opened_import SOURCE.step SHA256 NEW_CAPTURE_DIR [--retain-controls] [--work-limit=N]
//! One open query and one aggregate export query, each with the 20M default
//! allowance unless --work-limit names another. A census profile records the
//! limit it used, so no scratch edit of this file is needed to change it.
//! Observer metadata, serialization and disk I/O are outside numerical work;
//! process time is bounded.

use catallax_import::tolerant::edit::write_opened;
use std::{
    io::{self, Write},
    path::Path,
};

use catallax_import::{
    sha256_hex,
    tolerant::{
        self,
        opened::{self, OpenedStep},
    },
};
use catallax_numbers::{Decider, Refusal, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::{BodyId, BodyKind, Model, numerical::DEFAULT_WORK};
use serde_json::{Value, json};

fn error(error: &tolerant::Error) -> Value {
    match error {
        tolerant::Error::Source(error) => serde_json::to_value(error).unwrap(),
        tolerant::Error::Numerical(error) => json!({"code":error.code,"detail":error.detail}),
    }
}

fn emit(value: &Value) {
    println!("{value}");
    io::stdout().flush().unwrap();
}

/// The model that a body is in, and where. `None` where only its surfaces were read.
fn solid(
    opened: &OpenedStep,
    index: usize,
    dec: &mut Decider,
) -> Result<Option<(&Model, BodyId)>, tolerant::Error> {
    if opened.bodies()[index].is_loose() {
        return Ok(None);
    }
    if let Some(exact) = opened.exact(index) {
        return Ok(Some(exact));
    }
    let solid = opened.solid(index, dec)?;
    Ok(Some((&solid.model, solid.body)))
}

fn bodies(opened: &OpenedStep) -> Vec<Value> {
    opened.bodies().iter().enumerate().map(|(index, outcome)| {
        let source = &opened.source().bodies()[index];
        let made = solid(opened, index, &mut Decider::default());
        let counts = match &made {
            Ok(Some((model, body))) => {
                let c = model.counts(*body);
                json!({"faces":c.faces,"edges":c.edges,"vertices":c.vertices})
            }
            _ => Value::Null,
        };
        let proof = if outcome.is_loose() {
            "retained_source_surfaces"
        } else if opened.exact(index).is_some() {
            "certified"
        } else {
            "native_sampled"
        };
        json!({"body":index,"source_body":source.name(),"declared_solid":source.declared_solid(),
            "tier":outcome.tier(),"approximate":outcome.approximate(),"proof":proof,
            "checked_brep_counts":counts,"exportable":!outcome.is_loose(),
            "source_entity_inventory":if source.declaration().is_some() {Value::Null} else {json!({"faces":source.shells().iter().map(|s|s.faces.len()).sum::<usize>(),"edges":source.edges().len(),"vertices":source.vertices().len()})},
            "first_blocker":outcome.first_blocker().and_then(|stage| {
                opened.tolerant_admission().and_then(|native| native.body_failure(index))
                    .map(|failure| json!({"stage":stage,"refusal":error(&failure.error),
                        "resource_limited":failure.resource_limited(),"work_used":failure.work_used}))
            }),
            "proof_left":outcome.proof_left(),
            "checked_refusal":outcome.checked_refusal().map(error),
            "refusal":outcome.refusal().map(error)})
    }).collect()
}

fn selected_record(file: &opened::SelectedStepFile) -> Value {
    let roots: Vec<_> = file.bodies().iter().map(|body| json!({
        "body":body.source_index,"name":format!("#{}",body.source_entity),
        "parts":body.roots.len(),"entities":body.roots,
        "counts":{"faces":body.counts[0],"edges":body.counts[1],"vertices":body.counts[2]},
        "tolerance_mm":catallax_numbers::Rational::parse(&body.tolerance_mm).unwrap().to_f64_nearest(),
        "unit_factors":body.unit_factors,
    })).collect();
    json!({"bodies":file.bodies().iter().map(|body|body.source_index).collect::<Vec<_>>(),
        "kind":"selected_document","source_roots":roots,"authority":"selected_bodies",
        "selected_body_evidence":file.bodies()})
}

fn export(
    opened: &OpenedStep,
    index: usize,
    dec: &mut Decider,
) -> Result<Option<(Vec<u8>, Value)>, Refusal> {
    // Only surfaces were read, so there is no checked STEP authority. Retained input
    // bytes are separate from a body export.
    let made = solid(opened, index, dec).map_err(|error| match error {
        tolerant::Error::Numerical(refusal) => refusal,
        tolerant::Error::Source(error) => Refusal::new("observer.source", error.to_string()),
    })?;
    let Some((model, body)) = made else {
        return Ok(None);
    };
    let kind = match model.body(body).kind {
        BodyKind::Solid => "solid",
        _ => "surface",
    };
    let bytes = if opened.exact(index).is_some() {
        let mut bytes = Vec::new();
        let mut options = catallax_step::StepOptions::default();
        if opened.bodies()[index].approximate() {
            options.product_name = "catallax approximate source repair".into();
        }
        catallax_step::write_step(model, &[body], &options, dec, &mut bytes)?;
        bytes
    } else {
        write_opened(opened, index, dec)?.bytes
    };
    Ok(Some((bytes, json!({"bodies":[index],"kind":kind}))))
}

fn save_export(out: &Path, name: &str, bytes: &[u8], mut record: Value) -> Result<Value, Refusal> {
    let path = out.join(name);
    std::fs::write(&path, bytes)
        .map_err(|error| Refusal::new("observer.write", error.to_string()))?;
    let saved =
        std::fs::read(path).map_err(|error| Refusal::new("observer.reread", error.to_string()))?;
    if saved != bytes {
        return Err(Refusal::new(
            "observer.byte-identity",
            "written bytes changed",
        ));
    }
    record["file"] = json!(name);
    record["bytes"] = json!(saved.len());
    record["sha256"] = json!(sha256_hex(&saved));
    Ok(record)
}

fn run(
    bytes: &[u8],
    expected: &str,
    out: &Path,
    retain: bool,
    limit: u64,
) -> Result<Value, Box<dyn std::error::Error>> {
    let actual = sha256_hex(bytes);
    let (result, work) = with_operation_budget(limit, || {
        opened::open_step(
            bytes,
            expected,
            &StepId::new("opened-import-census").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let opened = match result {
        Ok(opened) => opened, // An optional admission refusal may retain surfaces.
        Err(refusal) => {
            return Ok(
                json!({"stage":"open","outcome":"refused","source_sha256":actual,
            "work_used":work.used,"work_exhausted":work.exhausted,"work_limit":limit,"refusal":error(&refusal)}),
            );
        }
    };
    let body_info = bodies(&opened);
    let checkpoint = json!({"stage":"open","outcome":"opened","source_sha256":actual,
        "bodies":body_info,"work_used":work.used,"work_exhausted":work.exhausted,"work_limit":limit,
        "read_work_used":opened.read_work_used(),
        "native_admission_work_used":opened.native_admission_work_used(),
        "checked_upgrade_work_used":opened.checked_upgrade_work_used(),
        "first_refusal":opened.first_refusal().map(error)});
    emit(&checkpoint);
    std::fs::write(out.join("opened.json"), serde_json::to_vec(&checkpoint)?)?;
    if retain {
        std::fs::write(out.join("source.step"), bytes)?;
        std::fs::write(
            out.join("controls.json"),
            serde_json::to_vec(&opened.saved_controls())?,
        )?;
    }
    let mut files = Vec::new();
    let mut failed_body = None;
    let (exported, export_work) = with_operation_budget(limit, || {
        let mut dec = Decider::default();
        if opened
            .bodies()
            .iter()
            .all(|body| body.tier() != opened::Tier::SurfaceBody)
        {
            let file = opened.export_step_document(&mut dec)?;
            let record = selected_record(&file);
            files.push(save_export(out, "document.step", file.bytes(), record)?);
            return Ok::<_, Refusal>(());
        }
        for index in 0..opened.bodies().len() {
            failed_body = Some(index);
            dec.charge_work(1)?;
            if let Some((bytes, record)) = export(&opened, index, &mut dec)? {
                let file = format!("body-{index}.step");
                files.push(save_export(out, &file, &bytes, record)?);
            }
        }
        failed_body = None;
        Ok::<_, Refusal>(())
    });
    let refusal = exported
        .err()
        .map(|r| json!({"code":r.code,"detail":r.detail}));
    Ok(
        json!({"stage":"export","outcome":if refusal.is_none()&&!export_work.exhausted {"complete"} else {"refused"},
        "source_sha256":actual,"open":checkpoint,"files":files,"failed_body":failed_body,"refusal":refusal,
        "work_used":export_work.used,"work_exhausted":export_work.exhausted,"work_limit":limit,
        "complete_source_body_bound_established":false}),
    )
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<_> = std::env::args_os().skip(1).collect();
    let mut limit = DEFAULT_WORK;
    let mut retain = false;
    while args.len() > 3 {
        let flag = args.pop().unwrap();
        let flag = flag.to_str().ok_or("flags must be text")?;
        if flag == "--retain-controls" && !retain {
            retain = true;
        } else if let Some(value) = flag.strip_prefix("--work-limit=") {
            limit = value
                .parse()
                .map_err(|_| "--work-limit takes an unsigned integer")?;
        } else {
            return Err(format!("unknown flag {flag}").into());
        }
    }
    if args.len() != 3 {
        return Err(
            "expected SOURCE.step SHA256 NEW_CAPTURE_DIR [--retain-controls] [--work-limit=N]"
                .into(),
        );
    }
    let expected = args[1].to_str().ok_or("SHA-256 must be text")?;
    if expected.len() != 64 || !expected.bytes().all(|c| c.is_ascii_hexdigit()) {
        return Err("expected SHA-256".into());
    }
    let bytes = std::fs::read(&args[0])?;
    let out = Path::new(&args[2]);
    std::fs::create_dir(out)?;
    let response = run(&bytes, expected, out, retain, limit)?;
    std::fs::write(out.join("response.json"), serde_json::to_vec(&response)?)?;
    emit(
        &json!({"stage":response["stage"],"outcome":response["outcome"],"source_sha256":response["source_sha256"]}),
    );
    Ok(())
}
