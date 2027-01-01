//! Small adapter for the kernel-site comparison. It times opening a file,
//! measures a recipe's volume enclosure, and reads sections and hidden-line
//! views. It is an example, not part of any application or test path.
//!
//! Usage:
//!   site_probe open FILE OUT_DIR [--timing-only]
//!   site_probe build REQUEST.json OUT_DIR
//!   site_probe views REQUEST.json OUT_DIR

use catallax_app::body_step;
use catallax_app::queries::{SectionPlane, section_curves};
use catallax_app::views::{DrawingCurve, Visibility, hidden_line_view, stroke_drawing};
use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
    model_body::ModelBody,
};
use catallax_iges::{IgesOptions, write_iges};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_import::{build_file, read_iges, sha256_hex};
use catallax_measure::{Accuracy, volume_area_centroid};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{RPoint3, RVector3};
use catallax_step::{StepOptions, write_step};
use catallax_topology::Model;
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

fn rational(text: &str) -> Rational {
    Rational::parse(text).expect("rational")
}

fn rational_of(value: &Value) -> Rational {
    match value {
        Value::String(text) => rational(text),
        Value::Number(number) => rational(&number.to_string()),
        other => panic!("not a number: {other}"),
    }
}

fn point(value: &Value) -> RPoint3 {
    let a = value.as_array().expect("point");
    RPoint3::new(rational_of(&a[0]), rational_of(&a[1]), rational_of(&a[2]))
}

fn vector(value: &Value) -> RVector3 {
    let a = value.as_array().expect("vector");
    RVector3::new(rational_of(&a[0]), rational_of(&a[1]), rational_of(&a[2]))
}

fn f64_text(value: &Rational) -> f64 {
    value.to_f64_nearest()
}

fn curve_length(curve: &DrawingCurve, direction: Option<&[f64; 3]>) -> Result<f64, String> {
    match curve {
        DrawingCurve::Line { a, b } => {
            let mut v = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            if let Some(dir) = direction {
                let norm = dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2];
                let dot = (v[0] * dir[0] + v[1] * dir[1] + v[2] * dir[2]) / norm;
                v = [
                    v[0] - dot * dir[0],
                    v[1] - dot * dir[1],
                    v[2] - dot * dir[2],
                ];
            }
            Ok((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt())
        }
        DrawingCurve::Arc {
            radius,
            start_deg,
            end_deg,
            ..
        } => Ok(radius * (end_deg - start_deg).abs().to_radians()),
        DrawingCurve::Circle { radius, .. } => Ok(std::f64::consts::TAU * radius),
        DrawingCurve::Nurbs { .. } => Err("NURBS drawing curve".into()),
    }
}

fn measure_exact(model: &Model, body: catallax_topology::BodyId) -> Result<Value, String> {
    let (answer, _) = with_operation_budget(u64::MAX, || {
        let mut dec = Decider::default();
        volume_area_centroid(model, body, &Accuracy::default(), &mut dec)
    });
    let props = answer.map_err(|error| error.to_string())?.value;
    Ok(json!({
        "volume_lo": f64_text(&props.volume.lo),
        "volume_hi": f64_text(&props.volume.hi),
        "volume": (f64_text(&props.volume.lo) + f64_text(&props.volume.hi)) / 2.0,
        "volume_error": (f64_text(&props.volume.hi) - f64_text(&props.volume.lo)) / 2.0,
        "area_lo": f64_text(&props.area.lo),
        "area_hi": f64_text(&props.area.hi),
    }))
}

fn open_command(args: &[String]) -> Result<Value, String> {
    let file = args.first().ok_or("open needs FILE")?;
    let out = args.get(1).ok_or("open needs OUT_DIR")?;
    let timing_only = args.iter().any(|a| a == "--timing-only");
    let path = Path::new(file);
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let out_path = Path::new(out);
    if !timing_only {
        fs::create_dir_all(out_path).map_err(|e| e.to_string())?;
    }
    if ext == "igs" || ext == "iges" {
        let started = Instant::now();
        let (built, _) = with_operation_budget(
            u64::MAX,
            || -> Result<(Model, catallax_topology::BodyId), String> {
                let parsed = read_iges(&bytes).map_err(|e| format!("{e:?}"))?;
                let mut model = Model::new();
                let bodies = build_file(&mut model, &parsed, None).map_err(|e| format!("{e:?}"))?;
                let body = *bodies.first().ok_or("no solid")?;
                Ok((model, body))
            },
        );
        let open_ms = started.elapsed().as_secs_f64() * 1000.0;
        let (model, body) = built?;
        if timing_only {
            return Ok(
                json!({"kind": "iges", "input": file, "open_ms": open_ms, "outcome": "opened"}),
            );
        }
        let measured = measure_exact(&model, body)?;
        let mut step_bytes = Vec::new();
        let mut step_dec = Decider::default();
        write_step(
            &model,
            &[body],
            &StepOptions::default(),
            &mut step_dec,
            &mut step_bytes,
        )
        .map_err(|e| e.to_string())?;
        fs::write(out_path.join("opened.step"), &step_bytes).map_err(|e| e.to_string())?;
        let mut record = json!({
            "kind": "iges", "input": file, "open_ms": open_ms, "outcome": "opened",
            "bodies": 1, "solids": 1, "step": "opened.step",
        });
        for (k, v) in measured.as_object().unwrap() {
            record[k] = v.clone();
        }
        return Ok(record);
    }
    let sha = sha256_hex(&bytes);
    let started = Instant::now();
    let (opened, _) = with_operation_budget(u64::MAX, || {
        open_step(
            &bytes,
            &sha,
            &StepId::new("site-open").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let open_ms = started.elapsed().as_secs_f64() * 1000.0;
    let opened = match opened {
        Ok(opened) => opened,
        Err(error) => {
            return Ok(json!({
                "kind": "step", "input": file, "open_ms": open_ms,
                "outcome": "refused", "error": format!("{error:?}"),
            }));
        }
    };
    if timing_only {
        return Ok(json!({
            "kind": "step", "input": file, "open_ms": open_ms,
            "outcome": "opened", "bodies": opened.bodies().len(),
        }));
    }
    let mut volume = 0.0;
    let mut error = 0.0;
    let mut measured_ok = true;
    let mut per_body = Vec::new();
    for index in 0..opened.bodies().len() {
        let weight = with_operation_budget(u64::MAX, || {
            weigh_opened(&opened, index, 1e-9, &mut Decider::default())
        })
        .0;
        match weight {
            Ok((weight, _)) => {
                volume += weight.volume.value;
                error += weight.volume.error.abs();
                per_body.push(json!({"value": weight.volume.value, "error": weight.volume.error}));
            }
            Err(error) => {
                measured_ok = false;
                per_body.push(json!({"error": format!("{error:?}")}));
            }
        }
    }
    let mut record = json!({
        "kind": "step", "input": file, "open_ms": open_ms,
        "outcome": "opened", "bodies": opened.bodies().len(),
        "volume": if measured_ok { Some(volume) } else { None },
        "volume_error": if measured_ok { Some(error) } else { None },
        "per_body": per_body,
    });
    if let Ok(document) = opened.export_step_document(&mut Decider::default()) {
        fs::write(out_path.join("opened.step"), document.bytes()).map_err(|e| e.to_string())?;
        record["step"] = json!("opened.step");
    }
    Ok(record)
}

fn parse_recipe(value: &Value) -> Result<Recipe, String> {
    Recipe::parse(&serde_json::to_string(value).map_err(|e| e.to_string())?)
        .map_err(|e| format!("{e:?}"))
}

fn request_files(request: &Value) -> ImportFiles<'_> {
    let mut files = BTreeMap::new();
    if let Some(map) = request.get("files").and_then(|v| v.as_object()) {
        for (sha, value) in map {
            if let Some(text) = value.as_str() {
                files.insert(sha.clone(), text.as_bytes());
            }
        }
    }
    files
}

fn open_request_files(files: &ImportFiles<'_>) -> Result<OpenedFiles, String> {
    let mut opened = OpenedFiles::new();
    for (sha, bytes) in files.iter() {
        let step = StepId::new("part").map_err(|e| format!("{e:?}"))?;
        let (answer, _) = with_operation_budget(u64::MAX, || {
            open_step(
                bytes,
                sha,
                &step,
                Default::default(),
                &mut Decider::default(),
            )
        });
        opened.insert(
            sha.clone(),
            Arc::new(answer.map_err(|error| format!("{error:?}"))?),
        );
    }
    Ok(opened)
}

fn drawing_curve_json(curve: &DrawingCurve) -> Value {
    match curve {
        DrawingCurve::Line { a, b } => json!({"kind": "line", "a": a, "b": b}),
        DrawingCurve::Arc {
            center,
            normal,
            x_axis,
            radius,
            start_deg,
            end_deg,
        } => json!({
            "kind": "arc", "center": center, "normal": normal, "x_axis": x_axis,
            "radius": radius, "start_deg": start_deg, "end_deg": end_deg,
        }),
        DrawingCurve::Circle {
            center,
            normal,
            radius,
        } => json!({"kind": "circle", "center": center, "normal": normal, "radius": radius}),
        DrawingCurve::Nurbs {
            degree,
            knots,
            points,
            weights,
        } => json!({
            "kind": "nurbs", "degree": degree, "knots": knots,
            "points": points, "weights": weights,
        }),
    }
}

fn measure_body(body: &ModelBody) -> Result<Value, String> {
    if let (Some(model), Some(body)) = (body.model(), body.body()) {
        return measure_exact(model, body);
    }
    if let Some(opened) = body.opened() {
        let mut volume = 0.0;
        let mut error = 0.0;
        for index in 0..opened.bodies().len() {
            let (weight, _) = with_operation_budget(u64::MAX, || {
                weigh_opened(opened, index, 1e-9, &mut Decider::default())
            });
            let (weight, _) = weight.map_err(|error| format!("{error:?}"))?;
            volume += weight.volume.value;
            error += weight.volume.error.abs();
        }
        return Ok(json!({
            "volume": volume,
            "volume_error": error,
        }));
    }
    Err("no model in body".into())
}

fn build_command(args: &[String]) -> Result<Value, String> {
    let request_file = args.first().ok_or("build needs REQUEST.json")?;
    let out = args.get(1).ok_or("build needs OUT_DIR")?;
    let request: Value =
        serde_json::from_slice(&fs::read(request_file).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let recipe = parse_recipe(&request["recipe"])?;
    let files = request_files(&request);
    let opened = match open_request_files(&files) {
        Ok(opened) => opened,
        Err(error) => {
            return Ok(json!({"outcome": "refused", "error": error}));
        }
    };
    let started = Instant::now();
    let (built, work) = with_operation_budget(u64::MAX, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
    });
    let build_ms = started.elapsed().as_secs_f64() * 1000.0;
    let mut record = json!({
        "outcome": "built",
        "build_ms": build_ms,
        "work": work.used,
    });
    let built = match built {
        Ok(built) => built,
        Err(error) => {
            record["outcome"] = json!("refused");
            record["error"] = json!(format!("{error:?}"));
            return Ok(record);
        }
    };
    let EvaluationOutcome::Model(body) = built;
    let out_path = Path::new(out);
    fs::create_dir_all(out_path).map_err(|e| e.to_string())?;
    let want_measure = request["measure"].as_bool().unwrap_or(true);
    let want_step = request["step"].as_bool().unwrap_or(true);
    let want_iges = request["iges"].as_bool().unwrap_or(true);
    if want_measure {
        let measure_start = Instant::now();
        match measure_body(&body) {
            Ok(measured) => {
                for (k, v) in measured.as_object().unwrap() {
                    record[k] = v.clone();
                }
            }
            Err(error) => {
                record["measurement_error"] = json!(error);
            }
        }
        record["measure_ms"] = json!(measure_start.elapsed().as_secs_f64() * 1000.0);
    }
    if want_step {
        let step_start = Instant::now();
        match body_step(&body, &mut Decider::default()) {
            Ok(step_bytes) => {
                fs::write(out_path.join("part.step"), &step_bytes).map_err(|e| e.to_string())?;
                record["step"] = json!("part.step");
            }
            Err(error) => {
                record["step_error"] = json!(format!("{error:?}"));
            }
        }
        record["step_ms"] = json!(step_start.elapsed().as_secs_f64() * 1000.0);
    }
    if want_iges {
        let iges_start = Instant::now();
        if let (Some(model), Some(result)) = (body.model(), body.body()) {
            let mut dec = Decider::default();
            let mut iges_bytes = Vec::new();
            match write_iges(
                model,
                &[result],
                &IgesOptions::default(),
                &mut dec,
                &mut iges_bytes,
            ) {
                Ok(_) => {
                    fs::write(out_path.join("part.igs"), &iges_bytes).map_err(|e| e.to_string())?;
                    record["iges"] = json!("part.igs");
                }
                Err(error) => {
                    record["iges_error"] = json!(format!("{error:?}"));
                }
            }
        } else {
            record["iges_error"] = json!("a file-held body cannot be written as IGES");
        }
        record["iges_ms"] = json!(iges_start.elapsed().as_secs_f64() * 1000.0);
    }
    if let Some(edited) = request.get("edited_recipe") {
        let edited_recipe = parse_recipe(edited)?;
        let edit_start = Instant::now();
        let (edit_built, edit_work) = with_operation_budget(u64::MAX, || {
            evaluate_outcome_with_opened(
                &edited_recipe,
                None,
                &files,
                &opened,
                &mut Decider::default(),
            )
        });
        record["edit_build_ms"] = json!(edit_start.elapsed().as_secs_f64() * 1000.0);
        record["edit_work"] = json!(edit_work.used);
        record["edit_outcome"] = match edit_built {
            Ok(_) => json!("built"),
            Err(error) => json!(format!("{error:?}")),
        };
    }
    Ok(record)
}

fn views_command(args: &[String]) -> Result<Value, String> {
    let request_file = args.first().ok_or("views needs REQUEST.json")?;
    let _out = args.get(1);
    let request: Value =
        serde_json::from_slice(&fs::read(request_file).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let recipe = parse_recipe(&request["recipe"])?;
    let files = request_files(&request);
    let opened = match open_request_files(&files) {
        Ok(opened) => opened,
        Err(error) => {
            return Ok(json!({"outcome": "refused", "error": error}));
        }
    };
    let (built, _) = with_operation_budget(u64::MAX, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
    });
    let built = match built {
        Ok(built) => built,
        Err(error) => {
            return Ok(json!({"outcome": "refused", "error": format!("{error:?}")}));
        }
    };
    let EvaluationOutcome::Model(body) = built;
    let solids = match body.solids(&mut Decider::default()) {
        Ok(solids) => solids,
        Err(error) => {
            return Ok(json!({"outcome": "refused", "error": format!("{error:?}")}));
        }
    };
    let (model, body_id) = match solids.first() {
        Some(&(model, body_id)) => (model, body_id),
        None => return Ok(json!({"outcome": "refused", "error": "no solid"})),
    };
    let mut sections = Vec::new();
    if let Some(list) = request["sections"].as_array() {
        for plane_json in list {
            let plane = SectionPlane {
                origin: point(&plane_json["origin"]),
                normal: vector(&plane_json["normal"]),
            };
            let result = with_operation_budget(u64::MAX, || {
                section_curves(model, body_id, &plane, &mut Decider::default())
            })
            .0;
            match result {
                Ok(answer) => {
                    let mut total = 0.0;
                    let mut count = 0usize;
                    let mut error = None;
                    for arc in &answer.value.curves {
                        let drawn = catallax_app::views::drawing_curve(
                            &answer.value.model,
                            arc.curve,
                            arc.start,
                            arc.end,
                            &mut Decider::default(),
                        );
                        match drawn {
                            Ok(drawn) => match curve_length(&drawn.value.curve, None) {
                                Ok(length) => {
                                    total += length;
                                    count += 1;
                                }
                                Err(reason) => error = Some(reason),
                            },
                            Err(refusal) => error = Some(format!("{refusal:?}")),
                        }
                    }
                    sections.push(json!({
                        "length": total, "curves": count, "error": error,
                    }));
                }
                Err(refusal) => {
                    sections.push(json!({"refused": format!("{refusal:?}")}));
                }
            }
        }
    }
    let mut views = Vec::new();
    if let Some(list) = request["views"].as_array() {
        for view_json in list {
            let direction = vector(&view_json["direction"]);
            let dirf = [
                direction.x.to_f64_nearest(),
                direction.y.to_f64_nearest(),
                direction.z.to_f64_nearest(),
            ];
            let result = with_operation_budget(u64::MAX, || {
                let mut dec = Decider::default();
                hidden_line_view(model, body_id, &direction, &mut dec)
            })
            .0;
            match result {
                Ok(answer) => {
                    let view = &answer.value;
                    let (mut visible, mut hidden, mut uncertain) = (0.0, 0.0, 0.0);
                    let (mut visible_n, mut hidden_n, mut uncertain_n) = (0usize, 0usize, 0usize);
                    let mut error = None;
                    let mut strokes = Vec::with_capacity(view.strokes.len());
                    for stroke in &view.strokes {
                        let visibility = match stroke.visibility {
                            Visibility::Visible => "visible",
                            Visibility::Hidden => "hidden",
                            Visibility::Uncertain => "uncertain",
                        };
                        match stroke_drawing(view, stroke, &mut Decider::default()) {
                            Ok(drawn) => {
                                strokes.push(json!({
                                    "visibility": visibility, "smooth": stroke.smooth,
                                    "seam": stroke.seam, "curve": drawing_curve_json(&drawn.value.curve),
                                }));
                                if stroke.smooth {
                                    continue;
                                }
                                let length = match curve_length(&drawn.value.curve, Some(&dirf)) {
                                    Ok(length) => length,
                                    Err(reason) => {
                                        error = Some(reason);
                                        continue;
                                    }
                                };
                                match stroke.visibility {
                                    Visibility::Visible => {
                                        visible += length;
                                        visible_n += 1;
                                    }
                                    Visibility::Hidden => {
                                        hidden += length;
                                        hidden_n += 1;
                                    }
                                    Visibility::Uncertain => {
                                        uncertain += length;
                                        uncertain_n += 1;
                                    }
                                }
                            }
                            Err(refusal) => {
                                let reason = format!("{refusal:?}");
                                error = Some(reason.clone());
                                strokes.push(json!({
                                    "visibility": visibility, "smooth": stroke.smooth,
                                    "seam": stroke.seam, "error": reason,
                                }));
                            }
                        }
                    }
                    views.push(json!({
                        "visible": visible, "hidden": hidden, "uncertain": uncertain,
                        "visible_strokes": visible_n, "hidden_strokes": hidden_n,
                        "uncertain_strokes": uncertain_n, "strokes": strokes,
                        "unsupported": view.unsupported.len(), "error": error,
                    }));
                }
                Err(refusal) => views.push(json!({"refused": format!("{refusal:?}")})),
            }
        }
    }
    Ok(json!({"outcome": "built", "sections": sections, "views": views}))
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let command = args.first().map(String::as_str).unwrap_or("");
    let rest = if args.len() > 1 { &args[1..] } else { &[] };
    let result = match command {
        "open" => open_command(rest),
        "build" => build_command(rest),
        "views" => views_command(rest),
        _ => Err("usage: site_probe open|build|views ...".into()),
    };
    match result {
        Ok(value) => println!("{}", value),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
}
