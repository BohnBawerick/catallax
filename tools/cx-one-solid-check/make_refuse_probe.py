"""Turn a checkout's guard_probe into a probe that reports what a refused move says."""
from pathlib import Path

folder = Path("crates/catallax-features/examples")
text = (folder / "guard_probe.rs").read_text()
text = text[: text.index("fn main() {")]
tail = """
fn try_move(solid: &DirectSolid, face: &str, by: &Rational) -> Value {
    let edit = Edit::OffsetFace { face: face.to_owned(), distance_mm: by.clone() };
    let start = std::time::Instant::now();
    let (done, _) = with_operation_budget(STEP, || {
        solid.clone().apply(edit, Default::default(), Default::default(), &mut Decider::default())
    });
    let seconds = start.elapsed().as_secs_f64();
    match done {
        Ok(_) => json!({"is": "moved", "seconds": seconds}),
        Err(catallax_import::numerical::ImportError::Numerical(r)) => {
            json!({"is": "refused", "code": r.code, "detail": r.detail, "seconds": seconds})
        }
        Err(_) => json!({"is": "refused", "code": "step.source", "seconds": seconds}),
    }
}

/// The distance a refusal offers, as text.
fn offered(answer: &Value) -> Option<String> {
    let detail = answer["detail"].as_str()?;
    let after = detail.split("; it can move ").nth(1)?;
    let after = after.split(" by ").nth(1)?;
    Some(after.split(" mm").next()?.to_owned())
}

fn main() {
    let path = std::env::args().nth(1).expect("a job file");
    let job: Value = serde_json::from_slice(&std::fs::read(path).expect("the job")).expect("JSON");
    let bytes = std::fs::read(job["file"].as_str().expect("file")).expect("the part");
    let opened = match open(&bytes) {
        Ok((opened, _)) => Arc::new(opened),
        Err(code) => return println!("{}", json!({"open": code})),
    };
    let mut solids: BTreeMap<usize, Option<DirectSolid>> = BTreeMap::new();
    let solid_of = |body: usize| {
        with_operation_budget(STEP, || DirectSolid::from_opened(opened.clone(), body, &mut Decider::default())).0.ok()
    };
    let mut cases: Vec<(usize, String, String)> = job["cases"].as_array().into_iter().flatten()
        .map(|c| (c["body"].as_u64().unwrap_or(0) as usize, c["face"].as_str().unwrap_or_default().to_owned(),
            c["by"].as_str().unwrap_or("0").to_owned()))
        .collect();
    if let Some(shares) = job["grid"].as_array() {
        if let Some(solid) = solid_of(0) {
            let chord = Rational::parse("0.5").expect("a number");
            let mut low = [f64::INFINITY; 3];
            let mut high = [f64::NEG_INFINITY; 3];
            for body in bodies(&opened).iter().filter(|b| b.solid) {
                if let Ok(mesh) = draw(&body.view, &chord) {
                    for p in &mesh.at {
                        for i in 0..3 {
                            low[i] = low[i].min(p[i]);
                            high[i] = high[i].max(p[i]);
                        }
                    }
                }
            }
            let size = length(sub(high, low));
            let size = if size.is_finite() && size > 0.0 { size } else { 100.0 };
            let mut names: Vec<String> = solid.faces().iter()
                .filter(|f| format!("{:?}", f.surface).starts_with("Plane"))
                .map(|f| f.name.clone()).collect();
            names.sort();
            for name in names.into_iter().take(3) {
                for share in shares {
                    let by = size * share.as_f64().expect("a share");
                    cases.push((0, name.clone(), format!("{by:.3}")));
                }
            }
        }
    }
    for (body, face, by) in cases {
        let solid = solids.entry(body).or_insert_with(|| solid_of(body));
        let Some(solid) = solid else {
            println!("{}", json!({"body": body, "face": face, "by": by, "answer": {"is": "refused", "code": "no-solid"}}));
            continue;
        };
        let asked = Rational::parse(&by).expect("a number");
        let answer = catch_unwind(AssertUnwindSafe(|| try_move(solid, &face, &asked)))
            .unwrap_or_else(|_| json!({"is": "refused", "code": "crash"}));
        let mut row = json!({"body": body, "face": face, "by": by, "answer": answer});
        if let Some(far) = offered(&row["answer"]) {
            let signed = if by.starts_with('-') { format!("-{far}") } else { far.clone() };
            row["offered"] = far.into();
            row["offer"] = try_move(solid, &face, &Rational::parse(&signed).expect("a number"));
        }
        println!("{}", row);
    }
}
"""
(folder / "refuse_probe.rs").write_text("#![allow(dead_code, unused_imports)]\n" + text + tail)
print("refuse_probe written")
