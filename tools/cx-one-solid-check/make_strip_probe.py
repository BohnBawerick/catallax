"""Turn a checkout's guard_probe into a probe that says where a drawing is open."""
from pathlib import Path

folder = Path("crates/catallax-features/examples")
text = (folder / "guard_probe.rs").read_text()
text = text[: text.index("fn main() {")]
for old, new in (
    ("    left_out: bool,\n}", "    left_out: bool,\n    omitted: Vec<String>,\n}"),
    ("left_out: !mesh.omitted.is_empty(),",
     'left_out: !mesh.omitted.is_empty(),\n        omitted: mesh.omitted.iter().take(8).map(|o| format!("{o:?}").chars().take(300).collect()).collect(),'),
):
    assert text.count(old) == 1, old
    text = text.replace(old, new)
tail = """
fn detail(mesh: &Result<Drawn, String>) -> Value {
    let mesh = match mesh {
        Ok(mesh) => mesh,
        Err(code) => return json!({"closed": "refused", "code": code}),
    };
    let (volume, _, closed) = measured(mesh);
    let mut seen = BTreeMap::new();
    let ids: Vec<usize> = mesh.at.iter().map(|p| {
        let n = seen.len();
        *seen.entry(p.map(|v| (v + 0.0).to_bits())).or_insert(n)
    }).collect();
    let mut sides = BTreeMap::<(usize, usize), u32>::new();
    for (t, _) in &mesh.triangles {
        let [a, b, c] = t.map(|i| ids[i]);
        if a != b && b != c && c != a {
            for side in [(a, b), (b, c), (c, a)] {
                *sides.entry(side).or_default() += 1;
            }
        }
    }
    let mut faces = BTreeMap::<&str, u32>::new();
    let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut samples = Vec::new();
    let mut open = 0u32;
    for (t, face) in &mesh.triangles {
        let k = t.map(|i| ids[i]);
        if k[0] == k[1] || k[1] == k[2] || k[2] == k[0] {
            continue;
        }
        for j in 0..3 {
            let (a, b) = (k[j], k[(j + 1) % 3]);
            if sides.get(&(a, b)) != Some(&1) || sides.get(&(b, a)) != Some(&1) {
                open += 1;
                *faces.entry(face.as_str()).or_default() += 1;
                for v in [t[j], t[(j + 1) % 3]] {
                    for d in 0..3 {
                        low[d] = low[d].min(mesh.at[v][d]);
                        high[d] = high[d].max(mesh.at[v][d]);
                    }
                }
                if samples.len() < 4 {
                    samples.push(json!({"face": face, "from": mesh.at[t[j]], "to": mesh.at[t[(j + 1) % 3]],
                        "uses": sides.get(&(a, b)), "back": sides.get(&(b, a))}));
                }
            }
        }
    }
    let mut out = json!({"closed": if closed { "closed" } else { "open" }, "triangles": mesh.triangles.len(),
        "volume": volume, "open_sides": open, "left_out": mesh.omitted});
    if open > 0 {
        out["faces"] = json!(faces);
        out["low"] = json!(low);
        out["high"] = json!(high);
        out["samples"] = json!(samples);
    }
    out
}

fn reread(bytes: &[u8], chords: &[Rational]) -> Value {
    let (opened, _) = match open(bytes) {
        Ok(found) => found,
        Err(code) => return refused(&code),
    };
    let mut out = Map::new();
    for chord in chords {
        let found: Vec<Value> = bodies(&opened).iter().filter(|b| b.solid)
            .map(|b| detail(&draw(&b.view, chord))).collect();
        out.insert(chord.to_f64_nearest().to_string(), found.into());
    }
    Value::Object(out)
}

fn made(name: &str, steps: &[Value], saves: &Path, chords: &[Rational]) -> Value {
    let last = steps.last().expect("a step")["id"].clone();
    let text = json!({"format": catallax_recipe::FORMAT_V6, "name": "part", "steps": steps, "result": last});
    let recipe = match Recipe::parse(&text.to_string()) {
        Ok(recipe) => recipe,
        Err(error) => return refused(&format!("recipe: {error}")),
    };
    let (built, _) = with_operation_budget(STEP, || {
        catallax_features::evaluate_incremental_outcome(&recipe, None, &ImportFiles::new(), &mut Decider::default())
    });
    match &built {
        Ok(EvaluationOutcome::Numerical(done)) => {
            let mut drawn_as_built = Map::new();
            for chord in chords {
                drawn_as_built.insert(chord.to_f64_nearest().to_string(), detail(&draw(&BodyView::Numerical(done.body()), chord)));
            }
            let mut out = json!({"built": drawn_as_built});
            match with_operation_budget(LOOK, || write_fitted(done.body(), None, &mut Decider::default())).0 {
                Ok(file) => {
                    let path = saves.join(format!("{name}.step"));
                    std::fs::write(&path, &file.bytes).expect("the saved file");
                    out["file"] = path.display().to_string().into();
                    out["reopened"] = reread(&file.bytes, chords);
                }
                Err(error) => out["save"] = error.code.into(),
            }
            out
        }
        Ok(_) => refused("another-outcome"),
        Err(catallax_features::BuildError::Geometry { refusal, .. }) => refused(refusal.code),
        Err(catallax_features::BuildError::Recipe(_)) => refused("recipe"),
    }
}

fn main() {
    let path = std::env::args().nth(1).expect("a job file");
    let job: Value = serde_json::from_slice(&std::fs::read(path).expect("the job")).expect("JSON");
    let saves = PathBuf::from(job["saves"].as_str().unwrap_or("."));
    let chords: Vec<Rational> = job["chords"].as_array().expect("chords").iter()
        .map(|c| Rational::parse(c.as_str().expect("a chord")).expect("a number")).collect();
    let say = |name: &str, found: &Value| println!("{}", json!({"step": name, "answer": found}));
    for (name, steps) in job["recipes"].as_object().into_iter().flatten() {
        say(name, &run(|| made(name, steps.as_array().expect("steps"), &saves, &chords)));
    }
    for (name, file) in job["files"].as_object().into_iter().flatten() {
        let bytes = std::fs::read(file.as_str().expect("a path")).expect("the file");
        say(name, &run(|| reread(&bytes, &chords)));
    }
}
"""
(folder / "strip_probe.rs").write_text("#![allow(dead_code, unused_imports)]\n" + text + tail)
print("strip_probe written")
