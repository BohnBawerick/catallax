//! Runs the steps of one part and writes what came of each, for the check in
//! `tools/guard`. Every step goes the way the app sends it.
//!
//! Usage: guard_probe JOB.json
//!
//! The job names one STEP file and either the steps to run (`steps`) or
//! `pick`, which proposes steps from the part's own faces.
use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::direct::{DirectSolid, Edit};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{EditSolid, weigh_opened, write_fitted, write_opened};
use catallax_import::tolerant::opened::{OpenedStep, Tier, open_step};
use catallax_measure::weigh::{WITHIN, weigh_body};
use catallax_mesh::preview::{PreviewMesh, PreviewOptions};
use catallax_numbers::{Decider, Rational, current_operation_work, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_topology::{BodyId, Model, numerical::Admission};
use serde_json::{Map, Value, json};
use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// What opening a file, and each step on it, may spend.
const STEP: u64 = 20_000_000;
/// What drawing, measuring and writing a result may spend.
const LOOK: u64 = 100_000_000;

/// One body as the screen and the file see it.
struct Body<'a> {
    form: Form<'a>,
    solid: bool,
}

enum Form<'a> {
    Exact(&'a Model, BodyId),
    /// As a direct edit builds one.
    Fitted(&'a Admission),
    /// Within a tolerance: the opened file it is a body of, and its place there.
    Opened(&'a OpenedStep, usize),
}

fn form(opened: &OpenedStep, index: usize) -> Form<'_> {
    match opened.exact(index) {
        Some((model, body)) => Form::Exact(model, body),
        None => Form::Opened(opened, index),
    }
}

fn bodies(opened: &OpenedStep) -> Vec<Body<'_>> {
    (0..opened.bodies().len())
        .map(|i| {
            let body = &opened.bodies()[i];
            Body {
                form: form(opened, i),
                solid: !body.is_loose() && body.tier() != Tier::SurfaceBody,
            }
        })
        .collect()
}

struct Drawn {
    at: Vec<[f64; 3]>,
    triangles: Vec<([usize; 3], String)>,
    left_out: bool,
}

fn drawn<F: std::fmt::Debug, E: std::fmt::Debug>(
    mesh: PreviewMesh<F, E>,
    name: impl Fn(&F) -> String,
) -> Drawn {
    Drawn {
        left_out: !mesh.omitted.is_empty(),
        triangles: mesh
            .triangles
            .iter()
            .map(|t| (t.vertices, name(&t.face)))
            .collect(),
        at: mesh.positions,
    }
}

fn draw(form: &Form<'_>, chord: &Rational) -> Result<Drawn, String> {
    let options = PreviewOptions {
        chord_tolerance: chord.clone(),
        angular_deviation: None,
        max_vertices: 1_000_000,
    };
    let dec = &mut Decider::default();
    with_operation_budget(LOOK, || match form {
        Form::Exact(model, body) => catallax_mesh::preview_body(model, *body, &options, dec)
            .map(|m| drawn(m, |f| format!("{f:?}"))),
        Form::Fitted(body) => {
            let (model, body) = body.solid();
            catallax_mesh::preview_body(model, body, &options, dec)
                .map(|m| drawn(m, |f| format!("{f:?}")))
        }
        Form::Opened(opened, index) => {
            let solid = opened.solid(*index, dec)?;
            catallax_mesh::preview_body(&solid.model, solid.body, &options, dec)
                .map(|m| drawn(m.named(solid), String::clone))
        }
    })
    .0
    .map_err(|e| e.code.to_owned())
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn length(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Volume inside, area, and whether every side of a triangle has its one
/// other side, with points at the same place taken as one.
fn measured(mesh: &Drawn) -> (f64, f64, bool) {
    let mut seen = BTreeMap::new();
    let ids: Vec<usize> = mesh
        .at
        .iter()
        .map(|p| {
            let n = seen.len();
            *seen.entry(p.map(|v| (v + 0.0).to_bits())).or_insert(n)
        })
        .collect();
    let origin = mesh.at.first().copied().unwrap_or_default();
    let (mut volume, mut area) = (0.0, 0.0);
    let mut sides = BTreeMap::<(usize, usize), u32>::new();
    for (t, _) in &mesh.triangles {
        let [a, b, c] = t.map(|i| sub(mesh.at[i], origin));
        volume += dot(a, cross(b, c)) / 6.0;
        area += length(cross(sub(b, a), sub(c, a))) / 2.0;
        let [a, b, c] = t.map(|i| ids[i]);
        if a != b && b != c && c != a {
            for side in [(a, b), (b, c), (c, a)] {
                *sides.entry(side).or_default() += 1;
            }
        }
    }
    let closed = !mesh.left_out
        && !sides.is_empty()
        && sides
            .iter()
            .all(|(&(a, b), &n)| n == 1 && sides.get(&(b, a)) == Some(&1));
    (volume, area, closed)
}

/// What a set of bodies is: exact or approximate, how many solids, their
/// volume with what that figure can be off by, and whether they draw closed.
struct Answer {
    exact: bool,
    solids: usize,
    others: usize,
    volume: Option<f64>,
    within: f64,
    closed: &'static str,
    /// The surface of the drawing.
    area: f64,
}

/// How far a solid's surfaces may move, in millimetres, when they are read from
/// the rounded numbers of a file as an exact solid.
const FITTED: f64 = 1e-6;

fn answer(bodies: &[Body<'_>], chord: &Rational) -> Answer {
    let chord_mm = chord.to_f64_nearest();
    let mut all = Answer {
        exact: true,
        solids: 0,
        others: 0,
        volume: Some(0.0),
        within: 0.0,
        closed: "closed",
        area: 0.0,
    };
    for body in bodies {
        if !body.solid {
            all.others += 1;
            continue;
        }
        all.solids += 1;
        let mesh = draw(&body.form, chord);
        let seen = mesh.as_ref().ok().map(measured);
        all.area += seen.map_or(0.0, |s| s.1);
        match (&mesh, seen) {
            (Err(_), _) => all.closed = "refused",
            (_, Some((_, _, false))) if all.closed == "closed" => all.closed = "open",
            _ => {}
        }
        // An exact body states its own volume, and any other weighs what the app
        // shows for it. The drawing is no measure of the solid: one with a face left
        // out encloses anything. But where it is closed it has to enclose that much,
        // as nearly as it is drawn.
        let (volume, within) = match &body.form {
            Form::Exact(model, body) => {
                let dec = &mut Decider::default();
                let found = with_operation_budget(LOOK, || {
                    catallax_measure::volume(model, *body, &Default::default(), dec)
                })
                .0
                .ok()
                .map(|a| [a.value.lo.to_f64_nearest(), a.value.hi.to_f64_nearest()]);
                (
                    found.map(|[lo, hi]| 0.5 * (lo + hi)),
                    found.map_or(0.0, |[lo, hi]| hi - lo),
                )
            }
            form => {
                all.exact = false;
                let dec = &mut Decider::default();
                let stored = match form {
                    Form::Fitted(body) => body.options().tolerance_mm.to_f64_nearest(),
                    Form::Opened(opened, index) => {
                        let solid = with_operation_budget(LOOK, || opened.solid(*index, dec)).0;
                        solid
                            .ok()
                            .and_then(|solid| solid.model.largest_tolerance(solid.body))
                            .map_or(0.0, |own| own.mm().to_f64_nearest())
                    }
                    Form::Exact(..) => unreachable!("it is above"),
                };
                let weight = with_operation_budget(LOOK, || match form {
                    Form::Opened(opened, index) => {
                        weigh_opened(opened, *index, WITHIN, dec).map(|(weight, _)| weight)
                    }
                    Form::Fitted(body) => {
                        let (model, body) = body.solid();
                        weigh_body(model, body, WITHIN, dec)
                    }
                    Form::Exact(..) => unreachable!("it is above"),
                })
                .0
                .ok()
                .map(|weight| weight.volume);
                if let (Some(weight), Some((drawn, area, true))) = (weight, seen)
                    && (drawn - weight.value).abs() > area * (stored + chord_mm) + weight.error
                    && all.closed == "closed"
                {
                    all.closed = "another volume";
                }
                (weight.map(|w| w.value), weight.map_or(0.0, |w| w.error))
            }
        };
        all.volume = all.volume.zip(volume).map(|(a, b)| a + b);
        all.within += within + 1e-9 * volume.map_or(0.0, f64::abs);
    }
    all
}

impl Answer {
    fn kind(&self) -> &'static str {
        if self.exact { "exact" } else { "approx" }
    }
    fn json(&self) -> Map<String, Value> {
        let Value::Object(map) = json!({
            "is": self.kind(), "solids": self.solids,
            "volume": self.volume, "within": self.within, "closed": self.closed,
        }) else {
            unreachable!()
        };
        map
    }
}

fn refused(code: &str) -> Value {
    json!({"is": "refused", "code": code})
}

/// The STEP files the bodies are saved as.
fn saved(bodies: &[Body<'_>]) -> Result<Vec<Vec<u8>>, String> {
    let dec = &mut Decider::default();
    bodies
        .iter()
        .filter(|b| b.solid)
        .map(|body| {
            with_operation_budget(LOOK, || match &body.form {
                Form::Exact(model, body) => {
                    let mut out = Vec::new();
                    catallax_step::write_step(model, &[*body], &Default::default(), dec, &mut out)
                        .map(|_| out)
                        .map_err(|e| e.code.to_owned())
                }
                Form::Fitted(body) => write_fitted(body, None, dec)
                    .map(|f| f.bytes)
                    .map_err(|e| e.code.to_owned()),
                Form::Opened(opened, index) => write_opened(opened, *index, dec)
                    .map(|f| f.bytes)
                    .map_err(|e| e.code.to_owned()),
            })
            .0
        })
        .collect()
}

/// Opens a file and reads its solid under one allowance, as a job on a file
/// does. The second value says whether the opening left room for that.
fn open(bytes: &[u8]) -> Result<(OpenedStep, bool), String> {
    let step = StepId::new("part").expect("an id");
    with_operation_budget(STEP, || {
        let dec = &mut Decider::default();
        let opened = open_step(bytes, &sha256_hex(bytes), &step, Default::default(), dec)
            .map_err(|_| "step.open".to_owned())?;
        // A file whose solid cannot be read for another reason says so at each
        // step. Only running out here is the opening's own answer.
        let _ = EditSolid::of_opened(&opened, &step, None, dec);
        let room = !current_operation_work().exhausted;
        Ok((opened, room))
    })
    .0
}

/// Whether every solid is exact once the proofs that opening left are asked for,
/// each under an allowance of its own.
fn exact_on_request(opened: &OpenedStep) -> bool {
    let mut opened = opened.clone();
    for i in 0..opened.bodies().len() {
        if opened.bodies()[i].proof_left() {
            let _ = with_operation_budget(STEP, || opened.prove(i, &mut Decider::default()));
        }
    }
    bodies(&opened)
        .iter()
        .filter(|body| body.solid)
        .all(|body| matches!(body.form, Form::Exact(..)))
}

/// Opens what was saved and compares it with what was saved from.
fn reopened(files: Result<Vec<Vec<u8>>, String>, before: &Answer, chord: &Rational) -> String {
    let files = match files {
        Ok(files) => files,
        Err(code) => return format!("refused:{code}"),
    };
    let opened: Result<Vec<(OpenedStep, bool)>, String> =
        files.iter().map(|bytes| open(bytes)).collect();
    let opened = match opened {
        Ok(opened) if opened.iter().all(|(_, room)| *room) => opened,
        Ok(_) => return "refused:numbers.work-limit".to_owned(),
        Err(code) => return format!("refused:{code}"),
    };
    let opened: Vec<OpenedStep> = opened.into_iter().map(|(opened, _)| opened).collect();
    let after = answer(&opened.iter().flat_map(bodies).collect::<Vec<_>>(), chord);
    if after.solids == 0 {
        return "refused:not-solid".to_owned();
    }
    if after.solids != before.solids {
        return format!("solids:{}", after.solids);
    }
    if after.closed != "closed" && before.closed == "closed" {
        return after.closed.to_owned();
    }
    let within = before.within + after.within + FITTED * after.area;
    match (before.volume, after.volume) {
        (Some(a), Some(b)) if (a - b).abs() > within => format!("volume:{b}"),
        (Some(_), None) => "refused:volume".to_owned(),
        _ if !after.exact && opened.iter().all(exact_on_request) => "request".to_owned(),
        _ => after.kind().to_owned(),
    }
}

/// The answer for a whole result, with the save and reopen of it. The saved
/// files are kept beside `keep`, for a reader outside this code to judge.
fn result(bodies: &[Body<'_>], files: Option<Vec<u8>>, chord: &Rational, keep: &Path) -> Value {
    let found = answer(bodies, chord);
    if found.solids == 0 {
        return refused("not-solid");
    }
    let mut map = found.json();
    let files = files.map_or_else(|| saved(bodies), |file| Ok(vec![file]));
    if let Ok(files) = &files {
        let names: Vec<String> = (0..files.len())
            .map(|i| format!("{}.{i}.step", keep.display()))
            .collect();
        for (name, file) in names.iter().zip(files) {
            std::fs::write(name, file).expect("the saved file");
        }
        map.insert("files".into(), names.into());
    }
    map.insert("reopen".into(), reopened(files, &found, chord).into());
    Value::Object(map)
}

struct Part {
    bytes: Vec<u8>,
    sha256: String,
    opened: Arc<OpenedStep>,
    tools: BTreeMap<String, Vec<u8>>,
    chord: Rational,
    /// What one step on the part may spend.
    work: u64,
    /// The folder saved files are written to.
    saves: PathBuf,
}

impl Part {
    /// A recipe step on the part, written as the app writes it: the import,
    /// then the step's own operations.
    fn built(&self, name: &str, steps: &[Value]) -> Value {
        let keep = &self.saves.join(name);
        let pose = json!({"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]});
        let mut all = vec![json!({"id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": self.sha256}, "pose": pose})];
        let mut files = ImportFiles::from([(self.sha256.clone(), &self.bytes[..])]);
        let mut opened = OpenedFiles::from([(self.sha256.clone(), Arc::clone(&self.opened))]);
        for step in steps {
            let mut step = step.clone();
            // A tool read from a file is named by its path in the list.
            if let Some(path) = step.pointer("/file/sha256").and_then(Value::as_str) {
                let bytes = &self.tools[path];
                let sha256 = sha256_hex(bytes);
                files.insert(sha256.clone(), &bytes[..]);
                // The app opens a tool's file before the step, as any file.
                match open(bytes) {
                    Ok((tool, true)) => opened.insert(sha256.clone(), Arc::new(tool)),
                    Ok((_, false)) => return refused("numbers.work-limit"),
                    Err(code) => return refused(&code),
                };
                step["file"]["sha256"] = sha256.into();
            }
            all.push(step);
        }
        let last = all.last().expect("the import at least")["id"].clone();
        let text = json!({"format": catallax_recipe::FORMAT_V6, "name": "part", "steps": all, "result": last});
        let recipe = match Recipe::parse(&text.to_string()) {
            Ok(recipe) => recipe,
            Err(error) => return refused(&format!("recipe: {error}")),
        };
        let (built, work) = with_operation_budget(self.work, || {
            evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
        });
        let mut found = match &built {
            Ok(EvaluationOutcome::Model(done)) if done.checkpoint().is_some() => {
                let done = done.checkpoint().expect("matched as exact").built();
                result(
                    &[Body {
                        form: Form::Exact(&done.model, done.result),
                        solid: true,
                    }],
                    None,
                    &self.chord,
                    keep,
                )
            }
            Ok(EvaluationOutcome::Model(done)) if done.admission().is_some() => result(
                &[Body {
                    form: Form::Fitted(done.admission().unwrap()),
                    solid: true,
                }],
                None,
                &self.chord,
                keep,
            ),
            Ok(EvaluationOutcome::Model(done)) => match done.opened() {
                Some(opened) => result(
                    &bodies(opened),
                    done.step_bytes().map(<[u8]>::to_vec),
                    &self.chord,
                    keep,
                ),
                None => result(
                    &[Body {
                        form: Form::Exact(
                            done.model().expect("no file holds it"),
                            done.body().expect("no file holds it"),
                        ),
                        solid: true,
                    }],
                    None,
                    &self.chord,
                    keep,
                ),
            },
            Err(catallax_features::BuildError::Geometry { refusal, .. }) => refused(refusal.code),
            Err(catallax_features::BuildError::Recipe(_)) => refused("recipe"),
        };
        found["work"] = work.used.into();
        found
    }

    /// Move face, which the app asks of the part itself.
    fn moved(&self, step: &Value) -> Value {
        let keep = &self.saves.join("move");
        let index = step["body"].as_u64().unwrap_or(0) as usize;
        let dec = &mut Decider::default();
        let (solid, _) = with_operation_budget(STEP, || {
            DirectSolid::from_opened(self.opened.clone(), index, dec)
        });
        let solid = match solid {
            Ok(solid) => solid,
            Err(error) => return refused(&code(&error)),
        };
        let edit = Edit::OffsetFace {
            face: step["face"].as_str().unwrap_or_default().to_owned(),
            distance_mm: Rational::parse(step["by"].as_str().unwrap_or("0")).expect("a number"),
        };
        let (done, work) = with_operation_budget(STEP, || {
            solid.apply(edit, Default::default(), Default::default(), dec)
        });
        let mut found = match &done {
            Ok(done) => result(
                &[Body {
                    form: match done.stated() {
                        Some(stated) => form(&stated.opened, 0),
                        None => Form::Fitted(done.admission().expect("an edited body").body()),
                    },
                    solid: true,
                }],
                // Within a tolerance the step wrote the file that the app keeps.
                done.stated().map(|stated| stated.bytes.clone()),
                &self.chord,
                keep,
            ),
            Err(error) => refused(&code(error)),
        };
        found["work"] = work.used.into();
        found
    }
}

fn code(error: &catallax_import::numerical::ImportError) -> String {
    match error {
        catallax_import::numerical::ImportError::Source(_) => "step.source".to_owned(),
        catallax_import::numerical::ImportError::Numerical(refusal) => refusal.code.to_owned(),
    }
}

/// What a first reading gives: the bodies that open as solids, those left as
/// surfaces, and the work the approximate reading of them took.
fn reading(bytes: &[u8]) -> Value {
    let step = StepId::new("part").expect("an id");
    let (opened, _) = with_operation_budget(STEP, || {
        open_step(
            bytes,
            &sha256_hex(bytes),
            &step,
            Default::default(),
            &mut Decider::default(),
        )
    });
    let Ok(opened) = opened else {
        return json!({"is": "refused", "code": "step.open", "solids": 0, "surfaces": 0, "read_work": 0});
    };
    let found = bodies(&opened);
    let solids = found.iter().filter(|b| b.solid).count();
    let exact = found.iter().all(|b| matches!(b.form, Form::Exact(..)));
    let is = match solids {
        0 => "refused",
        _ if exact => "exact",
        _ => "approx",
    };
    let work = opened.native_admission_work_used();
    json!({"is": is, "solids": solids, "surfaces": found.len() - solids, "read_work": work})
}

/// Runs one step, so that a crash is that step's answer and no other's.
fn run(step: impl FnOnce() -> Value) -> Value {
    catch_unwind(AssertUnwindSafe(step)).unwrap_or_else(|_| refused("crash"))
}

fn main() {
    let path = std::env::args().nth(1).expect("a job file");
    let job: Value = serde_json::from_slice(&std::fs::read(path).expect("the job")).expect("JSON");
    let bytes = std::fs::read(job["file"].as_str().expect("file")).expect("the part");
    let sha256 = sha256_hex(&bytes);
    let tools = job["tools"]
        .as_object()
        .into_iter()
        .flatten()
        .map(|(name, path)| {
            (
                name.clone(),
                std::fs::read(path.as_str().expect("path")).expect("the tool"),
            )
        })
        .collect();
    let say = |name: &str, found: &Value| println!("{}", json!({"step": name, "answer": found}));
    if job["read"].as_bool() == Some(true) {
        return say("open", &run(|| reading(&bytes)));
    }
    let opened = catch_unwind(|| open(&bytes));
    let (opened, room) = match opened {
        Ok(Ok((opened, room))) => (Arc::new(opened), room),
        Ok(Err(code)) => return say("open", &refused(&code)),
        Err(_) => return say("open", &refused("crash")),
    };
    let picking = job["pick"].as_bool() == Some(true);
    let chord = match job["chord"].as_str() {
        Some(chord) => Rational::parse(chord).expect("a chord"),
        None => pick::chord(&opened),
    };
    let work = job["work"].as_u64().unwrap_or(STEP);
    let part = Part {
        bytes,
        sha256,
        opened,
        tools,
        chord,
        work,
        saves: PathBuf::from(job["saves"].as_str().unwrap_or(".")),
    };
    let steps = if picking {
        pick::steps(&part.opened, &part.chord)
    } else {
        job["steps"].clone()
    };
    if picking {
        println!(
            "{}",
            json!({"chord": part.chord.to_f64_nearest(), "steps": steps})
        );
        return;
    }
    for (name, step) in steps.as_object().expect("steps") {
        let found = match name.as_str() {
            "open" => run(|| {
                let found = bodies(&part.opened);
                let keep = part.saves.join("open");
                let mut found = result(&found, None, &part.chord, &keep);
                if found["is"] != "refused" {
                    found["read"] = room.into();
                    if found["is"] == "approx" && exact_on_request(&part.opened) {
                        found["request"] = "exact".into();
                    }
                }
                found
            }),
            "move" => run(|| part.moved(step)),
            _ => run(|| part.built(name, step.as_array().expect("recipe steps"))),
        };
        say(name, &found);
    }
}

/// Proposes one step of each kind from a part's own faces. The list keeps
/// what is proposed, so a later change here changes no recorded step.
mod pick {
    use super::*;

    fn all_drawn(opened: &OpenedStep, chord: &Rational) -> Vec<(usize, Drawn)> {
        bodies(opened)
            .iter()
            .enumerate()
            .filter(|(_, b)| b.solid)
            .filter_map(|(i, b)| draw(&b.form, chord).ok().map(|m| (i, m)))
            .collect()
    }

    fn corners<'a>(meshes: impl Iterator<Item = &'a Drawn>) -> ([f64; 3], [f64; 3]) {
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for p in meshes.flat_map(|m| &m.at) {
            for i in 0..3 {
                low[i] = low[i].min(p[i]);
                high[i] = high[i].max(p[i]);
            }
        }
        (low, high)
    }

    /// A figure of two digits, so that the list reads as a person wrote it.
    fn short(value: f64) -> f64 {
        format!("{value:.1e}").parse().expect("a number")
    }
    fn text(value: f64) -> String {
        let text = format!("{value:.6}");
        text.trim_end_matches('0').trim_end_matches('.').to_owned()
    }

    /// One ten-thousandth of the part's size.
    pub fn chord(opened: &OpenedStep) -> Rational {
        let coarse = all_drawn(opened, &Rational::parse("0.5").expect("a number"));
        let (low, high) = corners(coarse.iter().map(|(_, m)| m));
        let size = length(sub(high, low));
        let chord = if size.is_finite() {
            short(size / 10_000.0).max(0.0001)
        } else {
            0.01
        };
        Rational::parse(&text(chord)).expect("a number")
    }

    struct Face {
        name: String,
        body: usize,
        area: f64,
        flat: bool,
        normal: [f64; 3],
        /// The centre of its largest triangle, and how wide a circle that holds.
        inside: [f64; 3],
        room: f64,
    }

    pub fn steps(opened: &Arc<OpenedStep>, chord: &Rational) -> Value {
        let meshes = all_drawn(opened, chord);
        let (low, high) = corners(meshes.iter().map(|(_, m)| m));
        let extent = sub(high, low);
        let size = length(extent);
        let mut steps = Map::new();
        steps.insert("open".into(), Value::Null);
        if meshes.is_empty() || !size.is_finite() {
            return steps.into();
        }
        let mut faces: Vec<Face> = Vec::new();
        // Edges of the drawing shared by two faces: how long, per pair.
        let mut shared = BTreeMap::<(usize, usize), f64>::new();
        for (body, mesh) in &meshes {
            // Exact faces have handles, so their names come from the file's
            // own flat faces.
            let source =
                DirectSolid::from_opened(opened.clone(), *body, &mut Decider::default()).ok();
            let certified = opened.exact(*body).is_some();
            let mut index = BTreeMap::<&str, usize>::new();
            let mut first = Vec::<[f64; 3]>::new();
            let mut sides = BTreeMap::<[[u64; 3]; 2], usize>::new();
            let base = faces.len();
            for (t, name) in &mesh.triangles {
                let p = t.map(|i| mesh.at[i]);
                let n = cross(sub(p[1], p[0]), sub(p[2], p[0]));
                let twice = length(n);
                if twice <= 0.0 {
                    continue;
                }
                let n = n.map(|v| v / twice);
                let at = *index.entry(name).or_insert_with(|| {
                    faces.push(Face {
                        name: name.clone(),
                        body: *body,
                        area: 0.0,
                        flat: true,
                        normal: n,
                        inside: p[0],
                        room: 0.0,
                    });
                    first.push(p[0]);
                    faces.len() - 1
                });
                let face = &mut faces[at];
                face.area += twice / 2.0;
                if dot(n, face.normal) < 1.0 - 1e-9
                    || dot(sub(p[0], first[at - base]), face.normal).abs() > 1e-6 * size
                {
                    face.flat = false;
                }
                let around: f64 = (0..3).map(|i| length(sub(p[(i + 1) % 3], p[i]))).sum();
                if twice / around > face.room {
                    face.room = twice / around;
                    face.inside = std::array::from_fn(|i| (p[0][i] + p[1][i] + p[2][i]) / 3.0);
                }
                for i in 0..3 {
                    let mut side = [p[i], p[(i + 1) % 3]].map(|v| v.map(|c| (c + 0.0).to_bits()));
                    side.sort_unstable();
                    match sides.insert(side, at) {
                        Some(other) if other != at => {
                            let pair = (other.min(at), other.max(at));
                            *shared.entry(pair).or_default() += length(sub(p[(i + 1) % 3], p[i]));
                        }
                        _ => {}
                    }
                }
            }
            if certified {
                for face in &mut faces[base..] {
                    face.name = source
                        .as_ref()
                        .and_then(|s| plane_of(s, face.inside, face.normal, size))
                        .filter(|_| face.flat)
                        .unwrap_or_default();
                }
            }
        }
        let named = |f: &Face| f.name.starts_with('#');
        let flat = faces
            .iter()
            .enumerate()
            .filter(|(_, f)| f.flat && named(f))
            .max_by(|a, b| a.1.area.total_cmp(&b.1.area))
            .map(|(i, _)| i);
        let key = |name: &str| json!({"step": "part", "role": {"imported": {"key": name}}});

        // A hole through the largest flat face, or down from the top.
        let (from, along, room) = match flat {
            Some(i) => (faces[i].inside, faces[i].normal.map(|v| -v), faces[i].room),
            None => (
                [0.5 * (low[0] + high[0]), 0.5 * (low[1] + high[1]), high[2]],
                [0.0, 0.0, -1.0],
                size,
            ),
        };
        let wide = short((1.2 * room).clamp(size / 200.0, size / 12.0));
        let above: [f64; 3] = std::array::from_fn(|i| from[i] - along[i] * size / 50.0);
        steps.insert(
            "hole".into(),
            json!([{"id": "hole", "op": "hole", "target": "part",
            "at": [{"id": "a", "point": above.map(text), "direction": along.map(text)}],
            "diameter": text(wide), "depth": "through", "tip": "flat"}]),
        );

        // A plain mirror writes every face and edge of the part again.
        steps.insert(
            "mirror".into(),
            json!([{"id": "mirror", "op": "mirror", "body": "part",
            "plane": {"point": ["1", "0", "0"], "normal": ["1", "0", "0"]}, "keep_original": false}]),
        );

        // A block taking one corner of the part.
        let corner: [f64; 3] = std::array::from_fn(|i| low[i] + 0.62 * extent[i]);
        let block = extent.map(|v| short(0.5 * v).max(short(size / 50.0)));
        steps.insert(
            "cut".into(),
            json!([
            {"id": "tool", "op": "block", "size": block.map(text),
             "pose": {"rotation": ["1", "0", "0", "0"], "translation": corner.map(text)}},
            {"id": "cut", "op": "boolean", "kind": "subtract", "target": "part", "tool": "tool"}]),
        );

        // The longest sharp edge, between flat faces where there is one.
        let edge = shared
            .iter()
            .filter(|&(&(a, b), _)| {
                named(&faces[a]) && named(&faces[b]) && dot(faces[a].normal, faces[b].normal) < 0.94
            })
            .max_by(|a, b| {
                let flat =
                    |&(x, y): &(usize, usize)| u8::from(faces[x].flat) + u8::from(faces[y].flat);
                flat(a.0).cmp(&flat(b.0)).then(a.1.total_cmp(b.1))
            });
        if let Some((&(a, b), _)) = edge {
            let small = faces[a].area.min(faces[b].area).sqrt();
            let radius = short((0.2 * small).min(size / 60.0));
            steps.insert("round".into(), json!([{"id": "round", "op": "fillet", "body": "part",
                "edges": [{"between": [key(&faces[a].name), key(&faces[b].name)]}], "radius": text(radius)}]));
        }

        let wall = short(size / 50.0);
        let open: Vec<Value> = flat
            .iter()
            .map(|&i| json!({"face": key(&faces[i].name)}))
            .collect();
        steps.insert(
            "hollow".into(),
            json!([{"id": "hollow", "op": "shell", "body": "part",
            "thickness": text(wall), "open": open}]),
        );

        if let Some(i) = flat {
            steps.insert(
                "move".into(),
                json!({"body": faces[i].body, "face": faces[i].name, "by": text(wall)}),
            );
        }
        steps.into()
    }

    /// The name of the file's flat face that holds a point with this normal.
    fn plane_of(solid: &DirectSolid, at: [f64; 3], normal: [f64; 3], size: f64) -> Option<String> {
        solid
            .faces()
            .iter()
            .find(|face| {
                let catallax_import::Surface::Plane(plane) = &face.surface else {
                    return false;
                };
                let origin = plane.origin.each_ref().map(Rational::to_f64_nearest);
                let axis = plane.axis.each_ref().map(Rational::to_f64_nearest);
                let unit = axis.map(|v| v / length(axis));
                dot(unit, normal).abs() > 1.0 - 1e-9
                    && dot(sub(at, origin), unit).abs() < 1e-6 * size
            })
            .map(|face| face.name.clone())
    }
}
