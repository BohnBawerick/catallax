//! Round parts whose tip a file has put a little beside its axis, weighed as they open.
//! The stated error holds the volume of the formula.
#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_measure::weigh::WITHIN;
use catallax_mesh::PreviewOptions;
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::f64::consts::PI;
use std::sync::Arc;
use step_file::{DOWN, File, P, X, Z};

const WIDE: f64 = 9.;
const TALL: f64 = 14.;

/// A pointed top on a flat, turned from a line that ends `off` beside the axis, or bends
/// on the way to it. Its part `angle` round is there, whole or cut off by two flats.
fn turned(off: f64, bent: bool, angle: Option<f64>) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let profile = if bent {
        // Halfway up it is as wide as below.
        vec![[WIDE, 0., 0.], [WIDE, 0., TALL / 2.], [off, 0., TALL]]
    } else {
        vec![[WIDE, 0., 0.], [off, 0., TALL]]
    };
    let count = profile.len();
    let spline = |f: &mut File, turn: f64| {
        let (sin, cos) = turn.sin_cos();
        let points: Vec<String> = profile
            .iter()
            .map(|[x, _, z]| format!("#{}", f.point([x * cos, x * sin, *z])))
            .collect();
        let (many, knots) = if count == 3 {
            ("2,1,2", "0.,1.,2.")
        } else {
            ("2,2", "0.,1.")
        };
        f.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,({many}),({knots}),.UNSPECIFIED.)",
            points.join(",")
        ))
    };
    let line = spline(&mut f, 0.);
    let (at, up) = (f.point([0.; 3]), f.direction(Z));
    let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
    let top = f.add(format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"));
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let circle = f.on("CIRCLE", [[0.; 3], Z, X], "9.");
    let start: P = [WIDE, 0., 0.];
    let near = f.vertex(start);
    let tip = [off, 0., TALL];
    let high = f.vertex(tip);
    let rise = f.edge(near, high, line);
    // How much of its cylinder the whole part fills.
    let area = if bent { 2. / 3. } else { 1. / 3. };
    let faces = match angle {
        None => {
            let rim = f.edge(near, near, circle);
            vec![
                f.face(top, &[vec![(rim, true), (rise, true), (rise, false)]], true),
                f.face(bottom, &[vec![(rim, false)]], true),
            ]
        }
        Some(angle) => {
            let (sin, cos) = angle.sin_cos();
            let end = [WIDE * cos, WIDE * sin, 0.];
            let far = f.vertex(end);
            let other = spline(&mut f, angle);
            let fall = f.edge(far, high, other);
            let rim = f.edge(near, far, circle);
            let foot = [0.; 3];
            let middle = f.vertex(foot);
            let post = f.segment((middle, foot), (high, tip));
            let [out, back] = [
                f.segment((middle, foot), (near, start)),
                f.segment((far, end), (middle, foot)),
            ];
            let sides = [[0., -1., 0.], [-sin, cos, 0.]];
            let sides = sides.map(|side| f.on("PLANE", [[0.; 3], side, Z], ""));
            vec![
                f.face(top, &[vec![(rim, true), (fall, true), (rise, false)]], true),
                f.face(
                    bottom,
                    &[vec![(back, false), (rim, false), (out, false)]],
                    true,
                ),
                f.face(
                    sides[0],
                    &[vec![(out, true), (rise, true), (post, false)]],
                    true,
                ),
                f.face(
                    sides[1],
                    &[vec![(back, true), (post, true), (fall, false)]],
                    true,
                ),
            ]
        }
    };
    let share = angle.unwrap_or(2. * PI) / (2. * PI);
    (f.solid(&faces), PI * WIDE * WIDE * TALL * area * share)
}

/// What the part weighs after some steps, and how surely, drawn with every face.
fn edited(source: &[u8], steps: &[Value]) -> Result<[f64; 2], String> {
    let sha256 = sha256_hex(source);
    let still = json!({"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]});
    let mut all = vec![json!({"id": "part", "op": "import_step", "pose": still,
        "file": {"name": "part.step", "sha256": sha256}})];
    all.extend_from_slice(steps);
    let last = all.last().unwrap()["id"].clone();
    let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "part", "steps": all,
        "result": last});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = open_step(source, &sha256, &step, Default::default(), dec).unwrap();
    let files = ImportFiles::from([(sha256.clone(), source)]);
    let opened = OpenedFiles::from([(sha256, Arc::new(opened))]);
    match evaluate_outcome_with_opened(&recipe, None, &files, &opened, dec) {
        Ok(EvaluationOutcome::Model(done)) if done.opened().is_some() => {
            if done.opened().unwrap().gaps(0).is_none() {
                return Err("no approximate body".into());
            }
            let options = PreviewOptions::default();
            let drawn = drawing::of_opened(done.opened().unwrap(), 0, &options, dec);
            drawn
                .and_then(|mesh| mesh.closed())
                .and_then(|()| weigh_opened(done.opened().unwrap(), 0, WITHIN, dec))
                .map(|(weight, _)| [weight.volume.value, weight.volume.error])
                .map_err(|refusal| format!("{refusal:?}"))
        }
        Ok(_) => Err("not an approximate part".into()),
        Err(refusal) => Err(format!("{refusal:?}")),
    }
}

/// A line that misses its axis by a hair ends on it for every edit: no line across the
/// face would meet a boundary otherwise. The hole lies over the seam, which it parts in
/// two that both come to the tip. The drawing has all of its faces. Where the edit does
/// not hold such a tip it says so, and never gives a part that is wrong.
#[test]
fn a_part_with_such_a_tip_is_drilled_beside_it() {
    const BESIDE: f64 = 4.;
    let hole = json!({"id": "hole", "op": "hole", "target": "part", "diameter": "2",
        "at": [{"id": "a", "point": ["4", "0", "30"], "direction": ["0", "0", "-1"]}],
        "depth": "through", "tip": "flat"});
    // What the hole takes, summed over rings and turns.
    let taken = |bent: bool| {
        const STEPS: u32 = 400;
        let mut sum = 0.;
        for ring in 0..STEPS {
            let out = (f64::from(ring) + 0.5) / f64::from(STEPS);
            for turn in 0..STEPS {
                let (sin, cos) = (2. * PI * f64::from(turn) / f64::from(STEPS)).sin_cos();
                let from_axis = (BESIDE + out * cos).hypot(out * sin);
                let slope = 1. - from_axis / WIDE;
                sum += out * if bent { 0.5 + 0.5 * slope } else { slope };
            }
        }
        2. * PI * TALL * sum / f64::from(STEPS * STEPS)
    };
    let mut wrong = Vec::new();
    for bent in [false, true] {
        for off in [0., 1e-5, 1e-4] {
            let (source, whole) = turned(off, bent, None);
            let truth = whole - taken(bent);
            let found = edited(&source, std::slice::from_ref(&hole));
            let near = |value: f64| (value / truth - 1.).abs() < 1e-4;
            // Further off, a line that is straight up to its tip may be refused.
            let may_refuse = off > 5e-5 || (off > 0. && !bent);
            let right = match &found {
                Ok([value, _]) => near(*value),
                Err(_) => may_refuse,
            };
            if !right {
                wrong.push(format!("bent {bent}, off {off}: {found:?}, not {truth}"));
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// Cut in half beside its axis, by less than the tip is off it, such a part has its tip
/// or not, and the file does not tell. The half is right and drawn whole, or refused.
#[test]
fn a_part_with_such_a_tip_is_halved_or_refused() {
    let mut wrong = Vec::new();
    for off in [1e-5, 1e-4] {
        for share in [-2., -0.5, -0.1, 0., 0.1, 0.5, 2.] {
            let (source, whole) = turned(off, true, None);
            let place = format!("{:.7}", share * off);
            let tool = json!({"id": "tool", "op": "block", "size": ["40", "40", "40"],
                "pose": {"rotation": ["1", "0", "0", "0"],
                    "translation": ["-20", place, "-1"]}});
            let cut = json!({"id": "cut", "op": "boolean", "kind": "subtract",
                "target": "part", "tool": "tool"});
            match edited(&source, &[tool, cut]) {
                Ok([value, _]) if (value / whole * 2. - 1.).abs() < 1e-4 => {}
                Err(why) if why.contains("\"tolerant.") => {}
                found => wrong.push(format!("{off} {share}: {found:?} of {}", whole / 2.)),
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A top that does end in a flat, of a radius that a file could leave out by its digits.
/// The flat is a face with an edge round it. What a cut leaves of the top below it does
/// not go there, and is not taken to end in a point.
#[test]
fn a_top_with_a_small_flat_is_cut_below_it_and_through_it() {
    const FLAT: f64 = 0.02;
    let mut f = File::default();
    let points = [[WIDE, 0., 0.], [FLAT, 0., TALL]];
    let row = points.map(|p| format!("#{}", f.point(p))).join(",");
    let line = f.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({row}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)"
    ));
    let (at, up) = (f.point([0.; 3]), f.direction(Z));
    let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
    let side = f.add(format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"));
    let ends = points.map(|p| f.vertex(p));
    let rise = f.edge(ends[0], ends[1], line);
    let [low, high] = [0, 1].map(|k| {
        let [out, _, z] = points[k];
        let circle = f.on("CIRCLE", [[0., 0., z], Z, X], &format!("{out:?}"));
        f.edge(ends[k], ends[k], circle)
    });
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let top = f.on("PLANE", [[0., 0., TALL], Z, X], "");
    let round = vec![(low, true), (rise, true), (high, false), (rise, false)];
    let faces = [
        f.face(side, &[round], true),
        f.face(bottom, &[vec![(low, false)]], true),
        f.face(top, &[vec![(high, true)]], true),
    ];
    let source = f.solid(&faces);
    // Between two heights.
    let part = |from: f64, to: f64| {
        let [a, b] = [from, to].map(|z| WIDE + (FLAT - WIDE) * z / TALL);
        PI * (to - from) * (a * a + a * b + b * b) / 3.
    };
    let slab = json!({"id": "tool", "op": "block", "size": ["40", "40", "3"],
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-20", "-20", "2"]}});
    let joined = json!({"id": "cut", "op": "boolean", "kind": "union", "target": "part",
        "tool": "tool"});
    let hole = json!({"id": "hole", "op": "hole", "target": "part", "diameter": "1.5",
        "at": [{"id": "a", "point": ["0", "0", "30"], "direction": ["0", "0", "-1"]}],
        "depth": "through", "tip": "flat"});
    // Where the side of the hole leaves the top, and the ring outside it.
    let up_to = TALL * (WIDE - 0.75) / (WIDE - FLAT);
    let drilled = part(0., up_to) - PI * 0.75 * 0.75 * up_to;
    let cases = [
        (
            "slab",
            vec![slab, joined],
            part(0., 2.) + 4800. + part(5., TALL),
        ),
        ("hole", vec![hole], drilled),
    ];
    for (name, steps, truth) in cases {
        let [value, error] = edited(&source, &steps).unwrap_or_else(|why| panic!("{name}: {why}"));
        assert!(
            (value - truth).abs() <= error && error < 3e-3,
            "{name}: {value} give or take {error}, not {truth}"
        );
    }
}

#[test]
fn a_tip_a_hair_off_its_axis_closes_and_weighs() {
    let mut wrong = Vec::new();
    for bent in [false, true] {
        for angle in [None, Some(PI / 2.), Some(PI), Some(1.5 * PI)] {
            for off in [0., 1e-9, 1e-7, 1e-5, 1e-4, 1e-3] {
                let (source, truth) = turned(off, bent, angle);
                let name = format!("bent {bent}, angle {angle:?}, off {off}");
                let dec = &mut Decider::default();
                let step = StepId::new("tip").unwrap();
                let opened = open_step(
                    &source,
                    &sha256_hex(&source),
                    &step,
                    Default::default(),
                    dec,
                )
                .unwrap();
                match weigh_opened(&opened, 0, WITHIN, dec) {
                    Ok((weight, _)) => {
                        // The line that ends beside the axis adds so much of its own.
                        let own = PI * WIDE * TALL * off;
                        let [value, error] = [weight.volume.value, weight.volume.error];
                        if (value - truth).abs() > error + own + 1e-6 * truth
                            || error > 1e-3 * truth
                        {
                            wrong
                                .push(format!("{name}: {value} give or take {error}, not {truth}"));
                        }
                    }
                    Err(refusal) => wrong.push(format!("{name}: {refusal:?}")),
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
