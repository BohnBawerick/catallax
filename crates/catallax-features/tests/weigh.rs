//! One weight for every kind of solid: exact, fitted, freeform, edited and opened.

use catallax_features::{EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_import::tolerant::{edit, opened};
use catallax_measure::weigh::{Measured, WITHIN, Weight, weigh_body, weigh_numerical};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{FORMAT_V6, Recipe};
use serde_json::{Value, json};
use std::f64::consts::PI;

#[allow(dead_code)]
mod form_cages;
use form_cages::fixture;

fn evaluated(recipe: &Recipe) -> EvaluationOutcome {
    let dec = &mut Decider::default();
    evaluate_incremental_outcome(recipe, None, &ImportFiles::new(), dec)
        .unwrap_or_else(|error| panic!("{}: {error:?}", recipe.name))
}

fn part(steps: &[Value]) -> Recipe {
    let result = steps.last().unwrap()["id"].clone();
    let recipe = json!({"format": FORMAT_V6, "name": "part", "steps": steps, "result": result});
    Recipe::parse(&recipe.to_string()).unwrap()
}

/// Weighs a result of any kind, for less than a tenth of an edit's allowance.
fn weight(outcome: &EvaluationOutcome) -> Weight {
    let dec = &mut Decider::default();
    let (found, work) = with_operation_budget(2_000_000, || match outcome {
        EvaluationOutcome::Exact(built) => {
            let built = built.built();
            weigh_body(&built.model, built.result, WITHIN, dec)
        }
        EvaluationOutcome::Numerical(built) => weigh_numerical(built.body(), WITHIN, dec),
        EvaluationOutcome::Tolerant(built) => {
            edit::weigh_opened(built.opened(), 0, WITHIN, dec).map(|found| found.0)
        }
    });
    found.unwrap_or_else(|error| panic!("{error:?} {work:?}"))
}

/// The number holds what is known within the error it states, and the error is no more
/// than `most`.
fn holds(what: &str, found: Measured, known: f64, most: f64) {
    assert!(
        (found.value - known).abs() <= found.error && found.error <= most,
        "{what}: {found:?} for {known}, within {most}"
    );
}

#[test]
fn an_exact_part_and_its_file_weigh_what_is_proved_of_it() {
    for text in [
        include_str!("../../../parts/P1-bracket.json"),
        include_str!("../../../parts/P3-filleted-boss.json"),
        include_str!("../../../parts/P4-shelled-tray.json"),
    ] {
        let recipe = Recipe::parse(text).unwrap();
        let outcome = evaluated(&recipe);
        let EvaluationOutcome::Exact(built) = &outcome else {
            panic!("{} is exact", recipe.name)
        };
        let (model, body) = (&built.built().model, built.built().result);
        let dec = &mut Decider::default();
        let proved = catallax_measure::mass_properties(model, body, &Default::default(), dec)
            .unwrap()
            .value;
        let mut bytes = Vec::new();
        catallax_step::write_step(model, &[body], &Default::default(), dec, &mut bytes).unwrap();
        let opened = opened::open_step(
            &bytes,
            &catallax_import::sha256_hex(&bytes),
            &catallax_recipe::StepId::new("part").unwrap(),
            Default::default(),
            dec,
        )
        .unwrap();
        let (read, faces) = edit::weigh_opened(&opened, 0, WITHIN, dec).unwrap();
        assert_eq!(faces.len(), model.faces_of_body(body).len());
        for (way, found) in [("built", weight(&outcome)), ("opened", read)] {
            let name = format!("{} {way}", recipe.name);
            let known = |x: &catallax_measure::Enclosure| x.lo.to_f64_nearest();
            let (volume, area) = (known(&proved.volume), known(&proved.area));
            // An opened part states the tolerance its file gave it.
            let room = if way == "built" { 1e-8 } else { 1e-5 };
            holds(&name, found.volume, volume, room * volume);
            holds(&name, found.area, area, room * area);
            let long = area.sqrt();
            let (centre, inertia) = (proved.centroid.as_ref().unwrap(), &proved.inertia);
            for i in 0..3 {
                holds(&name, found.centroid[i], known(&centre[i]), room * long);
                for j in 0..3 {
                    let known = known(&inertia.as_ref().unwrap()[i][j]);
                    holds(&name, found.inertia[i][j], known, room * volume * area);
                }
            }
        }
    }
}

/// Proving all of these took more than 100 million units and two minutes, most of it
/// for the inertia.
#[test]
fn a_round_on_a_spline_wall_is_weighed_at_once() {
    let pose = |turn: [&str; 4], at: [&str; 3]| json!({"rotation": turn, "translation": at});
    let mut steps = vec![
        json!({"id": "section", "op": "sketch", "plane": pose(["1", "1", "0", "0"], ["0", "0", "0"]),
            "loops": [[{"kind": "bezier", "id": "wall", "controls": [["2", "4"]], "to": ["4", "0"]},
                       {"kind": "line", "id": "floor", "to": ["0", "0"]}]]}),
        json!({"id": "target", "op": "extrude", "profile": "section",
            "direction": ["0", "1", "0"], "distance": "4"}),
        json!({"id": "profile", "op": "sketch",
            "plane": pose(["1", "0", "0", "0"], ["21/10", "19/10", "6"]),
            "loops": [[{"kind": "circle", "id": "round", "centre": ["0", "0"], "radius": "1/2"}]]}),
        json!({"id": "boss", "op": "extrude_from", "target": "target", "profile": "profile",
            "start": {"face": {"step": "target", "role": {"side": {"segment": "wall"}}}},
            "direction": ["0", "0", "-1"], "distance": "-2"}),
        json!({"id": "joined", "op": "boolean", "kind": "union", "target": "target", "tool": "boss"}),
    ];
    let one = 64.0 / 3.0 + 0.5 * PI;
    holds(
        "joined",
        weight(&evaluated(&part(&steps))).volume,
        one,
        1e-6,
    );
    // Copies turned by a third have coordinates in the root of three.
    steps.push(json!({"id": "three", "op": "pattern", "body": "joined", "layout": {"circular": {
        "axis": {"point": ["20", "0", "0"], "direction": ["0", "0", "1"]}, "count": 3, "angle": "120"}}}));
    holds(
        "three",
        weight(&evaluated(&part(&steps))).volume,
        3.0 * one,
        1e-5,
    );
}

#[test]
fn freeform_and_bent_solids_weigh_what_was_worked_by_hand() {
    // From an independent program (forms.rs).
    for (name, volume) in [
        ("grip", 101_007.450_6),
        ("joint", 160_259.742_8),
        ("bottle", 730_304.590_8),
    ] {
        let cage = serde_json::to_value(fixture(name)).unwrap();
        let form = weight(&evaluated(&part(&[
            json!({"id": "form", "op": "form", "cage": cage}),
        ])));
        // The reference has ten digits.
        let off = (form.volume.value / volume - 1.0).abs();
        assert!(
            off < 1e-9 + form.volume.error / volume,
            "{name}: {off:e} {:?}",
            form.volume
        );
        assert!(
            form.volume.error < 1e-4 * volume,
            "{name}: {:?}",
            form.volume
        );
    }
    // A twist keeps the volume, and so does a bend about the middle of a plate.
    let block = |id: &str, at: [&str; 3], size: [&str; 3]| {
        json!({"id": id, "op": "block", "size": size,
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": at}})
    };
    let axis = json!({"point": ["0", "0", "0"], "direction": ["0", "0", "1"]});
    let bar = block("bar", ["-10", "-10", "0"], ["20", "20", "40"]);
    let twist = json!({"id": "twisted", "op": "twist", "body": "bar", "axis": axis,
        "angle": "20", "length": "40"});
    let plate = block("plate", ["-15", "19", "0"], ["30", "2", "20"]);
    let bend = json!({"id": "bent", "op": "bend", "body": "plate", "axis": axis,
        "toward": ["0", "1", "0"], "radius": "20"});
    let tool = block("tool", ["-4", "-3", "30"], ["8", "6", "20"]);
    let cut = json!({"id": "cut", "op": "boolean", "kind": "subtract", "target": "twisted", "tool": "tool"});
    for (name, steps, volume) in [
        ("twisted", vec![bar.clone(), twist.clone()], 16_000.0),
        ("bent", vec![plate, bend], 1_200.0),
        ("twisted and cut", vec![bar, twist, tool, cut], 15_520.0),
    ] {
        holds(
            name,
            weight(&evaluated(&part(&steps))).volume,
            volume,
            1e-2 * volume,
        );
    }
}

/// The bodies differ in what they keep of the tool, so each is the other's proof. A rim
/// that goes round is an edge with no vertex, and one point is all that is known of it.
#[test]
fn a_blind_hole_across_a_round_body_weighs_what_the_joined_tool_adds() {
    let cylinder = |id: &str, radius: &str, height: &str, turn: [&str; 4], at: [&str; 3]| {
        json!({"id": id, "op": "cylinder", "radius": radius, "height": height,
            "pose": {"rotation": turn, "translation": at}})
    };
    let up = ["1", "0", "0", "0"];
    let ball = || {
        json!({"id": "a", "op": "sphere", "radius": "10",
        "pose": {"rotation": up, "translation": ["0", "0", "0"]}})
    };
    let ring = || {
        json!({"id": "a", "op": "torus", "major": "15", "minor": "4",
        "pose": {"rotation": up, "translation": ["0", "0", "0"]}})
    };
    let whole = 9.0 * PI * 20.0;
    for (name, body, tool) in [
        (
            "ball",
            ball(),
            cylinder("b", "3", "20", up, ["4", "0", "2"]),
        ),
        (
            "ball, middle",
            ball(),
            cylinder("b", "3", "20", up, ["4", "0", "0"]),
        ),
        (
            "ball, near its axis",
            ball(),
            cylinder("b", "3", "20", up, ["1/1000", "0", "0"]),
        ),
        // The next three touch from within, and the rim goes through that point twice.
        (
            "ball, grazed",
            ball(),
            cylinder("b", "3", "20", up, ["7", "0", "0"]),
        ),
        (
            "ring, grazed outside",
            ring(),
            cylinder("b", "2", "45", up, ["17", "0", "0"]),
        ),
        (
            "ring, grazed inside",
            ring(),
            cylinder("b", "2", "45", up, ["13", "0", "0"]),
        ),
        (
            "shaft",
            cylinder("a", "8", "30", up, ["0", "0", "0"]),
            cylinder("b", "3", "20", ["1", "0", "1", "0"], ["2", "0", "15"]),
        ),
    ] {
        let [cut, joined] = ["subtract", "union"].map(|kind| {
            let boolean =
                json!({"id": "u", "op": "boolean", "kind": kind, "target": "a", "tool": "b"});
            weight(&evaluated(&part(&[body.clone(), tool.clone(), boolean]))).volume
        });
        let off = (joined.value - cut.value - whole).abs();
        assert!(
            off <= joined.error + cut.error + 1e-9 && off < 1e-6,
            "{name}: {cut:?} {joined:?}"
        );
    }
}

/// Files that OpenCASCADE wrote. It gives the bound of a ring face a flag that is at odds
/// with the faces beside it. And some writers turn every normal of a part inwards.
#[test]
fn rings_and_lone_shells_weigh_the_same_whichever_way_their_file_turns_them() {
    // The square between a corner and its round, turned about the axis (Pappus): `side` is
    // one where the round is inside the square's near edge, and minus one outside.
    let spandrel = |middle: f64, r: f64, side: f64| {
        2.0 * PI
            * (r * r * (middle + side * r / 2.0)
                - PI * r * r / 4.0 * (middle + side * 4.0 * r / (3.0 * PI)))
    };
    let rims = 800.0 * PI - 2.0 * spandrel(8.5, 1.5, 1.0);
    let foot = 2000.0 * PI + 360.0 * PI + spandrel(8.0, 2.0, -1.0);
    let ring = 2.0 * PI * PI * 15.0 * 9.0;
    macro_rules! file {
        ($name:literal) => {
            include_str!(concat!(
                "../../catallax-import/tests/fixtures/rings/",
                $name,
                ".step"
            ))
        };
    }
    for (name, text, volume) in [
        ("rims", file!("cylinder-both-rims-rounded"), rims),
        (
            "rims, mirrored",
            file!("cylinder-both-rims-rounded-mirrored"),
            rims,
        ),
        ("foot", file!("boss-rounded-at-its-foot"), foot),
        ("ring", file!("ring"), ring),
        ("ring, mirrored", file!("ring-mirrored"), ring),
        ("ball", file!("ball"), 4.0 / 3.0 * PI * 343.0),
    ] {
        // The sense is the last word of a face.
        let text = text.replace('\n', "");
        let inwards: String = text
            .split_inclusive(';')
            .map(|entity| match entity.contains("ADVANCED_FACE") {
                true if entity.ends_with(",.T.);") => entity.replace(",.T.);", ",.F.);"),
                true => entity.replace(",.F.);", ",.T.);"),
                false => entity.to_owned(),
            })
            .collect();
        assert_ne!(text, inwards);
        for (way, text) in [("as written", text), ("normals turned", inwards)] {
            let dec = &mut Decider::default();
            let sha = catallax_import::sha256_hex(text.as_bytes());
            let step = catallax_recipe::StepId::new("part").unwrap();
            let opened =
                opened::open_step(text.as_bytes(), &sha, &step, Default::default(), dec).unwrap();
            let (found, _) = edit::weigh_opened(&opened, 0, WITHIN, dec)
                .unwrap_or_else(|error| panic!("{name} {way}: {error:?}"));
            holds(
                &format!("{name} {way}"),
                found.volume,
                volume,
                1e-4 * volume,
            );
        }
    }
}

/// Turns the last flag of some entities of a STEP file, each on a line of its own.
fn turned(lines: &[String], which: &dyn Fn(usize, &str) -> bool) -> String {
    let turned = lines.iter().enumerate().map(|(k, line)| {
        let flags = [".T.);", ".F.);"];
        match flags.iter().position(|flag| line.ends_with(flag)) {
            Some(own) if which(k, line) => {
                format!("{}{}", &line[..line.len() - 5], flags[1 - own])
            }
            _ => line.clone(),
        }
    });
    turned.collect::<Vec<_>>().join("\n")
}

/// What a file says of which side of a face is material does not count: where its faces
/// lie does. A file whose faces leave a choice, and whose marks do not agree, has no sure
/// weight, and the face is named.
#[test]
fn a_part_weighs_the_same_whichever_marks_of_its_file_are_wrong() {
    macro_rules! file {
        ($name:literal) => {
            include_str!(concat!(
                "../../catallax-import/tests/fixtures/sides/",
                $name,
                ".step"
            ))
        };
    }
    let rounds = (1.0 - PI / 4.0) * 4.0 * (10.0 + 8.0 + 6.0) + 8.0 - PI * 8.0 / 6.0;
    // The square between a rim and its round, turned about the axis (Pappus).
    let rim = 2.0 * PI * (1.5_f64.powi(2) * 9.25 - PI * 1.5_f64.powi(2) / 4.0 * (8.5 + 2.0 / PI));
    for (name, text, volume, seamless) in [
        (
            "plate with a boss",
            file!("plate-with-a-boss"),
            8000.0 + 288.0 * PI,
            false,
        ),
        (
            "block with a ring hollow",
            file!("block-with-a-ring-hollow"),
            216_000.0 - 480.0 * PI * PI,
            false,
        ),
        ("half a ring", file!("half-ring"), 135.0 * PI * PI, false),
        (
            "box with a rounded corner",
            file!("box-with-a-rounded-corner"),
            960.0 - rounds,
            true,
        ),
        (
            "rims without seams",
            file!("cylinder-both-rims-rounded-without-seams"),
            800.0 * PI - 2.0 * rim,
            true,
        ),
        (
            "cap without a seam",
            file!("ball-cap-without-a-seam"),
            288.0 * PI,
            true,
        ),
    ] {
        let lines: Vec<String> = text
            .replace('\n', "")
            .split_inclusive(';')
            .map(str::to_owned)
            .collect();
        let face = |line: &str| line.contains("ADVANCED_FACE");
        let bound = |line: &str| line.contains("FACE_BOUND");
        let mut ways = vec![
            ("as written".to_owned(), turned(&lines, &|_, _| false)),
            (
                "all normals".to_owned(),
                turned(&lines, &|_, line| face(line)),
            ),
            (
                "all bounds".to_owned(),
                turned(&lines, &|_, line| bound(line)),
            ),
        ];
        for (k, line) in lines.iter().enumerate() {
            if face(line) || bound(line) {
                ways.push((line.clone(), turned(&lines, &|own, _| own == k)));
            }
        }
        let (mut unsure, mut exacts) = (0, 0);
        for (way, text) in &ways {
            let dec = &mut Decider::default();
            let sha = catallax_import::sha256_hex(text.as_bytes());
            let step = catallax_recipe::StepId::new("part").unwrap();
            let mut opened =
                opened::open_step(text.as_bytes(), &sha, &step, Default::default(), dec).unwrap();
            match edit::weigh_opened(&opened, 0, WITHIN, dec) {
                Ok((found, _)) => {
                    let what = format!("{name}, {way} turned");
                    holds(&what, found.volume, volume, 1e-4 * volume);
                    if name == "half a ring" {
                        holds(&what, found.centroid[2], 4.0 / PI, 1e-3);
                    }
                }
                Err(refusal) => {
                    assert!(
                        seamless
                            && way != "as written"
                            && refusal.code == "measure.side-not-sure"
                            && refusal.detail.starts_with("face #"),
                        "{name}, {way} turned: {refusal:?}"
                    );
                    unsure += 1;
                }
            }
            // The exact import has the same solid, or none.
            let mut model = catallax_topology::Model::new();
            let exact = catallax_import::apply(&mut model, text.as_bytes(), "part.step", None);
            for (_, body) in exact.iter().flat_map(|exact| &exact.bodies) {
                let found = weigh_body(&model, *body, WITHIN, dec).unwrap();
                let what = format!("{name}, {way} turned, exact");
                holds(&what, found.volume, volume, 1e-4 * volume);
                exacts += 1;
            }
            // So has the proof of the opened body that is asked for.
            let proved = opened.prove(0, dec);
            assert!(proved.is_err() || opened.unsure_side(0).is_none());
            if let Some(opened::BodyView::Certified { model, body }) = opened.body(0) {
                let found = weigh_body(model, body, WITHIN, dec).unwrap();
                let what = format!("{name}, {way} turned, proved");
                holds(&what, found.volume, volume, 1e-4 * volume);
            }
        }
        assert!(exacts > 0, "{name} has an exact form");
        // A cap has the same edge as the rest of its ball, so one wrong mark is enough.
        if name == "cap without a seam" {
            assert_eq!(unsure, 6, "two faces, two bounds, all of each");
        }
    }
}

/// A file may be careless and leave no doubt all the same. Each of these is one kind that
/// public files have.
#[test]
fn a_careless_file_weighs_what_its_formula_says() {
    macro_rules! file {
        ($name:literal) => {
            include_str!(concat!(
                "../../catallax-import/tests/fixtures/careless/",
                $name,
                ".step"
            ))
        };
    }
    // Half of a tube of 1 mm in a wall of 5 mm, turned about the axis (Pappus).
    let groove = PI * PI * (5.0 + 4.0 / (3.0 * PI));
    for (what, text, volume) in [
        // All the edge there is of it is one vertex, and its profile is a closed spline.
        (
            "ring of one face",
            file!("ring-of-one-face"),
            Some(72.0 * PI),
        ),
        // Its wall is a piece of 4 mm of a cone that the file gives 20 km of.
        (
            "frustum on a line of 20 km",
            file!("frustum-on-a-line-of-20-km"),
            Some(76.0 / 3.0 * PI),
        ),
        // The tube of its ring is as wide as the ring, so it touches its axis in one point,
        // and the file names that point.
        (
            "horn on a rod",
            file!("horn-on-a-rod"),
            Some(128.0 * PI * (4.0 / 3.0 - PI / 4.0)),
        ),
        // Each end of it is a circle that starts and ends in such a point.
        (
            "half a ring that meets itself",
            file!("half-a-ring-that-meets-itself"),
            Some(64.0 * PI * PI),
        ),
        // The two ends of its slit are 5e-6 mm wide, and two edges of each miss each other
        // by as much at the corner that they share.
        (
            "frame with a slit",
            file!("frame-with-a-slit"),
            Some(3.0 * (6.5 * 6.25 - 6.0 * (6.0 - 5e-6) - 4.5 * 5e-6)),
        ),
        // The groove is more of its ring than a round would be. Its marks say so, and a
        // vertex on its own says it again.
        (
            "slab with a groove",
            file!("slab-with-a-groove"),
            Some(78.0 * PI - groove),
        ),
        // The marks alone are one witness.
        (
            "slab without the vertex",
            file!("slab-with-a-groove-untold"),
            None,
        ),
    ] {
        let dec = &mut Decider::default();
        let sha = catallax_import::sha256_hex(text.as_bytes());
        let step = catallax_recipe::StepId::new("part").unwrap();
        let opened =
            opened::open_step(text.as_bytes(), &sha, &step, Default::default(), dec).unwrap();
        let first = edit::weigh_opened(&opened, 0, WITHIN, dec);
        // Asked again it is the same answer.
        assert_eq!(first, edit::weigh_opened(&opened, 0, WITHIN, dec), "{what}");
        match (first, volume) {
            (Ok((found, _)), Some(volume)) => holds(what, found.volume, volume, 1e-5 * volume),
            (Err(refusal), None) => assert_eq!(refusal.code, "measure.side-not-sure", "{what}"),
            (found, _) => panic!("{what}: {found:?}"),
        }
    }
}

/// A surface model whose faces close is taken for a solid, so its marks are looked at as
/// those of one. Where the faces share no edge, that is after they are sewn.
#[test]
fn a_surface_model_that_closes_weighs_what_its_solid_does() {
    let text =
        include_str!("../../catallax-import/tests/fixtures/sides/elbow-as-a-surface-model.step");
    let lines: Vec<String> = text
        .replace('\n', "")
        .split_inclusive(';')
        .map(str::to_owned)
        .collect();
    let mark = |line: &str| line.contains("ADVANCED_FACE") || line.contains("FACE_BOUND");
    let mut ways = vec![("as written".to_owned(), lines.join("\n"))];
    for (k, line) in lines.iter().enumerate().filter(|(_, line)| mark(line)) {
        ways.push((line.clone(), turned(&lines, &|own, _| own == k)));
    }
    // The rims are where two faces meet. The other face of each gets a copy of its own.
    let mut apart = lines.clone();
    let mut copies = Vec::new();
    for edge in lines.iter().filter(|line| line.contains("EDGE_CURVE")) {
        let (id, rest) = edge.split_once(" = ").unwrap();
        let ends: Vec<_> = rest.split(',').skip(1).take(2).collect();
        if ends[0] != ends[1] {
            continue;
        }
        let used = |line: &&mut String| {
            line.contains("ORIENTED_EDGE") && line.contains(&format!(",{id},"))
        };
        let mut uses: Vec<_> = apart.iter_mut().filter(used).collect();
        assert_eq!(uses.len(), 2);
        let own = format!("#{}", 9000 + copies.len());
        let last = uses.last_mut().unwrap();
        **last = last.replace(&format!(",{id},"), &format!(",{own},"));
        copies.push(format!("{own} = {rest}"));
    }
    assert_eq!(copies.len(), 2);
    let end = apart.iter().rposition(|line| line == "ENDSEC;").unwrap();
    apart.splice(end..end, copies);
    ways.push(("cut apart".to_owned(), apart.join("\n")));
    // Nothing can tell that a mark is wrong before the faces are sewn. It is put right then.
    for (k, line) in apart.iter().enumerate().filter(|(_, line)| mark(line)) {
        let way = format!("cut apart, {line}");
        ways.push((way, turned(&apart, &|own, _| own == k)));
    }
    let all = turned(&apart, &|_, line| {
        line.contains("ADVANCED_FACE") || line.contains("FACE_BOUND")
    });
    ways.push(("cut apart, looking in".to_owned(), all));
    // A quarter of a ring of 15 mm with a tube of 4 mm (Pappus).
    let volume = 120.0 * PI * PI;
    for (way, text) in ways {
        let dec = &mut Decider::default();
        let sha = catallax_import::sha256_hex(text.as_bytes());
        let step = catallax_recipe::StepId::new("part").unwrap();
        let mut opened =
            opened::open_step(text.as_bytes(), &sha, &step, Default::default(), dec).unwrap();
        let sewn = way.starts_with("cut apart");
        let (found, _) = edit::weigh_opened(&opened, 0, WITHIN, dec)
            .unwrap_or_else(|refusal| panic!("{way}: {refusal:?}"));
        holds(&way, found.volume, volume, 1e-4 * volume);
        let proved = opened.prove(0, dec);
        assert!(sewn || proved.is_ok(), "{way}: {proved:?}");
        if let Some(opened::BodyView::Certified { model, body }) = opened.body(0) {
            let found = weigh_body(model, body, WITHIN, dec).unwrap();
            holds(
                &format!("{way}, proved"),
                found.volume,
                volume,
                1e-4 * volume,
            );
        }
    }
}

/// The axes in a file are rounded, so an edge drawn through the pole of a ball passes
/// beside it.
#[test]
fn a_ball_whose_edges_pass_beside_its_pole_weighs_what_its_formula_says() {
    macro_rules! file {
        ($name:literal) => {
            include_str!(concat!(
                "../../catallax-import/tests/fixtures/poles/",
                $name,
                ".step"
            ))
        };
    }
    // A slice of a ball of 10 mm between two planes at 4.4 (2/3 r^3 times the angle).
    let slice = 8800.0 / 3.0;
    // A block of 30 x 20 x 12 mm rounded by 2 mm (Steiner).
    let [a, b, c] = [26.0, 16.0, 8.0];
    let block =
        a * b * c + 4.0 * (a * b + b * c + c * a) + 4.0 * PI * (a + b + c) + 32.0 / 3.0 * PI;
    // A ball of 10 mm less a bore of 3 mm, 5 mm off its middle: the height of the ball
    // summed over the bore by the rule of Gauss with 40 and with 60 places.
    let bored = 3_716.935_553_373_1;
    for (name, text, volume) in [
        ("slice", file!("ball-slice-beside-its-pole"), slice),
        (
            "turned slice, 8 digits",
            file!("ball-slice-turned-8-digits"),
            slice,
        ),
        (
            "turned slice, 6 digits",
            file!("ball-slice-turned-6-digits"),
            slice,
        ),
        (
            "turned slice, 5 digits",
            file!("ball-slice-turned-5-digits"),
            slice,
        ),
        (
            "rounded block",
            file!("block-with-all-edges-rounded-turned"),
            block,
        ),
        ("bored ball", file!("bored-ball-turned"), bored),
        (
            "small bored ball",
            file!("bored-ball-small"),
            bored / 50.0_f64.powi(3),
        ),
    ] {
        let dec = &mut Decider::default();
        let sha = catallax_import::sha256_hex(text.as_bytes());
        let step = catallax_recipe::StepId::new("part").unwrap();
        let opened =
            opened::open_step(text.as_bytes(), &sha, &step, Default::default(), dec).unwrap();
        let (found, _) = edit::weigh_opened(&opened, 0, WITHIN, dec)
            .unwrap_or_else(|refusal| panic!("{name}: {refusal:?}"));
        holds(name, found.volume, volume, 1e-4 * volume);
    }
}

/// A block with a hollow, and a block in the hollow. Files differ on how they say which way
/// a shell looks, and where it lies tells.
#[test]
fn a_hollow_counts_as_one_however_its_file_marks_it() {
    let block = |id: &str, at: &str, size: &str| {
        json!({"id": id, "op": "block", "size": [size, size, size],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": [at, at, at]}})
    };
    let boolean = |id: &str, kind: &str, target: &str, tool: &str| json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool});
    let recipe = part(&[
        block("whole", "0", "10"),
        block("space", "2", "5"),
        boolean("hollow", "subtract", "whole", "space"),
    ]);
    let EvaluationOutcome::Exact(built) = evaluated(&recipe) else {
        panic!("blocks are exact")
    };
    let dec = &mut Decider::default();
    let mut bytes = Vec::new();
    let (model, body) = (&built.built().model, built.built().result);
    catallax_step::write_step(model, &[body], &Default::default(), dec, &mut bytes).unwrap();
    let text = String::from_utf8(bytes).unwrap();
    let line = text
        .lines()
        .find(|line| line.contains("ORIENTED_CLOSED_SHELL"))
        .expect("a hollow is written as a shell of its own");
    let turned = if line.contains(".F.") {
        line.replace(".F.", ".T.")
    } else {
        line.replace(".T.", ".F.")
    };
    for (way, text) in [
        ("as written", text.clone()),
        ("marked the other way", text.replace(line, &turned)),
    ] {
        let sha = catallax_import::sha256_hex(text.as_bytes());
        let step = catallax_recipe::StepId::new("part").unwrap();
        let opened =
            opened::open_step(text.as_bytes(), &sha, &step, Default::default(), dec).unwrap();
        assert_eq!(opened.bodies().len(), 1, "{way}");
        let (found, _) = edit::weigh_opened(&opened, 0, WITHIN, dec).unwrap();
        holds(way, found.volume, 1000.0 - 125.0, 1e-3);
    }
}

/// A ball rolled along a rim leaves a band whose stored sense says nothing of its
/// parameters. The rim of a cylinder cut at a slant, and the loop in which a thinner
/// cylinder comes out of a thicker one.
#[test]
fn a_rolled_rim_weighs_what_is_proved_of_it() {
    let pose = |turn: [&str; 4], at: [&str; 3]| json!({"rotation": turn, "translation": at});
    let straight = ["1", "0", "0", "0"];
    let laid = ["1", "1", "0", "0"];
    let side =
        |step: &str, segment: &str| json!({"step": step, "role": {"side": {"segment": segment}}});
    let round = |between: [Value; 2]| {
        json!({"id": "round", "op": "fillet", "body": "joined", "radius": "1/2",
            "edges": [{"between": between}]})
    };
    let slanted = [
        json!({"id": "post", "op": "cylinder", "radius": "5", "height": "16",
            "pose": pose(straight, ["0", "0", "0"])}),
        json!({"id": "section", "op": "sketch", "plane": pose(laid, ["0", "-30", "0"]),
            "loops": [[{"kind": "line", "id": "slant", "to": ["30", "-29/2"]},
                       {"kind": "line", "id": "right", "to": ["30", "40"]},
                       {"kind": "line", "id": "top", "to": ["-30", "40"]},
                       {"kind": "line", "id": "left", "to": ["-30", "61/2"]}]]}),
        json!({"id": "over", "op": "extrude", "profile": "section",
            "direction": ["0", "1", "0"], "distance": "60"}),
        json!({"id": "joined", "op": "boolean", "kind": "subtract", "target": "post", "tool": "over"}),
        round([side("post", "wall"), side("over", "slant")]),
    ];
    let crossed = [
        json!({"id": "post", "op": "cylinder", "radius": "10", "height": "40",
            "pose": pose(straight, ["0", "0", "0"])}),
        json!({"id": "pin", "op": "cylinder", "radius": "4", "height": "40",
            "pose": pose(laid, ["8", "20", "20"])}),
        json!({"id": "joined", "op": "boolean", "kind": "union", "target": "post", "tool": "pin"}),
        round([side("post", "wall"), side("pin", "wall")]),
    ];
    for (what, steps) in [("slanted", &slanted[..]), ("crossed", &crossed[..])] {
        let outcome = evaluated(&part(steps));
        let EvaluationOutcome::Exact(built) = &outcome else {
            panic!("{what} is exact")
        };
        let (model, body) = (&built.built().model, built.built().result);
        let dec = &mut Decider::default();
        let proved = catallax_measure::volume(model, body, &Default::default(), dec).unwrap();
        let [low, high] = [&proved.value.lo, &proved.value.hi].map(|x| x.to_f64_nearest());
        let found = weight(&outcome).volume;
        assert!(
            found.value - found.error <= high
                && found.value + found.error >= low
                && high - low <= 2e-6 * low
                && found.error <= 1e-6 * low,
            "{what}: {found:?} for {low} to {high}"
        );
    }
}
