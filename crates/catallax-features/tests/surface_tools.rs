//! The P19 surface examples (ROADMAP 6.10): open paths imprinted where they
//! lie on a part, paths projected along a direction onto curved faces, and
//! parts split by the sheet a path sweeps. Each example builds through
//! `evaluate_incremental_outcome`, then rebuilds from its checkpoint after
//! one edit of the recipe.
use catallax_boolean::{Containment, classify_point};
use catallax_features::{EvaluationCheckpoint, EvaluationOutcome, evaluate_incremental_outcome};
use catallax_numbers::{Decider, Outcome, Rational, with_operation_budget};
use catallax_recipe::{Origin, Recipe, Role, StepId};
use catallax_shapes::RPoint3;
use catallax_topology::BodyKind;
use serde_json::{Value, json};

fn pose(x: &str, y: &str, z: &str) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": [x, y, z]})
}

/// A quarter turn about `+y`: local `+z` becomes `+x`.
fn along_x(x: &str, y: &str, z: &str) -> Value {
    json!({"rotation": ["1", "0", "1", "0"], "translation": [x, y, z]})
}

fn recipe(result: &str, steps: Value) -> Recipe {
    let doc = json!({"format": "catallax-recipe/6", "name": "surface tools",
        "result": result, "steps": steps});
    Recipe::parse(&doc.to_string()).unwrap()
}

fn build(recipe: &Recipe, prefix: Option<EvaluationCheckpoint>) -> EvaluationCheckpoint {
    let (outcome, work) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, prefix, &Default::default(), &mut Decider::default())
    });
    assert!(!work.exhausted, "{work:?}");
    match outcome {
        Ok(EvaluationOutcome::Exact(checkpoint)) => checkpoint,
        Ok(_) => panic!("the example builds exactly"),
        Err(error) => panic!("the example builds: {error:?}"),
    }
}

fn refusal(recipe: &Recipe) -> String {
    let (outcome, _) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    });
    match outcome {
        Err(error) => format!("{error:?}"),
        Ok(_) => panic!("the example refuses"),
    }
}

fn origin(step: &str, role: Role) -> Origin {
    Origin {
        step: StepId::new(step).unwrap(),
        role,
    }
}

fn side(step: &str, segment: &str) -> Origin {
    origin(
        step,
        Role::Side {
            segment: catallax_recipe::ElementId::new(segment).unwrap(),
            path: None,
        },
    )
}

/// The body is checked, and the faces carrying each origin number as given.
fn faces(checkpoint: &EvaluationCheckpoint, total: usize, named: &[(Origin, usize)]) {
    let built = checkpoint.built();
    assert_eq!(built.model.check(built.result), Vec::new());
    assert_eq!(built.model.body(built.result).kind, BodyKind::Solid);
    assert_eq!(built.model.faces_of_body(built.result).len(), total);
    for (origin, count) in named {
        let found = built.model.faces_with_origin(built.result, origin).len();
        assert_eq!(found, *count, "{origin:?}");
    }
}

fn located(checkpoint: &EvaluationCheckpoint, point: [&str; 3]) -> Containment {
    let built = checkpoint.built();
    let mut model = built.model.clone();
    let [x, y, z] = point.map(|c| Rational::parse(c).unwrap());
    match classify_point(
        &mut model,
        built.result,
        &RPoint3::new(x, y, z),
        &mut Decider::default(),
    ) {
        Outcome::Proven(containment) => containment,
        other => panic!("{point:?}: {other:?}"),
    }
}

/// The volume of a step's body, or of the result, enclosed to 1e-5.
fn volume(checkpoint: &EvaluationCheckpoint, step: Option<&str>) -> [Rational; 2] {
    let built = checkpoint.built();
    let body = step.map_or(built.result, |step| {
        built.bodies[&StepId::new(step).unwrap()]
    });
    let value = catallax_measure::volume(
        &built.model,
        body,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap_or_else(|refusal| panic!("volume of {step:?}: {refusal:?}"))
    .value;
    assert!(
        &value.hi - &value.lo <= Rational::parse("1e-5").unwrap(),
        "{value:?}"
    );
    [value.lo, value.hi]
}

/// Two volume enclosures of one point set overlap.
fn same_volume(a: &[Rational; 2], b: &[Rational; 2]) {
    assert!(
        a[0] <= b[1] && b[0] <= a[1],
        "{} and {} differ",
        a[0].to_f64_nearest(),
        b[0].to_f64_nearest()
    );
}

/// An imprint keeps its target's point set, so its volume.
fn keeps_volume(checkpoint: &EvaluationCheckpoint, target: &str) {
    same_volume(&volume(checkpoint, None), &volume(checkpoint, Some(target)));
}

/// The two sides of one split make up its target's volume.
fn sides_sum(above: &EvaluationCheckpoint, below: &EvaluationCheckpoint, target: &str) {
    let [a, b] = [volume(above, None), volume(below, None)];
    let sum = [&a[0] + &b[0], &a[1] + &b[1]];
    same_volume(&sum, &volume(below, Some(target)));
}

/// The result writes as STEP. With `CX_SURFACE_TOOLS_STEP` naming a folder,
/// the file is saved there as `name.step` for an OpenCASCADE read-back.
fn exported(checkpoint: &EvaluationCheckpoint, name: &str) {
    exported_body(checkpoint, None, name);
}

/// A step's body, or the result, written as STEP like [`exported`].
fn exported_body(checkpoint: &EvaluationCheckpoint, step: Option<&str>, name: &str) {
    let built = checkpoint.built();
    let body = step.map_or(built.result, |step| {
        built.bodies[&StepId::new(step).unwrap()]
    });
    let mut bytes = Vec::new();
    catallax_step::write_step(
        &built.model,
        &[body],
        &catallax_step::StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|refusal| panic!("{name} writes as STEP: {refusal:?}"));
    if let Ok(folder) = std::env::var("CX_SURFACE_TOOLS_STEP") {
        std::fs::write(
            std::path::Path::new(&folder).join(format!("{name}.step")),
            bytes,
        )
        .unwrap();
    }
}

/// The STEP writer covers a spline face only as a whole chart, or trimmed
/// beside a spline fillet. A spline face that a cut trims is refused with a
/// typed code, pinned here so that a writer for trimmed charts updates it.
fn export_refused(checkpoint: &EvaluationCheckpoint) {
    let built = checkpoint.built();
    let refusal = catallax_step::write_step(
        &built.model,
        &[built.result],
        &catallax_step::StepOptions::default(),
        &mut Decider::default(),
        &mut Vec::new(),
    )
    .expect_err("a trimmed spline face has no STEP writer yet");
    assert!(
        refusal.detail.contains("complete rational patch row"),
        "{refusal:?}"
    );
}

fn line(id: &str, to: [&str; 3]) -> Value {
    json!({"kind": "line", "id": id, "to": to})
}

fn block(id: &str, size: [&str; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size, "pose": pose("0", "0", "0")})
}

// A1: an open line across the top of a block, edge to edge.
fn a1(start: [&str; 3], end: [&str; 3]) -> Recipe {
    recipe(
        "marked",
        json!([block("b", ["20", "20", "10"]),
        {"id": "p", "op": "path", "start": start, "segments": [line("l", end)]},
        {"id": "marked", "op": "imprint", "target": "b", "path": "p"}]),
    )
}

#[test]
fn a1_an_open_line_on_the_top_divides_it_and_follows_an_edit() {
    let first = build(&a1(["5", "0", "10"], ["5", "20", "10"]), None);
    faces(&first, 7, &[(origin("b", Role::End), 2)]);
    assert_eq!(located(&first, ["5", "9", "11"]), Containment::Outside);
    let second = build(&a1(["12", "0", "10"], ["5", "20", "10"]), Some(first));
    faces(&second, 7, &[(origin("b", Role::End), 2)]);
    assert_eq!(located(&second, ["10", "10", "5"]), Containment::Inside);
    exported(&second, "a1");
    keeps_volume(&second, "b");
}

// A2: a two-segment path across the top and down the right side.
fn a2(corner: [&str; 3]) -> Recipe {
    recipe(
        "marked",
        json!([block("b", ["20", "20", "10"]),
        {"id": "p", "op": "path", "start": ["0", "10", "10"],
         "segments": [line("over", corner), line("down", ["20", "10", "0"])]},
        {"id": "marked", "op": "imprint", "target": "b", "path": "p"}]),
    )
}

#[test]
fn a2_a_path_over_an_edge_divides_both_faces_and_follows_an_edit() {
    let first = build(&a2(["20", "10", "10"]), None);
    faces(
        &first,
        8,
        &[(origin("b", Role::End), 2), (side("b", "x_max"), 2)],
    );
    let second = build(&a2(["20", "14", "10"]), Some(first));
    faces(
        &second,
        8,
        &[(origin("b", Role::End), 2), (side("b", "x_max"), 2)],
    );
    exported(&second, "a2");
    keeps_volume(&second, "b");
}

// A3: an open cubic spline across the top, left edge to right edge.
fn a3(control: [&str; 3]) -> Recipe {
    recipe(
        "marked",
        json!([block("b", ["20", "20", "10"]),
        {"id": "p", "op": "path", "start": ["0", "5", "10"], "segments": [
            {"kind": "spline", "id": "s", "degree": 3,
             "control_points": [["0", "5", "10"], control, ["13", "20", "10"], ["20", "15", "10"]],
             "weights": ["1", "1", "1", "1"],
             "knots": ["0", "0", "0", "0", "1", "1", "1", "1"]}]},
        {"id": "marked", "op": "imprint", "target": "b", "path": "p"}]),
    )
}

#[test]
fn a3_an_open_spline_on_the_top_divides_it_and_follows_an_edit() {
    let first = build(&a3(["7", "0", "10"]), None);
    faces(&first, 7, &[(origin("b", Role::End), 2)]);
    let second = build(&a3(["7", "2", "10"]), Some(first));
    faces(&second, 7, &[(origin("b", Role::End), 2)]);
    exported(&second, "a3");
    keeps_volume(&second, "b");
}

// B1: a line projected along -z onto the wall of a cylinder lying along x.
// The sheet runs both ways, so it meets the wall on top and underneath.
fn b1(y: &str) -> Recipe {
    recipe(
        "marked",
        json!([
        {"id": "c", "op": "cylinder", "radius": "10", "height": "40", "pose": along_x("0", "0", "0")},
        {"id": "p", "op": "path", "start": ["-5", y, "20"], "segments": [line("l", ["45", y, "20"])]},
        {"id": "marked", "op": "imprint", "target": "c", "path": "p", "direction": ["0", "0", "-1"],
         "faces": [{"face": {"step": "c", "role": {"side": {"segment": "wall"}}}}]}]),
    )
}

#[test]
fn b1_a_line_projected_onto_a_cylinder_wall_cuts_it_in_two() {
    let first = build(&b1("-3"), None);
    faces(
        &first,
        4,
        &[(side("c", "wall"), 2), (origin("c", Role::Start), 1)],
    );
    let second = build(&b1("4"), Some(first));
    faces(
        &second,
        4,
        &[(side("c", "wall"), 2), (origin("c", Role::End), 1)],
    );
    exported(&second, "b1");
    keeps_volume(&second, "c");
}

// B2: a line projected along -z across the top and a round on one edge.
fn b2(from: [&str; 3], to: [&str; 3]) -> Recipe {
    recipe(
        "marked",
        json!([block("b", ["40", "20", "20"]),
        {"id": "f", "op": "fillet", "body": "b", "edges": [{"between": [
            {"step": "b", "role": "end"},
            {"step": "b", "role": {"side": {"segment": "y_min"}}}]}], "radius": "6"},
        {"id": "p", "op": "path", "start": from, "segments": [line("l", to)]},
        {"id": "marked", "op": "imprint", "target": "f", "path": "p", "direction": ["0", "0", "-1"],
         "faces": [{"face": {"step": "b", "role": "end"}}, {"face": {"step": "f"}}]}]),
    )
}

#[test]
fn b2_a_line_projected_across_a_round_cuts_the_top_and_the_round() {
    let first = build(&b2(["10", "-5", "30"], ["30", "25", "30"]), None);
    faces(&first, 9, &[(origin("b", Role::End), 2)]);
    let second = build(&b2(["16", "-5", "30"], ["36", "25", "30"]), Some(first));
    faces(&second, 9, &[(origin("b", Role::End), 2)]);
    exported(&second, "b2");
    keeps_volume(&second, "f");
}

// B3: a hemisphere: a line across it from rim to rim, then a circle.
fn b3(radius: &str) -> Recipe {
    let r = Rational::parse(radius).unwrap();
    let neg = (-r.clone()).to_string();
    let pos = r.to_string();
    recipe(
        "marked",
        json!([
        {"id": "s", "op": "sphere", "radius": "10", "pose": pose("0", "0", "0")},
        {"id": "h", "op": "split", "target": "s", "plane": pose("0", "0", "0"), "keep": "above"},
        {"id": "p", "op": "path", "start": ["-15", "6", "20"], "segments": [line("l", ["15", "6", "20"])]},
        {"id": "lined", "op": "imprint", "target": "h", "path": "p", "direction": ["0", "0", "-1"],
         "faces": [{"face": {"step": "s"}}]},
        {"id": "c", "op": "path", "start": [pos, "0", "20"], "segments": [
            {"kind": "arc", "id": "a1", "centre": ["0", "0", "20"], "to": [neg, "0", "20"], "axis": ["0", "0", "1"]},
            {"kind": "arc", "id": "a2", "centre": ["0", "0", "20"], "to": [pos, "0", "20"], "axis": ["0", "0", "1"]}]},
        {"id": "marked", "op": "imprint", "target": "lined", "path": "c", "direction": ["0", "0", "-1"],
         "faces": [{"face": {"step": "s"}}]}]),
    )
}

#[test]
fn b3_a_line_and_a_circle_projected_onto_a_dome_cut_it_in_three() {
    let first = build(&b3("4"), None);
    faces(
        &first,
        4,
        &[(side("s", "wall"), 3), (origin("h", Role::Cut), 1)],
    );
    let second = build(&b3("5"), Some(first));
    faces(
        &second,
        4,
        &[(side("s", "wall"), 3), (origin("h", Role::Cut), 1)],
    );
    exported(&second, "b3");
    keeps_volume(&second, "h");
}

// C1: a block split by the sheet an arc sweeps along z.
fn c1(centre: [&str; 3], from: [&str; 3], to: [&str; 3], keep: &str) -> Recipe {
    recipe(
        "part",
        json!([block("b", ["20", "20", "10"]),
        {"id": "p", "op": "path", "start": from, "segments": [
            {"kind": "arc", "id": "a", "centre": centre, "to": to, "axis": ["0", "0", "-1"]}]},
        {"id": "part", "op": "split", "target": "b", "path": "p", "direction": ["0", "0", "1"], "keep": keep}]),
    )
}

#[test]
fn c1_an_arc_sheet_splits_a_block_and_follows_an_edit() {
    // The sheet's normal, the arc's tangent crossed with +z, points to the
    // arc's centre, so "above" keeps the part inside the circle.
    let first = build(
        &c1(
            ["10", "-5", "5"],
            ["-5", "-5", "5"],
            ["25", "-5", "5"],
            "above",
        ),
        None,
    );
    faces(&first, 6, &[(origin("part", Role::Cut), 1)]);
    assert_eq!(located(&first, ["10", "2", "5"]), Containment::Inside);
    assert_eq!(located(&first, ["10", "15", "5"]), Containment::Outside);
    let other = build(
        &c1(
            ["10", "-5", "5"],
            ["-5", "-5", "5"],
            ["25", "-5", "5"],
            "below",
        ),
        Some(first.clone()),
    );
    sides_sum(&first, &other, "b");
    exported(&first, "c1-above");
    exported(&other, "c1-below");
    let second = build(
        &c1(
            ["10", "-15", "5"],
            ["-15", "-15", "5"],
            ["35", "-15", "5"],
            "below",
        ),
        Some(other),
    );
    faces(&second, 6, &[(origin("part", Role::Cut), 1)]);
    assert_eq!(located(&second, ["10", "15", "5"]), Containment::Inside);
    assert_eq!(located(&second, ["10", "2", "5"]), Containment::Outside);
    exported(&second, "c1");
}

// C2: a block split by the sheet a cubic spline sweeps along z.
fn c2(control: [&str; 3], keep: &str) -> Recipe {
    recipe(
        "part",
        json!([block("b", ["20", "20", "10"]),
        {"id": "p", "op": "path", "start": ["-5", "6", "5"], "segments": [
            {"kind": "spline", "id": "s", "degree": 3,
             "control_points": [["-5", "6", "5"], control, ["15", "6", "5"], ["25", "14", "5"]],
             "weights": ["1", "1", "1", "1"],
             "knots": ["0", "0", "0", "0", "1", "1", "1", "1"]}]},
        {"id": "part", "op": "split", "target": "b", "path": "p", "direction": ["0", "0", "1"], "keep": keep}]),
    )
}

#[test]
fn c2_a_spline_sheet_splits_a_block_and_follows_an_edit() {
    // Travelling +x with +z, the sheet's normal points to -y.
    let first = build(&c2(["5", "14", "5"], "above"), None);
    faces(&first, 6, &[(origin("part", Role::Cut), 1)]);
    assert_eq!(located(&first, ["10", "1", "5"]), Containment::Inside);
    assert_eq!(located(&first, ["10", "19", "5"]), Containment::Outside);
    // A spline cut face has no volume integral or STEP writer here; the
    // sides are checked by exact point classification.
    export_refused(&first);
    let other = build(&c2(["5", "14", "5"], "below"), Some(first));
    assert_eq!(located(&other, ["10", "19", "5"]), Containment::Inside);
    assert_eq!(located(&other, ["10", "1", "5"]), Containment::Outside);
    let second = build(&c2(["5", "18", "5"], "below"), Some(other));
    faces(&second, 6, &[(origin("part", Role::Cut), 1)]);
    assert_eq!(located(&second, ["10", "19", "5"]), Containment::Inside);
}

// A block split by the sheet of a path whose segments join tangentially: a
// line in, a cubic spline written as two spans, a line out. Each sheet
// face's section of the top touches the next face along their shared ruling.
fn tangent_joins(keep: &str, out: &str) -> Recipe {
    let spline: Value = serde_json::from_str(r#"{"kind":"spline","id":"s","degree":3,"control_points":[["5","12","5"],["10","12","5"],["15","14","5"],["20","16","5"],["25","18","5"],["30","20","5"],["35","20","5"]],"weights":["1","1","1","1","1","1","1"],"knots":["0","0","0","0","1/2","1/2","1/2","1","1","1","1"]}"#).unwrap();
    recipe(
        "part",
        json!([block("b", ["40", "30", "10"]),
        {"id": "p", "op": "path", "start": ["-5", "12", "5"], "segments": [
            line("in", ["5", "12", "5"]), spline, line("out", [out, "20", "5"])]},
        {"id": "part", "op": "split", "target": "b", "path": "p", "direction": ["0", "0", "1"], "keep": keep}]),
    )
}

#[test]
fn a_sheet_with_tangent_joins_splits_a_block_and_follows_an_edit() {
    // Travelling +x with +z, the sheet's normal points to -y. Four sheet
    // faces cross the block: the line in, two spans and the line out.
    let first = build(&tangent_joins("above", "45"), None);
    faces(&first, 9, &[(origin("part", Role::Cut), 4)]);
    for (point, expected) in [
        (["2", "11", "5"], Containment::Inside),
        (["2", "13", "5"], Containment::Outside),
        (["20", "15", "5"], Containment::Inside),
        (["20", "17", "5"], Containment::Outside),
        (["38", "19", "5"], Containment::Inside),
        (["38", "21", "5"], Containment::Outside),
    ] {
        assert_eq!(located(&first, point), expected, "{point:?}");
    }
    let other = build(&tangent_joins("below", "50"), Some(first));
    faces(&other, 9, &[(origin("part", Role::Cut), 4)]);
    assert_eq!(located(&other, ["20", "17", "5"]), Containment::Inside);
    assert_eq!(located(&other, ["20", "15", "5"]), Containment::Outside);
}

// C3: a round bar along x split by the sheet an arc in the xz plane sweeps
// along y: a cylinder across a cylinder.
fn c3(centre_z: &str, keep: &str) -> Recipe {
    let z: Rational = Rational::parse(centre_z).unwrap();
    let end_z = z.to_string();
    recipe(
        "part",
        json!([
        {"id": "c", "op": "cylinder", "radius": "5", "height": "40", "pose": along_x("0", "0", "0")},
        {"id": "p", "op": "path", "start": ["-2", "0", end_z.clone()], "segments": [
            {"kind": "arc", "id": "a", "centre": ["20", "0", end_z.clone()], "to": ["42", "0", end_z],
             "axis": ["0", "1", "0"]}]},
        {"id": "part", "op": "split", "target": "c", "path": "p", "direction": ["0", "1", "0"], "keep": keep}]),
    )
}

#[test]
fn c3_a_cylindrical_sheet_splits_a_round_bar_and_follows_an_edit() {
    let first = build(&c3("-20", "above"), None);
    let built = first.built();
    assert_eq!(built.model.check(built.result), Vec::new());
    exported(&first, "c3-above");
    let other = build(&c3("-20", "below"), Some(first.clone()));
    sides_sum(&first, &other, "c");
    exported(&other, "c3-below");
    let second = build(&c3("-21", "below"), Some(other));
    let built = second.built();
    assert_eq!(built.model.check(built.result), Vec::new());
    exported(&second, "c3");
}

// C4: a slab split by a wavy sheet that dips into its top twice: two lenses
// above the sheet and the rest below. Each dip is a quadratic span, lowest
// at 7 + depth / 2.
fn c4(depth: &str, keep: &str) -> Recipe {
    recipe(
        "part",
        json!([block("b", ["40", "20", "10"]),
        {"id": "p", "op": "path", "start": ["-5", "10", "14"], "segments": [
            {"kind": "spline", "id": "w1", "degree": 2,
             "control_points": [["-5", "10", "14"], ["15/2", "10", depth], ["20", "10", "14"]],
             "weights": ["1", "1", "1"], "knots": ["0", "0", "0", "1", "1", "1"]},
            {"kind": "spline", "id": "w2", "degree": 2,
             "control_points": [["20", "10", "14"], ["65/2", "10", depth], ["45", "10", "14"]],
             "weights": ["1", "1", "1"], "knots": ["0", "0", "0", "1", "1", "1"]}]},
        {"id": "part", "op": "split", "target": "b", "path": "p", "direction": ["0", "1", "0"], "keep": keep}]),
    )
}

#[test]
fn c4_a_wavy_sheet_cuts_two_lenses_from_a_slab_and_follows_an_edit() {
    let first = build(&c4("2", "above"), None);
    let built = first.built();
    assert_eq!(built.model.check(built.result), Vec::new());
    assert_eq!(built.model.body(built.result).lumps.len(), 2);
    assert_eq!(located(&first, ["15/2", "5", "9"]), Containment::Inside);
    assert_eq!(located(&first, ["20", "5", "5"]), Containment::Outside);
    export_refused(&first);
    let other = build(&c4("2", "below"), Some(first));
    let built = other.built();
    assert_eq!(built.model.check(built.result), Vec::new());
    assert_eq!(built.model.body(built.result).lumps.len(), 1);
    assert_eq!(located(&other, ["20", "5", "5"]), Containment::Inside);
    let second = build(&c4("0", "below"), Some(other));
    let built = second.built();
    assert_eq!(built.model.check(built.result), Vec::new());
    assert_eq!(built.model.body(built.result).lumps.len(), 1);
    assert_eq!(
        located(&second, ["15/2", "5", "15/2"]),
        Containment::Outside
    );
}

// B4: a boss with a rounded top rim: a line through the axis, projected
// along -z, cuts the torus band along two meridians; the edit turns it.
fn b4(end: [&str; 2]) -> Recipe {
    let [x, y] = end;
    let from = [format!("-{x}"), format!("-{y}"), "20".to_owned()];
    recipe(
        "marked",
        json!([
        {"id": "c", "op": "cylinder", "radius": "10", "height": "10", "pose": pose("0", "0", "0")},
        {"id": "f", "op": "fillet", "body": "c", "edges": [{"between": [
            {"step": "c", "role": "end"},
            {"step": "c", "role": {"side": {"segment": "wall"}}}]}], "radius": "3"},
        {"id": "p", "op": "path", "start": from, "segments": [line("l", [x, y, "20"])]},
        {"id": "marked", "op": "imprint", "target": "f", "path": "p", "direction": ["0", "0", "-1"],
         "faces": [{"face": {"step": "f"}}]}]),
    )
}

#[test]
fn b4_a_line_projected_across_a_rounded_rim_cuts_the_torus_band() {
    let first = build(&b4(["15", "0"]), None);
    faces(&first, 5, &[(origin("c", Role::End), 1)]);
    let second = build(&b4(["12", "9"]), Some(first));
    faces(&second, 5, &[(origin("c", Role::End), 1)]);
    exported(&second, "b4");
    keeps_volume(&second, "f");
}

// B5: the spline face a split leaves on a block: a line projected along -z
// crosses it from its top edge to its bottom edge.
fn b5(x: &str) -> Recipe {
    recipe(
        "marked",
        json!([block("b", ["20", "20", "10"]),
        {"id": "p", "op": "path", "start": ["-5", "6", "5"], "segments": [
            {"kind": "spline", "id": "s", "degree": 3,
             "control_points": [["-5", "6", "5"], ["5", "14", "5"], ["15", "6", "5"], ["25", "14", "5"]],
             "weights": ["1", "1", "1", "1"],
             "knots": ["0", "0", "0", "0", "1", "1", "1", "1"]}]},
        {"id": "part", "op": "split", "target": "b", "path": "p", "direction": ["0", "0", "1"], "keep": "above"},
        {"id": "q", "op": "path", "start": [x, "-5", "20"], "segments": [line("l", [x, "25", "20"])]},
        {"id": "marked", "op": "imprint", "target": "part", "path": "q", "direction": ["0", "0", "-1"],
         "faces": [{"face": {"step": "part", "role": "cut"}}]}]),
    )
}

#[test]
fn b5_a_line_projected_onto_a_spline_face_cuts_it_and_follows_an_edit() {
    let first = build(&b5("10"), None);
    faces(&first, 7, &[(origin("part", Role::Cut), 2)]);
    let second = build(&b5("8"), Some(first));
    faces(&second, 7, &[(origin("part", Role::Cut), 2)]);
    assert_eq!(located(&second, ["10", "1", "5"]), Containment::Inside);
    export_refused(&second);
}

// C5, kernel only: a block split by an exact biquadratic saddle, a doubly
// curved sheet. A saddle too small to cut through the block refuses.
fn saddle(scale: &str, offset: &str) -> catallax_shapes::BSplineSurface {
    let [scale, offset] = [scale, offset].map(|v| Rational::parse(v).unwrap());
    let mut controls = Vec::new();
    for i in 0..3i64 {
        for j in 0..3i64 {
            let at = |k: i64| &(&scale * &Rational::from_i64(k)) + &offset;
            let z = Rational::from_ratio((i - 1) * (j - 1), 2).unwrap();
            controls.push(RPoint3::new(at(i), at(j), z).to_real());
        }
    }
    let knots = ["0", "0", "0", "1", "1", "1"].map(|v| Rational::parse(v).unwrap());
    catallax_shapes::BSplineSurface::new(
        [2, 2],
        [knots.to_vec(), knots.to_vec()],
        [3, 3],
        controls,
        vec![catallax_numbers::Real::one(); 9],
        &mut Decider::default(),
    )
    .unwrap()
}

#[test]
fn c5_an_exact_saddle_splits_a_block_and_a_small_one_refuses() {
    let block = recipe(
        "b",
        json!([{"id": "b", "op": "block", "size": ["4", "4", "2"], "pose": pose("-1", "-1", "-1")}]),
    );
    let checkpoint = build(&block, None);
    let built = checkpoint.built();
    let mut dec = Decider::default();
    let mut model = built.model.clone();
    let small = catallax_features::spline_sheet(&mut model, saddle("1", "0"), &mut dec).unwrap();
    let Err(refused) = catallax_boolean::split_by_sheet(&mut model, built.result, small, &mut dec)
    else {
        panic!("a saddle inside the block does not cut through");
    };
    assert_eq!(refused.refusal.code, "boolean.split-sheet-open");
    let large = catallax_features::spline_sheet(&mut model, saddle("4", "-3"), &mut dec).unwrap();
    let split = catallax_boolean::split_by_sheet(&mut model, built.result, large, &mut dec)
        .unwrap_or_else(|error| panic!("the saddle splits the block: {error:?}"));
    assert_eq!(split.pieces.len(), 2);
    for piece in &split.pieces {
        assert_eq!(model.check(piece.body), Vec::new());
        // The saddle's normal, u along x crossed with v along y, points up.
        let (inside, outside) = match piece.side {
            catallax_boolean::SheetSide::Front => (["0", "0", "1/2"], ["0", "0", "-1/2"]),
            catallax_boolean::SheetSide::Back => (["0", "0", "-1/2"], ["0", "0", "1/2"]),
            side => panic!("each piece lies on one side: {side:?}"),
        };
        for (point, want) in [
            (inside, Containment::Inside),
            (outside, Containment::Outside),
        ] {
            let [x, y, z] = point.map(|c| Rational::parse(c).unwrap());
            let found = classify_point(
                &mut model,
                piece.body,
                &RPoint3::new(x, y, z),
                &mut Decider::default(),
            );
            assert!(
                matches!(found, Outcome::Proven(found) if found == want),
                "{point:?}: {found:?}"
            );
        }
    }
}

#[test]
fn a_sheet_that_ends_inside_and_curves_that_divide_nothing_refuse() {
    // The arc ends at (15, -5), so its sheet stops inside the block.
    let open = refusal(&c1(
        ["10", "-5", "5"],
        ["-5", "-5", "5"],
        ["10", "10", "5"],
        "above",
    ));
    assert!(open.contains("boolean.split-sheet-open"), "{open}");
    // A line that ends inside the top divides nothing.
    let dangling = refusal(&a1(["5", "0", "10"], ["5", "12", "10"]));
    assert!(dangling.contains("boolean.imprint-open-end"), "{dangling}");
    // One rim-to-rim cut on the closed wall of an upright cylinder.
    let slit = refusal(&recipe(
        "marked",
        json!([
        {"id": "c", "op": "cylinder", "radius": "10", "height": "40", "pose": pose("0", "0", "0")},
        {"id": "p", "op": "path", "start": ["0", "-20", "50"], "segments": [line("l", ["0", "-5", "50"])]},
        {"id": "marked", "op": "imprint", "target": "c", "path": "p", "direction": ["0", "0", "-1"],
         "faces": [{"face": {"step": "c", "role": {"side": {"segment": "wall"}}}}]}]),
    ));
    assert!(slit.contains("boolean.imprint-slit"), "{slit}");
}

#[test]
fn imprint_and_split_tools_are_checked() {
    let parse = |steps: Value| {
        let doc =
            json!({"format": "catallax-recipe/6", "name": "bad", "result": "r", "steps": steps});
        Recipe::parse(&doc.to_string()).unwrap_err().to_string()
    };
    let b = block("b", ["1", "1", "1"]);
    let p = json!({"id": "p", "op": "path", "start": ["0", "0", "0"], "segments": [line("l", ["1", "0", "0"])]});
    let both =
        parse(json!([b, p, {"id": "r", "op": "imprint", "target": "b", "tool": "b", "path": "p"}]));
    assert!(both.contains("exactly one"), "{both}");
    let faces = parse(
        json!([b, p, {"id": "r", "op": "imprint", "target": "b", "path": "p",
        "faces": [{"face": {"step": "b"}}]}]),
    );
    assert!(faces.contains("direction"), "{faces}");
    let undirected = parse(
        json!([b, p, {"id": "r", "op": "split", "target": "b", "path": "p", "keep": "above"}]),
    );
    assert!(undirected.contains("direction"), "{undirected}");
    let zero = parse(
        json!([b, p, {"id": "r", "op": "split", "target": "b", "path": "p",
        "direction": ["0", "0", "0"], "keep": "above"}]),
    );
    assert!(zero.contains("zero"), "{zero}");
}
