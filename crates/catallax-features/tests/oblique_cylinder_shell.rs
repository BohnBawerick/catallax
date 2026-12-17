//! Shells and inward offsets of a cylinder cut by an oblique plane: exact
//! capped-cylinder cavities with an elliptical cap section.

use std::collections::BTreeMap;

use catallax_boolean::Containment;
use catallax_features::{BuildError, Built, evaluate};
use catallax_numbers::{BudgetPolicy, Decider, Outcome, Rational};
use catallax_recipe::Recipe;
use catallax_shapes::{Curve, RPoint3, Surface};
use serde_json::{Value, json};

fn decider() -> Decider {
    Decider::new(BudgetPolicy {
        max_work: 20_000_000,
        ..Default::default()
    })
}

fn r(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}

/// The radius 5 cylinder of height 16 cut by the plane through (0, 0, 8)
/// with unit normal (336/625, 0, 527/625), the stock of the
/// `oblique-cylinder` fillet case.
fn recipe(last: Value) -> Recipe {
    Recipe::parse(
        &json!({
            "format": "catallax-recipe/4", "name": "oblique cylinder distance",
            "steps": [
                {"id":"c","op":"cylinder","radius":"5","height":"16",
                 "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
                {"id":"section","op":"sketch",
                 "plane":{"rotation":["24/25","0","7/25","0"],"translation":["0","0","8"]},
                 "loops":[[{"kind":"line","id":"0","to":["30","-30"]},
                           {"kind":"line","id":"1","to":["30","30"]},
                           {"kind":"line","id":"2","to":["-30","30"]},
                           {"kind":"line","id":"3","to":["-30","-30"]}]]},
                {"id":"cut","op":"extrude","profile":"section","distance":"30"},
                {"id":"j","op":"boolean","kind":"subtract","target":"c","tool":"cut"},
                last
            ],
            "result": "out"
        })
        .to_string(),
    )
    .unwrap()
}

fn shell(open: &[Value]) -> Recipe {
    recipe(json!({"id":"out","op":"shell","body":"j","open":open,"thickness":"1"}))
}

fn bottom() -> Value {
    json!({"face":{"step":"c","role":"start"}})
}
fn top() -> Value {
    json!({"face":{"step":"cut","role":"start"}})
}
fn wall() -> Value {
    json!({"face":{"step":"c","role":{"side":{"segment":"wall"}}}})
}

fn build(recipe: &Recipe) -> Built {
    let built = evaluate(recipe, &mut decider()).unwrap();
    assert_eq!(built.model.check(built.result), vec![]);
    built
}

fn kinds(built: &Built) -> BTreeMap<&'static str, usize> {
    let mut found = BTreeMap::new();
    for face in built.model.faces_of_body(built.result) {
        let kind = match built.model.geom().surface(built.model.face(face).surface) {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            _ => "other",
        };
        *found.entry(kind).or_insert(0) += 1;
    }
    found
}

fn ellipses(built: &Built) -> usize {
    built
        .model
        .edges_of_body(built.result)
        .into_iter()
        .filter(|edge| {
            matches!(
                built.model.geom().curve(built.model.edge(*edge).curve),
                Curve::Ellipse(_)
            )
        })
        .count()
}

/// `pi * coefficient`, checked against the measured volume enclosure.
fn assert_volume(built: &Built, coefficient: Rational) {
    let mass = catallax_measure::mass_properties(
        &built.model,
        built.result,
        &Default::default(),
        &mut decider(),
    )
    .unwrap();
    let below = &coefficient * &r("3.14159265358979");
    let above = &coefficient * &r("3.14159265358980");
    let volume = &mass.value.volume;
    assert!(
        volume.lo <= above && volume.hi >= below,
        "[{}, {}] against {} pi",
        volume.lo,
        volume.hi,
        coefficient
    );
}

fn assert_material(built: &mut Built, points: &[([&str; 3], Containment)]) {
    let mut dec = decider();
    for (point, want) in points {
        let p = RPoint3::new(r(point[0]), r(point[1]), r(point[2]));
        assert!(
            matches!(
                catallax_boolean::classify_point(&mut built.model, built.result, &p, &mut dec),
                Outcome::Proven(actual) if actual == *want
            ),
            "{point:?}"
        );
    }
}

// The top plane meets the axis at z = 8 and its inset by 1 at z = 8 - 625/527.
// Volumes are pi r^2 times the axial height between the caps.
#[test]
fn closed_shell_leaves_a_capped_cylinder_void() {
    let mut built = build(&shell(&[]));
    assert_eq!(
        kinds(&built),
        BTreeMap::from([("cylinder", 2), ("plane", 4)])
    );
    assert_eq!(ellipses(&built), 2);
    // 200 pi less 16 pi (7 - 625/527).
    assert_volume(&built, r("56376/527"));
    use Containment::{Inside, Outside};
    assert_material(
        &mut built,
        &[
            (["0", "0", "4"], Outside),
            (["9/2", "0", "4"], Inside),
            (["0", "0", "1/2"], Inside),
            (["0", "0", "15/2"], Inside),
            (["0", "0", "-1/2"], Outside),
            (["0", "0", "17/2"], Outside),
        ],
    );
}

#[test]
fn shell_open_at_the_flat_base_keeps_a_rim() {
    let mut built = build(&shell(&[bottom()]));
    // The rim keeps the base's plane; both tops keep theirs.
    assert_eq!(
        kinds(&built),
        BTreeMap::from([("cylinder", 2), ("plane", 3)])
    );
    assert_eq!(ellipses(&built), 2);
    // 200 pi less 16 pi (8 - 625/527).
    assert_volume(&built, r("47944/527"));
    use Containment::{Inside, Outside};
    assert_material(
        &mut built,
        &[
            (["0", "0", "1/2"], Outside),
            (["9/2", "0", "1/2"], Inside),
            (["0", "0", "15/2"], Inside),
            (["0", "0", "4"], Outside),
        ],
    );
}

#[test]
fn inward_offset_is_the_closed_cavity() {
    let built = build(&recipe(
        json!({"id":"out","op":"offset","body":"j","distance":"-1"}),
    ));
    assert_eq!(
        kinds(&built),
        BTreeMap::from([("cylinder", 1), ("plane", 2)])
    );
    assert_volume(&built, r("49024/527"));
}

#[test]
fn openings_that_need_a_pipe_keep_a_named_refusal() {
    for open in [vec![top()], vec![wall()], vec![bottom(), top()]] {
        let Err(BuildError::Geometry { refusal, .. }) = evaluate(&shell(&open), &mut decider())
        else {
            panic!("{open:?} built");
        };
        assert_eq!(refusal.code, "distance.cylinder-domain", "{refusal:?}");
        assert!(refusal.detail.contains("pipe"), "{refusal:?}");
    }
}

#[test]
fn shell_answers_export_without_marks() {
    for open in [vec![], vec![bottom()]] {
        let built = build(&shell(&open));
        let mut bytes = Vec::new();
        let answer = catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            &mut Decider::default(),
            &mut bytes,
        )
        .unwrap();
        assert!(answer.marks.is_empty(), "{:?}", answer.marks);
        let text = String::from_utf8(bytes).unwrap();
        assert_eq!(text.matches("ELLIPSE(").count(), 2);
    }
}
