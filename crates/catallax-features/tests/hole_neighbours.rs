//! Countersinks, drill points and plain holes beside other cylinders and cones.
use catallax_boolean::{Containment, classify_point};
use catallax_features::evaluate;
use catallax_field::{Location, Plan, Workspace};
use catallax_numbers::{Ball, Decider, Rational, with_operation_budget};
use catallax_recipe::{Origin, Recipe, Role};
use catallax_shapes::{RPoint3, Surface};
use serde_json::{Value, json};

// Identity, exact axis swap plus translation, and the app's corner placement.
const PLACEMENTS: [u8; 3] = [0, 1, 2];

fn q(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}
fn place(moved: u8, [x, y, z]: [&str; 3]) -> [Rational; 3] {
    match moved {
        0 => [q(x), q(y), q(z)],
        1 => [q(x) + q("7"), -q(z) + q("11"), q(y) - q("13")],
        2 => [q(x) + q("30"), q(y) + q("20"), q(z)],
        _ => unreachable!(),
    }
}
fn direction(moved: u8, [x, y, z]: [&str; 3]) -> Value {
    let [x, y, z] = [q(x), q(y), q(z)];
    let v = if moved == 1 { [x, -z, y] } else { [x, y, z] };
    json!(v.map(|c| c.to_string()))
}
fn pose(moved: u8, translation: [&str; 3]) -> Value {
    let rotation = if moved == 1 {
        ["1", "1", "0", "0"]
    } else {
        ["1", "0", "0", "0"]
    };
    let t = place(moved, translation);
    json!({"rotation":rotation,"translation":t.map(|c| c.to_string())})
}
fn hole(
    moved: u8,
    target: &str,
    at: &[[&str; 2]],
    depth: Value,
    tip: Value,
    head: Option<Value>,
) -> Value {
    let at: Vec<_> = at
        .iter()
        .enumerate()
        .map(|(i, [x, y])| {
            json!({"id":format!("h{i}"),"point":place(moved, [x, y, "10"]).map(|c| c.to_string()),
                "direction":direction(moved, ["0", "0", "-1"])})
        })
        .collect();
    let mut h = json!({"id":"hole","op":"hole","target":target,"at":at,"diameter":"4","depth":depth,"tip":tip});
    if let Some(head) = head {
        h["head"] = head;
    }
    h
}
fn boss(moved: u8) -> [Value; 2] {
    [
        json!({"id":"boss","op":"cylinder","radius":"5","height":"10","pose":pose(moved, ["15","0","10"])}),
        json!({"id":"body","op":"boolean","kind":"union","target":"plate","tool":"boss"}),
    ]
}

// Builds a 60 x 40 x 10 plate, then the steps, under the application's
// operation allowance. Each probe is checked against the independent field.
fn check(name: &str, moved: u8, mut steps: Vec<Value>, probes: &[([&str; 3], bool)]) {
    let result = steps.last().unwrap()["id"].clone();
    steps.insert(
        0,
        json!({"id":"plate","op":"block","size":["60","40","10"],"pose":pose(moved, ["-30","-20","0"])}),
    );
    let recipe = Recipe::parse(
        &json!({"format":"catallax-recipe/3","name":name,"steps":steps,"result":result})
            .to_string(),
    )
    .unwrap();
    let (built, work) = catallax_numbers::with_operation_budget(100_000_000, || {
        evaluate(&recipe, &mut Decider::default())
    });
    let mut built = built.unwrap_or_else(|e| panic!("{name}, moved {moved}: {e}: {work:?}"));
    assert!(!work.exhausted, "{name}");
    assert!(built.model.check(built.result).is_empty(), "{name}");
    assert!(built.model.body(built.result).marks.is_empty(), "{name}");
    let field = Plan::compile(&recipe).unwrap();
    let mut workspace = Workspace::default();
    for (point, material) in probes {
        let [x, y, z] = place(moved, *point);
        let point = RPoint3::new(x, y, z);
        let expected = if *material {
            (Containment::Inside, Location::Inside)
        } else {
            (Containment::Outside, Location::Outside)
        };
        assert_eq!(
            classify_point(
                &mut built.model,
                built.result,
                &point,
                &mut Decider::default()
            )
            .proven(),
            Some(&expected.0),
            "{name}, moved {moved}, {point:?}"
        );
        assert_eq!(
            field.proven(&point, &mut workspace).location,
            expected.1,
            "{name}, moved {moved}, {point:?}"
        );
    }
}

#[test]
fn two_blind_drill_points_in_one_feature_build_within_the_allowance() {
    // The 118 degree tip cones have irrational slopes. Each hole's entry ring
    // lies far from the other hole's whole double cone.
    for moved in PLACEMENTS {
        for spacing in [["-10", "10"], ["-3", "3"]] {
            let at = [[spacing[0], "0"], [spacing[1], "0"]];
            check(
                "two drill points",
                moved,
                vec![hole(
                    moved,
                    "plate",
                    &at,
                    json!({"blind":"5"}),
                    json!({"cone":"118"}),
                    None,
                )],
                &[
                    ([spacing[0], "0", "7"], false),
                    ([spacing[1], "0", "7"], false),
                    ([spacing[1], "0", "4"], false),
                    ([spacing[1], "0", "3"], true),
                    ([spacing[1], "5/2", "7"], true),
                    (["0", "0", "1"], true),
                ],
            );
        }
    }
}

#[test]
fn countersinks_and_drill_points_build_beside_a_boss() {
    for moved in PLACEMENTS {
        for (tip, depth, head) in [
            (
                json!("flat"),
                json!("through"),
                Some(json!({"countersink":{"diameter":"8","angle":"90"}})),
            ),
            (
                json!("flat"),
                json!("through"),
                Some(json!({"countersink":{"diameter":"8","angle":"82"}})),
            ),
            (json!({"cone":"118"}), json!({"blind":"5"}), None),
        ] {
            let [boss, body] = boss(moved);
            check(
                "beside a boss",
                moved,
                vec![
                    boss,
                    body,
                    hole(moved, "body", &[["-15", "0"]], depth, tip, head),
                ],
                &[
                    (["-15", "0", "6"], false),
                    (["-15", "3", "1"], true),
                    (["15", "0", "15"], true),
                    (["15", "6", "15"], false),
                ],
            );
        }
    }
}

#[test]
fn a_countersink_builds_beside_a_bore() {
    for moved in PLACEMENTS {
        check(
            "beside a bore",
            moved,
            vec![
                json!({"id":"bore","op":"cylinder","radius":"5","height":"10","pose":pose(moved, ["15","0","0"])}),
                json!({"id":"body","op":"boolean","kind":"subtract","target":"plate","tool":"bore"}),
                hole(
                    moved,
                    "body",
                    &[["-15", "0"]],
                    json!("through"),
                    json!("flat"),
                    Some(json!({"countersink":{"diameter":"8","angle":"90"}})),
                ),
            ],
            &[
                (["-15", "3", "19/2"], false),
                (["-15", "3", "1"], true),
                (["15", "0", "5"], false),
                (["15", "6", "5"], true),
            ],
        );
    }
}

#[test]
fn a_plain_hole_builds_beside_a_bevel_cone() {
    for moved in PLACEMENTS {
        let [boss, body] = boss(moved);
        check(
            "beside a bevel",
            moved,
            vec![
                boss,
                body,
                json!({"id":"bevel","op":"chamfer","body":"body","distance":"1","edges":[{"between":[
                    {"step":"boss","role":"end"},{"step":"boss","role":{"side":{"segment":"wall"}}}]}]}),
                hole(
                    moved,
                    "bevel",
                    &[["-15", "0"]],
                    json!("through"),
                    json!("flat"),
                    None,
                ),
            ],
            &[
                (["-15", "0", "5"], false),
                (["-15", "3", "5"], true),
                (["15", "0", "39/2"], true),
                (["15", "19/4", "79/4"], false),
            ],
        );
    }
}

// Quaternion (1, 2, 3, 4) as an exact matrix acting on columns, and its offset.
const COLLAR_ROTATION: [[&str; 3]; 3] = [
    ["-2/3", "2/15", "11/15"],
    ["2/3", "-1/3", "2/3"],
    ["1/3", "14/15", "2/15"],
];
const COLLAR_OFFSET: [&str; 3] = ["7", "11", "-13"];

fn collar_vector(moved: bool, v: [&str; 3]) -> [Rational; 3] {
    let v = v.map(q);
    if !moved {
        return v;
    }
    COLLAR_ROTATION
        .map(|row| (0..3).fold(Rational::zero(), |sum, i| sum + q(row[i]) * v[i].clone()))
}
fn collar_point(moved: bool, p: [&str; 3]) -> [Rational; 3] {
    let [x, y, z] = collar_vector(moved, p);
    if !moved {
        return [x, y, z];
    }
    let [a, b, c] = COLLAR_OFFSET.map(q);
    [x + a, y + b, z + c]
}
fn strings(v: [Rational; 3]) -> Value {
    json!(v.map(|c| c.to_string()))
}

// P2's turned collar with one hole of the given centre and direction.
fn collar(moved: bool, point: [&str; 3], direction: [&str; 3]) -> Recipe {
    let plane = if moved {
        json!({"rotation":["1","2","3","4"],"translation":COLLAR_OFFSET})
    } else {
        json!({"rotation":["1","0","0","0"],"translation":["0","0","0"]})
    };
    let side = |segment: &str| json!({"step":"ring","role":{"side":{"segment":segment}}});
    Recipe::parse(
        &json!({"format":"catallax-recipe/3","name":"collar plain hole","steps":[
            {"id":"section","op":"sketch","plane":plane,"loops":[[
                {"kind":"line","id":"bottom","to":["12","0"]},
                {"kind":"line","id":"right","to":["12","12"]},
                {"kind":"line","id":"top","to":["6","12"]},
                {"kind":"line","id":"left","to":["6","0"]}
            ]]},
            {"id":"ring","op":"revolve","profile":"section","axis":{
                "point":strings(collar_point(moved, ["0", "0", "0"])),
                "direction":strings(collar_vector(moved, ["0", "1", "0"]))},"angle":"360"},
            {"id":"collar","op":"chamfer","body":"ring","distance":"1","edges":[
                {"between":[side("right"), side("bottom")]},
                {"between":[side("right"), side("top")]}
            ]},
            {"id":"drilled","op":"hole","target":"collar","at":[{"id":"radial-0",
                "point":strings(collar_point(moved, point)),
                "direction":strings(collar_vector(moved, direction))}],
                "diameter":"2","depth":"through","tip":"flat"}
        ],"result":"drilled"})
        .to_string(),
    )
    .unwrap()
}

mod cylinder_span {
    use super::*;
    use catallax_features::hole::HoleTool;
    use catallax_recipe::{HolePart, Operation};

    fn compile(recipe: &Recipe, bound: &str) -> HoleTool {
        let Operation::Hole {
            at,
            diameter,
            depth,
            tip,
            head,
            ..
        } = &recipe.steps.last().unwrap().op
        else {
            panic!("expected a final Hole step")
        };
        HoleTool::new(
            &at[0],
            diameter.value(),
            depth,
            tip,
            head.as_ref(),
            &q(bound),
            &catallax_features::AnglePlan::default(),
            &mut Decider::default(),
        )
        .unwrap()
    }

    #[test]
    fn through_span_uses_authored_origin_and_preserves_both_part_intervals() {
        for (point, direction, extent) in [
            (["10", "12", "0"], ["0", "-1", "0"], "49"),
            (["21/2", "12", "0"], ["0", "-1", "0"], "99/2"),
            (["21/2", "12", "0"], ["1", "-1", "1"], "99/2"),
        ] {
            let tool = compile(&collar(false, point, direction), "26");
            let span = tool.cylinder_span().unwrap();
            assert_eq!(span.interval_mm, [-q(extent), q(extent)]);
            assert_eq!(span.bands.len(), 2);
            assert_eq!(span.bands[0].part, HolePart::Entry);
            assert_eq!(span.bands[0].interval_mm, [-q(extent), q("0")]);
            assert_eq!(span.bands[1].part, HolePart::Wall);
            assert_eq!(span.bands[1].interval_mm, [q("0"), q(extent)]);
            for (actual, expected) in [
                (&span.cylinder.origin.x, point[0]),
                (&span.cylinder.origin.y, point[1]),
                (&span.cylinder.origin.z, point[2]),
            ] {
                assert_eq!(actual.as_rational(), Some(q(expected)));
            }
        }
    }

    #[test]
    fn posed_algebraic_axis_and_compiled_seam_are_retained() {
        for moved in [false, true] {
            let tool = compile(&collar(moved, ["21/2", "12", "0"], ["1", "-1", "1"]), "100");
            let span = tool.cylinder_span().unwrap();
            for (actual, expected) in [
                (&span.cylinder.axis.x, &tool.axis.x),
                (&span.cylinder.axis.y, &tool.axis.y),
                (&span.cylinder.axis.z, &tool.axis.z),
                (&span.cylinder.ref_dir.x, &tool.reference.x),
                (&span.cylinder.ref_dir.y, &tool.reference.y),
                (&span.cylinder.ref_dir.z, &tool.reference.z),
            ] {
                assert!(actual.same_definition(expected));
            }
            assert!(span.cylinder.axis.x.as_rational().is_none());
            let norm = Decider::default()
                .enclose_at(&span.cylinder.axis.norm_squared(), 128)
                .unwrap();
            assert!(norm.lo() <= q("1") && norm.hi() >= q("1"));
            assert!(norm.hi() - norm.lo() < q("1e-30"));
        }
    }

    #[test]
    fn heads_and_conical_tips_do_not_collapse_into_one_cylinder() {
        let plain =
            serde_json::to_value(collar(false, ["9", "12", "0"], ["0", "-1", "0"])).unwrap();
        for (depth, tip, head) in [
            (json!({"blind":"4"}), json!({"cone":"118"}), None),
            (
                json!("through"),
                json!("flat"),
                Some(json!({"counterbore":{"diameter":"4","depth":"2"}})),
            ),
            (
                json!("through"),
                json!("flat"),
                Some(json!({"countersink":{"diameter":"4","angle":"82"}})),
            ),
        ] {
            let mut value = plain.clone();
            let hole = &mut value["steps"][3];
            hole["depth"] = depth;
            hole["tip"] = tip;
            if let Some(head) = head {
                hole["head"] = head;
            }
            let recipe = Recipe::parse(&value.to_string()).unwrap();
            assert!(compile(&recipe, "26").cylinder_span().is_none());
        }
    }
}

#[test]
fn a_plain_hole_strictly_inside_a_bevel_ring_builds() {
    // The hole's radial extent is [a - 1, a + 1] and each bevel's is [11, 12].
    for moved in [false, true] {
        for a in ["9", "9999/1000"] {
            let recipe = collar(moved, [a, "12", "0"], ["0", "-1", "0"]);
            let (built, work) =
                with_operation_budget(20_000_000, || evaluate(&recipe, &mut Decider::default()));
            let mut built = built.unwrap_or_else(|e| panic!("{a}, moved {moved}: {e}: {work:?}"));
            assert!(!work.exhausted);
            assert!(built.model.check(built.result).is_empty());
            assert!(built.model.body(built.result).marks.is_empty());

            let field = Plan::compile(&recipe).unwrap();
            let mut workspace = Workspace::default();
            for (point, material) in [
                ([a, "6", "0"], false),
                ([a, "6", "3/2"], true),
                (["0", "6", "0"], false),
                (["47/4", "47/4", "0"], false),
                (["11", "47/4", "0"], true),
            ] {
                let [x, y, z] = collar_point(moved, point);
                let point = RPoint3::new(x, y, z);
                let (solid, located) = if material {
                    (Containment::Inside, Location::Inside)
                } else {
                    (Containment::Outside, Location::Outside)
                };
                assert_eq!(
                    classify_point(
                        &mut built.model,
                        built.result,
                        &point,
                        &mut Decider::default()
                    )
                    .proven(),
                    Some(&solid),
                    "{a}, moved {moved}, {point:?}"
                );
                assert_eq!(
                    field.proven(&point, &mut workspace).location,
                    located,
                    "{a}, moved {moved}, {point:?}"
                );
            }

            let origin = |value: Value| serde_json::from_value::<Origin>(value).unwrap();
            let wall =
                origin(json!({"step":"drilled","role":{"hole":{"at":"radial-0","part":"wall"}}}));
            let faces = built.model.faces_of_body(built.result);
            let named = |origin: &Origin| {
                faces
                    .iter()
                    .copied()
                    .filter(|f| built.model.face_origins(*f).contains(origin))
                    .collect::<Vec<_>>()
            };
            let walls = named(&wall);
            assert_eq!(walls.len(), 1);
            assert!(matches!(
                built
                    .model
                    .geom()
                    .surface(built.model.face(walls[0]).surface),
                Surface::Cylinder(_)
            ));
            let origins: Vec<_> = faces
                .iter()
                .flat_map(|f| built.model.face_origins(*f))
                .collect();
            assert!(
                origins
                    .iter()
                    .all(|o| !matches!(o.role, Role::Hole { .. }) || **o == wall),
                "{origins:?}"
            );
            let mut bevels: Vec<_> = origins
                .iter()
                .filter(|o| matches!(o.role, Role::Bevel { .. }))
                .collect();
            bevels.sort();
            bevels.dedup();
            assert_eq!(bevels.len(), 2, "{origins:?}");
            for segment in ["right", "left"] {
                let side = origin(json!({"step":"ring","role":{"side":{"segment":segment}}}));
                assert!(!named(&side).is_empty(), "{segment}: {origins:?}");
            }

            let volume = catallax_measure::volume(
                &built.model,
                built.result,
                &Default::default(),
                &mut Decider::default(),
            )
            .unwrap()
            .value;
            let expected = Ball::from_rational(&q("3782/3"), 128) * Ball::pi(128);
            assert!(volume.lo <= expected.hi() && expected.lo() <= volume.hi);
            assert!(volume.width() <= q("1/200"));
        }
    }
}

/// A built body's checks, its volume against an independent value and each
/// probe against the exact classifier and the independent field. Some probes
/// sit on a cone's axis beyond its apex, so a classification ray from them
/// can pass through the apex and must give way to another ray.
fn check_built(name: &str, recipe: &Recipe, volume: &Rational, probes: &[([Rational; 3], bool)]) {
    let (built, work) =
        with_operation_budget(100_000_000, || evaluate(recipe, &mut Decider::default()));
    let mut built = built.unwrap_or_else(|e| panic!("{name}: {e}: {work:?}"));
    assert!(!work.exhausted, "{name}: {work:?}");
    assert!(built.model.check(built.result).is_empty(), "{name}");
    assert!(built.model.body(built.result).marks.is_empty(), "{name}");
    let measured = catallax_measure::volume(
        &built.model,
        built.result,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    let slack = q("1/1000000000");
    assert!(
        measured.lo <= volume + &slack && volume - &slack <= measured.hi,
        "{name}: {measured:?} against {volume}"
    );
    assert!(measured.width() <= q("1/1000000"), "{name}: {measured:?}");
    let field = Plan::compile(recipe).unwrap();
    let mut workspace = Workspace::default();
    for (point, material) in probes {
        let [x, y, z] = point.clone();
        let point = RPoint3::new(x, y, z);
        let (solid, located) = if *material {
            (Containment::Inside, Location::Inside)
        } else {
            (Containment::Outside, Location::Outside)
        };
        let classified = classify_point(
            &mut built.model,
            built.result,
            &point,
            &mut Decider::default(),
        );
        assert_eq!(
            classified.proven(),
            Some(&solid),
            "{name}, {point:?}: {classified:?}"
        );
        assert_eq!(
            field.proven(&point, &mut workspace).location,
            located,
            "{name}, {point:?}"
        );
    }
}

#[test]
fn a_hole_meeting_a_bevel_builds() {
    // The hole's radial extent is [a - 1, a + 1] and each bevel runs from
    // radius 11 at the collar's end faces to 12. At a = 10 the hole touches
    // each bevel at one point and removes a whole cylinder, 3782 pi / 3 left.
    // At a = 21/2 it cuts both bevels. Its volume integrates the area of the
    // hole's disc inside the outer radius over the height, with the circle
    // intersection area in closed form, split where the disc turns tangent to
    // the outer circle (mpmath, 50 digits).
    let crossed = Ball::from_rational(&q("3960.762306088196772368338"), 128);
    for moved in [false, true] {
        for (a, volume) in [
            ("10", Ball::from_rational(&q("3782/3"), 128) * Ball::pi(128)),
            ("21/2", crossed.clone()),
        ] {
            let recipe = collar(moved, [a, "12", "0"], ["0", "-1", "0"]);
            let mut probes = vec![
                ([a, "6", "0"], false),
                ([a, "6", "3/2"], true),
                (["0", "6", "0"], false),
            ];
            // Just outside the hole by its upper bevel, and just beyond that bevel.
            if a == "10" {
                probes.extend([
                    (["221/20", "119/10", "0"], true),
                    (["227/20", "119/10", "0"], false),
                ]);
            } else {
                probes.extend([
                    (["58/5", "56/5", "0"], true),
                    (["58/5", "23/2", "0"], false),
                ]);
            }
            let probes: Vec<_> = probes
                .into_iter()
                .map(|(point, material)| (collar_point(moved, point), material))
                .collect();
            check_built(
                &format!("{a}, moved {moved}"),
                &recipe,
                &volume.mid(),
                &probes,
            );
        }
    }
}

#[test]
fn a_skew_hole_meeting_a_bevel_keeps_its_typed_refusal() {
    // The skew unit axis is irrational, so exact rational source admission
    // names its missing proof before a native window can be constructed.
    let recipe = collar(false, ["21/2", "12", "0"], ["1", "-1", "1"]);
    let (built, work) =
        with_operation_budget(20_000_000, || evaluate(&recipe, &mut Decider::default()));
    assert!(!work.exhausted, "{work:?}");
    match built {
        Err(catallax_features::BuildError::Geometry { step, refusal }) => {
            assert_eq!(step.as_str(), "drilled");
            assert_eq!(refusal.code, "intersect.trace-native-cover");
        }
        other => panic!("{:?}", other.map(|_| "built")),
    }
}

fn countersunk(id: &str, target: &str, points: &[[&str; 3]], diameter: &str, head: &str) -> Value {
    let at: Vec<_> = points
        .iter()
        .enumerate()
        .map(|(i, point)| json!({"id":format!("h{i}"),"point":point,"direction":["0","0","-1"]}))
        .collect();
    json!({"id":id,"op":"hole","target":target,"at":at,"diameter":diameter,"depth":"through",
        "tip":"flat","head":{"countersink":{"diameter":head,"angle":"90"}}})
}

fn recipe_of(steps: Vec<Value>) -> Recipe {
    let result = steps.last().unwrap()["id"].clone();
    Recipe::parse(
        &json!({"format":"catallax-recipe/6","name":"countersinks","steps":steps,"result":result})
            .to_string(),
    )
    .unwrap()
}

#[test]
fn the_apps_countersink_off_the_boss_axis_builds() {
    // SolidDraft's countersink scenario: a 60 x 40 x 5 plate with two
    // countersinks, a radius 8 boss and a third countersink, then a 90 degree
    // countersink 6 from the boss axis on its end. Its cone meets the boss wall
    // with parallel axes, and the earlier countersink's cone with an equal
    // slope. The plate and boss come as SolidDraft writes them and as solids.
    let identity = json!({"rotation":["1","0","0","0"],"translation":["0","0","0"]});
    let plane = |z: &str| json!({"rotation":["-1","0","0","0"],"translation":["0","0",z]});
    let solids = vec![
        json!({"id":"plate","op":"block","size":["60","40","5"],"pose":identity}),
        json!({"id":"boss","op":"cylinder","radius":"8","height":"10",
            "pose":{"rotation":["1","0","0","0"],"translation":["30","20","5"]}}),
    ];
    let sketched = vec![
        json!({"id":"plate_sketch","op":"sketch","plane":plane("0"),"loops":[[
            {"id":"a","kind":"line","to":["60","0"]},{"id":"b","kind":"line","to":["60","40"]},
            {"id":"c","kind":"line","to":["0","40"]},{"id":"d","kind":"line","to":["0","0"]}]]}),
        json!({"id":"plate","op":"extrude","profile":"plate_sketch","direction":["0","0","1"],"distance":"5"}),
        json!({"id":"boss_sketch","op":"sketch","plane":plane("5"),"loops":[[
            {"id":"c","kind":"circle","centre":["30","20"],"radius":"8"}]]}),
        json!({"id":"boss","op":"extrude","profile":"boss_sketch","direction":["0","0","1"],"distance":"10"}),
    ];
    // The plate and boss less the four countersunk holes, the last as the
    // boss's area integral: 12000 + 3085 pi / 6 - 225 pi / 8 - I, with I the
    // countersink's area inside the boss from z = 12.5 to 15 (mpmath, 40 digits).
    let volume = q("13472.321415862962433");
    let probes = [
        (["30", "26", "14"], false),
        (["30", "559/20", "27/2"], false),
        (["30", "20", "14"], true),
        (["30", "26", "1"], false),
        (["30", "57/2", "1"], true),
        (["34", "20", "10"], true),
    ]
    .map(|(point, material)| (point.map(q), material));
    for (name, base) in [("solids", solids), ("sketches", sketched)] {
        let mut steps = base;
        steps.insert(
            steps.iter().position(|step| step["id"] == "boss").unwrap()
                - usize::from(name == "sketches"),
            countersunk(
                "h1",
                "plate",
                &[["15", "20", "5"], ["45", "20", "5"]],
                "5",
                "9",
            ),
        );
        steps.extend([
            json!({"id":"u","op":"boolean","kind":"union","target":"h1","tool":"boss"}),
            countersunk("h2", "u", &[["30", "34", "5"]], "5", "8"),
            countersunk("h3", "h2", &[["30", "26", "15"]], "3", "8"),
        ]);
        check_built(name, &recipe_of(steps), &volume, &probes);
    }
}

#[test]
fn countersinks_of_one_angle_with_overlapping_mouths_build() {
    // Two 90 degree countersinks, radius 4 at the face over holes of radius
    // 1.5, through a 5 mm plate. Their cones meet in a hyperbola branch of
    // their pencil. The volumes integrate the union of the two discs over the
    // plate's depth (mpmath, 40 digits); mouths 8 apart only touch.
    let plate = json!({"id":"plate","op":"block","size":["60","40","5"],
        "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}});
    for (name, steps, volume) in [
        (
            "one feature",
            vec![
                plate.clone(),
                countersunk(
                    "h",
                    "plate",
                    &[["20", "20", "5"], ["26", "20", "5"]],
                    "3",
                    "8",
                ),
            ],
            "11840.505598129563267",
        ),
        (
            "one after the other",
            vec![
                plate.clone(),
                countersunk("h1", "plate", &[["20", "20", "5"]], "3", "8"),
                countersunk("h2", "h1", &[["26", "20", "5"]], "3", "8"),
            ],
            "11840.505598129563267",
        ),
        (
            "touching mouths",
            vec![
                plate.clone(),
                countersunk(
                    "h",
                    "plate",
                    &[["20", "20", "5"], ["28", "20", "5"]],
                    "3",
                    "8",
                ),
            ],
            "11837.684379564527349",
        ),
    ] {
        let probes = [
            (["23", "20", "49/10"], false),
            (["24", "20", "49/10"], name == "touching mouths"),
            (["23", "20", "1"], true),
            (["20", "20", "1/2"], false),
            (["23", "57/10", "49/10"], true),
        ]
        .map(|(point, material)| (point.map(q), material));
        check_built(name, &recipe_of(steps), &q(volume), &probes);
    }
}

#[test]
fn a_plain_hole_through_a_cone_boss_wall_builds() {
    // A frustum boss from radius 10 to 6 over 10 mm on a 60 x 40 x 5 plate,
    // and a hole of radius 1.5 parallel to its axis, 5 from it, that leaves
    // the boss wall near the top. The volume integrates the hole's disc inside
    // the boss over the height (mpmath, 40 digits).
    let steps = vec![
        json!({"id":"plate","op":"block","size":["60","40","5"],
            "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}),
        json!({"id":"boss","op":"cone","base_radius":"10","top_radius":"6","height":"10",
            "pose":{"rotation":["1","0","0","0"],"translation":["30","20","5"]}}),
        json!({"id":"u","op":"boolean","kind":"union","target":"plate","tool":"boss"}),
        json!({"id":"h","op":"hole","target":"u","at":[{"id":"a","point":["30","25","15"],
            "direction":["0","0","-1"]}],"diameter":"3","depth":"through","tip":"flat"}),
    ];
    let probes = [
        (["30", "25", "10"], false),
        (["30", "27", "10"], true),
        (["30", "263/10", "29/2"], false),
        (["30", "259/10", "14"], false),
        (["30", "20", "14"], true),
    ]
    .map(|(point, material)| (point.map(q), material));
    check_built(
        "cone boss",
        &recipe_of(steps),
        &q("13946.919845035816156"),
        &probes,
    );
}

#[test]
fn a_boss_builds_between_the_apps_existing_countersinks() {
    let recipe = Recipe::parse(
        &json!({
            "format":"catallax-recipe/3", "name":"app countersinks then boss",
            "steps":[
                {"id":"plate","op":"block","size":["60","40","5"],
                 "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
                {"id":"drilled","op":"hole","target":"plate","at":[
                    {"id":"left","point":["15","20","5"],"direction":["0","0","-1"]},
                    {"id":"right","point":["45","20","5"],"direction":["0","0","-1"]}
                 ],"diameter":"5","depth":"through","tip":"flat",
                 "head":{"countersink":{"diameter":"9","angle":"90"}}},
                {"id":"boss","op":"cylinder","radius":"8","height":"10",
                 "pose":{"rotation":["1","0","0","0"],"translation":["30","20","5"]}},
                {"id":"body","op":"boolean","kind":"union","target":"drilled","tool":"boss"}
            ], "result":"body"
        })
        .to_string(),
    )
    .unwrap();
    let (built, work) = catallax_numbers::with_operation_budget(100_000_000, || {
        evaluate(&recipe, &mut Decider::default())
    });
    let mut built = built.unwrap_or_else(|e| panic!("{e}: {work:?}"));
    assert!(!work.exhausted);
    assert!(built.model.check(built.result).is_empty());
    assert!(built.model.body(built.result).marks.is_empty());
    let field = Plan::compile(&recipe).unwrap();
    let mut workspace = Workspace::default();
    for (point, material) in [
        (["15", "20", "2"], false),
        (["45", "20", "2"], false),
        (["30", "20", "10"], true),
        (["39", "20", "10"], false),
        (["20", "20", "2"], true),
        (["19", "20", "19/4"], false),
    ] {
        let [x, y, z] = point.map(q);
        let p = RPoint3::new(x, y, z);
        assert_eq!(
            classify_point(&mut built.model, built.result, &p, &mut Decider::default()).proven(),
            Some(&if material {
                Containment::Inside
            } else {
                Containment::Outside
            })
        );
        assert_eq!(
            field.proven(&p, &mut workspace).location,
            if material {
                Location::Inside
            } else {
                Location::Outside
            }
        );
    }
    let volume = catallax_measure::volume(
        &built.model,
        built.result,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let expected = catallax_numbers::Ball::from_rational(&q("12000"), 128)
        + catallax_numbers::Ball::from_rational(&q("3313/6"), 128)
            * catallax_numbers::Ball::pi(128);
    assert!(volume.value.lo <= expected.lo() && expected.hi() <= volume.value.hi);
}
