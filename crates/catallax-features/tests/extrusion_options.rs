//! Agreed 6.9 extrusion cases (docs/evidence/p2-case-lists.md): up to a
//! curved face of an evaluated body, and tapers of profiles with holes. Each
//! test names the SolidCraft extent tests it follows; the expected values are
//! worked out here from the dimensions.
use catallax_features::{BuildError, Built, evaluate};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use serde_json::{Value, json};

const IDENTITY: [&str; 4] = ["1", "0", "0", "0"];
/// Local x, y and z become world y, z and x.
const CYCLE: [&str; 4] = ["1", "1", "1", "1"];
/// A quarter turn about x: local y becomes world z, and the normal world -y.
const UPRIGHT: [&str; 4] = ["1", "1", "0", "0"];
/// A quarter turn about y: local x becomes world -z, and the normal world x.
const SIDEWAYS: [&str; 4] = ["1", "0", "1", "0"];

fn pose(rotation: [&str; 4], translation: [&str; 3]) -> Value {
    json!({"rotation":rotation,"translation":translation})
}

fn rectangle(x: [&str; 2], y: [&str; 2]) -> Value {
    json!([[
        {"kind":"line","id":"bottom","to":[x[1],y[0]]},
        {"kind":"line","id":"right","to":[x[1],y[1]]},
        {"kind":"line","id":"top","to":[x[0],y[1]]},
        {"kind":"line","id":"left","to":[x[0],y[0]]}
    ]])
}

fn wall(step: &str, segment: &str) -> Value {
    json!({"face":{"step":step,"role":{"side":{"segment":segment}}}})
}

fn recipe(name: &str, steps: Value, result: &str) -> Recipe {
    let value = json!({"format":"catallax-recipe/6","name":name,"steps":steps,"result":result});
    Recipe::parse(&value.to_string()).unwrap()
}

fn build(recipe: &Recipe) -> Built {
    let (built, work) =
        with_operation_budget(100_000_000, || evaluate(recipe, &mut Decider::default()));
    let built = built.unwrap_or_else(|error| panic!("{}: {error} ({work:?})", recipe.name));
    let (faults, _) = with_operation_budget(100_000_000, || {
        catallax_boolean::check_body(&built.model, built.result, &mut Decider::default())
    });
    let faults = faults.unwrap_or_else(|error| panic!("{}: {error}", recipe.name));
    assert!(faults.is_empty(), "{}: {faults:?}", recipe.name);
    assert!(
        built.model.body(built.result).marks.is_empty(),
        "{}",
        recipe.name
    );
    eprintln!("{}: {} build work", recipe.name, work.used);
    built
}

fn refusal(recipe: &Recipe) -> String {
    let (built, work) =
        with_operation_budget(100_000_000, || evaluate(recipe, &mut Decider::default()));
    match built {
        Err(BuildError::Geometry { refusal, .. }) => refusal.code.to_string(),
        Err(error) => panic!("{}: not a geometric refusal: {error}", recipe.name),
        Ok(_) => panic!("{}: built ({work:?})", recipe.name),
    }
}

fn volume(built: &Built, expected: f64) {
    let (actual, work) = with_operation_budget(100_000_000, || {
        catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    let actual = actual.unwrap_or_else(|error| panic!("{error} ({work:?})"));
    let low = actual.value.lo.to_f64_nearest();
    let high = actual.value.hi.to_f64_nearest();
    assert!(
        (low - expected).abs() < 1e-6 && (high - expected).abs() < 1e-6,
        "{low}..{high} vs {expected}"
    );
}

/// For faces the exact volume integrals do not cover yet, such as a trimmed
/// piece of a joined spline face: a mesh whose every triangle is proved
/// within the chord tolerance of its face. The solid between the mesh and the
/// body lies within that distance of the mesh's faces, so the volumes differ
/// by at most the tolerance times the meshed area.
fn certified_mesh_volume(built: &Built, expected: f64) {
    let options = catallax_mesh::MeshOptions {
        chord_tolerance: Rational::parse("1e-4").unwrap(),
        max_vertices: 4_000_000,
        ..Default::default()
    };
    let (mesh, work) = with_operation_budget(100_000_000, || {
        catallax_mesh::mesh_body(
            &built.model,
            built.result,
            &options,
            &mut Decider::default(),
        )
    });
    let mesh = mesh.unwrap_or_else(|error| panic!("{error} ({work:?})"));
    assert!(mesh.marks.is_empty());
    let mesh = mesh.value;
    let corners = |t: &catallax_mesh::Triangle| t.vertices.map(|i| mesh.positions[i]);
    let (mut volume, mut slack) = (0.0, 0.0);
    for face in &mesh.faces {
        let chord = face.max_chord_error.to_f64_nearest();
        for [a, b, c] in mesh.triangles[face.triangles.clone()].iter().map(corners) {
            volume += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0;
            let (u, v) = (
                [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
                [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
            );
            let normal = [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ];
            slack += chord * normal.iter().map(|x| x * x).sum::<f64>().sqrt() / 2.0;
        }
    }
    eprintln!("mesh volume {volume} within {slack} of the body, against {expected}");
    assert!(
        (volume - expected).abs() <= slack + 1e-6 * expected,
        "{volume} vs {expected} (slack {slack})"
    );
}

/// Every face belongs to the extrusion, and it has a start, an end and walls.
fn extrusion_names(built: &Built, step: &str) {
    let origins: Vec<_> = built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .flat_map(|face| built.model.face_origins(face))
        .collect();
    assert!(origins.iter().all(|origin| origin.step.as_str() == step));
    for role in [Role::Start, Role::End] {
        assert!(origins.iter().any(|origin| origin.role == role), "{role:?}");
    }
    assert!(
        origins
            .iter()
            .any(|origin| matches!(origin.role, Role::Side { .. }))
    );
}

/// The area under the circle of radius `r` over `0 <= y <= y1`.
fn circle_strip(r: f64, y1: f64) -> f64 {
    0.5 * (y1 * (r * r - y1 * y1).sqrt() + r * r * (y1 / r).asin())
}

/// SolidCraft `extrude_to_a_cylinder_beside_another_body`: a ridge above a
/// plate runs up to a post that stands on the plate. The target is their
/// union, so the post's wall is a trimmed face of an evaluated body.
#[test]
fn a_ridge_ends_on_the_wall_of_a_post_joined_to_a_plate() {
    let ridge = recipe(
        "ridge to a post on a plate",
        json!([
            {"id":"plate","op":"block","size":["101","10","3"],"pose":pose(IDENTITY,["-98","-5","0"])},
            {"id":"post","op":"cylinder","radius":"11/4","height":"10","pose":pose(IDENTITY,["0","0","0"])},
            {"id":"model","op":"boolean","kind":"union","target":"plate","tool":"post"},
            {"id":"end","op":"sketch","plane":pose(CYCLE,["-98","0","0"]),"loops":rectangle(["-3/2","0"],["4","7"])},
            {"id":"ridge","op":"extrude_to","target":"model","profile":"end","limit":wall("post","wall")}
        ]),
        "ridge",
    );
    let built = build(&ridge);
    extrusion_names(&built, "ridge");
    volume(&built, 3.0 * (98.0 * 1.5 - circle_strip(2.75, 1.5)));
}

fn tube(extra: Vec<Value>) -> Value {
    let mut steps = vec![
        json!({"id":"outer","op":"cylinder","radius":"20","height":"20","pose":pose(IDENTITY,["0","0","0"])}),
        json!({"id":"bore","op":"cylinder","radius":"18","height":"22","pose":pose(IDENTITY,["0","0","-1"])}),
        json!({"id":"tube","op":"boolean","kind":"subtract","target":"outer","tool":"bore"}),
    ];
    steps.extend(extra);
    Value::Array(steps)
}

/// The area under `sqrt(r^2 - x^2)` over `-1 <= x <= 1`.
fn chord_band(r: f64) -> f64 {
    (r * r - 1.0).sqrt() + r * r * (1.0 / r).asin()
}

/// Simpson's rule on 2000 steps; far below the volume tolerance here.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// SolidCraft `cut_to_the_far_side_of_a_curved_wall`: a window through the
/// side of a tube ends on the bore it selects, and the cut takes the wall
/// under it. From inside the wall it ends on the outside face instead.
#[test]
fn a_window_ends_on_the_tube_wall_it_selects() {
    let outside = 3.0 * 391f64.sqrt() + 400.0 * 0.15f64.asin();
    let inside = 3.0 * 315f64.sqrt() + 324.0 * (1.0f64 / 6.0).asin();
    let window = || {
        vec![
            json!({"id":"window","op":"sketch","plane":pose(UPRIGHT,["0","-30","0"]),"loops":rectangle(["-3","3"],["8","12"])}),
            json!({"id":"tool","op":"extrude_to","target":"tube","profile":"window","direction":["0","1","0"],"limit":wall("bore","wall")}),
        ]
    };
    let built = build(&recipe("window to the bore", tube(window()), "tool"));
    extrusion_names(&built, "tool");
    volume(&built, 4.0 * (180.0 - inside));
    let mut cut = window();
    cut.push(json!({"id":"cut","op":"boolean","kind":"subtract","target":"tube","tool":"tool"}));
    volume(
        &build(&recipe("window cut to the bore", tube(cut), "cut")),
        1520.0 * std::f64::consts::PI - 4.0 * (outside - inside),
    );
    let from_wall = recipe(
        "window from inside the wall",
        tube(vec![
            json!({"id":"window","op":"sketch","plane":pose(UPRIGHT,["0","-19","0"]),"loops":rectangle(["-3","3"],["8","12"])}),
            json!({"id":"tool","op":"extrude_to","target":"tube","profile":"window","limit":wall("outer","wall")}),
        ]),
        "tool",
    );
    volume(&build(&from_wall), 4.0 * (outside - 114.0));
}

/// SolidCraft `a_cut_to_a_tube_s_outside_behind_its_bore_ends_on_the_outside`
/// and its ball and frustum siblings: a slot on the plane through the axis
/// crosses the bore first, then ends on the selected outside face.
#[test]
fn a_slot_past_a_bore_ends_on_the_outside_face() {
    let slot = |z: [&str; 2]| json!({"id":"slot","op":"sketch","plane":pose(UPRIGHT,["0","0","0"]),"loops":rectangle(["-1","1"],z)});
    let cases = [
        (
            "tube",
            tube(vec![
                slot(["8", "12"]),
                json!({"id":"tool","op":"extrude_to","target":"tube","profile":"slot","limit":wall("outer","wall")}),
            ]),
            4.0 * chord_band(20.0),
        ),
        (
            "ball",
            json!([
                {"id":"ball","op":"sphere","radius":"20","pose":pose(IDENTITY,["0","0","0"])},
                {"id":"bore","op":"cylinder","radius":"4","height":"50","pose":pose(IDENTITY,["0","0","-25"])},
                {"id":"body","op":"boolean","kind":"subtract","target":"ball","tool":"bore"},
                slot(["-2", "2"]),
                {"id":"tool","op":"extrude_to","target":"body","profile":"slot","limit":wall("ball","wall")}
            ]),
            simpson(|z| chord_band((400.0 - z * z).sqrt()), -2.0, 2.0),
        ),
        (
            "frustum",
            json!([
                {"id":"frustum","op":"cone","base_radius":"10","top_radius":"12","height":"20","pose":pose(IDENTITY,["0","0","0"])},
                {"id":"bore","op":"cylinder","radius":"4","height":"30","pose":pose(IDENTITY,["0","0","-5"])},
                {"id":"body","op":"boolean","kind":"subtract","target":"frustum","tool":"bore"},
                slot(["8", "12"]),
                {"id":"tool","op":"extrude_to","target":"body","profile":"slot","limit":wall("frustum","wall")}
            ]),
            simpson(|z| chord_band(10.0 + z / 10.0), 8.0, 12.0),
        ),
    ];
    for (name, steps, expected) in cases {
        let built = build(&recipe(name, steps, "tool"));
        extrusion_names(&built, "tool");
        volume(&built, expected);
    }
}

/// SolidCraft `cut_to_a_curved_face_from_inside_the_material_takes_the_material_between`:
/// a slot on the floor of a block ends on the underside of a bore above it.
#[test]
fn a_slot_from_the_floor_ends_on_the_bore_above_it() {
    let built = build(&recipe(
        "slot to a bore",
        json!([
            {"id":"block","op":"block","size":["20","20","10"],"pose":pose(IDENTITY,["-10","-10","0"])},
            {"id":"bore","op":"cylinder","radius":"2","height":"22","pose":pose(["1","-1","0","0"],["0","-11","6"])},
            {"id":"body","op":"boolean","kind":"subtract","target":"block","tool":"bore"},
            {"id":"slot","op":"sketch","plane":pose(IDENTITY,["0","0","0"]),"loops":rectangle(["-1","1"],["-5","5"])},
            {"id":"tool","op":"extrude_to","target":"body","profile":"slot","limit":wall("bore","wall")}
        ]),
        "tool",
    ));
    extrusion_names(&built, "tool");
    volume(
        &built,
        10.0 * (12.0 - 3f64.sqrt() - 2.0 * std::f64::consts::PI / 3.0),
    );
}

/// SolidCraft `cut_to_a_round_from_the_far_side_ends_at_the_round` and
/// `extrude_to_a_round_along_a_curved_edge_ends_on_it_shelled_or_not`: rounds
/// are trimmed faces of a fillet, a cylinder whose back lies inside the part
/// and a torus under an annular profile.
#[test]
fn extrusions_end_on_cylindrical_and_toroidal_rounds() {
    let round_corner = |bottom: &str| {
        recipe(
            "post to a rounded corner",
            json!([
                {"id":"plate","op":"block","size":["40","30","5"],"pose":pose(IDENTITY,["0","0","0"])},
                {"id":"round","op":"fillet","body":"plate","edges":[{"between":[
                    {"step":"plate","role":{"side":{"segment":"x_max"}}},
                    {"step":"plate","role":{"side":{"segment":"y_max"}}}]}],"radius":"10"},
                {"id":"p","op":"sketch","plane":pose(CYCLE,["-10","0","0"]),"loops":rectangle(["22","28"],[bottom,"4"])},
                {"id":"tool","op":"extrude_to","target":"round","profile":"p","limit":{"face":{"step":"round"}}}
            ]),
            "tool",
        )
    };
    let strip = |u: f64| u / 2.0 * (100.0 - u * u).sqrt() + 50.0 * (u / 10.0).asin();
    let built = build(&round_corner("1"));
    extrusion_names(&built, "tool");
    volume(&built, 3.0 * (240.0 + strip(8.0) - strip(2.0)));
    // Below the plate no round lies ahead of the profile.
    assert_eq!(refusal(&round_corner("-1")), "features.limit-missed");

    let f = |u: f64| u / 2.0 * (25.0 - u * u).sqrt() + 12.5 * (u / 5.0).asin();
    let g = |u: f64| -(25.0 - u * u).powf(1.5) / 3.0;
    let built = build(&recipe(
        "ring to a rounded rim",
        json!([
            {"id":"cup","op":"cylinder","radius":"20","height":"20","pose":pose(IDENTITY,["0","0","0"])},
            {"id":"round","op":"fillet","body":"cup","edges":[{"between":[
                {"step":"cup","role":"start"},{"step":"cup","role":{"side":{"segment":"wall"}}}]}],"radius":"5"},
            {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","-10"]),"loops":[
                [{"kind":"circle","id":"outer","centre":["0","0"],"radius":"17"}],
                [{"kind":"circle","id":"inner","centre":["0","0"],"radius":"16"}]]},
            {"id":"tool","op":"extrude_to","target":"round","profile":"p","limit":{"face":{"step":"round"}}}
        ]),
        "tool",
    ));
    extrusion_names(&built, "tool");
    // The ring rho = 15 + u rises from z = -10 to the round z = 5 - sqrt(25 - u^2).
    let under = 15.0 * (f(2.0) - f(1.0)) + g(2.0) - g(1.0);
    volume(&built, 2.0 * std::f64::consts::PI * (15.0 * 16.5 - under));
}

/// SolidCraft `a_wedge_short_of_the_inner_rim_cut_removes_the_wall` family and
/// `to_on_the_edge_of_a_wall_along_the_extrusion_ends_on_the_face_that_ends_the_cut`:
/// cones of revolved bodies, under an annular sector and under a post.
#[test]
fn extrusions_end_on_cones_of_revolved_bodies() {
    let lines = |points: &[[&str; 2]], ids: &[&str]| {
        json!([points
            .iter()
            .zip(ids)
            .map(|(to, id)| json!({"kind":"line","id":id,"to":to}))
            .collect::<Vec<_>>()])
    };
    // Sketch (x, y) = (-z, r): parallel cones z = 15 - r and z = 18 - r.
    let section = lines(
        &[
            ["10", "17"],
            ["-7", "17"],
            ["-7", "13"],
            ["-5", "13"],
            ["-12", "6"],
            ["-14", "6"],
            ["-14", "3"],
            ["-10", "3"],
            ["-10", "5"],
            ["0", "15"],
            ["10", "15"],
        ],
        &["a", "b", "c", "d", "exit", "f", "g", "h", "i", "lower", "k"],
    );
    let built = build(&recipe(
        "sector to the exit cone",
        json!([
            {"id":"section","op":"sketch","plane":pose(SIDEWAYS,["0","0","0"]),"loops":section},
            {"id":"wall","op":"revolve","profile":"section","axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"360"},
            {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","-10"]),"loops":[[
                {"kind":"arc","id":"outer","centre":["0","0"],"to":["5","-12"],"turn":"ccw"},
                {"kind":"line","id":"right","to":["5/2","-6"]},
                {"kind":"arc","id":"inner","centre":["0","0"],"to":["-5/2","-6"],"turn":"cw"},
                {"kind":"line","id":"left","to":["-5","-12"]}]]},
            {"id":"tool","op":"extrude_to","target":"wall","profile":"p",
             "limit":{"face":{"step":"wall","role":{"side":{"segment":"exit"}}}}}
        ]),
        "tool",
    ));
    extrusion_names(&built, "tool");
    // Height 28 - r over the sector between the rays through (+-5, -12).
    let theta = 2.0 * (5.0f64 / 12.0).atan();
    let moment = |r: f64| 14.0 * r * r - r * r * r / 3.0;
    volume(&built, theta * (moment(13.0) - moment(6.5)));

    // Sketch (x, y) = (r, z): a conical bore z = 2 - r over an undercut.
    let outline = lines(
        &[
            ["10", "-10"],
            ["10", "0"],
            ["2", "0"],
            ["6", "-4"],
            ["6", "-8"],
            ["0", "-8"],
            ["0", "-10"],
        ],
        &["bottom", "rim", "top", "bore", "wall", "floor", "axis"],
    );
    let built = build(&recipe(
        "post to a conical bore",
        json!([
            {"id":"outline","op":"sketch","plane":pose(UPRIGHT,["0","0","0"]),"loops":outline},
            {"id":"part","op":"revolve","profile":"outline","axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"360"},
            {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","10"]),"loops":rectangle(["3","5"],["-1/2","1/2"])},
            {"id":"tool","op":"extrude_to","target":"part","profile":"p","direction":["0","0","-1"],
             "limit":{"face":{"step":"part","role":{"side":{"segment":"bore"}}}}}
        ]),
        "tool",
    ));
    extrusion_names(&built, "tool");
    // The post runs from z = 10 down to z = 2 - r: 8 + r over the rectangle.
    let across = |x: f64| simpson(|y| 8.0 + (x * x + y * y).sqrt(), -0.5, 0.5);
    volume(&built, simpson(across, 3.0, 5.0));
}

/// SolidCraft `a_cut_to_a_face_its_profile_never_meets_is_refused` and
/// `cut_to_a_curved_face_the_profile_partly_misses_is_refused`: a profile line
/// with no hit on the selected trimmed face makes the capped extrusion
/// impossible, beside a tube or across a bar.
#[test]
fn a_profile_beside_or_across_the_curved_face_is_refused_by_name() {
    let beside = recipe(
        "slot beside a tube",
        tube(vec![
            json!({"id":"slot","op":"sketch","plane":pose(UPRIGHT,["0","0","0"]),"loops":rectangle(["25","27"],["8","12"])}),
            json!({"id":"tool","op":"extrude_to","target":"tube","profile":"slot","limit":wall("outer","wall")}),
        ]),
        "tool",
    );
    let across = recipe(
        "post across a bar",
        json!([
            {"id":"bar","op":"cylinder","radius":"10","height":"40","pose":pose(SIDEWAYS,["-20","0","30"])},
            {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","0"]),"loops":rectangle(["-4","4"],["-12","12"])},
            {"id":"post","op":"extrude_to","target":"bar","profile":"p","limit":wall("bar","wall")}
        ]),
        "post",
    );
    for case in [beside, across] {
        assert_eq!(refusal(&case), "features.limit-missed", "{}", case.name);
    }
}

/// SolidCraft `extrude_with_a_taper_of_zero_on_a_profile_with_a_hole_is_straight`,
/// taken past zero: the outline narrows and its hole widens by the same angle.
#[test]
fn a_taper_widens_the_hole_of_its_profile() {
    let plate = json!([[
        {"kind":"line","id":"a","to":["40","0"]},{"kind":"line","id":"b","to":["40","30"]},
        {"kind":"line","id":"c","to":["0","30"]},{"kind":"line","id":"d","to":["0","0"]}
    ],[{"kind":"circle","id":"hole","centre":["20","15"],"radius":"5"}]]);
    for (angle, s) in [("45", 1.0f64), ("-45", -1.0)] {
        let built = build(&recipe(
            "tapered plate with a hole",
            json!([
                {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","0"]),"loops":plate},
                {"id":"plate","op":"extrude_tapered","profile":"p","distance":"2","angle":angle}
            ]),
            "plate",
        ));
        let origins: Vec<_> = built
            .model
            .faces_of_body(built.result)
            .into_iter()
            .flat_map(|face| built.model.face_origins(face))
            .collect();
        assert!(origins.iter().all(|origin| origin.step.as_str() == "plate"));
        assert!(origins.iter().any(|origin| matches!(
            &origin.role,
            Role::Side { segment, .. } if segment.as_str() == "hole"
        )));
        // At height z the outline is 40 - 2sz by 30 - 2sz and the hole radius 5 + sz.
        let section = |z: f64| {
            (40.0 - 2.0 * s * z) * (30.0 - 2.0 * s * z)
                - std::f64::consts::PI * (5.0 + s * z).powi(2)
        };
        volume(&built, simpson(section, 0.0, 2.0));
    }
}

/// tan 5 degrees in binary64, for the expected volumes.
const TAN_5: f64 = 0.087_488_663_525_924_01;

/// SolidCraft's frustum: a circle of radius 10 tapered over 20 by 5 degrees,
/// widening for "-5" and narrowing for "5".
fn tapered_frustum(angle: &str) -> Vec<Value> {
    vec![
        json!({"id":"base","op":"sketch","plane":pose(IDENTITY,["0","0","0"]),
            "loops":[[{"kind":"circle","id":"rim","centre":["0","0"],"radius":"10"}]]}),
        json!({"id":"frustum","op":"extrude_tapered","profile":"base","distance":"20","angle":angle}),
    ]
}

/// A 4 by 4 window cut through the widening 5 degree frustum, `x` in
/// `[-2, 2]`, `z` in `[8, 12]`, takes `2 integral of (2 sqrt(r^2 - 4) +
/// r^2 asin(2 / r))` over `z` from the frustum `pi h (R0^2 + R0 R1 + R1^2) / 3`,
/// `r = 10 + z tan 5`. Main spent the whole work allowance on one sign of it.
#[test]
fn a_window_cut_through_a_five_degree_frustum() {
    let mut steps = tapered_frustum("-5");
    steps.extend([
        json!({"id":"w","op":"sketch","plane":pose(UPRIGHT,["0","-30","0"]),"loops":rectangle(["-2","2"],["8","12"])}),
        json!({"id":"block","op":"extrude","profile":"w","distance":"60","direction":["0","1","0"]}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"frustum","tool":"block"}),
    ]);
    let built = build(&recipe(
        "window through a 5 degree frustum",
        Value::Array(steps),
        "cut",
    ));
    let top = 10.0 + 20.0 * TAN_5;
    let frustum = std::f64::consts::PI * 20.0 * (100.0 + 10.0 * top + top * top) / 3.0;
    let removed = simpson(
        |z| {
            let r = 10.0 + z * TAN_5;
            2.0 * (2.0 * (r * r - 4.0).sqrt() + r * r * (2.0 / r).asin())
        },
        8.0,
        12.0,
    );
    volume(&built, frustum - removed);
}

/// SolidCraft `a_cut_to_a_frustum_s_outside_behind_its_bore_ends_on_the_outside`
/// on its own 5 degree tapered frustum: a slot through the axis crosses the
/// bore, then ends on the outside `r = 10 + z tan 5`. As for the stock
/// frustum, the tool runs from the slot's plane, across the bore.
#[test]
fn a_slot_past_a_bore_ends_on_a_five_degree_frustum() {
    let mut steps = tapered_frustum("-5");
    steps.extend([
        json!({"id":"bore","op":"cylinder","radius":"4","height":"30","pose":pose(IDENTITY,["0","0","-5"])}),
        json!({"id":"body","op":"boolean","kind":"subtract","target":"frustum","tool":"bore"}),
        json!({"id":"slot","op":"sketch","plane":pose(UPRIGHT,["0","0","0"]),"loops":rectangle(["-1","1"],["8","12"])}),
        json!({"id":"tool","op":"extrude_to","target":"body","profile":"slot","limit":wall("frustum","rim")}),
    ]);
    let built = build(&recipe(
        "slot to a 5 degree frustum",
        Value::Array(steps),
        "tool",
    ));
    extrusion_names(&built, "tool");
    volume(&built, simpson(|z| chord_band(10.0 + z * TAN_5), 8.0, 12.0));
}

/// A 4 by 4 post from `y = -30` up to the near side
/// `y = -sqrt(r^2 - x^2)` of a 5 degree tapered frustum, `r = 10 +- z tan 5`,
/// joined to the frustum when `join` is set.
fn post_to_frustum(angle: &str, join: bool) -> Recipe {
    let mut steps = tapered_frustum(angle);
    steps.extend([
        json!({"id":"p","op":"sketch","plane":pose(UPRIGHT,["0","-30","0"]),"loops":rectangle(["-2","2"],["8","12"])}),
        json!({"id":"post","op":"extrude_to","target":"frustum","profile":"p","direction":["0","1","0"],"limit":wall("frustum","rim")}),
    ]);
    if join {
        steps.push(
            json!({"id":"joined","op":"boolean","kind":"union","target":"frustum","tool":"post"}),
        );
    }
    recipe(
        "post to a 5 degree frustum",
        Value::Array(steps),
        if join { "joined" } else { "post" },
    )
}

/// The volume of the post from `y = -30` up to a 5 degree tapered frustum
/// of radius `r = 10 + s z tan 5`, for `z` from 8 to 12.
fn post_volume(s: f64) -> f64 {
    let section = |z: f64| {
        let r = 10.0 + s * z * TAN_5;
        120.0 - 2.0 * (r * r - 4.0).sqrt() - r * r * (2.0 / r).asin()
    };
    simpson(section, 8.0, 12.0)
}

/// SolidCraft `join_up_to_a_cone_that_narrows_or_widens_adds_the_material_between`,
/// on 5 degree tapered frustums both ways: the post that runs up to the
/// frustum.
#[test]
fn posts_run_up_to_five_degree_frustums_that_widen_or_narrow() {
    for (angle, s) in [("-5", 1.0), ("5", -1.0)] {
        let built = build(&post_to_frustum(angle, false));
        extrusion_names(&built, "post");
        volume(&built, post_volume(s));
    }
}

/// The same posts joined to their frustums hold both volumes.
#[test]
fn posts_join_up_to_five_degree_frustums_that_widen_or_narrow() {
    for (angle, s) in [("-5", 1.0), ("5", -1.0)] {
        let built = build(&post_to_frustum(angle, true));
        let top = 10.0 + s * 20.0 * TAN_5;
        let frustum = std::f64::consts::PI * 20.0 * (100.0 + 10.0 * top + top * top) / 3.0;
        volume(&built, frustum + post_volume(s));
    }
}

/// The revolved wall of SolidCraft's sector and wedge cuts, sketched as
/// `(x, y) = (-z, r)`: the exit cone is `z = 18 - r` for `r` from 6 to 13,
/// 3 above the parallel cone `z = 15 - r`.
fn revolved_wall() -> Vec<Value> {
    let points = [
        ["10", "17"],
        ["-7", "17"],
        ["-7", "13"],
        ["-5", "13"],
        ["-12", "6"],
        ["-14", "6"],
        ["-14", "3"],
        ["-10", "3"],
        ["-10", "5"],
        ["0", "15"],
        ["10", "15"],
    ];
    let ids = ["a", "b", "c", "d", "exit", "f", "g", "h", "i", "lower", "k"];
    let section: Vec<Value> = points
        .iter()
        .zip(ids)
        .map(|(to, id)| json!({"kind":"line","id":id,"to":to}))
        .collect();
    vec![
        json!({"id":"section","op":"sketch","plane":pose(SIDEWAYS,["0","0","0"]),"loops":[section]}),
        json!({"id":"wall","op":"revolve","profile":"section","axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"360"}),
    ]
}

/// The wall's volume by Pappus: `2 pi` times the first moment about the
/// axis of its `(r, z)` section.
fn revolved_wall_volume() -> f64 {
    let rz = [
        (17.0, -10.0),
        (17.0, 7.0),
        (13.0, 7.0),
        (13.0, 5.0),
        (6.0, 12.0),
        (6.0, 14.0),
        (3.0, 14.0),
        (3.0, 10.0),
        (5.0, 10.0),
        (15.0, 0.0),
        (15.0, -10.0),
    ];
    let moment: f64 = (0..rz.len())
        .map(|i| {
            let (r0, z0) = rz[i];
            let (r1, z1) = rz[(i + 1) % rz.len()];
            (r0 + r1) * (r0 * z1 - r1 * z0) / 6.0
        })
        .sum();
    2.0 * std::f64::consts::PI * moment.abs()
}

/// Half the angle between the rays through `(+-5, -12)`.
fn half_angle() -> f64 {
    (5.0f64 / 12.0).atan()
}

/// An annular sector between radii `ri` and `ro` on the rays through
/// `(+-5, -12)`, given by its four corners.
fn sector_window(outer: [[&str; 2]; 2], inner: [[&str; 2]; 2]) -> Value {
    json!([[
        {"kind":"arc","id":"outer","centre":["0","0"],"to":outer[1],"turn":"ccw"},
        {"kind":"line","id":"right","to":inner[1]},
        {"kind":"arc","id":"inner","centre":["0","0"],"to":inner[0],"turn":"cw"},
        {"kind":"line","id":"left","to":outer[0]}
    ]])
}

/// A wedge from `vertex` to the arc counterclockwise between `outer`'s ends.
fn wedge_window(vertex: [&str; 2], outer: [[&str; 2]; 2]) -> Value {
    json!([[
        {"kind":"line","id":"left","to":outer[0]},
        {"kind":"arc","id":"outer","centre":["0","0"],"to":outer[1],"turn":"ccw"},
        {"kind":"line","id":"right","to":vertex}
    ]])
}

/// A window at `z = -10` cut up to the exit cone, alone or patterned four
/// times about the axis: the tool or its copies, subtracted once.
fn cut_to_exit(name: &str, window: Value, copies: u32, near: Option<[&str; 3]>) -> Recipe {
    let mut limit = json!({"face":{"step":"wall","role":{"side":{"segment":"exit"}}}});
    if let Some(near) = near {
        limit["near"] = json!(near);
    }
    let mut steps = revolved_wall();
    steps.extend([
        json!({"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","-10"]),"loops":window}),
        json!({"id":"tool","op":"extrude_to","target":"wall","profile":"p","limit":limit}),
    ]);
    let tool = if copies > 1 {
        steps.push(json!({"id":"tools","op":"pattern","body":"tool","layout":{"circular":{
            "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"90","count":copies}}}));
        "tools"
    } else {
        "tool"
    };
    steps.push(json!({"id":"cut","op":"boolean","kind":"subtract","target":"wall","tool":tool}));
    let name = format!("{name} cut to the exit cone, {copies} copies");
    recipe(&name, Value::Array(steps), "cut")
}

/// SolidCraft's sector and wedge cuts to the exit cone, single and patterned
/// four times: every window lies between the radii 6 and 13 where the wall
/// is 3 thick, so each copy removes 3 times its area. Rational points stand
/// in for SolidCraft's angles: the rays through `(+-5, -12)`.
#[test]
fn sector_and_wedge_cuts_to_the_exit_cone_remove_the_wall() {
    let theta = 2.0 * half_angle();
    let sector = |ri: f64, ro: f64| theta / 2.0 * (ro * ro - ri * ri);
    // The triangle from the vertex to the chord, and the segment past it.
    let wedge = |vertex: f64, ro: f64| {
        let k = ro / 13.0;
        5.0 * k * (12.0 * k - vertex) + ro * ro / 2.0 * (theta - 120.0 / 169.0)
    };
    let whole = revolved_wall_volume();
    let cases = [
        // SolidCraft a_full_width_sector_cut_to_the_exit_cone_removes_the_wall
        (
            "full-width sector",
            sector_window(
                [["-5", "-12"], ["5", "-12"]],
                [["-30/13", "-72/13"], ["30/13", "-72/13"]],
            ),
            sector(6.0, 13.0),
        ),
        // SolidCraft an_inset_sector_cut_to_the_exit_cone_removes_the_wall
        (
            "inset sector",
            sector_window(
                [["-60/13", "-144/13"], ["60/13", "-144/13"]],
                [["-35/13", "-84/13"], ["35/13", "-84/13"]],
            ),
            sector(7.0, 12.0),
        ),
        // SolidCraft a_full_width_wedge_cut_to_the_exit_cone_removes_the_wall
        (
            "full-width wedge",
            wedge_window(["0", "-6"], [["-5", "-12"], ["5", "-12"]]),
            wedge(6.0, 13.0),
        ),
        // SolidCraft a_wedge_short_of_the_inner_rim_cut_removes_the_wall
        (
            "wedge short of the inner rim",
            wedge_window(["0", "-7"], [["-5", "-12"], ["5", "-12"]]),
            wedge(7.0, 13.0),
        ),
        // SolidCraft a_wedge_short_of_the_outer_rim_cut_removes_the_wall
        (
            "wedge short of the outer rim",
            wedge_window(["0", "-6"], [["-60/13", "-144/13"], ["60/13", "-144/13"]]),
            wedge(6.0, 12.0),
        ),
    ];
    for (name, window, area) in cases {
        for copies in [1, 4] {
            let built = build(&cut_to_exit(name, window.clone(), copies, None));
            volume(&built, whole - 3.0 * area * f64::from(copies));
        }
    }
}

/// SolidCraft `a_pattern_builds_for_a_to_pick_anywhere_on_the_split_face` and
/// `a_pattern_of_a_cut_that_splits_its_to_face_ends_each_copy_on_it`: a pick
/// on the exit cone at any radius inside the full-width sector names the same
/// face, so the four copies remove the same wall.
#[test]
fn a_pattern_of_a_sector_cut_takes_its_limit_from_a_pick_anywhere_on_the_cone() {
    let theta = 2.0 * half_angle();
    let removed = 4.0 * 3.0 * theta / 2.0 * (169.0 - 36.0);
    let whole = revolved_wall_volume();
    let window = sector_window(
        [["-5", "-12"], ["5", "-12"]],
        [["-30/13", "-72/13"], ["30/13", "-72/13"]],
    );
    for r in ["6", "10", "129/10"] {
        let z = (&q(18) - &Rational::parse(r).unwrap()).to_string();
        let near = ["0", &format!("-{r}"), &z];
        let built = build(&cut_to_exit(
            &format!("pick at radius {r}"),
            window.clone(),
            4,
            Some(near),
        ));
        volume(&built, whole - removed);
    }
}

fn q(n: i64) -> Rational {
    Rational::from_i64(n)
}

/// SolidCraft `extend_to_face_on_a_rods_end_edge_ends_on_the_end_face`: a
/// post of radius 1 from `z = 10` down to a rod's planar end face at
/// `z = 8` holds `2 pi`.
#[test]
fn a_post_ends_on_a_rod_s_end_face() {
    let built = build(&recipe(
        "post to a rod's end",
        json!([
            {"id":"rod","op":"cylinder","radius":"5","height":"8","pose":pose(IDENTITY,["0","0","0"])},
            {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","10"]),
                "loops":[[{"kind":"circle","id":"rim","centre":["0","0"],"radius":"1"}]]},
            {"id":"tool","op":"extrude_to","target":"rod","profile":"p","direction":["0","0","-1"],
                "limit":{"face":{"step":"rod","role":"end"}}}
        ]),
        "tool",
    ));
    extrusion_names(&built, "tool");
    volume(&built, 2.0 * std::f64::consts::PI);
}

/// SolidCraft `a_plain_to_on_an_edge_whose_face_the_profile_never_reaches_is_refused`
/// and `extend_the_to_face_refuses_where_the_surface_never_meets_the_profile`:
/// a profile the selected cone never lies over is refused by name, whether
/// it misses the cone entirely or partly lies over its hole.
#[test]
fn profiles_a_selected_cone_does_not_lie_over_are_refused_by_name() {
    let lines = |points: &[[&str; 2]], ids: &[&str]| {
        json!([points
            .iter()
            .zip(ids)
            .map(|(to, id)| json!({"kind":"line","id":id,"to":to}))
            .collect::<Vec<_>>()])
    };
    // Sketch (x, y) = (r, z): a conical bore z = 2 - r from r 2 to 6.
    let outline = lines(
        &[
            ["10", "-10"],
            ["10", "0"],
            ["2", "0"],
            ["6", "-4"],
            ["6", "-8"],
            ["0", "-8"],
            ["0", "-10"],
        ],
        &["bottom", "rim", "top", "bore", "wall", "floor", "axis"],
    );
    let missed = recipe(
        "post beside a conical bore",
        json!([
            {"id":"outline","op":"sketch","plane":pose(UPRIGHT,["0","0","0"]),"loops":outline},
            {"id":"part","op":"revolve","profile":"outline","axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"360"},
            {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","10"]),"loops":rectangle(["7","9"],["-1/2","1/2"])},
            {"id":"tool","op":"extrude_to","target":"part","profile":"p","direction":["0","0","-1"],
             "limit":{"face":{"step":"part","role":{"side":{"segment":"bore"}}}}}
        ]),
        "tool",
    );
    // A 60 degree cone shell, inner face from r 4 at z 0 to r 14 at its foot,
    // under a profile over r 3 to 8: x 3 to 4 lies over its hole.
    let shell = lines(
        &[["0", "4"], ["35/2", "14"], ["35/2", "15"], ["0", "5"]],
        &["top", "inner", "foot", "outer"],
    );
    let partly = recipe(
        "post partly over a cone's hole",
        json!([
            {"id":"shell","op":"sketch","plane":pose(SIDEWAYS,["0","0","0"]),"loops":shell},
            {"id":"cone","op":"revolve","profile":"shell","axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"360"},
            {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","0"]),"loops":rectangle(["3","8"],["0","1"])},
            {"id":"tool","op":"extrude_to","target":"cone","profile":"p","direction":["0","0","-1"],
             "limit":{"face":{"step":"cone","role":{"side":{"segment":"inner"}}}}}
        ]),
        "tool",
    );
    for case in [missed, partly] {
        assert_eq!(refusal(&case), "features.limit-missed", "{}", case.name);
    }
}

/// A post ends on a twisted side of a ruled loft, a bilinear patch with no
/// global equation of the kinds above. The loft runs from the square of half
/// width 10 at `z = 0` to the diamond through `(+-10, 0)` and `(0, +-10)` at
/// `z = 20`, so its `+x` side is `P(u, v) = (1 - v) (10, 20 u - 10, 0) +
/// v (10 - 10 u, 10 u, 20)`. A 4 by 4 post from `x = 30` runs back to it;
/// at `v = z / 20` it meets the side at `x = 10 - 10 u v` with
/// `u = (y + 10 - 10 v) / (20 - 10 v)`.
#[test]
fn a_post_ends_on_a_twisted_loft_side() {
    let diamond = json!([[
        {"kind":"line","id":"d0","to":["10","0"]},
        {"kind":"line","id":"d1","to":["0","10"]},
        {"kind":"line","id":"d2","to":["-10","0"]},
        {"kind":"line","id":"d3","to":["0","-10"]}
    ]]);
    let built = build(&recipe(
        "post to a twisted loft side",
        json!([
            {"id":"lower","op":"sketch","plane":pose(IDENTITY,["0","0","0"]),"loops":rectangle(["-10","10"],["-10","10"])},
            {"id":"upper","op":"sketch","plane":pose(IDENTITY,["0","0","20"]),"loops":diamond},
            {"id":"twist","op":"loft","shape":"ruled","sections":[
                {"profile":"lower","start":["bottom"]},{"profile":"upper","start":["d0"]}]},
            {"id":"p","op":"sketch","plane":pose(SIDEWAYS,["30","0","0"]),"loops":rectangle(["-12","-8"],["-2","2"])},
            {"id":"tool","op":"extrude_to","target":"twist","profile":"p","direction":["-1","0","0"],
             "limit":wall("twist","right")}
        ]),
        "tool",
    ));
    extrusion_names(&built, "tool");
    let hit = |y: f64, z: f64| {
        let v = z / 20.0;
        let u = (y + 10.0 - 10.0 * v) / (20.0 - 10.0 * v);
        10.0 - 10.0 * u * v
    };
    certified_mesh_volume(
        &built,
        simpson(|z| simpson(|y| 30.0 - hit(y, z), -2.0, 2.0), 8.0, 12.0),
    );
}

/// A round post down to a Bézier extrusion wall, a profile outside the
/// wall's chord chart path. The wall is the quadratic from `(0, 0)` over
/// `(2, 4)` to `(4, 0)` in the `xz` plane, extruded 4 along `y`: the roof
/// `z = 2 - u^2 / 2` at `u = x - 2`. The unit disc about `(2, 2)` from
/// `z = 3` holds `integral of 2 sqrt(1 - u^2) (1 + u^2 / 2) = 9 pi / 8`.
#[test]
fn a_round_post_ends_on_a_bezier_extrusion_wall() {
    let built = build(&recipe(
        "round post to a Bezier wall",
        json!([
            {"id":"section","op":"sketch","plane":pose(UPRIGHT,["0","0","0"]),"loops":[[
                {"kind":"bezier","id":"roof","controls":[["2","4"]],"to":["4","0"]},
                {"kind":"line","id":"floor","to":["0","0"]}
            ]]},
            {"id":"target","op":"extrude","profile":"section","direction":["0","1","0"],"distance":"4"},
            {"id":"p","op":"sketch","plane":pose(IDENTITY,["0","0","3"]),
                "loops":[[{"kind":"circle","id":"rim","centre":["2","2"],"radius":"1"}]]},
            {"id":"tool","op":"extrude_to","target":"target","profile":"p","direction":["0","0","-1"],
             "limit":wall("target","roof")}
        ]),
        "tool",
    ));
    extrusion_names(&built, "tool");
    certified_mesh_volume(&built, 9.0 * std::f64::consts::PI / 8.0);
}
