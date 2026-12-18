//! Agreed 6.10 fill cases F1 to F4 (docs/evidence/p6-fill.md): a closed
//! chain of lines and arcs filled by exact rational Coons patches, and a box
//! with its top face left out and filled again.
use catallax_features::{Built, evaluate};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use catallax_shapes::{Curve, SplineSupport, Surface};
use catallax_topology::{BodyKind, RationalPatchFace};
use serde_json::{Value, json};

fn recipe(name: &str, steps: Value) -> Recipe {
    let value = json!({"format":"catallax-recipe/6","name":name,"steps":steps,"result":"fill"});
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
    assert!(built.model.body(built.result).marks.is_empty());
    eprintln!("{}: {} build work", recipe.name, work.used);
    built
}

fn line(id: &str, to: [&str; 3]) -> Value {
    json!({"kind":"line","id":id,"to":to})
}

fn arc(id: &str, centre: [&str; 3], to: [&str; 3], axis: [&str; 3]) -> Value {
    json!({"kind":"arc","id":id,"centre":centre,"to":to,"axis":axis})
}

fn fill(start: [&str; 3], segments: Vec<Value>) -> Value {
    json!([
        {"id":"boundary","op":"path","start":start,"segments":segments},
        {"id":"fill","op":"fill","boundary":"boundary"}
    ])
}

/// The fill's faces: each an exact rational patch whose four rows are its
/// physical edges, named after the boundary segment it starts at.
fn patches(built: &Built) -> Vec<String> {
    assert_eq!(built.model.body(built.result).kind, BodyKind::Surface);
    let mut names = Vec::new();
    for face in built.model.faces_of_body(built.result) {
        assert!(matches!(
            built.model.geom().surface(built.model.face(face).surface),
            Surface::BSpline(SplineSupport::RationalPatch(_))
        ));
        RationalPatchFace::of_face(&built.model, face, &mut Decider::default())
            .unwrap()
            .expect("a rational patch face");
        let origins = built.model.face_origins(face);
        assert_eq!(origins.len(), 1);
        let Role::Fill {
            segment: Some(segment),
        } = &origins[0].role
        else {
            panic!("unexpected role {:?}", origins[0].role)
        };
        names.push(segment.as_str().to_owned());
    }
    names.sort();
    names
}

fn edges(built: &Built, face: catallax_topology::FaceId) -> Vec<catallax_topology::EdgeId> {
    let mut out = Vec::new();
    for lp in &built.model.face(face).loops {
        if let catallax_topology::Loop::Coedges(coedges) = built.model.loop_(*lp) {
            out.extend(coedges.iter().map(|c| built.model.coedge(*c).edge));
        }
    }
    out
}

/// The certified enclosure of the sheet's area, summed over its faces.
fn area(built: &Built) -> (f64, f64) {
    let mut total = (0.0, 0.0);
    for face in built.model.faces_of_body(built.result) {
        let (area, work) = with_operation_budget(100_000_000, || {
            catallax_measure::face_area(
                &built.model,
                face,
                &Default::default(),
                &mut Decider::default(),
            )
        });
        let area = area.unwrap_or_else(|error| panic!("{error} ({work:?})"));
        total.0 += area.value.lo.to_f64_nearest();
        total.1 += area.value.hi.to_f64_nearest();
    }
    total
}

/// The area of the bilinear patch through four corners, by a 400 by 400
/// midpoint rule on the cross product of its partial derivatives.
fn bilinear_area(corners: [[f64; 3]; 4]) -> f64 {
    let [a, b, c, d] = corners;
    let n = 400;
    let mut sum = 0.0;
    for i in 0..n {
        for j in 0..n {
            let (u, v) = ((i as f64 + 0.5) / n as f64, (j as f64 + 0.5) / n as f64);
            let du: Vec<f64> = (0..3)
                .map(|k| (1.0 - v) * (b[k] - a[k]) + v * (c[k] - d[k]))
                .collect();
            let dv: Vec<f64> = (0..3)
                .map(|k| (1.0 - u) * (d[k] - a[k]) + u * (c[k] - b[k]))
                .collect();
            let cross = [
                du[1] * dv[2] - du[2] * dv[1],
                du[2] * dv[0] - du[0] * dv[2],
                du[0] * dv[1] - du[1] * dv[0],
            ];
            sum += (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
        }
    }
    sum / (n * n) as f64
}

/// F1: a twisted quad of four lines fills with one bilinear patch. The edit
/// moves one boundary vertex.
#[test]
fn f1_a_twisted_quad_fills_with_one_bilinear_patch() {
    for raised in ["5", "8"] {
        let built = build(&recipe(
            "F1 twisted quad",
            fill(
                ["0", "0", "0"],
                vec![
                    line("a", ["10", "0", "0"]),
                    line("b", ["10", "10", raised]),
                    line("c", ["0", "10", "0"]),
                    line("d", ["0", "0", "0"]),
                ],
            ),
        ));
        assert_eq!(patches(&built), ["a"]);
        let z: f64 = raised.parse().unwrap();
        let expected = bilinear_area([
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, z],
            [0.0, 10.0, 0.0],
        ]);
        let (lo, hi) = area(&built);
        eprintln!("F1 area [{lo}, {hi}] against {expected}");
        assert!(hi - lo < 1e-6, "[{lo}, {hi}]");
        assert!((lo - expected).abs() < 1e-4 * expected);
    }
}

/// F2: three quarter circles of radius 10 that bound a sphere's octant fill
/// with three patches; every boundary edge is still on its circle.
#[test]
fn f2_three_quarter_circles_fill_with_three_patches() {
    let built = build(&recipe(
        "F2 octant",
        fill(
            ["10", "0", "0"],
            vec![
                arc("xy", ["0", "0", "0"], ["0", "10", "0"], ["0", "0", "1"]),
                arc("yz", ["0", "0", "0"], ["0", "0", "10"], ["1", "0", "0"]),
                arc("zx", ["0", "0", "0"], ["10", "0", "0"], ["0", "1", "0"]),
            ],
        ),
    ));
    assert_eq!(patches(&built), ["xy", "yz", "zx"]);
    let mut circles = 0;
    for face in built.model.faces_of_body(built.result) {
        for edge in edges(&built, face) {
            if let Curve::Circle(circle) = built.model.geom().curve(built.model.edge(edge).curve) {
                assert_eq!(circle.radius_sq.to_f64(), 100.0);
                circles += 1;
            }
        }
    }
    assert_eq!(circles, 6);
    let (lo, hi) = area(&built);
    eprintln!("F2 area [{lo}, {hi}]");
    assert!(lo <= hi);
}

fn pentagon(sides: usize) -> Vec<Value> {
    let corners: Vec<[&str; 3]> = vec![
        ["10", "0", "0"],
        ["13", "9", "4"],
        ["5", "15", "0"],
        ["-3", "9", "4"],
        ["0", "0", "0"],
        ["4", "-4", "2"],
    ];
    let mut segments: Vec<Value> = (0..sides - 1)
        .map(|k| line(&format!("s{k}"), corners[k]))
        .collect();
    segments.push(line(&format!("s{}", sides - 1), corners[sides - 1]));
    segments
}

/// F3: a non-planar pentagon of lines fills with five patches; the edit
/// adds a sixth side.
#[test]
fn f3_a_non_planar_pentagon_fills_with_five_patches() {
    for sides in [5, 6] {
        let mut segments = pentagon(sides);
        // Close the chain back to the start.
        let start = if sides == 5 {
            ["0", "0", "0"]
        } else {
            ["4", "-4", "2"]
        };
        segments.truncate(sides);
        let built = build(&recipe("F3 pentagon", fill(start, segments)));
        let names = patches(&built);
        assert_eq!(names.len(), sides);
        let (lo, hi) = area(&built);
        eprintln!("F3 with {sides} sides: area [{lo}, {hi}]");
        assert!(lo <= hi);
    }
}

/// F4: a box with its top face left out, filled and sewn back, keeps its
/// volume.
#[test]
fn f4_a_box_top_left_out_and_filled_keeps_the_volume() {
    let built = build(&Recipe::parse(
        &json!({
            "format":"catallax-recipe/6",
            "name":"F4 box",
            "steps":[
                {"id":"box","op":"block","size":["10","20","30"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
                {"id":"fill","op":"fill","body":"box","face":{"step":"box","role":"end"}}
            ],
            "result":"fill"
        })
        .to_string(),
    )
    .unwrap());
    assert_eq!(built.model.body(built.result).kind, BodyKind::Solid);
    let faces = built.model.faces_of_body(built.result);
    assert_eq!(faces.len(), 6);
    let filled: Vec<_> = faces
        .iter()
        .filter(|f| {
            built
                .model
                .face_origins(**f)
                .iter()
                .any(|o| matches!(o.role, Role::Fill { segment: None }))
        })
        .collect();
    assert_eq!(filled.len(), 1);
    let (volume, work) = with_operation_budget(100_000_000, || {
        catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    let volume = volume.unwrap_or_else(|error| panic!("{error} ({work:?})"));
    let (lo, hi) = (
        volume.value.lo.to_f64_nearest(),
        volume.value.hi.to_f64_nearest(),
    );
    eprintln!("F4 volume [{lo}, {hi}], {} work", work.used);
    assert!((lo - 6000.0).abs() < 1e-6 && (hi - 6000.0).abs() < 1e-6);
}
