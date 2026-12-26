//! A filleted ruled loft keeps the areas of all the faces that have one.
//!
//! Where a spline fillet meets a cap plane the edge is an intersection with no
//! line, conic or spline form. It is traced instead, and every measure of the
//! cap has to take that road.

use catallax_features::{Built, evaluate};
use catallax_intersect::{CurveForm, curve_form};
use catallax_measure::{Accuracy, face_area, face_areas, face_bounding_box, face_centroid};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::Recipe;
use catallax_shapes::{Curve, SPLINE_FILLET_CUT, SplineSupport, Surface};
use catallax_topology::{FaceId, Loop};
use serde_json::{Value, json};

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

fn side(i: usize) -> Value {
    json!({"step":"loft","role":{"side":{"segment":format!("a_{i}")}}})
}

/// The ruled loft from the square of half-width 1 at height 0 to `top` at
/// height 2, every length times `scale`, with these steps after it.
fn loft(top: [[&str; 2]; 4], scale: &str, later: &[Value]) -> Built {
    let scale = q(scale);
    let length = |value: &str| (&q(value) * &scale).to_string();
    let section = |i: usize, height: &str, prefix: &str, points: [[&str; 2]; 4]| {
        let lines: Vec<Value> = points
            .iter()
            .enumerate()
            .map(|(i, [x, y])| {
                json!({"kind":"line","id":format!("{prefix}_{i}"),"to":[length(x),length(y)]})
            })
            .collect();
        json!({"id":format!("section{i}"),"op":"sketch",
            "plane":{"rotation":["1","0","0","0"],"translation":["0","0",length(height)]},
            "loops":[lines]})
    };
    let square = [["1", "-1"], ["1", "1"], ["-1", "1"], ["-1", "-1"]];
    let mut steps = vec![
        section(0, "0", "a", square),
        section(1, "2", "b", top),
        json!({"id":"loft","op":"loft","shape":"ruled","sections":[
            {"profile":"section0","start":["a_0"]},
            {"profile":"section1","start":["b_0"]}]}),
    ];
    let mut body = "loft".to_owned();
    for (i, step) in later.iter().enumerate() {
        let mut step = step.clone();
        let id = format!("later{i}");
        step["id"] = json!(id);
        step["body"] = json!(body);
        for size in ["radius", "distance"] {
            if let Some(value) = step.get(size).and_then(Value::as_str) {
                step[size] = json!(length(value));
            }
        }
        body = id;
        steps.push(step);
    }
    let recipe = json!({"format":"catallax-recipe/5","name":"rounded loft",
        "steps":steps,"result":body});
    evaluate(
        &Recipe::parse(&recipe.to_string()).unwrap(),
        &mut Decider::default(),
    )
    .unwrap()
}

fn fillet(radius: &str, edge: usize) -> Value {
    json!({"op":"fillet","radius":radius,
        "edges":[{"between":[side(edge),side((edge + 1) % 4)]}]})
}

const TURNED: [[&str; 2]; 4] = [["1", "0"], ["0", "2"], ["-2", "0"], ["0", "-1"]];

/// Moves each top corner by a thousandth: nearly a prism, but no side is flat.
const WARPED: [[&str; 2]; 4] = [
    ["1", "-999/1000"],
    ["999/1000", "1001/1000"],
    ["-1001/1000", "999/1000"],
    ["-999/1000", "-1"],
];
const SKEWED: [[&str; 2]; 4] = [
    ["11/10", "-9/10"],
    ["9/10", "6/5"],
    ["-6/5", "4/5"],
    ["-4/5", "-11/10"],
];
const TAPERED: [[&str; 2]; 4] = [
    ["1/2", "-1/2"],
    ["1/2", "1/2"],
    ["-1/2", "1/2"],
    ["-1/2", "-1/2"],
];

/// The faces with an edge where a spline fillet meets their plane.
fn cut_edges(built: &Built, face: FaceId) -> Vec<catallax_shapes::CurveId> {
    let model = &built.model;
    let mut found = Vec::new();
    for lp in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*lp) else {
            continue;
        };
        for coedge in coedges {
            let curve = model.edge(model.coedge(*coedge).edge).curve;
            if let Curve::Intersection(branch) = model.geom().curve(curve)
                && branch.surfaces.iter().any(|surface| {
                    matches!(
                        model.geom().surface(*surface),
                        Surface::BSpline(SplineSupport::SplineFillet(_))
                    )
                })
                && matches!(
                    model.geom().surface(model.face(face).surface),
                    Surface::Plane(_)
                )
            {
                found.push(curve);
            }
        }
    }
    found
}

/// Whether an area is as tight as asked for, to one part in 10^12.
fn tight(area: &catallax_measure::Enclosure) -> bool {
    area.lo > Rational::zero() && area.width() <= &area.lo * &q("1e-12")
}

/// Checks every face and returns how many areas are enclosed and how many
/// faces a fillet cut trims.
fn check(built: &Built) -> [usize; 2] {
    let model = &built.model;
    assert_eq!(model.check(built.result), vec![]);
    let faces = model.faces_of_body(built.result);
    let accuracy = Accuracy::default();
    let mut dec = Decider::default();
    let together = face_areas(model, &faces, &accuracy, &mut dec);
    let (mut enclosed, mut trimmed) = (0, 0);
    for (&face, answer) in faces.iter().zip(&together) {
        let alone = face_area(model, face, &accuracy, &mut dec);
        assert_eq!(
            alone.as_ref().map(|area| &area.value).map_err(|e| e.code),
            answer.as_ref().map(|area| &area.value).map_err(|e| e.code)
        );
        if let Ok(area) = &alone {
            assert!(tight(&area.value), "{:?}", area.value);
            enclosed += 1;
        }
        let cuts = cut_edges(built, face);
        if cuts.is_empty() {
            continue;
        }
        trimmed += 1;
        for curve in cuts {
            assert!(matches!(
                curve_form(model.geom(), curve, &mut dec).unwrap(),
                CurveForm::Branch
            ));
        }
        // The trace of a cut has no enclosed tangent over a whole arc yet, so
        // these measures may refuse. The trace itself has to say so: callers
        // take the display's area on its code, and on no other.
        let traced = ["intersect.fillet-cut-derivative", SPLINE_FILLET_CUT];
        let centre = face_centroid(model, face, &accuracy, &mut dec).map(|_| ());
        let bounds = face_bounding_box(model, face, &accuracy, &mut dec).map(|_| ());
        for answer in [alone.map(|_| ()), centre, bounds] {
            if let Err(refusal) = answer {
                assert!(traced.contains(&refusal.code), "{refusal:?}");
            }
        }
    }
    [enclosed, trimmed]
}

#[test]
fn a_filleted_loft_keeps_its_face_areas() {
    // The two sides away from the edge keep the area of their whole patch.
    for (top, scale, radius, edge) in [
        (TURNED, "1/10", "1/10", 0),
        (TURNED, "1", "1/4", 0),
        (WARPED, "1", "1/10", 0),
        (WARPED, "1/1000", "1/20", 0),
        (SKEWED, "1000", "1/10", 2),
    ] {
        let built = loft(top, scale, &[fillet(radius, edge)]);
        assert_eq!(check(&built), [2, 2], "{top:?} {scale} {radius} {edge}");
    }
}

#[test]
fn two_filleted_edges_cut_both_ends_twice() {
    let built = loft(SKEWED, "1", &[fillet("1/10", 0), fillet("1/20", 2)]);
    let model = &built.model;
    let cuts: Vec<usize> = model
        .faces_of_body(built.result)
        .into_iter()
        .map(|face| cut_edges(&built, face).len())
        .filter(|count| *count > 0)
        .collect();
    assert_eq!(cuts, [2, 2]);
    // Every side now has a rounded edge, so none is a whole patch.
    assert_eq!(check(&built), [0, 2]);
}

#[test]
fn a_flat_sided_loft_encloses_every_area_after_a_fillet_or_a_chamfer() {
    let chamfer = json!({"op":"chamfer","distance":"1/10",
        "edges":[{"between":[side(0),side(1)]}]});
    for scale in ["1/1000", "1", "1000"] {
        for step in [fillet("1/10", 0), chamfer.clone()] {
            let built = loft(TAPERED, scale, std::slice::from_ref(&step));
            assert_eq!(check(&built), [7, 0], "{scale} {step}");
        }
    }
}
