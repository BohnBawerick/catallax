//! Views of bodies whose outlines have no exact construction: spline faces from a file and
//! a smooth form. Nothing of an outline may be missing: seen from any side, what is drawn
//! solid reaches as far in every direction on the sheet as the body does.

use catallax_app::views::{
    DrawingCurve, PartDefinition, PartInstance, VIEW_SAMPLED_MARK, Visibility, assembly_drawing,
    assembly_view, hidden_line_view, stroke_drawing,
};
use catallax_features::{EvaluationOutcome, evaluate_incremental_outcome};
use catallax_import::tolerant::opened::open_step;
use catallax_mesh::{PreviewOptions, preview_body};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{Isometry, Pose, RVector3, Rotation};
use catallax_topology::{BodyId, Model};

#[allow(dead_code)]
#[path = "../../catallax-features/tests/form_cages/mod.rs"]
mod form_cages;

fn opened(bytes: &[u8]) -> (Model, BodyId) {
    let sha = catallax_import::sha256_hex(bytes);
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let file = open_step(bytes, &sha, &step, Default::default(), dec).unwrap();
    let solid = file.solid(0, dec).unwrap();
    (solid.model.clone(), solid.body)
}

fn form() -> (Model, BodyId) {
    let cage = serde_json::to_value(form_cages::boxed([1, 1, 1])).unwrap();
    let step = serde_json::json!({"id": "form", "op": "form", "cage": cage});
    let recipe = serde_json::json!({"format": catallax_recipe::FORMAT_V6, "name": "form",
        "steps": [step], "result": "form"});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let built =
        evaluate_incremental_outcome(&recipe, None, &Default::default(), &mut Decider::default());
    match built.unwrap() {
        EvaluationOutcome::Model(made) if made.checkpoint().is_none() => {
            (made.model().unwrap().clone(), made.body().unwrap())
        }
        _ => panic!("a form is one body of the model"),
    }
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let long = a.iter().map(|x| x * x).sum::<f64>().sqrt();
    a.map(|x| x / long)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The points of a drawn curve, close enough to read how far it reaches.
fn points(curve: DrawingCurve) -> Vec<[f64; 3]> {
    let round = |center: [f64; 3], x: [f64; 3], y: [f64; 3], radius: f64, [from, to]: [f64; 2]| {
        (0..=360)
            .map(|i| {
                let a = from + (to - from) * f64::from(i) / 360.0;
                std::array::from_fn(|k| center[k] + radius * (a.cos() * x[k] + a.sin() * y[k]))
            })
            .collect()
    };
    match curve {
        DrawingCurve::Line { a, b } => vec![a, b],
        // Only splines of degree one come out of a sampled view, which are their points.
        DrawingCurve::Nurbs { degree, points, .. } => {
            assert_eq!(degree, 1);
            points
        }
        DrawingCurve::Arc {
            center,
            normal,
            x_axis,
            radius,
            start_deg,
            end_deg,
        } => round(
            center,
            x_axis,
            cross(normal, x_axis),
            radius,
            [start_deg.to_radians(), end_deg.to_radians()],
        ),
        DrawingCurve::Circle {
            center,
            normal,
            radius,
        } => {
            let other = if normal[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            let x = unit(cross(other, normal));
            round(
                center,
                x,
                cross(normal, x),
                radius,
                [0.0, std::f64::consts::TAU],
            )
        }
    }
}

#[test]
fn every_outline_of_a_spline_body_is_drawn_solid() {
    let bodies = [
        (
            "ball",
            opened(include_bytes!(
                "../../catallax-features/tests/fixtures/bored-ball-of-splines.step"
            )),
        ),
        (
            "rod with a horn",
            opened(include_bytes!(
                "../../catallax-features/tests/fixtures/rod-with-a-horn-of-splines.step"
            )),
        ),
        ("form", form()),
    ];
    for (name, (model, body)) in bodies {
        let fine = PreviewOptions {
            chord_tolerance: Rational::from_ratio(1, 200).unwrap(),
            angular_deviation: None,
            max_vertices: 1_000_000,
        };
        let skin = preview_body(&model, body, &fine, &mut Decider::default())
            .unwrap()
            .positions;
        for direction in [[1_i64, -1, 1], [0, -1, 0], [0, 0, 1], [3, 1, 2]] {
            let along = direction.map(|x| Rational::from_ratio(x, 1).unwrap());
            let [x, y, z] = along;
            let (view, _) = with_operation_budget(20_000_000, || {
                let along = RVector3::new(x.clone(), y.clone(), z.clone());
                hidden_line_view(&model, body, &along, &mut Decider::default())
            });
            let view = view.unwrap_or_else(|why| panic!("{name}: {why:?}"));
            assert!(view.marks.iter().any(|mark| mark.code == VIEW_SAMPLED_MARK));
            let view = view.value;
            assert!(view.unsupported.is_empty(), "{name} {direction:?}");
            let mut solid = Vec::new();
            for stroke in &view.strokes {
                assert_ne!(stroke.visibility, Visibility::Uncertain);
                let drawn = stroke_drawing(&view, stroke, &mut Decider::default())
                    .unwrap_or_else(|why| panic!("{name} {direction:?}: {why:?}"));
                if stroke.visibility == Visibility::Visible {
                    solid.extend(points(drawn.value.curve));
                }
            }
            let d = unit(direction.map(|x| x as f64));
            let other = if d[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            let u = unit(cross(other, d));
            let v = cross(d, u);
            let size = (0..3)
                .map(|k| {
                    let each = skin.iter().map(|p| p[k]);
                    let most = each.clone().fold(f64::NEG_INFINITY, f64::max);
                    most - each.fold(f64::INFINITY, f64::min)
                })
                .fold(0.0, f64::max);
            for turn in 0..24 {
                let angle = std::f64::consts::TAU * f64::from(turn) / 24.0;
                let way: [f64; 3] =
                    std::array::from_fn(|k| angle.cos() * u[k] + angle.sin() * v[k]);
                let reach = |points: &[[f64; 3]]| {
                    points
                        .iter()
                        .map(|p| p[0] * way[0] + p[1] * way[1] + p[2] * way[2])
                        .fold(f64::NEG_INFINITY, f64::max)
                };
                let [body_reaches, lines_reach] = [reach(&skin), reach(&solid)];
                assert!(
                    (body_reaches - lines_reach).abs() < 0.01 * size,
                    "{name} {direction:?} at {turn}: {body_reaches} {lines_reach}"
                );
            }
        }
    }
}

/// The length of an instance's strokes of one visibility, in assembly coordinates.
fn length(curves: &[Vec<[f64; 3]>]) -> f64 {
    curves
        .iter()
        .flat_map(|points| points.windows(2))
        .map(|p| {
            (0..3)
                .map(|k| (p[1][k] - p[0][k]).powi(2))
                .sum::<f64>()
                .sqrt()
        })
        .sum()
}

#[test]
fn a_part_behind_its_own_copy_is_hidden_by_it() {
    let (model, body) = form();
    let definitions = [PartDefinition {
        model: &model,
        body,
    }];
    let at = |x: i64| {
        let turn = Rotation::from_quaternion(1.into(), 0.into(), 0.into(), 0.into()).unwrap();
        let along = |x: i64| Rational::from_ratio(x, 1).unwrap();
        PartInstance {
            definition: 0,
            placement: Isometry::from(&Pose::from_rational(
                turn,
                RVector3::new(along(x), along(0), along(0)),
            )),
        }
    };
    let [one, none] = [1, 0].map(|x| Rational::from_ratio(x, 1).unwrap());
    let toward = RVector3::new(one, none.clone(), none);
    let dec = &mut Decider::default();
    let view = assembly_view(&definitions, &[at(0), at(100)], &toward, 20_000_000, dec).unwrap();
    assert!(view.marks.iter().any(|mark| mark.code == VIEW_SAMPLED_MARK));
    let view = view.value;
    let drawn = assembly_drawing(&view, dec).unwrap().value;
    let mut lengths = [[Vec::new(), Vec::new()], [Vec::new(), Vec::new()]];
    for (stroke, curve) in view.strokes.iter().zip(drawn) {
        let hidden = usize::from(stroke.stroke.visibility == Visibility::Hidden);
        assert_ne!(stroke.stroke.visibility, Visibility::Uncertain);
        lengths[stroke.instance][hidden].push(points(curve.unwrap().curve));
    }
    let [far, near] = lengths.map(|each| each.map(|curves| length(&curves)));
    assert!(near[0] > 1.0, "{near:?}");
    // The far copy lies wholly behind the near one, outline on outline.
    assert!(far[0] < 0.05 * near[0], "{far:?} {near:?}");
    // By itself each shows the same.
    assert_eq!(view.views[0].strokes.len(), view.views[1].strokes.len());
}
