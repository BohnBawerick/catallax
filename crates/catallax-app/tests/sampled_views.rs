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

/// One small part of each kind that the kernel builds within a tolerance: its display
/// closes with nothing left out, and so does its drawing. The proved mesh has no
/// such faces, and says which call draws them.
#[test]
fn every_kind_of_part_within_a_tolerance_is_shown_and_drawn_whole() {
    let parts: Vec<serde_json::Value> =
        serde_json::from_str(include_str!("fixtures/fitted-parts.json")).unwrap();
    for part in parts {
        let name = part["name"].as_str().unwrap();
        let recipe = Recipe::parse(&part.to_string()).unwrap();
        // The application's allowance. Without one the exact rounds take as long as they like.
        let (built, _) = with_operation_budget(100_000_000, || {
            let dec = &mut Decider::default();
            evaluate_incremental_outcome(&recipe, None, &Default::default(), dec)
        });
        let EvaluationOutcome::Model(made) = built.unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(made.checkpoint().is_none(), "{name} is not exact");
        let solids = made.solids(&mut Decider::default()).unwrap();
        let [(model, body)] = solids[..] else {
            panic!("{name}: one solid")
        };
        let options = PreviewOptions::default();
        let (shown, _) = with_operation_budget(20_000_000, || {
            preview_body(model, body, &options, &mut Decider::default())
        });
        let shown = shown.unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(shown.omitted.is_empty(), "{name}: {:?}", shown.omitted);
        shown.closed().unwrap_or_else(|e| panic!("{name}: {e}"));
        // Its weights are answered, and say that they are measured and not proved.
        let (weights, work) = with_operation_budget(20_000_000, || {
            let dec = &mut Decider::default();
            catallax_measure::mass_properties(model, body, &Default::default(), dec)
        });
        let weights = weights.unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(work.used < 1_000_000, "{name}: {work:?}");
        if model.largest_tolerance(body).is_some() {
            let code = catallax_measure::MEASURED_MARK;
            assert!(weights.marks.iter().any(|mark| mark.code == code), "{name}");
        }
        let drawn: f64 = (shown.triangles.iter())
            .map(|t| {
                let [a, b, c] = t.vertices.map(|i| shown.positions[i]);
                let n = cross(b, c);
                (a[0] * n[0] + a[1] * n[1] + a[2] * n[2]) / 6.0
            })
            .sum();
        let volume = weights.value.volume.lo.to_f64_nearest();
        assert!(
            (drawn / volume - 1.0).abs() < 0.01,
            "{name}: {drawn} {volume}"
        );
        let z = |x: i64| Rational::from_i64(x);
        let (view, _) = with_operation_budget(20_000_000, || {
            let toward = RVector3::new(z(1), z(-2), z(3));
            hidden_line_view(model, body, &toward, &mut Decider::default())
        });
        let view = view.unwrap_or_else(|e| panic!("{name}: {e}")).value;
        assert!(
            view.unsupported.is_empty(),
            "{name}: {:?}",
            view.unsupported
        );
        let (proved, _) = with_operation_budget(20_000_000, || {
            catallax_mesh::mesh_body(model, body, &Default::default(), &mut Decider::default())
        });
        if let Err(refusal) = proved {
            assert!(refusal.detail.contains("preview_body"), "{name}: {refusal}");
        }
    }
}

/// A box takes one side of a loft away from a quarter of its height up. The walls left
/// bow in and out again, and a large triangle on one of them can have its centre and the
/// middles of its sides on the wall while the rest of it is not.
#[test]
fn a_wall_that_bows_both_ways_is_drawn_as_close_as_asked() {
    let square = |id: &str, half: &str, z: &str| {
        let line = |id: &str, x: String, y: String| serde_json::json!({"kind": "line", "id": id, "to": [x, y]});
        let (plus, minus) = (half.to_string(), format!("-{half}"));
        serde_json::json!({"id": id, "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", z]},
            "loops": [[line("a", plus.clone(), plus.clone()), line("b", minus.clone(), plus.clone()),
                line("c", minus.clone(), minus.clone()), line("d", plus, minus)]]})
    };
    // The walls are a natural cubic spline through the three squares.
    let (half, step) = ([4.59, 3.82, 5.35], 13.13);
    let bend = 6.0 * ((half[2] - half[1]) - (half[1] - half[0])) / step / (4.0 * step);
    let wall = |z: f64| {
        let (from, to, near) = if z < step {
            (half[0], half[1], z)
        } else {
            (half[2], half[1], 2.0 * step - z)
        };
        let part = near / step;
        from + (to - from) * part + bend * step * step / 6.0 * (part * part * part - part)
    };
    let (low, all) = (6.565, 2.0 * step);
    let layers = 100_000;
    let volume = (0..layers)
        .map(|k| {
            let z = (f64::from(k) + 0.5) * all / f64::from(layers);
            let whole = 4.0 * wall(z) * wall(z);
            if z < low { whole } else { whole / 2.0 }
        })
        .sum::<f64>()
        * all
        / f64::from(layers);
    let recipe = serde_json::json!({"format": catallax_recipe::FORMAT_V6, "name": "cut loft",
        "result": "cut", "steps": [square("s0", "4.59", "0"), square("s1", "3.82", "13.13"),
            square("s2", "5.35", "26.26"),
            {"id": "loft", "op": "loft", "shape": "smooth", "sections": [
                {"profile": "s0", "start": ["a"]}, {"profile": "s1", "start": ["a"]},
                {"profile": "s2", "start": ["a"]}]},
            {"id": "box", "op": "block", "size": ["40", "60", "60"],
                "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "-30", "6.565"]}},
            {"id": "cut", "op": "boolean", "kind": "subtract", "target": "loft", "tool": "box"}]});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let built = evaluate_incremental_outcome(&recipe, None, &Default::default(), dec).unwrap();
    let EvaluationOutcome::Model(made) = built;
    let solids = made.solids(dec).unwrap();
    let weighed = catallax_measure::volume(solids[0].0, solids[0].1, &Default::default(), dec);
    let weighed = weighed.unwrap().value.lo.to_f64_nearest();
    assert!((weighed / volume - 1.0).abs() < 1e-5, "{weighed} {volume}");
    for chord in ["1/100", "1/1000"] {
        let options = PreviewOptions {
            chord_tolerance: Rational::parse(chord).unwrap(),
            ..Default::default()
        };
        let shown = preview_body(solids[0].0, solids[0].1, &options, dec).unwrap();
        let drawn: f64 = (shown.triangles.iter())
            .map(|t| {
                let [a, b, c] = t.vertices.map(|i| shown.positions[i]);
                let n = cross(b, c);
                (a[0] * n[0] + a[1] * n[1] + a[2] * n[2]) / 6.0
            })
            .sum();
        // No farther off anywhere than asked, over 902 mm2 of faces.
        let most = 902.0 * options.chord_tolerance.to_f64_nearest();
        assert!(
            (drawn - volume).abs() < most,
            "{chord}: {drawn} for {volume}"
        );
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

/// How many pixels of the outline of the filled mesh, on a sheet `WIDE` pixels across,
/// have no solid line of the outline's kind within three pixels.
fn bare_outline(model: &Model, body: BodyId, direction: [i64; 3]) -> (usize, usize) {
    const WIDE: usize = 800;
    let fine = PreviewOptions {
        chord_tolerance: Rational::from_ratio(1, 500).unwrap(),
        angular_deviation: None,
        max_vertices: 1_000_000,
    };
    let mesh = preview_body(model, body, &fine, &mut Decider::default()).unwrap();
    let [x, y, z] = direction.map(|x| Rational::from_ratio(x, 1).unwrap());
    let along = RVector3::new(x, y, z);
    let view = hidden_line_view(model, body, &along, &mut Decider::default())
        .unwrap()
        .value;
    let d = unit(direction.map(|x| x as f64));
    let other = if d[2].abs() < 0.9 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let u = unit(cross(other, d));
    let v = cross(d, u);
    let flat = |p: &[f64; 3]| [u, v].map(|a| a[0] * p[0] + a[1] * p[1] + a[2] * p[2]);
    let places: Vec<[f64; 2]> = mesh.positions.iter().map(flat).collect();
    let low: [f64; 2] =
        std::array::from_fn(|k| places.iter().map(|p| p[k]).fold(f64::INFINITY, f64::min));
    let span = (0..2)
        .map(|k| places.iter().map(|p| p[k] - low[k]).fold(0.0, f64::max))
        .fold(0.0, f64::max);
    let scale = (WIDE - 20) as f64 / span;
    let pixel = |p: [f64; 2]| [0, 1].map(|k| (p[k] - low[k]) * scale + 10.0);
    let mut filled = vec![false; WIDE * WIDE];
    for triangle in &mesh.triangles {
        let [a, b, c] = triangle.vertices.map(|i| pixel(places[i]));
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if area == 0.0 {
            continue;
        }
        let end = |k: usize, most: bool| {
            let each = [a[k], b[k], c[k]];
            if most {
                each.into_iter().fold(f64::NEG_INFINITY, f64::max) as usize
            } else {
                each.into_iter().fold(f64::INFINITY, f64::min) as usize
            }
        };
        for row in end(1, false)..=end(1, true) {
            for column in end(0, false)..=end(0, true) {
                let [x, y] = [column as f64 + 0.5, row as f64 + 0.5];
                let s = ((x - a[0]) * (c[1] - a[1]) - (y - a[1]) * (c[0] - a[0])) / area;
                let t = ((b[0] - a[0]) * (y - a[1]) - (b[1] - a[1]) * (x - a[0])) / area;
                if s >= -1e-6 && t >= -1e-6 && s + t <= 1.0 + 1e-6 {
                    filled[row * WIDE + column] = true;
                }
            }
        }
    }
    let mut drawn = vec![false; WIDE * WIDE];
    for stroke in &view.strokes {
        if stroke.visibility != Visibility::Visible || stroke.smooth || stroke.seam {
            continue;
        }
        let curve = stroke_drawing(&view, stroke, &mut Decider::default())
            .unwrap()
            .value
            .curve;
        for pair in points(curve).windows(2) {
            let [a, b] = [pixel(flat(&pair[0])), pixel(flat(&pair[1]))];
            let count = ((a[0] - b[0]).hypot(a[1] - b[1]).ceil() as usize).max(1);
            for i in 0..=count {
                let share = i as f64 / count as f64;
                let [x, y] = [0, 1].map(|k| (a[k] + (b[k] - a[k]) * share) as isize);
                for (dx, dy) in (-3..=3).flat_map(|dx| (-3..=3).map(move |dy| (dx, dy))) {
                    let [column, row] = [x + dx, y + dy];
                    if (0..WIDE as isize).contains(&column) && (0..WIDE as isize).contains(&row) {
                        drawn[row as usize * WIDE + column as usize] = true;
                    }
                }
            }
        }
    }
    let mut outline = 0;
    let mut bare = 0;
    for at in WIDE..WIDE * (WIDE - 1) {
        let beside = [at - 1, at + 1, at - WIDE, at + WIDE];
        if filled[at] && beside.iter().any(|&other| !filled[other]) {
            outline += 1;
            bare += usize::from(!drawn[at]);
        }
    }
    (bare, outline)
}

#[test]
fn the_outline_of_a_held_body_has_no_gap() {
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
    let mut found = Vec::new();
    for (name, (model, body)) in &bodies {
        for direction in [[1, -1, 1], [0, -1, 0], [0, 0, 1], [3, 1, 2], [-1, 0, 0]] {
            let (bare, outline) = bare_outline(model, *body, direction);
            assert!(outline > 500, "{name} {direction:?}: {outline}");
            if bare > 8 {
                found.push(format!("{name} {direction:?}: {bare} of {outline}"));
            }
        }
    }
    assert!(found.is_empty(), "{found:#?}");
}
