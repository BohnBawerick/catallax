//! Curvature-continuous (G2) fillets (roadmap 3.4, RECIPE.md section 4.5.3)
//! through the build the application calls, `evaluate_incremental_outcome`:
//! build, save, reopen, edit, display and STEP.
//!
//! Set `CATALLAX_G2_PROOF` to a directory to keep the STEP files for the raw
//! OpenCASCADE check in `tools/step-regressions/test_g2_fillets.py`.
use catallax_import::tolerant::edit::write_fitted;
use std::{collections::BTreeMap, sync::Arc};

use catallax_boolean::{Containment, classify_point};
use catallax_features::{
    BuildError, Built, EvaluationOutcome, evaluate_incremental_outcome, model_body::ModelBody,
};
use catallax_import::sha256_hex;
use catallax_measure::Accuracy;
use catallax_mesh::{MeshOptions, mesh_body};
use catallax_numbers::{
    Decider, OperationWork, Outcome, Rational, Real, StrictSign, with_operation_budget,
};
use catallax_recipe::{Recipe, RecipeError, Role};
use catallax_shapes::{Point3, RPoint3, SplineSupport, Surface};
use catallax_topology::RationalPatchFace;
use serde_json::{Value, json};

fn q(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}

fn side(segment: &str) -> Value {
    json!({"step": "b", "role": {"side": {"segment": segment}}})
}

fn top() -> Value {
    json!({"step": "b", "role": "end"})
}

/// A 20 by 20 by 10 block on the origin and a G2 fillet on the given edges.
fn rounded(edges: &[&str], radius: &str, fullness: Option<&str>) -> Value {
    let edges: Vec<_> = edges
        .iter()
        .map(|segment| json!({"between": [top(), side(segment)]}))
        .collect();
    let mut round = json!({"id": "round", "op": "fillet_g2", "body": "b",
        "edges": edges, "radius": radius});
    if let Some(fullness) = fullness {
        round["fullness"] = json!(fullness);
    }
    json!({"format": "catallax-recipe/5", "name": "g2 fillet", "result": "round", "steps": [
        {"id": "b", "op": "block", "size": ["20", "20", "10"],
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        round]})
}

fn parse(doc: &Value) -> Result<Recipe, RecipeError> {
    Recipe::parse(&doc.to_string())
}

/// The application's 100M allowance, as the ordinary no-display build gives.
fn build(recipe: &Recipe) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
    with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    })
}

/// The exact body, its STEP bytes and the work of the build.
fn built(recipe: &Recipe) -> (Built, Vec<u8>, OperationWork) {
    let (outcome, work) = build(recipe);
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(checkpoint) = outcome.unwrap();
    let checkpoint = checkpoint.checkpoint().expect("an exact body").clone();
    let built = checkpoint.into_built();
    assert!(built.model.check(built.result).is_empty());
    let mut step = Vec::new();
    let (report, export) = with_operation_budget(100_000_000, || {
        catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            &mut Decider::default(),
            &mut step,
        )
    });
    assert!(!export.exhausted, "{export:?}");
    let report = report.unwrap();
    assert!(report.marks.is_empty(), "{:?}", report.marks);
    println!(
        "{}: build work {}, STEP export work {}, STEP {} bytes, sha256 {}",
        recipe.name,
        work.used,
        export.used,
        step.len(),
        sha256_hex(&step)
    );
    (built, step, work)
}

fn keep(name: &str, bytes: &[u8]) {
    if let Some(directory) = std::env::var_os("CATALLAX_G2_PROOF") {
        std::fs::write(std::path::Path::new(&directory).join(name), bytes).unwrap();
    }
}

/// SMLib's tangent length rule (`SmBSplineCurve::FairBlendCurveDerivatives`)
/// solved as SMLib solves it, from its quadratic, for contacts `s` from the
/// edge at a material angle `angle`. The construction uses the closed form;
/// this is the independent check that the two agree.
fn smlib_tangent(s: f64, angle: f64) -> f64 {
    // The edge station at the origin, the contacts along unit rays at `angle`.
    let p0 = [s, 0.0];
    let p1 = [s * angle.cos(), s * angle.sin()];
    let v0 = [-1.0, 0.0];
    let v1 = [-angle.cos(), -angle.sin()];
    let a = [p1[0] - p0[0], p1[1] - p0[1]];
    let b = [v1[0] - v0[0], v1[1] - v0[1]];
    let qa = b[0] * b[0] + b[1] * b[1] - 1.0;
    let qb = 2.0 * (a[0] * b[0] + a[1] * b[1]);
    let qc = a[0] * a[0] + a[1] * a[1];
    let roots = if qa.abs() < 1e-14 {
        vec![-qc / qb]
    } else {
        let d = (qb * qb - 4.0 * qa * qc).sqrt();
        vec![(-qb - d) / (2.0 * qa), (-qb + d) / (2.0 * qa)]
    };
    let t = roots
        .into_iter()
        .filter(|t| *t > 0.0)
        .fold(f64::INFINITY, f64::min);
    3.0 * t
}

/// The section's six controls in the plane across a right-angled edge, with
/// the edge station at the origin and the contacts at (-s, 0) and (0, -s).
fn section(s: f64, fullness: f64) -> [[f64; 2]; 6] {
    let step = smlib_tangent(s, std::f64::consts::FRAC_PI_2) * fullness / 5.0 / s;
    [
        [-s, 0.0],
        [-s * (1.0 - step), 0.0],
        [-s * (1.0 - 2.0 * step), 0.0],
        [0.0, -s * (1.0 - 2.0 * step)],
        [0.0, -s * (1.0 - step)],
        [0.0, -s],
    ]
}

/// The area between the section and its edge station. The two straight sides
/// run through the station, so only the curve adds to the area integral. Its
/// integrand has degree 9, which five-point Gauss-Legendre integrates exactly.
fn removed_area(s: f64, fullness: f64) -> f64 {
    let c = section(s, fullness);
    let binomial = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
    let point = |t: f64| {
        let mut p = [0.0; 2];
        for (j, control) in c.iter().enumerate() {
            let basis = binomial[j] * t.powi(j as i32) * (1.0 - t).powi(5 - j as i32);
            p[0] += basis * control[0];
            p[1] += basis * control[1];
        }
        p
    };
    let tangent = |t: f64| {
        let mut d = [0.0; 2];
        for j in 0..5 {
            let basis =
                [1.0, 4.0, 6.0, 4.0, 1.0][j] * t.powi(j as i32) * (1.0 - t).powi(4 - j as i32);
            d[0] += 5.0 * basis * (c[j + 1][0] - c[j][0]);
            d[1] += 5.0 * basis * (c[j + 1][1] - c[j][1]);
        }
        d
    };
    let nodes = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_08),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    ];
    let mut twice = 0.0;
    for (x, w) in nodes {
        let t = 0.5 * (x + 1.0);
        let (p, d) = (point(t), tangent(t));
        twice += 0.5 * w * (p[0] * d[1] - p[1] * d[0]);
    }
    (twice / 2.0).abs()
}

fn volume(built: &Built) -> (f64, f64) {
    let enclosure = catallax_measure::volume(
        &built.model,
        built.result,
        &Accuracy {
            relative: Rational::zero(),
            absolute: q("1e-7"),
        },
        &mut Decider::default(),
    )
    .unwrap();
    assert!(enclosure.marks.is_empty(), "{:?}", enclosure.marks);
    (
        enclosure.value.lo.to_f64_nearest(),
        enclosure.value.hi.to_f64_nearest(),
    )
}

fn assert_volume(built: &Built, expected: f64) {
    let (lo, hi) = volume(built);
    println!("volume [{lo}, {hi}] mm^3, expected {expected}");
    assert!(
        lo - 1e-9 <= expected && expected <= hi + 1e-9,
        "[{lo}, {hi}] misses {expected}"
    );
}

/// Exact point membership, at the application's 100M allowance.
fn classify(built: &Built, p: [&str; 3]) -> Containment {
    let mut model = built.model.clone();
    let point = RPoint3::new(q(p[0]), q(p[1]), q(p[2]));
    let (answer, work) = with_operation_budget(100_000_000, || {
        classify_point(&mut model, built.result, &point, &mut Decider::default())
    });
    println!("{p:?}: work {}", work.used);
    match answer {
        Outcome::Proven(found) => found,
        other => panic!("{p:?}: {other:?}"),
    }
}

/// Whether a point lies exactly on one of the block's planes.
type OnPlane<'a> = &'a dyn Fn(&Point3) -> bool;

fn exactly_zero(value: &Real) -> bool {
    matches!(Decider::default().sign(value), Outcome::ProvenCoincident(_))
}

fn positive(value: &Real) -> bool {
    matches!(
        Decider::default().sign(value),
        Outcome::Proven(StrictSign::Positive)
    )
}

#[test]
fn smlib_fairing_matches_the_closed_form_at_every_angle() {
    // The construction's step 6 w sin(a/2) / (5 (1 + 2 sin(a/2))) of the
    // contact distance is SMLib's quadratic root rule, a fifth of `3 t`.
    for degrees in [20.0f64, 45.0, 60.0, 90.0, 120.0, 150.0, 175.0] {
        let angle = degrees.to_radians();
        let sine = (angle / 2.0).sin();
        let closed = 6.0 * sine / (1.0 + 2.0 * sine);
        let smlib = smlib_tangent(1.0, angle);
        assert!(
            (closed - smlib).abs() <= 1e-12,
            "{degrees}: {closed} {smlib}"
        );
    }
}

#[test]
fn a_box_edge_builds_exactly_with_curvature_continuous_contact() {
    let recipe = parse(&rounded(&["x_max"], "2", None)).unwrap();
    let (built, step, work) = built(&recipe);
    assert!(work.used <= 20_000_000, "{work:?}");
    keep("g2-box.step", &step);
    let faces = built.model.faces_of_body(built.result);
    assert_eq!(faces.len(), 7);
    let blend = faces
        .iter()
        .copied()
        .find(|f| {
            matches!(
                built.model.geom().surface(built.model.face(*f).surface),
                Surface::BSpline(SplineSupport::RationalPatch(_))
            )
        })
        .expect("one blend face");
    assert!(
        built
            .model
            .face_origins(blend)
            .iter()
            .all(|o| o.step.as_str() == "round" && matches!(o.role, Role::Blend { .. }))
    );
    let checked = RationalPatchFace::of_face(&built.model, blend, &mut Decider::default())
        .unwrap()
        .expect("a checked four-row patch face");
    // G1 and G2 at both rails, on the exact controls. Each section starts on
    // one face and ends on the other. Its first three controls lie in the
    // first face's plane, so the first and second derivatives across that
    // rail lie in it: the blend is tangent to the plane there and its normal
    // curvature is zero, as the plane's is. The last three lie in the other
    // plane. The patch is an extrusion along y, so no other second
    // derivative remains.
    let carrier = checked.support().carrier();
    assert_eq!(carrier.degrees(), [5, 1]);
    let controls = carrier.controls();
    let on_top = |p: &Point3| exactly_zero(&(&p.z - &Real::from_i64(10)));
    let on_side = |p: &Point3| exactly_zero(&(&p.x - &Real::from_i64(20)));
    let top_first = on_top(&controls[0]);
    for station in 0..2 {
        let row = |j: usize| &controls[2 * j + station];
        let (first, last): (OnPlane, OnPlane) = if top_first {
            (&on_top, &on_side)
        } else {
            (&on_side, &on_top)
        };
        for j in 0..3 {
            assert!(first(row(j)), "control {j} leaves its rail's plane");
            assert!(
                last(row(5 - j)),
                "control {} leaves its rail's plane",
                5 - j
            );
        }
        // The section turns at the middle: its third control is short of the
        // edge on the first plane, its fourth on the second. No control
        // leaves the block.
        assert!(!last(row(2)) && !first(row(3)));
        for j in 0..6 {
            assert!(!positive(&(&row(j).z - &Real::from_i64(10))));
            assert!(!positive(&(&row(j).x - &Real::from_i64(20))));
        }
    }
    // The material between the section and the edge is gone along all 20 mm.
    assert_volume(&built, 4000.0 - 20.0 * removed_area(2.0, 1.0));
    // The section runs nearer the edge than the circular fillet of the same
    // radius, whose middle is 2 - sqrt(2) = 0.586 from the edge on each axis:
    // this point, 0.52 from the edge, is material only under the G2 section.
    // The removed side is probed in the OpenCASCADE check; an exact probe
    // there projects onto the band, which this first build leaves for later.
    assert_eq!(
        classify(&built, ["19.48", "10", "9.48"]),
        Containment::Inside
    );
    assert_eq!(classify(&built, ["19.6", "10", "11"]), Containment::Outside);
    assert_eq!(classify(&built, ["10", "10", "5"]), Containment::Inside);
    // Display: every face meshed, closed and consistently oriented.
    let options = MeshOptions {
        chord_tolerance: q("0.01"),
        ..Default::default()
    };
    let mesh = mesh_body(
        &built.model,
        built.result,
        &options,
        &mut Decider::default(),
    )
    .unwrap();
    assert!(mesh.marks.is_empty(), "{:?}", mesh.marks);
    let mut incidence = BTreeMap::<_, (usize, i32)>::new();
    for triangle in &mesh.value.triangles {
        let [a, b, c] = triangle.vertices;
        for (a, b) in [(a, b), (b, c), (c, a)] {
            let uses = incidence.entry((a.min(b), a.max(b))).or_default();
            uses.0 += 1;
            uses.1 += if a < b { 1 } else { -1 };
        }
    }
    assert!(
        incidence.values().all(|v| *v == (2, 0)),
        "open or misoriented display"
    );
    assert_eq!(mesh.value.faces.len(), 7);
    assert!(
        mesh.value
            .faces
            .iter()
            .all(|f| f.max_chord_error <= options.chord_tolerance)
    );
}

#[test]
fn a_g2_fillet_saves_reopens_and_edits() {
    let recipe = parse(&rounded(&["x_max"], "2", None)).unwrap();
    let (_, step, work) = built(&recipe);
    let reopened = Recipe::parse(&recipe.to_text()).unwrap();
    assert_eq!(reopened, recipe);
    let (_, again, again_work) = built(&reopened);
    assert_eq!(
        again, step,
        "a reopened recipe must write the same STEP bytes"
    );
    assert_eq!(again_work.used, work.used);
    // Edits: a larger ball, then a thinner section.
    let (larger, step, _) = built(&parse(&rounded(&["x_max"], "3", None)).unwrap());
    keep("g2-box-radius-3.step", &step);
    assert_volume(&larger, 4000.0 - 20.0 * removed_area(3.0, 1.0));
    let (thinner, step, _) = built(&parse(&rounded(&["x_max"], "3", Some("1/2"))).unwrap());
    keep("g2-box-thin.step", &step);
    assert_volume(&thinner, 4000.0 - 20.0 * removed_area(3.0, 0.5));
}

#[test]
fn separate_edges_each_get_their_band() {
    let (built, step, _) = built(&parse(&rounded(&["x_max", "x_min"], "2", Some("5/4"))).unwrap());
    keep("g2-two-edges.step", &step);
    assert_eq!(built.model.faces_of_body(built.result).len(), 8);
    assert_volume(&built, 4000.0 - 40.0 * removed_area(2.0, 1.25));
}

#[test]
fn unsupported_and_invalid_g2_fillets_refuse_by_name() {
    let refusal = |doc: &Value| {
        let (outcome, work) = build(&parse(doc).unwrap());
        assert!(!work.exhausted, "{work:?}");
        let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
            panic!("expected a geometric refusal");
        };
        refusal.code
    };
    // Two bands meeting at a corner need a junction this first build lacks.
    assert!(
        refusal(&rounded(&["x_max", "y_min"], "2", None)).starts_with("fillet.unsupported-corner")
    );
    // A band wider than the side face reaches the bottom face.
    assert!(refusal(&rounded(&["x_max"], "12", None)).starts_with("fillet.unsupported-overflow"));
    // A second round whose edge runs on tangentially into the first round's
    // end section has no face to cut its strip off there.
    let after = json!({"format": "catallax-recipe/5", "name": "after", "result": "round", "steps": [
        {"id": "b", "op": "block", "size": ["40", "30", "20"],
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        {"id": "front", "op": "fillet_g2", "body": "b", "radius": "3",
         "edges": [{"between": [top(), side("y_min")]}]},
        {"id": "round", "op": "fillet_g2", "body": "front", "radius": "3",
         "edges": [{"between": [top(), side("x_max")]}]}]});
    let (outcome, work) = build(&parse(&after).unwrap());
    assert_eq!(work.used, 8839, "{work:?}");
    let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
        panic!("expected a geometric refusal");
    };
    assert!(
        refusal
            .detail
            .contains("continues tangentially at (40.000, 3.000, 20.000)"),
        "{refusal:?}"
    );
    // Structural rules: format 5, a positive radius, fullness in (0, 5/4].
    let mut old = rounded(&["x_max"], "2", None);
    old["format"] = json!("catallax-recipe/4");
    assert!(
        parse(&old)
            .unwrap_err()
            .to_string()
            .contains("catallax-recipe/5")
    );
    assert!(parse(&rounded(&["x_max"], "0", None)).is_err());
    assert!(parse(&rounded(&["x_max"], "2", Some("3/2"))).is_err());
    assert!(parse(&rounded(&["x_max"], "2", Some("0"))).is_err());
}

/// The fitted outcome of a G2 fillet the exact builders refuse, and its one
/// blend face's carrier.
fn fitted(
    recipe: &Recipe,
) -> (
    std::sync::Arc<catallax_features::model_body::ModelBody>,
    usize,
) {
    let (outcome, work) = build(recipe);
    println!("{}: build work {work:?}", recipe.name);
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(result) = outcome.unwrap();
    assert!(
        result.checkpoint().is_none() && result.opened().is_none(),
        "a fitted body"
    );
    let blends: Vec<_> = result
        .admission()
        .unwrap()
        .definition()
        .faces
        .iter()
        .enumerate()
        .filter(|(_, face)| {
            result.face_origins()[&face.key]
                .iter()
                .any(|o| o.step.as_str() == "round" && matches!(o.role, Role::Blend { .. }))
        })
        .map(|(index, _)| index)
        .collect();
    let [blend] = blends[..] else {
        panic!("one blend face, found {}", blends.len());
    };
    (result, blend)
}

/// Points of a quintic Bezier section, densely, for distance checks.
fn quintic_points(controls: &[[f64; 2]; 6]) -> Vec<[f64; 2]> {
    let binomial = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
    (0..=4000)
        .map(|k| {
            let t = f64::from(k) / 4000.0;
            let mut p = [0.0; 2];
            for (j, control) in controls.iter().enumerate() {
                let basis = binomial[j] * t.powi(j as i32) * (1.0 - t).powi(5 - j as i32);
                p[0] += basis * control[0];
                p[1] += basis * control[1];
            }
            p
        })
        .collect()
}

/// The distance from `p` to the polyline through `points`.
fn distance_to(points: &[[f64; 2]], p: [f64; 2]) -> f64 {
    points
        .windows(2)
        .map(|pair| {
            let d = [pair[1][0] - pair[0][0], pair[1][1] - pair[0][1]];
            let to = [p[0] - pair[0][0], p[1] - pair[0][1]];
            let length = d[0] * d[0] + d[1] * d[1];
            let s = if length > 0.0 {
                ((to[0] * d[0] + to[1] * d[1]) / length).clamp(0.0, 1.0)
            } else {
                0.0
            };
            (to[0] - s * d[0]).hypot(to[1] - s * d[1])
        })
        .fold(f64::INFINITY, f64::min)
}

/// Samples of the blend face's carrier and of its boundary curves, in world
/// coordinates. The carrier's samples include its runs past the trims.
fn carrier_and_boundary(
    result: &catallax_features::model_body::ModelBody,
    blend: usize,
) -> (Vec<[f64; 3]>, Vec<Vec<[f64; 3]>>) {
    let face = &result.admission().unwrap().definition().faces[blend];
    let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = &face.surface else {
        panic!("the band is a fitted spline");
    };
    let mut dec = Decider::default();
    let mut carrier = Vec::new();
    for chart in atlas.charts() {
        let domain = chart.patch().domain();
        let at = |axis: usize, i: i64| {
            let share = Rational::from_ratio(i, 6).unwrap();
            &domain[axis][0] + &(&(&domain[axis][1] - &domain[axis][0]) * &share)
        };
        for i in 0..=6 {
            for j in 0..=6 {
                let uv = [at(0, i), at(1, j)].map(Real::from_rational);
                let p = chart.patch().point_at(&uv, &mut dec).unwrap();
                carrier.push(
                    [&p.x, &p.y, &p.z]
                        .map(|v| dec.enclose_at(v, 128).unwrap().mid().to_f64_nearest()),
                );
            }
        }
    }
    let definition = result.admission().unwrap().definition();
    let boundary = face
        .loops
        .iter()
        .flatten()
        .map(|trim| {
            let edge = &definition.edges[trim.edge];
            (0..=16)
                .map(|i| {
                    let share = Rational::from_ratio(i, 16).unwrap();
                    let t = &edge.parameters[0]
                        + &(&(&edge.parameters[1] - &edge.parameters[0]) * &share);
                    let catallax_shapes::Curve::BSpline(curve) = &edge.curve else {
                        panic!("band edge {} is not a fitted curve", edge.key);
                    };
                    curve
                        .evaluate_box([&t, &t], 128, &dec)
                        .unwrap()
                        .map(|v| v.mid().to_f64_nearest())
                })
                .collect()
        })
        .collect();
    (carrier, boundary)
}

/// SMLib's section from RECIPE.md section 4.5.3, from its two contacts, the
/// centre of the ball touching both and the second derivative at the second
/// contact: the Bezier controls in the section plane.
fn smlib_section(a: [f64; 2], b: [f64; 2], centre: [f64; 2], bend_at_b: [f64; 2]) -> [[f64; 2]; 6] {
    let unit = |v: [f64; 2]| {
        let l = v[0].hypot(v[1]);
        [v[0] / l, v[1] / l]
    };
    let dot = |u: [f64; 2], v: [f64; 2]| u[0] * v[0] + u[1] * v[1];
    let chord = [b[0] - a[0], b[1] - a[1]];
    let tangent = |foot: [f64; 2]| {
        let d = unit([foot[0] - centre[0], foot[1] - centre[1]]);
        let along = dot(chord, d);
        unit([chord[0] - along * d[0], chord[1] - along * d[1]])
    };
    let (ta, tb) = (tangent(a), tangent(b));
    // The smallest positive root of |a + t ta - (b - t tb)| = t.
    let gap = [a[0] - b[0], a[1] - b[1]];
    let sum = [ta[0] + tb[0], ta[1] + tb[1]];
    let (qa, qb, qc) = (dot(sum, sum) - 1.0, 2.0 * dot(gap, sum), dot(gap, gap));
    let root = (qb * qb - 4.0 * qa * qc).sqrt();
    let t = [(-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa)]
        .into_iter()
        .filter(|t| *t > 0.0)
        .fold(f64::INFINITY, f64::min);
    let m = 3.0 * t;
    let p1 = [a[0] + m / 5.0 * ta[0], a[1] + m / 5.0 * ta[1]];
    let p2 = [2.0 * p1[0] - a[0], 2.0 * p1[1] - a[1]];
    let p4 = [b[0] - m / 5.0 * tb[0], b[1] - m / 5.0 * tb[1]];
    let p3 = [
        2.0 * p4[0] - b[0] + m * m / 20.0 * bend_at_b[0],
        2.0 * p4[1] - b[1] + m * m / 20.0 * bend_at_b[1],
    ];
    [a, p1, p2, p3, p4, b]
}

#[test]
fn a_pipe_root_takes_the_pipe_curvature_at_its_contact() {
    // The agreed case cov-fillet-section-curvature-pipe-on-plate-r2: a pipe of
    // radius 10 along x, its axis at (y, z) = (20, 16), dips 4 into a 60 x 40
    // x 10 plate. The concave edge y = 28 is rounded G2 at 2. The section
    // leaves the plate straight, and the pipe with the pipe's own curvature:
    // its second derivative there is m^2 / 10 towards the axis.
    let recipe = parse(
        &json!({"format": "catallax-recipe/5", "name": "g2 pipe root", "result": "round", "steps": [
        {"id": "plate", "op": "block", "size": ["60", "40", "10"],
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        {"id": "pipe", "op": "cylinder", "radius": "10", "height": "60",
         "pose": {"rotation": ["1", "0", "1", "0"], "translation": ["0", "20", "16"]}},
        {"id": "joined", "op": "boolean", "kind": "union", "target": "plate", "tool": "pipe"},
        {"id": "round", "op": "fillet_g2", "body": "joined", "radius": "2", "edges": [
            {"between": [{"step": "plate", "role": "end"}, {"step": "pipe", "role": {"side": {"segment": "wall"}}}],
             "near": ["30", "28", "10"]}]}]}),
    )
    .unwrap();
    let (result, blend) = fitted(&recipe);
    // In a plane x = const, with (y, z): the ball of radius 2 touching the
    // plate's top and the pipe from outside.
    let g = 128f64.sqrt();
    let a = [20.0 + g, 10.0];
    let centre = [20.0 + g, 12.0];
    let b = [20.0 + 10.0 * g / 12.0, 26.0 - 160.0 / 12.0];
    let axis = [20.0 - b[0], 16.0 - b[1]];
    let length = axis[0].hypot(axis[1]);
    let bend = [axis[0] / length / 10.0, axis[1] / length / 10.0];
    let section = quintic_points(&smlib_section(a, b, centre, bend));
    let (carrier, boundary) = carrier_and_boundary(&result, blend);
    for p in carrier.iter().filter(|p| p[0] > 1e-6 && p[0] < 60.0 - 1e-6) {
        let gap = distance_to(&section, [p[1], p[2]]);
        assert!(gap <= 1e-6, "{p:?} is {gap} from the section");
    }
    // Two rails along x, and the end sections in the planes x = 0 and 60.
    let mut kinds: Vec<_> = boundary
        .iter()
        .map(|curve| {
            let on = |q: [f64; 2]| {
                curve
                    .iter()
                    .all(|p| (p[1] - q[0]).hypot(p[2] - q[1]) <= 1e-6)
            };
            if on(a) {
                "plate rail"
            } else if on(b) {
                "pipe rail"
            } else if curve.iter().all(|p| p[0].abs() <= 1e-6) {
                "start"
            } else if curve.iter().all(|p| (p[0] - 60.0).abs() <= 1e-6) {
                "end"
            } else {
                panic!("a band edge is no rail or end section: {curve:?}")
            }
        })
        .collect();
    kinds.sort_unstable();
    assert_eq!(kinds, ["end", "pipe rail", "plate rail", "start"]);
}

/// The fitted ring of a G2 fillet round a hole's rim or a boss's root: in
/// every meridian plane the section of the two faces' square corner, with
/// `local` taking a point to that plane's frame (the edge station at the
/// origin, the contacts at (-s, 0) on the top and (0, -s) on the wall).
fn assert_ring(recipe: &Recipe, s: f64, local: impl Fn(&[f64; 3]) -> [f64; 2]) {
    let (result, blend) = fitted(recipe);
    // The application writes the fitted body as STEP.
    let (step, export) = with_operation_budget(100_000_000, || {
        write_fitted(result.admission().unwrap(), None, &mut Decider::default())
    });
    assert!(!export.exhausted, "{export:?}");
    let step = step.unwrap();
    println!("{}: STEP export work {}", recipe.name, export.used);
    keep(
        &format!("{}.step", recipe.name.replace(' ', "-")),
        &step.bytes,
    );
    let section = quintic_points(&section(s, 1.0));
    let (carrier, boundary) = carrier_and_boundary(&result, blend);
    for p in &carrier {
        let gap = distance_to(&section, local(p));
        assert!(gap <= 1e-6, "{p:?} is {gap} from the section");
    }
    // Two closed rails, on the top and on the wall, and the band's seam,
    // one section, at each end of the strip.
    let mut kinds: Vec<_> = boundary
        .iter()
        .map(|curve| {
            let ends: Vec<_> = curve.iter().map(&local).collect();
            if ends
                .iter()
                .all(|q| (q[0] + s).abs() <= 1e-6 && q[1].abs() <= 1e-6)
            {
                "top"
            } else if ends
                .iter()
                .all(|q| q[0].abs() <= 1e-6 && (q[1] + s).abs() <= 1e-6)
            {
                "wall"
            } else if ends.iter().all(|q| distance_to(&section, *q) <= 1e-6) {
                "seam"
            } else {
                panic!("a band edge is no rail or section: {curve:?}")
            }
        })
        .collect();
    kinds.sort_unstable();
    assert_eq!(kinds, ["seam", "seam", "top", "wall"]);
}

#[test]
fn rings_take_the_curvature_section_in_every_meridian_plane() {
    // The agreed case every-hole-top-rim-r1-curvature: a 40 x 40 x 10 plate
    // with a through hole of radius 5 at (20, 20), its top rim rounded G2 at
    // 1. In each meridian plane the top and the wall are square to each
    // other, so the section is the right-angle section of the box edge.
    let hole = parse(
        &json!({"format": "catallax-recipe/5", "name": "g2 hole rim", "result": "round", "steps": [
        {"id": "plate", "op": "block", "size": ["40", "40", "10"],
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        {"id": "bore", "op": "cylinder", "radius": "5", "height": "12",
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["20", "20", "-1"]}},
        {"id": "holed", "op": "boolean", "kind": "subtract", "target": "plate", "tool": "bore"},
        {"id": "round", "op": "fillet_g2", "body": "holed", "radius": "1", "edges": [
            {"between": [{"step": "plate", "role": "end"}, {"step": "bore", "role": {"side": {"segment": "wall"}}}]}]}]}),
    )
    .unwrap();
    assert_ring(&hole, 1.0, |p| {
        [5.0 - (p[0] - 20.0).hypot(p[1] - 20.0), p[2] - 10.0]
    });
    // The agreed case cov-fillet-section-curvature-boss-root-r2: a boss of
    // radius 8 on a 60 x 40 x 10 plate, its root rounded G2 at 2. The edge
    // is concave: the band adds material.
    let boss = parse(
        &json!({"format": "catallax-recipe/5", "name": "g2 boss root", "result": "round", "steps": [
        {"id": "plate", "op": "block", "size": ["60", "40", "10"],
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        {"id": "boss", "op": "cylinder", "radius": "8", "height": "10",
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["30", "20", "10"]}},
        {"id": "joined", "op": "boolean", "kind": "union", "target": "plate", "tool": "boss"},
        {"id": "round", "op": "fillet_g2", "body": "joined", "radius": "2", "edges": [
            {"between": [{"step": "plate", "role": "end"}, {"step": "boss", "role": {"side": {"segment": "wall"}}}]}]}]}),
    )
    .unwrap();
    assert_ring(&boss, 2.0, |p| {
        [8.0 - (p[0] - 30.0).hypot(p[1] - 20.0), 10.0 - p[2]]
    });
}

#[test]
fn a_rods_two_rims_round_in_one_step() {
    // Edges "all" on a capped cylinder selects its two rims, two separate
    // closed rings; each gets its own band.
    let rod = parse(
        &json!({"format": "catallax-recipe/5", "name": "g2 rod rims", "result": "round", "steps": [
        {"id": "rod", "op": "cylinder", "radius": "5", "height": "10",
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        {"id": "round", "op": "fillet_g2", "body": "rod", "radius": "1", "edges": "all"}]}),
    )
    .unwrap();
    let (outcome, work) = build(&rod);
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(result) = outcome.unwrap();
    assert!(
        result.checkpoint().is_none() && result.opened().is_none(),
        "a fitted body"
    );
    let blends = result
        .admission()
        .unwrap()
        .definition()
        .faces
        .iter()
        .filter(|face| {
            result.face_origins()[&face.key]
                .iter()
                .any(|o| o.step.as_str() == "round" && matches!(o.role, Role::Blend { .. }))
        })
        .count();
    assert_eq!(blends, 2);
}

fn stepped_band(a: [&str; 2], b: [&str; 2]) -> Value {
    let pose = |z: &str| json!({"rotation":["1","0","0","0"],"translation":["0","0",z]});
    json!({"format":"catallax-recipe/5","name":"stepped rim","result":"round","steps":[
        {"id":"rod","op":"cylinder","radius":"10","height":"15","pose":pose("15")},
        {"id":"sk","op":"sketch","plane":pose("0"),"loops":[[
            {"kind":"arc","id":"rim","centre":["0","0"],"to":a,"turn":"ccw"},
            {"kind":"line","id":"flat","to":b}]]},
        {"id":"half","op":"extrude","profile":"sk","distance":"15"},
        {"id":"step","op":"boolean","kind":"union","target":"rod","tool":"half"},
        {"id":"round","op":"fillet_g2","body":"step","radius":"1","edges":[
            {"between":[{"step":"rod","role":"end"},{"step":"rod","role":{"side":{"segment":"wall"}}}]}]}]})
}

#[test]
fn a_ring_on_a_clear_stepped_band_keeps_its_walk_and_work() {
    // A complete cylinder sits on a half cylinder. With rod as the union's
    // target, the stepped rim starts at its upper end (z=15), clear of
    // the axial edge below it. The upper ring is at z=30.
    for (a, b, expected_work, builds) in [
        (["10", "0"], ["-10", "0"], 7_456_269, true),
        (["0", "-10"], ["0", "10"], 12_892_985, false),
    ] {
        let doc = stepped_band(a, b);
        let (outcome, work) = build(&parse(&doc).unwrap());
        assert_eq!(work.used, expected_work, "{a:?}");
        match (builds, outcome) {
            (true, Ok(EvaluationOutcome::Model(result))) => assert!(
                result
                    .admission()
                    .unwrap()
                    .definition()
                    .vertices
                    .iter()
                    .all(|v| !v.key.ends_with(":seam-vertex"))
            ),
            (false, Err(BuildError::Geometry { refusal, .. })) => {
                assert!(
                    refusal.code == "shapes.rational-atlas-unproven"
                        || refusal
                            .causes()
                            .iter()
                            .any(|cause| cause.code == "shapes.rational-atlas-unproven"),
                    "{refusal:?}"
                );
            }
            _ => panic!("unexpected clear-seam outcome for {a:?}"),
        }
    }
}

#[test]
fn an_unselected_rotated_ring_keeps_the_stepped_band_walk_first() {
    let work_at_rotation = |turn: &str| {
        let mut doc = stepped_band(["0", "-10"], ["0", "10"]);
        let steps = doc["steps"].as_array_mut().unwrap();
        let mut round = steps.pop().unwrap();
        round["body"] = json!("joined");
        steps.extend([
            json!({"id":"boss","op":"cylinder","radius":"4","height":"5",
                "pose":{"rotation":["1","0","0",turn],"translation":["0","0","30"]}}),
            json!({"id":"joined","op":"boolean","kind":"union","target":"step","tool":"boss"}),
            round,
        ]);
        let ((outcome, work), log) =
            catallax_numbers::with_operation_log(|| build(&parse(&doc).unwrap()));
        assert!(!work.exhausted, "{work:?}");
        let BuildError::Geometry { step, refusal } = outcome.unwrap_err() else {
            panic!("expected the off-start band to refuse");
        };
        assert_eq!(step.as_str(), "round", "{refusal:?}");
        assert!(
            refusal.code == "shapes.rational-atlas-unproven"
                || refusal
                    .causes()
                    .iter()
                    .any(|cause| cause.code == "shapes.rational-atlas-unproven"),
            "{refusal:?}"
        );
        let round = log
            .iter()
            .find(|entry| entry.id == "round" && entry.operation == "fillet_g2")
            .unwrap();
        round.work_after - round.work_before
    };
    let aligned = work_at_rotation("0");
    let rotated = work_at_rotation("0.414213562373095");
    assert!(
        rotated <= aligned,
        "rotated work {rotated}, aligned work {aligned}"
    );
}

/// The agreed case every-block-cylinder-crease-block-top-edge-r2-curvature:
/// a 40 x 10 x 15 block joined to a cylinder of radius 10 and height 30 on
/// the z axis, the block's end on the cylinder's diameter, so its sides
/// y = -5 and y = 5 meet the wall along two lines parallel to the axis.
fn block_into_cylinder() -> Value {
    json!({"format": "catallax-recipe/5", "name": "g2 block into cylinder", "result": "round", "steps": [
        {"id": "block", "op": "block", "size": ["40", "10", "15"],
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "-5", "0"]}},
        {"id": "rod", "op": "cylinder", "radius": "10", "height": "30",
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        {"id": "joined", "op": "boolean", "kind": "union", "target": "block", "tool": "rod"},
        {"id": "round", "op": "fillet_g2", "body": "joined", "radius": "2", "edges": [
            {"between": [{"step": "block", "role": "end"},
                         {"step": "block", "role": {"side": {"segment": "y_max"}}}]}]}]})
}

#[test]
fn a_block_edge_running_into_a_cylinder_wall_is_fitted() {
    // Every vertex of the wall's rim lies on a line the wall shares with a
    // side of the block, so a seam from the top ring down to any of them
    // runs along such a line or through its other end.
    let recipe = parse(&block_into_cylinder()).unwrap();
    let (result, blend) = fitted(&recipe);
    // The wall's seam ends at a vertex of its own in the middle of the rim's
    // long arc, at (-10, 0, 0).
    let cuts: Vec<_> = result
        .admission()
        .unwrap()
        .definition()
        .vertices
        .iter()
        .filter(|vertex| vertex.key.ends_with(":seam-vertex"))
        .map(|vertex| vertex.position.each_ref().map(Rational::to_f64_nearest))
        .collect();
    let [at] = cuts[..] else {
        panic!("one seam vertex, found {cuts:?}");
    };
    assert!(
        (at[0] + 10.0).abs() <= 1e-9 && at[1].abs() <= 1e-9 && at[2].abs() <= 1e-9,
        "{at:?}"
    );
    let (step, export) = with_operation_budget(100_000_000, || {
        write_fitted(result.admission().unwrap(), None, &mut Decider::default())
    });
    assert!(!export.exhausted, "{export:?}");
    println!("{}: STEP export work {}", recipe.name, export.used);
    keep("g2-block-into-cylinder.step", &step.unwrap().bytes);
    // The top z = 15 and the side y = 5 are square to each other, so the
    // band is the right-angle section along x, from the end face x = 40 to
    // the wall.
    let section = quintic_points(&section(2.0, 1.0));
    let (carrier, boundary) = carrier_and_boundary(&result, blend);
    for p in &carrier {
        let gap = distance_to(&section, [p[1] - 5.0, p[2] - 15.0]);
        assert!(gap <= 1e-6, "{p:?} is {gap} from the section");
    }
    let mut kinds: Vec<_> = boundary
        .iter()
        .map(|curve| {
            let on = |q: [f64; 2]| {
                curve
                    .iter()
                    .all(|p| (p[1] - q[0]).hypot(p[2] - q[1]) <= 1e-6)
            };
            if on([3.0, 15.0]) {
                "top rail"
            } else if on([5.0, 13.0]) {
                "side rail"
            } else if curve.iter().all(|p| (p[0] - 40.0).abs() <= 1e-6) {
                "end face"
            } else if curve
                .iter()
                .all(|p| (p[0].hypot(p[1]) - 10.0).abs() <= 1e-6)
            {
                "wall"
            } else {
                panic!("a band edge is no rail or end section: {curve:?}")
            }
        })
        .collect();
    kinds.sort_unstable();
    assert_eq!(kinds, ["end face", "side rail", "top rail", "wall"]);
}

/// The agreed case report-peg-front-curvature-round-r2: a bar 40 x 16 x 10
/// whose far end is a half disc of radius 8 about (40, 8), with a peg of
/// that radius about the same axis standing 10 high on its top. The bar's
/// front face y = 0 runs tangent into the peg's wall along x = 40.
fn peg() -> Value {
    json!({"format": "catallax-recipe/5", "name": "g2 peg front", "result": "round", "steps": [
        {"id": "outline", "op": "sketch",
         "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
         "loops": [[
            {"kind": "line", "id": "front", "to": ["40", "0"]},
            {"kind": "arc", "id": "nose", "centre": ["40", "8"], "to": ["40", "16"], "turn": "ccw"},
            {"kind": "line", "id": "back", "to": ["0", "16"]},
            {"kind": "line", "id": "left", "to": ["0", "0"]}]]},
        {"id": "bar", "op": "extrude", "profile": "outline", "distance": "10"},
        {"id": "peg", "op": "cylinder", "radius": "8", "height": "10",
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["40", "8", "10"]}},
        {"id": "joined", "op": "boolean", "kind": "union", "target": "bar", "tool": "peg"},
        {"id": "round", "op": "fillet_g2", "body": "joined", "radius": "2", "edges": [
            {"between": [{"step": "bar", "role": "end"},
                         {"step": "bar", "role": {"side": {"segment": "front"}}}]}]}]})
}

#[test]
fn a_variable_round_at_the_peg_keeps_the_tangent_end_refusal() {
    let mut doc = peg();
    let round = &mut doc["steps"][4];
    let edge = round["edges"][0].take();
    *round = json!({
        "id": "round", "op": "fillet_variable", "body": "joined",
        "edges": [{
            "edge": edge,
            "from": {"faces": [
                {"step": "bar", "role": "end"},
                {"step": "bar", "role": {"side": {"segment": "front"}}},
                {"step": "bar", "role": {"side": {"segment": "left"}}}
            ]},
            "radius": {"kind": "linear", "start": "2", "end": "3"}
        }]
    });
    let (outcome, work) = build(&parse(&doc).unwrap());
    assert!(!work.exhausted, "{work:?}");
    let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
        panic!("expected a geometric refusal");
    };
    assert!(
        refusal
            .detail
            .contains("continues tangentially at (40.000, 0.000, 10.000)"),
        "{refusal:?}"
    );
}

#[test]
fn a_bar_edge_running_tangent_into_a_peg_is_fitted() {
    // Every vertex of the peg wall's rim lies on one of the two lines where
    // the bar's sides run tangent into it, so its seam ends at a vertex of
    // its own on a rim arc. The front face is tangent to the wall at the
    // round's end, where no other edge continues the rounded one, so the wall
    // still cuts the strip off: the front rail touches it at (40, 0, 8).
    let recipe = parse(&peg()).unwrap();
    let (result, blend) = fitted(&recipe);
    let cuts = result
        .admission()
        .unwrap()
        .definition()
        .vertices
        .iter()
        .filter(|vertex| vertex.key.ends_with(":seam-vertex"))
        .count();
    assert_eq!(cuts, 1);
    let (step, export) = with_operation_budget(100_000_000, || {
        write_fitted(result.admission().unwrap(), None, &mut Decider::default())
    });
    assert!(!export.exhausted, "{export:?}");
    println!("{}: STEP export work {}", recipe.name, export.used);
    keep("g2-peg-front.step", &step.unwrap().bytes);
    // The top z = 10 and the front y = 0 are square to each other.
    let section = quintic_points(&section(2.0, 1.0));
    let (carrier, boundary) = carrier_and_boundary(&result, blend);
    for p in &carrier {
        let gap = distance_to(&section, [-p[1], p[2] - 10.0]);
        assert!(gap <= 1e-6, "{p:?} is {gap} from the section");
    }
    let on_wall = |p: &[f64; 3]| ((p[0] - 40.0).hypot(p[1] - 8.0) - 8.0).abs() <= 1e-6;
    let mut kinds: Vec<_> = boundary
        .iter()
        .map(|curve| {
            let on = |q: [f64; 2]| {
                curve
                    .iter()
                    .all(|p| (p[1] - q[0]).hypot(p[2] - q[1]) <= 1e-6)
            };
            if on([2.0, 10.0]) {
                "top rail"
            } else if on([0.0, 8.0]) {
                "front rail"
            } else if curve.iter().all(|p| p[0].abs() <= 1e-6) {
                "end face"
            } else if curve.iter().all(on_wall) {
                // From where the top rail meets the wall to where the front
                // rail touches it.
                let ends = [curve[0], curve[curve.len() - 1]];
                let reach = 40.0 - 28f64.sqrt();
                for want in [[reach, 2.0, 10.0], [40.0, 0.0, 8.0]] {
                    assert!(
                        ends.iter()
                            .any(|p| (0..3).all(|i| (p[i] - want[i]).abs() <= 1e-6)),
                        "the wall's cut ends at {ends:?}, not at {want:?}"
                    );
                }
                "wall"
            } else {
                panic!("a band edge is no rail or end section: {curve:?}")
            }
        })
        .collect();
    kinds.sort_unstable();
    assert_eq!(kinds, ["end face", "front rail", "top rail", "wall"]);
}

/// A box with one round on each of the three edges at its far top corner.
fn corner_rounds(size: [&str; 3], round: Value) -> Value {
    let side = |segment: &str| json!({"step": "b", "role": {"side": {"segment": segment}}});
    let mut round = round;
    round["id"] = json!("round");
    round["body"] = json!("b");
    round["edges"] = json!([
        {"between": [top(), side("x_max")]},
        {"between": [top(), side("y_max")]},
        {"between": [side("x_max"), side("y_max")]}]);
    json!({"format": "catallax-recipe/5", "name": "corner rounds", "result": "round", "steps": [
        {"id": "b", "op": "block", "size": size,
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        round]})
}

/// A fitted face's carrier at an `n` by `n` grid of its whole domain.
fn carrier_grid(face: &catallax_topology::numerical::NumericalFace, n: i64) -> Vec<[f64; 3]> {
    let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = &face.surface else {
        panic!("{} is a fitted spline", face.key);
    };
    let carrier = atlas.source();
    let domain = carrier.domain();
    let dec = Decider::default();
    let at = |axis: usize, i: i64| {
        domain[axis][0]
            + &(&(domain[axis][1] - domain[axis][0]) * &Rational::from_ratio(i, n).unwrap())
    };
    let mut points = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let (u, v) = (at(0, i), at(1, j));
            points.push(
                carrier
                    .evaluate_box([&u, &u], [&v, &v], 128, &dec)
                    .unwrap()
                    .map(|x| x.mid().to_f64_nearest()),
            );
        }
    }
    points
}

/// What a corner of three rounds is checked against: the box's far top
/// vertex, the rounds' radius, how far from the vertex each round is its own
/// section, and how far it keeps the corner's.
struct Corner {
    vertex: [f64; 3],
    radius: f64,
    own_from: f64,
    corner_to: f64,
    /// The fullness of the corner's section, and how far along each axis
    /// from the corner ball's centre, over the radius, the patch's middle
    /// lies: the patch's definition evaluated apart from the kernel.
    fullness: f64,
    middle: f64,
}

/// Builds the corner and checks its ten faces: each round against `own`, its
/// section's distance from the edge's line in local coordinates, past
/// `own_from`, and against the curvature-continuous section up to
/// `corner_to`; the patch's three edges against that section in the planes
/// the radius from the vertex; and the patch's middle.
fn assert_corner(recipe: &Recipe, step_name: &str, at: &Corner, own: &dyn Fn([f64; 2]) -> f64) {
    let (outcome, work) = build(recipe);
    println!("{}: build work {}", step_name, work.used);
    assert!(!work.exhausted, "{work:?}");
    let result = match outcome {
        Ok(EvaluationOutcome::Model(result)) if result.checkpoint().is_none() => result,
        Ok(_) => panic!("a curvature-continuous corner is fitted"),
        Err(error) => panic!("{error:?}"),
    };
    let definition = result.admission().unwrap().definition();
    let with_role = |wanted: &dyn Fn(&Role) -> bool| -> Vec<_> {
        definition
            .faces
            .iter()
            .filter(|face| {
                result.face_origins()[&face.key]
                    .iter()
                    .any(|o| o.step.as_str() == "round" && wanted(&o.role))
            })
            .collect()
    };
    assert_eq!(definition.faces.len(), 10);
    let blends = with_role(&|role| matches!(role, Role::Blend { .. }));
    let corners = with_role(&|role| matches!(role, Role::Corner { .. }));
    assert_eq!((blends.len(), corners.len()), (3, 1));
    let (step, export) = with_operation_budget(100_000_000, || {
        write_fitted(result.admission().unwrap(), None, &mut Decider::default())
    });
    assert!(!export.exhausted, "{export:?}");
    println!("{}: STEP export work {}", step_name, export.used);
    keep(&format!("{step_name}.step"), &step.unwrap().bytes);
    let smooth = quintic_points(&section(at.radius, at.fullness));
    for blend in &blends {
        let points = carrier_grid(blend, 24);
        // The strip runs along the axis its points spread most on.
        let spread = |axis: usize| {
            let values = points.iter().map(|p| p[axis]);
            values.clone().fold(f64::MIN, f64::max) - values.fold(f64::MAX, f64::min)
        };
        let along = (0..3)
            .max_by(|a, b| spread(*a).total_cmp(&spread(*b)))
            .unwrap();
        let (a, b) = ((along + 1) % 3, (along + 2) % 3);
        let (mut plain, mut beside) = (0, 0);
        for p in &points {
            let from = at.vertex[along] - p[along];
            let local = [p[a] - at.vertex[a], p[b] - at.vertex[b]];
            if from >= at.own_from {
                let gap = own(local);
                assert!(gap <= 1e-6, "{p:?} is {gap} from the round's own section");
                plain += 1;
            } else if from <= at.corner_to {
                let gap = distance_to(&smooth, local);
                assert!(gap <= 1e-6, "{p:?} is {gap} from the corner's section");
                beside += 1;
            }
        }
        assert!(plain > 100 && beside > 20, "{plain} {beside}");
    }
    // The patch's three edges are the strips' sections where the corner's
    // ball touches the faces, the radius from the vertex along each edge.
    let [corner] = corners[..] else {
        unreachable!()
    };
    let [boundary] = &corner.loops[..] else {
        panic!("the patch has one boundary");
    };
    assert_eq!(boundary.len(), 3);
    let mut planes = Vec::new();
    for trim in boundary {
        let edge = &definition.edges[trim.edge];
        let catallax_shapes::Curve::BSpline(curve) = &edge.curve else {
            panic!("patch edge {} is not a fitted curve", edge.key);
        };
        let points: Vec<[f64; 3]> = (0..=16)
            .map(|i| {
                let t = Rational::from_ratio(i, 16).unwrap();
                curve
                    .evaluate_box([&t, &t], 128, &Decider::default())
                    .unwrap()
                    .map(|v| v.mid().to_f64_nearest())
            })
            .collect();
        let along = (0..3)
            .find(|axis| {
                points
                    .iter()
                    .all(|p| (at.vertex[*axis] - p[*axis] - at.radius).abs() <= 1e-6)
            })
            .unwrap_or_else(|| panic!("a patch edge is in no station plane: {points:?}"));
        let (a, b) = ((along + 1) % 3, (along + 2) % 3);
        for p in &points {
            let gap = distance_to(&smooth, [p[a] - at.vertex[a], p[b] - at.vertex[b]]);
            assert!(gap <= 1e-6, "{p:?} is {gap} from the corner's section");
        }
        planes.push(along);
    }
    planes.sort_unstable();
    assert_eq!(planes, [0, 1, 2]);
    // The patch's middle, on the diagonal from the corner ball's centre. The
    // carrier is level there, so the nearest sample of a grid some 0.03
    // radius apart is the middle's to second order.
    let middle = at.vertex.map(|v| v - at.radius * (1.0 - at.middle));
    let nearest = carrier_grid(corner, 48)
        .into_iter()
        .map(|p| {
            (0..3)
                .map(|i| (p[i] - middle[i]).powi(2))
                .sum::<f64>()
                .sqrt()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(nearest <= 0.03 * at.radius, "{nearest}");
}

#[test]
fn three_g2_edges_at_a_box_corner_close_on_a_fitted_patch() {
    // Curvature-continuous rounds of radius 3 on the three edges of a box
    // 40 x 30 x 20 at (40, 30, 20). They keep their section up to the
    // patch, which starts where the corner's ball touches the faces.
    let recipe = parse(&corner_rounds(
        ["40", "30", "20"],
        json!({"op": "fillet_g2", "radius": "3"}),
    ))
    .unwrap();
    let section = quintic_points(&section(3.0, 1.0));
    assert_corner(
        &recipe,
        "g2-box-corner",
        &Corner {
            vertex: [40.0, 30.0, 20.0],
            radius: 3.0,
            own_from: 3.0,
            corner_to: 3.0,
            fullness: 1.0,
            middle: 0.690_852_946_480_32,
        },
        &|local| distance_to(&section, local),
    );
}

#[test]
fn rolling_rounds_at_a_box_corner_close_on_a_curvature_patch() {
    // The agreed case 9-fillet-corner-r5-curvature-default-setback: a box
    // 60 x 40 x 20, rolling-ball rounds of radius 5 on the three edges at
    // (60, 40, 20) and a curvature corner. Past the default setback, 7.5
    // from the vertex, each round is the ball's: its points lie 5 from the
    // line the ball's centre runs on. It keeps the corner's section about
    // a third of the way from the patch to the setback.
    let recipe = parse(&corner_rounds(
        ["60", "40", "20"],
        json!({"op": "fillet", "radius": "5", "corner": "curvature"}),
    ))
    .unwrap();
    assert_corner(
        &recipe,
        "rolling-corner-curvature",
        &Corner {
            vertex: [60.0, 40.0, 20.0],
            radius: 5.0,
            own_from: 7.5,
            corner_to: 5.5,
            fullness: 1.0,
            middle: 0.690_852_946_480_32,
        },
        &|local| ((local[0] + 5.0).hypot(local[1] + 5.0) - 5.0).abs(),
    );
}

fn exported_case(doc: Value, name: &str, patches: usize) -> Arc<ModelBody> {
    let recipe = parse(&doc).unwrap();
    let (outcome, work) = build(&recipe);
    println!(
        "{name}: build work {}, refunded {}",
        work.used, work.refunded
    );
    let EvaluationOutcome::Model(result) = outcome.unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(
        result.checkpoint().is_none() && result.opened().is_none(),
        "a fitted body"
    );
    assert!(!work.exhausted, "{work:?}");
    let origins = result.face_origins();
    let count = origins
        .values()
        .filter(|uses| uses.iter().any(|o| matches!(o.role, Role::Corner { .. })))
        .count();
    assert_eq!(count, patches, "{name}: corner origins");
    let (step, export) = with_operation_budget(100_000_000, || {
        write_fitted(result.admission().unwrap(), None, &mut Decider::default())
    });
    println!(
        "{name}: {} faces, STEP export work {}",
        result.admission().unwrap().definition().faces.len(),
        export.used
    );
    let step = step.unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(!export.exhausted, "{export:?}");
    keep(&format!("{name}.step"), &step.bytes);
    result
}

/// A bore or a tool against a body with one fitted corner. The result states
/// a tolerance, and the corner keeps its name.
fn bored_case(doc: &Value, name: &str) -> Arc<ModelBody> {
    let (outcome, work) = build(&parse(doc).unwrap());
    assert!(!work.exhausted, "{name}: {work:?}");
    let EvaluationOutcome::Model(result) = outcome.unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(result.opened().is_some(), "a file holds the body");
    assert_eq!(result.opened().unwrap().bodies().len(), 1, "{name}");
    let corners = result
        .face_origins()
        .values()
        .filter(|uses| uses.iter().any(|o| matches!(o.role, Role::Corner { .. })))
        .count();
    assert_eq!(corners, 1, "{name}: corner origins");
    keep(&format!("{name}.step"), result.step_bytes().unwrap());
    result
}

/// Holds a bored body to the body before it less its bore, along lines in any
/// direction through the bore and the body round it. The bore is 4 mm across
/// about the upright line through (20, 8), from 1 mm under the body to 11 mm
/// up. A bore of another depth, place or side differs along some line.
fn bored_as(plain: &ModelBody, bored: &ModelBody, name: &str) {
    use catallax_import::tolerant::edit::EditSolid;
    let dec = &mut Decider::default();
    let id = catallax_recipe::StepId::new("part").unwrap();
    let [plain, bored] = [plain, bored]
        .map(|body| EditSolid::of_opened(body.opened().unwrap(), &id, None, dec).unwrap());
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = |low: f64, high: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        low + (high - low) * (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let lines: Vec<[[f64; 3]; 2]> = (0..300)
        .map(|_| {
            let at = [
                20.0 + next(-5.0, 5.0),
                8.0 + next(-5.0, 5.0),
                next(-2.0, 12.0),
            ];
            let way = [next(-1.0, 1.0), next(-1.0, 1.0), next(-1.0, 1.0)];
            let long = way.iter().map(|x| x * x).sum::<f64>().sqrt();
            [at, way.map(|x| x / long)]
        })
        .collect();
    let [before, after] = [&plain, &bored].map(|body| body.spans_inside(&lines, dec).unwrap());
    let mut read = 0;
    for (k, [p, d]) in lines.iter().enumerate() {
        let (Some(before), Some(after)) = (&before[k], &after[k]) else {
            continue;
        };
        read += 1;
        // Clear of every boundary by a hundredth, where a side is certain.
        let ends = || before.iter().chain(after).flatten();
        for i in -150..=150 {
            let t = 0.1 * f64::from(i);
            let q: [f64; 3] = std::array::from_fn(|k| p[k] + t * d[k]);
            let in_bore = (2.0 - (q[0] - 20.0).hypot(q[1] - 8.0))
                .min(q[2] + 1.0)
                .min(11.0 - q[2]);
            if in_bore.abs() < 1e-2 || ends().any(|end| (end - t).abs() < 1e-2) {
                continue;
            }
            let inside = |spans: &[[f64; 2]]| spans.iter().any(|s| s[0] < t && t < s[1]);
            assert_eq!(
                inside(after),
                inside(before) && in_bore < 0.0,
                "{name}: at {q:?}"
            );
        }
    }
    assert!(10 * read >= 9 * lines.len(), "{name}: {read} lines read");
}

/// The rolling bar with its bore beside it, where the bore takes nothing off.
fn bar_beside_its_bore(name: &str) -> Arc<ModelBody> {
    let mut doc = bar_corner(true, false, true);
    doc["steps"][5]["pose"]["translation"][0] = json!("200");
    bored_case(&doc, name)
}

/// The origins of the faces a step made.
fn named(result: &ModelBody, step: &str) -> Vec<Vec<catallax_recipe::Origin>> {
    result
        .face_origins()
        .values()
        .filter(|uses| uses.iter().any(|origin| origin.step.as_str() == step))
        .cloned()
        .collect()
}

fn apex(five: bool) -> Value {
    // The third wedge clips one ridge into two. Its normal (3/5,4/5,1)
    // gives the same slope and hence the same inscribed ball.
    let wall =
        |step: &str, segment: &str| json!({"step": step, "role": {"side": {"segment": segment}}});
    let triangle = json!([[{"kind": "line", "id": "left", "to": ["-10", "0"]},
                           {"kind": "line", "id": "base", "to": ["10", "0"]},
                           {"kind": "line", "id": "right", "to": ["0", "10"]}]]);
    let mut apex = json!({"format": "catallax-recipe/5", "name": "apex", "result": "round", "steps": [
        {"id": "as", "op": "sketch", "loops": triangle.clone(),
         "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "10", "0"]}},
        {"id": "a", "op": "extrude", "profile": "as", "distance": "20"},
        {"id": "bs", "op": "sketch", "loops": triangle,
         "plane": {"rotation": ["1", "1", "1", "1"], "translation": ["-10", "0", "0"]}},
        {"id": "b", "op": "extrude", "profile": "bs", "distance": "20"},
        {"id": "j", "op": "boolean", "kind": "intersect", "target": "a", "tool": "b"},
        {"id": "round", "op": "fillet_g2", "body": "j", "radius": "1/2", "edges": [
            {"between": [wall("a", "right"), wall("b", "right")]},
            {"between": [wall("a", "left"), wall("b", "right")]},
            {"between": [wall("a", "right"), wall("b", "left")]},
            {"between": [wall("a", "left"), wall("b", "left")]}]}]});
    if five {
        let steps = apex["steps"].as_array_mut().unwrap();
        let mut round = steps.pop().unwrap();
        steps.extend([
            json!({"id":"cs","op":"sketch","loops":[[
                {"kind":"line","id":"base","to":["15","-5"]},
                {"kind":"line","id":"right","to":["-25","35"]},
                {"kind":"line","id":"left","to":["-25","-5"]}]],
                "plane":{"rotation":["2","2","1","1"],"translation":["-12","9","0"]}}),
            json!({"id":"c","op":"extrude","profile":"cs","distance":"30"}),
            json!({"id":"k","op":"boolean","kind":"intersect","target":"j","tool":"c"}),
        ]);
        round["body"] = json!("k");
        round["edges"][0] = json!({"between":[wall("a","right"),wall("c","right")]});
        round["edges"]
            .as_array_mut()
            .unwrap()
            .push(json!({"between":[wall("b","right"),wall("c","right")]}));
        steps.push(round);
    }
    apex
}

#[test]
fn four_edges_end_at_one_apex() {
    exported_case(apex(false), "g2-four", 1);
}

#[test]
fn five_edges_end_at_one_apex() {
    exported_case(apex(true), "g2-five", 1);
}

#[test]
fn a_strip_between_two_patches_has_two_shared_sections() {
    let mut two = corner_rounds(
        ["60", "40", "20"],
        json!({"op": "fillet_g2", "radius": "2"}),
    );
    two["steps"][1]["edges"].as_array_mut().unwrap().extend([
        json!({"between": [top(), side("y_min")]}),
        json!({"between": [side("x_max"), side("y_min")]}),
    ]);
    exported_case(two, "g2-two-corners", 2);
}

#[test]
fn disjoint_corner_patches_in_one_operation() {
    let mut doc = corner_rounds(["60", "40", "20"], json!({"op":"fillet_g2","radius":"2"}));
    let base = json!({"step":"b","role":"start"});
    doc["steps"][1]["edges"].as_array_mut().unwrap().extend([
        json!({"between":[base,side("x_min")]}),
        json!({"between":[base,side("y_min")]}),
        json!({"between":[side("x_min"),side("y_min")]}),
    ]);
    exported_case(doc, "g2-disjoint", 2);
}

#[test]
fn mixed_selections_only_promote_the_named_corner_verdicts() {
    let mut doc = corner_rounds(["60", "40", "20"], json!({"op":"fillet_g2","radius":"2"}));
    let steps = doc["steps"].as_array_mut().unwrap();
    let mut round = steps.pop().unwrap();
    steps.extend([
        json!({"id":"bore","op":"cylinder","radius":"5","height":"22",
               "pose":{"translation":["30","20","-1"],"rotation":["1","0","0","0"]}}),
        json!({"id":"holed","op":"boolean","kind":"subtract","target":"b","tool":"bore"}),
    ]);
    round["body"] = json!("holed");
    let wall = |s: &str| json!({"step":"b","role":{"side":{"segment":s}}});
    round["edges"].as_array_mut().unwrap().extend([
        json!({"between":[top(),wall("y_min")]}),
        json!({"between":[wall("x_min"),wall("y_min")]}),
    ]);
    steps.push(round);
    let check = |doc: &Value, code: &str, detail: &str| {
        let (outcome, work) = build(&parse(doc).unwrap());
        assert!(!work.exhausted);
        let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
            panic!("expected geometric refusal")
        };
        assert_eq!(refusal.code, code, "{refusal:?}");
        assert!(refusal.detail.contains(detail), "{refusal:?}");
    };
    check(
        &doc,
        "fillet.unsupported-g2-contact",
        "meet two at a vertex",
    );
    // Add the third edge at the second corner, and a separate closed rim.
    doc["steps"][3]["edges"].as_array_mut().unwrap().extend([
        json!({"between":[top(),wall("x_min")]}),
        json!({"between":[top(),{"step":"bore","role":{"side":{"segment":"wall"}}}]}),
    ]);
    check(
        &doc,
        "fillet.unsupported-g2-contact",
        "meet two at a vertex",
    );
}

fn stadium_front() -> Value {
    let mut stadium = peg();
    stadium["steps"][0]["loops"][0][3] =
        json!({"kind":"arc","id":"tail","centre":["0","8"],"to":["0","0"],"turn":"ccw"});
    stadium["steps"][4]["body"] = json!("bar");
    stadium["steps"].as_array_mut().unwrap().drain(2..4);
    stadium
}

#[test]
fn a_stadiums_tangent_continuation_is_refused_by_name() {
    let (result, work) = build(&parse(&stadium_front()).unwrap());
    let BuildError::Geometry { refusal, .. } = result.unwrap_err() else {
        panic!("expected tangent continuation refusal");
    };
    assert_eq!(refusal.code, "fillet.unsupported-g2-contact");
    assert!(
        refusal
            .causes()
            .iter()
            .any(|cause| cause.code == "fillet.unsupported-end"),
        "{refusal:?}"
    );
    assert!(!work.exhausted, "{work:?}");
}

#[test]
fn invalid_nonplanar_fans_still_refuse() {
    let side = |step: &str, segment: &str| json!({"step":step,"role":{"side":{"segment":segment}}});
    let end = |step: &str| json!({"step":step,"role":"end"});
    let between = |a: Value, b: Value| json!({"between":[a,b]});
    let check = |doc: Value| {
        let (result, work) = build(&parse(&doc).unwrap());
        assert!(!work.exhausted);
        let BuildError::Geometry { refusal, .. } = result.unwrap_err() else {
            panic!("expected corner refusal")
        };
        assert!(refusal.code.starts_with("fillet."), "{refusal:?}");
    };
    // Four top edges form a closed tangent chain, but each edge has two
    // distinct vertices. A selected upright shares one of their junctions.
    let mut stadium = stadium_front();
    let mut edges: Vec<_> = ["front", "nose", "back", "tail"]
        .iter()
        .map(|s| between(end("bar"), side("bar", s)))
        .collect();
    edges.push(between(side("bar", "front"), side("bar", "nose")));
    stadium["steps"][2]["edges"] = json!(edges);
    check(stadium);

    // At (sqrt(75),5,15) the cylinder and side plane also fail the ball's
    // contact proof for radius 8. That does not describe this corner.
    let mut clipped = block_into_cylinder();
    clipped["steps"][2]["kind"] = json!("intersect");
    clipped["steps"][3]["radius"] = json!("8");
    clipped["steps"][3]["edges"] = json!([
        between(end("block"), side("block", "y_max")),
        between(end("block"), side("rod", "wall")),
        between(side("rod", "wall"), side("block", "y_max")),
    ]);
    check(clipped.clone());
    clipped["steps"][3]["radius"] = json!("0.000000001");
    check(clipped);
}

#[test]
fn a_curvature_corner_still_needs_a_positive_ball_radius() {
    let doc = corner_rounds(
        ["10", "10", "10"],
        json!({"op":"fillet","radius":"0","corner":"curvature"}),
    );
    let (outcome, _) = build(&parse(&doc).unwrap());
    let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
        panic!("expected geometric refusal")
    };
    assert_eq!(refusal.code, "fillet.non-positive-radius", "{refusal:?}");
}

#[test]
fn an_algebraic_edge_shorter_than_the_setback_refuses_before_rounding() {
    let mut doc = block_into_cylinder();
    doc["steps"][0]["size"][0] = json!("15");
    let side = |s: &str| json!({"step":"block","role":{"side":{"segment":s}}});
    doc["steps"][3] = json!({"id":"round","op":"fillet","body":"joined","radius":"2",
        "corner":"curvature","setback":"6.339745962155613532362768292470638165285973731",
        "edges":[{"between":[{"step":"block","role":"end"},side("y_max")]},
                 {"between":[{"step":"block","role":"end"},side("x_max")]},
                 {"between":[side("x_max"),side("y_max")]}]});
    let (outcome, work) = build(&parse(&doc).unwrap());
    assert!(!work.exhausted);
    let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
        panic!("expected geometric refusal")
    };
    assert_eq!(refusal.code, "fillet.setback-too-long", "{refusal:?}");
}

#[test]
fn a_curvature_corner_of_rolling_rounds_needs_its_setback_past_the_radius() {
    // The agreed cases 9-fillet-corner-setback-2-not-past-r2-curvature and
    // 9-fillet-corner-setback-1-5-not-past-r2-curvature.
    let rounds = |setback: Option<&str>| {
        let mut round = json!({"op": "fillet", "radius": "2", "corner": "curvature"});
        if let Some(setback) = setback {
            round["setback"] = json!(setback);
        }
        corner_rounds(["60", "40", "20"], round)
    };
    for setback in ["2", "1.5"] {
        let (outcome, work) = build(&parse(&rounds(Some(setback))).unwrap());
        assert!(!work.exhausted, "{work:?}");
        let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
            panic!("expected a geometric refusal");
        };
        assert_eq!(refusal.code, "fillet.setback-too-short", "{refusal:?}");
        assert!(
            refusal.detail.contains(
                "the setback must be more than the radius (2 mm) at the corner (60.000, 40.000, 20.000)"
            ),
            "{refusal:?}"
        );
        // The refusal comes before any strip is walked.
        assert!(work.used < 100_000, "{work:?}");
    }
    // The box's upright edge is 20 mm long: a setback of 21 leaves its
    // round no room.
    let (outcome, work) = build(&parse(&rounds(Some("21"))).unwrap());
    let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
        panic!("expected a geometric refusal");
    };
    assert_eq!(refusal.code, "fillet.setback-too-long", "{refusal:?}");
    assert!(
        refusal
            .detail
            .contains("the setback (21 mm) from its corner does not fit an edge 20.000000 mm long"),
        "{refusal:?}"
    );
    assert!(work.used < 100_000, "{work:?}");
    // A setback names a curvature corner, and both need format 5.
    let mut plain = rounds(Some("3"));
    plain["steps"][1].as_object_mut().unwrap().remove("corner");
    assert!(parse(&plain).is_err());
    assert!(parse(&rounds(Some("0"))).is_err());
    let mut old = rounds(None);
    old["format"] = json!("catallax-recipe/4");
    assert!(
        parse(&old)
            .unwrap_err()
            .to_string()
            .contains("catallax-recipe/5")
    );
    // On one edge the option changes nothing: the exact round.
    let mut single = rounds(None);
    single["steps"][1]["edges"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    let (outcome, _) = build(&parse(&single).unwrap());
    assert!(matches!(
        outcome,
        Ok(EvaluationOutcome::Model(body)) if body.checkpoint().is_some()
    ));
}

/// The agreed case cov-fillet-g2-pocket-corner: a plate 60 x 40 x 10 less a
/// pocket 30 x 20 and 5 deep from (15, 10), and a G2 fillet of radius 2 on
/// the pocket's two floor edges and the upright edge at (15, 10).
fn pocket() -> Value {
    json!({"format": "catallax-recipe/5", "name": "g2 pocket corner", "result": "round", "steps": [
        {"id": "plate", "op": "block", "size": ["60", "40", "10"],
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
        {"id": "tool", "op": "block", "size": ["30", "20", "10"],
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["15", "10", "5"]}},
        {"id": "pocketed", "op": "boolean", "kind": "subtract", "target": "plate", "tool": "tool"},
        {"id": "round", "op": "fillet_g2", "body": "pocketed", "radius": "2", "edges": [
            {"between": [{"step": "tool", "role": "start"},
                         {"step": "tool", "role": {"side": {"segment": "x_min"}}}]},
            {"between": [{"step": "tool", "role": "start"},
                         {"step": "tool", "role": {"side": {"segment": "y_min"}}}]},
            {"between": [{"step": "tool", "role": {"side": {"segment": "x_min"}}},
                         {"step": "tool", "role": {"side": {"segment": "y_min"}}}]}]}]})
}

#[test]
fn a_pockets_inner_corner_closes_on_a_fitted_patch() {
    let recipe = parse(&pocket()).unwrap();
    let (outcome, work) = build(&recipe);
    println!("{}: build work {}", recipe.name, work.used);
    assert!(!work.exhausted, "{work:?}");
    let result = match outcome {
        Ok(EvaluationOutcome::Model(result)) if result.checkpoint().is_none() => result,
        Ok(_) => panic!("a curvature-continuous corner is fitted"),
        Err(error) => panic!("{error:?}"),
    };
    let definition = result.admission().unwrap().definition();
    // The plate's six faces, the pocket's five, three rounds and the patch.
    assert_eq!(definition.faces.len(), 15);
    let (step, export) = with_operation_budget(100_000_000, || {
        write_fitted(result.admission().unwrap(), None, &mut Decider::default())
    });
    assert!(!export.exhausted, "{export:?}");
    println!("{}: STEP export work {}", recipe.name, export.used);
    keep("g2-pocket-corner.step", &step.unwrap().bytes);
    // The patch fills the corner the three rounds leave at (15, 10, 5): it
    // lies in the cube of side 2 there, and its middle is the definition's,
    // on the diagonal from the corner ball's centre (17, 12, 7).
    let corner = definition
        .faces
        .iter()
        .find(|face| {
            result.face_origins()[&face.key]
                .iter()
                .any(|o| matches!(o.role, Role::Corner { .. }))
        })
        .expect("a corner patch");
    let vertex = [15.0, 10.0, 5.0];
    let middle = vertex.map(|v| v + 2.0 * (1.0 - 0.690_852_946_480_32));
    let nearest = carrier_grid(corner, 48)
        .into_iter()
        .map(|p| {
            (0..3)
                .map(|i| (p[i] - middle[i]).powi(2))
                .sum::<f64>()
                .sqrt()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(nearest <= 0.06, "{nearest}");
}

#[test]
fn a_bars_corner_beside_its_peg_closes_on_a_fitted_patch() {
    // The agreed case report-fillet-curvature-three-edges-at-bar-corner: the
    // three edges at the bar's top corner (0, 0, 10). The front edge's round
    // runs tangent into the peg's wall at its far end and into the corner's
    // patch at this one.
    let mut doc = peg();
    doc["name"] = json!("g2 bar corner");
    let side = |segment: &str| json!({"step": "bar", "role": {"side": {"segment": segment}}});
    let end = json!({"step": "bar", "role": "end"});
    doc["steps"][4]["edges"] = json!([
        {"between": [end, side("front")]},
        {"between": [end, side("left")]},
        {"between": [side("front"), side("left")]}]);
    let recipe = parse(&doc).unwrap();
    let (outcome, work) = build(&recipe);
    println!("{}: build work {}", recipe.name, work.used);
    assert!(!work.exhausted, "{work:?}");
    let result = match outcome {
        Ok(EvaluationOutcome::Model(result)) if result.checkpoint().is_none() => result,
        Ok(_) => panic!("a curvature-continuous corner is fitted"),
        Err(error) => panic!("{error:?}"),
    };
    let definition = result.admission().unwrap().definition();
    // Six planes and the wall, three rounds and the patch.
    assert_eq!(definition.faces.len(), 11);
    let (step, export) = with_operation_budget(100_000_000, || {
        write_fitted(result.admission().unwrap(), None, &mut Decider::default())
    });
    assert!(!export.exhausted, "{export:?}");
    println!("{}: STEP export work {}", recipe.name, export.used);
    keep("g2-bar-corner.step", &step.unwrap().bytes);
    // The patch's middle is the definition's, on the diagonal from the
    // corner ball's centre (2, 2, 8).
    let corner = definition
        .faces
        .iter()
        .find(|face| {
            result.face_origins()[&face.key]
                .iter()
                .any(|o| matches!(o.role, Role::Corner { .. }))
        })
        .expect("a corner patch");
    let middle = [
        2.0 * (1.0 - 0.690_852_946_480_32),
        2.0 * (1.0 - 0.690_852_946_480_32),
        10.0 - 2.0 * (1.0 - 0.690_852_946_480_32),
    ];
    let nearest = carrier_grid(corner, 48)
        .into_iter()
        .map(|p| {
            (0..3)
                .map(|i| (p[i] - middle[i]).powi(2))
                .sum::<f64>()
                .sqrt()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(nearest <= 0.06, "{nearest}");
}

#[test]
fn rolling_rounds_take_a_setback_just_past_their_radius() {
    // The agreed case every-box-corner-three-edges-r3-curvature-setback-3-5:
    // rounds of radius 3 on a box 40 x 30 x 20 pass into the corner within
    // half a millimetre.
    let recipe = parse(&corner_rounds(
        ["40", "30", "20"],
        json!({"op": "fillet", "radius": "3", "corner": "curvature", "setback": "3.5"}),
    ))
    .unwrap();
    assert_corner(
        &recipe,
        "rolling-corner-tight",
        &Corner {
            vertex: [40.0, 30.0, 20.0],
            radius: 3.0,
            own_from: 3.5,
            corner_to: 3.05,
            fullness: 1.0,
            middle: 0.690_852_946_480_32,
        },
        &|local| ((local[0] + 3.0).hypot(local[1] + 3.0) - 3.0).abs(),
    );
}

#[test]
fn oblique_corner() {
    // A prism on a triangle with a corner of 45 degrees: its top corner
    // there has two faces that are not square to each other.
    let side = |segment: &str| json!({"step": "prism", "role": {"side": {"segment": segment}}});
    let end = json!({"step": "prism", "role": "end"});
    let doc = json!({"format": "catallax-recipe/5", "name": "wedge corner", "result": "round", "steps": [
        {"id": "outline", "op": "sketch",
         "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
         "loops": [[
            {"kind": "line", "id": "base", "to": ["40", "0"]},
            {"kind": "line", "id": "rise", "to": ["40", "40"]},
            {"kind": "line", "id": "slope", "to": ["0", "0"]}]]},
        {"id": "prism", "op": "extrude", "profile": "outline", "distance": "20"},
        {"id": "round", "op": "fillet_g2", "body": "prism", "radius": "2", "edges": [
            {"between": [end, side("base")]},
            {"between": [end, side("slope")]},
            {"between": [side("base"), side("slope")]}]}]});
    exported_case(doc, "g2-oblique", 1);
}

#[test]
fn mixed_corner_at_a_pocket_lip() {
    let mut doc = pocket();
    for edge in &mut doc["steps"][3]["edges"].as_array_mut().unwrap()[..2] {
        edge["between"][0] = json!({"step":"plate","role":"end"});
    }
    exported_case(doc, "g2-mixed", 1);
}

#[test]
fn mixed_corner_at_a_boss_foot() {
    let mut doc = pocket();
    doc["steps"][0]["pose"]["translation"][2] = json!("10");
    doc["steps"][1]["size"][2] = json!("5");
    doc["steps"][2]["kind"] = json!("union");
    for edge in &mut doc["steps"][3]["edges"].as_array_mut().unwrap()[..2] {
        edge["between"][0] = json!({"step":"plate","role":"start"});
    }
    let (outcome, work) = build(&parse(&doc).unwrap());
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(result) = outcome.unwrap();
    assert!(
        result.checkpoint().is_none() && result.opened().is_none(),
        "a fitted body"
    );
    let definition = result.admission().unwrap().definition();
    let patch = definition
        .faces
        .iter()
        .find(|face| {
            result.face_origins()[&face.key]
                .iter()
                .any(|o| matches!(o.role, Role::Corner { .. }))
        })
        .expect("a mixed patch at the foot of the boss");
    assert_eq!(patch.loops.len(), 1);
    assert_eq!(patch.loops[0].len(), 4);
    for trim in &patch.loops[0] {
        let others: Vec<_> = definition
            .faces
            .iter()
            .filter(|face| face.key != patch.key)
            .flat_map(|face| face.loops.iter().flatten())
            .filter(|other| other.edge == trim.edge)
            .collect();
        let [other] = others.as_slice() else {
            panic!("each patch edge is shared with one other face");
        };
        assert_ne!(trim.sense, other.sense);
    }
}

#[test]
fn corner_on_a_cylinder() {
    let mut doc = block_into_cylinder();
    doc["steps"][2]["kind"] = json!("intersect");
    let wall = json!({"step":"rod","role":{"side":{"segment":"wall"}}});
    let side = json!({"step":"block","role":{"side":{"segment":"y_max"}}});
    let end = json!({"step":"block","role":"end"});
    doc["steps"][3]["edges"] = json!([
        {"between":[end,side]}, {"between":[end,wall]}, {"between":[side,wall]}]);
    exported_case(doc, "g2-cylinder-corner", 1);
}

#[test]
fn a_rod_rim_over_a_stepped_band() {
    let mut doc = block_into_cylinder();
    doc["steps"][3]["edges"] = json!([{"between":[{"step":"rod","role":"end"},
        {"step":"rod","role":{"side":{"segment":"wall"}}}]}]);
    exported_case(doc, "g2-rod-rim", 0);
}

fn bar_corner(rolling: bool, residue: bool, cut: bool) -> Value {
    let mut doc = peg();
    if residue {
        // The left side is off square by 5e-10 radians, not exactly normal.
        doc["steps"][0]["loops"][0][2]["to"][0] = json!("0.000000008");
    }
    let side = |segment: &str| json!({"step":"bar","role":{"side":{"segment":segment}}});
    let end = json!({"step":"bar","role":"end"});
    let round = &mut doc["steps"][4];
    round["edges"] = json!([{"between":[end,side("front")]},
        {"between":[end,side("left")]},{"between":[side("front"),side("left")]}]);
    if rolling {
        round["op"] = json!("fillet");
        round["corner"] = json!("curvature");
    }
    if cut {
        doc["steps"].as_array_mut().unwrap().extend([
            json!({"id":"bore","op":"cylinder","radius":"2","height":"12",
                   "pose":{"rotation":["1","0","0","0"],"translation":["20","8","-1"]}}),
            json!({"id":"drilled","op":"boolean","kind":"subtract","target":"round","tool":"bore"}),
        ]);
        doc["result"] = json!("drilled");
    }
    doc
}

#[test]
fn rolling_bar_at_a_tangent_wall() {
    exported_case(bar_corner(true, false, false), "rolling-bar", 1);

    // A tool beside the body takes nothing off it.
    let beside = bar_beside_its_bore("rolling-bar-miss");
    assert!(named(&beside, "bore").is_empty());
}

#[test]
fn rolling_bar_cut_outside_the_setback() {
    let bored = bored_case(&bar_corner(true, false, true), "rolling-bar-cut");
    assert_eq!(named(&bored, "bore").len(), 1);
    // What the bore took off, and nothing else, against the body it missed.
    let beside = bar_beside_its_bore("rolling-bar-beside");
    bored_as(&beside, &bored, "rolling-bar-cut");
}

/// SolidDraft cuts a sketched circle as an extrusion. It takes off the same
/// bore as the stock cylinder, whichever way it runs, and the bore's wall
/// carries the extrusion's segment.
#[test]
fn an_extruded_circle_bores_the_rolling_bar_as_its_cylinder_does() {
    let beside = bar_beside_its_bore("rolling-bar-unbored");
    for (z, distance, name) in [
        ("-1", "12", "rolling-bar-extruded-up"),
        ("11", "-12", "rolling-bar-extruded-down"),
    ] {
        let mut doc = bar_corner(true, false, true);
        let steps = doc["steps"].as_array_mut().unwrap();
        let drilled = steps.pop().unwrap();
        assert_eq!(steps.pop().unwrap()["op"], "cylinder");
        steps.extend([
            json!({"id":"circle","op":"sketch",
               "plane":{"rotation":["1","0","0","0"],"translation":["0","0",z]},
               "loops":[[{"kind":"circle","id":"rim","centre":["20","8"],"radius":"2"}]]}),
            json!({"id":"bore","op":"extrude","profile":"circle","distance":distance}),
            drilled,
        ]);
        let bored = bored_case(&doc, name);
        bored_as(&beside, &bored, name);
        let walls = named(&bored, "bore");
        assert_eq!(
            walls,
            [[catallax_recipe::Origin {
                step: catallax_recipe::StepId::new("bore").unwrap(),
                role: Role::Side {
                    segment: catallax_recipe::ElementId::new("rim").unwrap(),
                    path: None,
                },
            }]],
            "{distance}"
        );
    }
}

#[test]
fn a_box_with_a_rounded_corner_takes_a_bore() {
    let mut doc = corner_rounds(
        ["40", "30", "20"],
        json!({"op":"fillet", "radius":"3", "corner":"curvature", "setback":"3.5"}),
    );
    let target = doc["result"].clone();
    doc["steps"].as_array_mut().unwrap().extend([
        json!({"id":"bore","op":"cylinder","radius":"2","height":"22",
               "pose":{"rotation":["1","0","0","0"],"translation":["20","15","-1"]}}),
        json!({"id":"drilled","op":"boolean","kind":"subtract","target":target,"tool":"bore"}),
    ]);
    doc["result"] = json!("drilled");
    let bored = bored_case(&doc, "rolling-box-cut");
    assert_eq!(named(&bored, "bore").len(), 1);
}

#[test]
fn scalar_tangent_end_refuses_on_a_strip_without_a_corner_run() {
    let mut doc = bar_corner(true, false, false);
    let outline = doc["steps"][0]["loops"][0].as_array_mut().unwrap();
    outline[2]["to"] = json!(["20", "16"]);
    outline.insert(3, json!({"kind":"line","id":"rear","to":["0","15"]}));
    doc["steps"][4]["edges"]
        .as_array_mut()
        .unwrap()
        .push(json!({"between":[
            {"step":"bar","role":"end"},
            {"step":"bar","role":{"side":{"segment":"back"}}}
        ]}));
    let (outcome, work) = build(&parse(&doc).unwrap());
    assert!(!work.exhausted, "{work:?}");
    let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
        panic!("expected the unrelated tangent strip to refuse");
    };
    assert!(
        refusal
            .detail
            .contains("tangentially at (40.000, 16.000, 10.000)"),
        "{refusal:?}"
    );
}

#[test]
fn square_within_solver_residue() {
    let result = exported_case(bar_corner(false, true, false), "g2-residue", 1);
    let corner = result
        .admission()
        .unwrap()
        .definition()
        .faces
        .iter()
        .find(|face| {
            result.face_origins()[&face.key]
                .iter()
                .any(|origin| matches!(origin.role, Role::Corner { .. }))
        })
        .unwrap();
    let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = &corner.surface else {
        panic!("expected a fitted corner carrier");
    };
    let carrier = atlas.source();
    let [[u0, u1], [v0, v1]] = carrier.domain();
    let dec = Decider::default();
    let point = |u: &Rational, v: &Rational| {
        carrier
            .evaluate_box([u, u], [v, v], 128, &dec)
            .unwrap()
            .map(|coordinate| coordinate.mid().to_f64_nearest())
    };
    let project = |[x, y, z]: [f64; 3]| [x + z, y + z];
    let difference = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
    let determinant = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let origin = project(point(u0, v0));
    let across = difference(project(point(u1, v0)), origin);
    let up = difference(project(point(u0, v1)), origin);
    let area = determinant(across, up);
    let recipe_patch_points = [
        [0.618_294_107, 0.618_294_107, 9.381_705_893],
        [0.493_813_297, 0.693_813_297, 9.306_186_703],
        [0.404_199_538, 0.844_199_538, 9.295_800_462],
    ];
    for expected in recipe_patch_points {
        let offset = difference(project(expected), origin);
        let u_share = Rational::from_f64_exact(determinant(offset, up) / area).unwrap();
        let v_share = Rational::from_f64_exact(determinant(across, offset) / area).unwrap();
        let u = u0 + &((u1 - u0) * u_share);
        let v = v0 + &((v1 - v0) * v_share);
        let actual = point(&u, &v);
        let error = (0..3)
            .map(|i| (actual[i] - expected[i]).powi(2))
            .sum::<f64>()
            .sqrt();
        assert!(
            error <= 5e-6,
            "{actual:?} is {error:e} mm from {expected:?}"
        );
    }

    let mut oblique = bar_corner(true, false, false);
    oblique["steps"][0]["loops"][0][2]["to"][0] = json!("0.000000024");
    oblique["steps"].as_array_mut().unwrap().drain(2..4);
    oblique["steps"][2]["body"] = json!("bar");
    let (outcome, work) = build(&parse(&oblique).unwrap());
    let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
        panic!("expected an oblique corner refusal");
    };
    assert_eq!(refusal.code, "fillet.unsupported-corner", "{refusal:?}");
    assert!(
        refusal
            .detail
            .contains("three plane faces square to each other"),
        "{refusal:?}"
    );
    assert!(work.used < 100_000, "{work:?}");
}

#[test]
fn scalar_corner_with_solver_residue() {
    exported_case(bar_corner(true, true, false), "rolling-residue", 1);
}

#[test]
fn scalar_corner_with_solver_residue_cut_outside_the_setback() {
    bored_case(&bar_corner(true, true, true), "rolling-residue-cut");
}

#[test]
fn residue_bar_cut_outside_the_setback() {
    bored_case(&bar_corner(false, true, true), "g2-residue-cut");
}

#[test]
fn corner_fit_modes_keep_the_requested_radius() {
    // The 8 mm transition fits the two long edges, but not the 5 mm one.
    let mut doc = corner_rounds(
        ["60", "40", "5"],
        json!({"op":"fillet","radius":"2","corner":"curvature","setback":"8"}),
    );
    let (outcome, _) = build(&parse(&doc).unwrap());
    assert!(
        matches!(outcome,Err(BuildError::Geometry{refusal,..}) if refusal.code=="fillet.setback-too-long")
    );
    for fit in ["reduce", "taper"] {
        doc["steps"][1]["fit"] = json!(fit);
        exported_case(doc.clone(), &format!("rolling-{fit}"), 1);
    }
}
