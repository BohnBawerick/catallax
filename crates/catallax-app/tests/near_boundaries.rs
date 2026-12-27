//! Faces whose border lines come close to each other or to a straight run.
//!
//! A display accuracy is a wish. Where two lines of one face pass nearer to
//! each other than it, the mesher samples both more finely there. Each mesh is
//! judged by its volume and by the side its flat facets face, which use nothing
//! of the mesher's own.

use catallax_features::Built;
use catallax_mesh::{Mesh, MeshOptions, mesh_body};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::Surface;
use catallax_topology::Sense;
use serde_json::{Value, json};

/// The inner ring of a ball bearing with a bore of 50, as SolidDraft sends it.
const RING: &str = r#"{"format":"catallax-recipe/6","name":"SolidDraft","steps":[{"id":"op_1","op":"sketch","plane":{"rotation":["-1","-1","0","0"],"translation":["0","0","0"]},"loops":[[{"kind":"line","id":"l0s0","to":["31.428125","0"]},{"kind":"line","id":"l0s1","to":["31.428125","5.115990216789077"]},{"kind":"arc","id":"l0s2","centre":["35.233125","10"],"to":["31.428125","14.884009783210923"],"turn":"cw"},{"kind":"line","id":"l0s3","to":["31.428125","20"]},{"kind":"line","id":"l0s4","to":["26.1","20"]},{"kind":"arc","id":"l0s5","centre":["26.1","18.9"],"to":["25","18.9"],"turn":"ccw"},{"kind":"line","id":"l0s6","to":["25","1.1"]},{"kind":"arc","id":"l0s7","centre":["26.1","1.1"],"to":["26.1","0"],"turn":"ccw"}]]},{"id":"op_3","op":"revolve","profile":"op_1","axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"360"}],"result":"op_3"}"#;

type P = [f64; 2];

fn line(from: P, to: P) -> Value {
    json!({"type":"line","from":from,"to":to})
}
fn arc(center: P, from: P, to: P) -> Value {
    json!({"type":"arc","center":center,"from":from,"to":to,"clockwise":false})
}
fn bezier(c: [P; 4]) -> Value {
    json!({"type":"bezier","from":c[0],"controls":[c[1],c[2]],"to":c[3]})
}
fn circle(center: P, radius: f64) -> Vec<Value> {
    vec![json!({"type":"circle","center":center,"radius":radius})]
}
fn profile(id: &str, outer: Vec<Value>, holes: Vec<Vec<Value>>) -> Value {
    json!({"id":id,"op":"profile","plane":"XY","loops":{"outer":outer,"holes":holes}})
}
fn slab(outer: Vec<Value>, hole: Vec<Value>) -> Vec<Value> {
    vec![
        profile("p", outer, vec![hole]),
        json!({"id":"part","op":"extrude","profile":"p","distance":5.0}),
    ]
}
/// A body turned about Y, with round tools along Z applied to it in turn.
fn turned(outer: Vec<Value>, tools: &[(&str, P, f64)]) -> Vec<Value> {
    let mut steps = vec![
        profile("p", outer, vec![]),
        json!({"id":"b0","op":"revolve","profile":"p","axis_origin":[0,0,0],
               "axis_direction":[0,1,0],"angle_deg":360.0}),
    ];
    for (i, (kind, center, radius)) in tools.iter().enumerate() {
        let last = i + 1 == tools.len();
        let id = if last {
            "part".into()
        } else {
            format!("b{}", i + 1)
        };
        steps.extend([
            profile(&format!("t{i}"), circle(*center, *radius), vec![]),
            json!({"id":format!("x{i}"),"op":"extrude","profile":format!("t{i}"),"distance":30.0}),
            json!({"id":id,"op":"boolean","kind":kind,"target":format!("b{i}"),"tool":format!("x{i}")}),
        ]);
    }
    steps
}
fn recipe(steps: Vec<Value>) -> Recipe {
    let source =
        json!({"format":"soliddraft-recipe/1","name":"part","steps":steps,"result":"part"});
    catallax_app::soliddraft::convert(&source.to_string())
        .unwrap()
        .recipe
}

fn options(chord: &str, degrees: Option<i64>) -> MeshOptions {
    MeshOptions {
        chord_tolerance: Rational::parse(chord).unwrap(),
        angular_deviation: degrees
            .map(|n| Rational::from_ratio(314_159_265 * n, 18_000_000_000).unwrap()),
        ..MeshOptions::default()
    }
}

fn draw(name: &str, built: &Built, options: &MeshOptions) -> Mesh {
    let (mesh, work) = with_operation_budget(20_000_000, || {
        mesh_body(&built.model, built.result, options, &mut Decider::default())
    });
    mesh.unwrap_or_else(|refusal| panic!("{name} at {options:?}: {refusal:?}, {work:?}"))
        .value
}

fn exact_volume(built: &Built) -> f64 {
    let (mass, _) = with_operation_budget(20_000_000, || {
        catallax_measure::mass_properties(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    mass.unwrap().value.volume.lo.to_f64_nearest()
}

/// The volume over a disc under a height, summed over rings and sectors.
fn column([x, y]: P, radius: f64, height: impl Fn(P) -> f64) -> f64 {
    let (rings, sectors) = (400, 720);
    let mut sum = 0.0;
    for i in 0..rings {
        let r = radius * (f64::from(i) + 0.5) / f64::from(rings);
        for j in 0..sectors {
            let (sin, cos) = (std::f64::consts::TAU * f64::from(j) / f64::from(sectors)).sin_cos();
            sum += r * height([x + r * cos, y + r * sin]);
        }
    }
    sum * radius / f64::from(rings) * std::f64::consts::TAU / f64::from(sectors)
}

/// The mesh is closed already when it is returned. A facet laid outside its
/// face, or twice, shows as volume or as a flat facet turned inward.
fn judge(name: &str, built: &Built, mesh: &Mesh, exact: f64) {
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let (mut volume, mut reach) = (0.0, 0.0);
    for report in &mesh.faces {
        let face = built.model.face(report.face);
        let outward = match built.model.geom().surface(face.surface) {
            Surface::Plane(plane) => {
                let sign = if face.sense == Sense::Same { 1.0 } else { -1.0 };
                let n = &plane.normal;
                Some([&n.x, &n.y, &n.z].map(|x| sign * x.to_f64()))
            }
            _ => None,
        };
        for triangle in &mesh.triangles[report.triangles.clone()] {
            let [p, q, r] = triangle.vertices.map(|v| mesh.positions[v]);
            let n = cross(
                std::array::from_fn(|i| q[i] - p[i]),
                std::array::from_fn(|i| r[i] - p[i]),
            );
            let twice = dot(n, n).sqrt();
            volume += dot(p, cross(q, r)) / 6.0;
            reach += twice / 2.0 * report.max_chord_error.to_f64_nearest();
            let inward = outward.is_some_and(|m| dot(n, m) < -1e-9 * twice.max(1e-9));
            assert!(
                !inward,
                "{name}: a facet of face {} faces in",
                report.face.index()
            );
        }
    }
    assert!(
        (volume - exact).abs() <= reach + 1e-3,
        "{name}: volume {volume}, not {exact}"
    );
}

/// The circle where the groove ends comes out as heights that differ by one
/// rounding or as equal ones, by the last digits of its height.
#[test]
fn a_ring_draws_whatever_the_last_digits_of_its_groove() {
    for last in ["923", "902", "916", "948", "924"] {
        let shift: i64 = last.parse::<i64>().unwrap() - 923;
        let centre =
            Rational::from_i64(10) + Rational::parse(&format!("{}e-16", 5 * shift)).unwrap();
        let mut source: Value = serde_json::from_str(RING).unwrap();
        let groove = &mut source["steps"][0]["loops"][0][2];
        groove["to"][1] = json!(format!("14.884009783210{last}"));
        groove["centre"][1] = json!(centre.to_string());
        let recipe = Recipe::parse(&source.to_string()).unwrap();
        let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
        let exact = exact_volume(&built);
        // The default, then the levels the application asks for.
        for options in [
            options("0.01", None),
            options("0.02277", Some(15)),
            options("0.36446", Some(15)),
        ] {
            judge(last, &built, &draw(last, &built, &options), exact);
        }
    }
}

#[test]
fn faces_draw_when_their_lines_nearly_touch() {
    let bar = |tools: &[(&str, P, f64)]| {
        let outline = [[0.0, 0.0], [20.0, 0.0], [20.0, 40.0], [0.0, 40.0]];
        turned(
            (0..4)
                .map(|i| line(outline[i], outline[(i + 1) % 4]))
                .collect(),
            tools,
        )
    };
    let ball = |tools: &[(&str, P, f64)]| {
        turned(
            vec![
                arc([0.0, 20.0], [0.0, 0.0], [0.0, 40.0]),
                line([0.0, 40.0], [0.0, 0.0]),
            ],
            tools,
        )
    };
    for g in [0.03, 0.0001] {
        let far = 50.0 - g - 0.01;
        let (sin, cos) = 0.37f64.sin_cos();
        let on_bar = |[x, _]: P| (400.0 - x * x).sqrt();
        let on_ball = |[x, y]: P| (400.0 - x * x - (y - 20.0) * (y - 20.0)).sqrt();
        // Volumes of parts cut by two curved surfaces are summed here.
        let cases = [
            (
                "ring between two circles",
                slab(circle([0.0; 2], 20.0), circle([0.5, 0.0], 19.5 - g)),
                None,
            ),
            // The hole lies between a coarse chord of the outline and its arc.
            (
                "small hole at the edge",
                slab(circle([0.0; 2], 50.0), circle([far * cos, far * sin], 0.01)),
                None,
            ),
            (
                "two splines",
                slab(
                    vec![
                        line([0.0, 0.0], [40.0, 0.0]),
                        line([40.0, 0.0], [40.0, 20.0]),
                        bezier([[40.0, 20.0], [27.0, 0.0], [13.0, 45.0], [0.0, 20.0]]),
                        line([0.0, 20.0], [0.0, 0.0]),
                    ],
                    vec![
                        bezier([
                            [1.0, 20.0 - g],
                            [13.0, 43.0 - g],
                            [27.0, -1.0 - g],
                            [38.0, 17.0 - g],
                        ]),
                        line([38.0, 17.0 - g], [38.0, 1.0]),
                        line([38.0, 1.0], [1.0, 1.0]),
                        line([1.0, 1.0], [1.0, 20.0 - g]),
                    ],
                ),
                None,
            ),
            (
                "hole by a cylinder's rim",
                bar(&[("subtract", [0.0, 37.0 - g], 3.0)]),
                Some(16_000.0 * std::f64::consts::PI - column([0.0, 37.0 - g], 3.0, on_bar)),
            ),
            (
                "ring on a cylinder",
                bar(&[
                    ("intersect", [0.0, 20.0], 10.0 + g),
                    ("subtract", [0.5, 20.0], 9.5),
                ]),
                Some(column([0.0, 20.0], 10.0 + g, on_bar) - column([0.5, 20.0], 9.5, on_bar)),
            ),
            (
                "ring on a ball",
                ball(&[
                    ("intersect", [0.0, 20.0], 10.0 + g),
                    ("subtract", [0.3, 20.4], 9.5),
                ]),
                Some(column([0.0, 20.0], 10.0 + g, on_ball) - column([0.3, 20.4], 9.5, on_ball)),
            ),
        ];
        for (name, steps, known) in cases {
            let recipe = recipe(steps);
            let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
            let exact = known.unwrap_or_else(|| exact_volume(&built));
            for options in [
                options("1", None),
                options("0.364", Some(15)),
                options("0.03", Some(15)),
            ] {
                judge(name, &built, &draw(name, &built, &options), exact);
            }
        }
    }
}
