//! Faces whose border lines come close to each other or to a straight run.
//!
//! A display accuracy is a wish. Where two lines of one face pass nearer to
//! each other than it, the mesher samples both more finely there. Each mesh is
//! judged by its volume and by the side its flat facets face. The allowance for
//! the volume comes from the accuracy asked for, not from what the mesher says.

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
/// An arc over the line from `a` to `b` of the x axis, back from `b`.
fn over(a: f64, b: f64, radius: f64) -> Value {
    let half = (b - a) / 2.0;
    let below = -(radius * radius - half * half).sqrt();
    arc([a + half, below], [b, 0.0], [a, 0.0])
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
fn prism(outer: Vec<Value>) -> Vec<Value> {
    vec![
        profile("p", outer, vec![]),
        json!({"id":"part","op":"extrude","profile":"p","distance":5.0}),
    ]
}
fn slab(outer: Vec<Value>, hole: Vec<Value>) -> Vec<Value> {
    vec![
        profile("p", outer, vec![hole]),
        json!({"id":"part","op":"extrude","profile":"p","distance":5.0}),
    ]
}
/// A body turned about Y, with round tools along Z applied to it in turn.
fn turned(outer: Vec<Value>, tools: &[(&str, P, f64)]) -> Vec<Value> {
    let tools: Vec<_> = (tools.iter())
        .map(|&(kind, center, radius)| (kind, circle(center, radius)))
        .collect();
    cut(outer, &tools)
}
/// The same with tools of any outline.
fn cut(outer: Vec<Value>, tools: &[(&str, Vec<Value>)]) -> Vec<Value> {
    let mut steps = vec![
        profile("p", outer, vec![]),
        json!({"id":"b0","op":"revolve","profile":"p","axis_origin":[0,0,0],
               "axis_direction":[0,1,0],"angle_deg":360.0}),
    ];
    for (i, (kind, outline)) in tools.iter().enumerate() {
        let last = i + 1 == tools.len();
        let id = if last {
            "part".into()
        } else {
            format!("b{}", i + 1)
        };
        steps.extend([
            profile(&format!("t{i}"), outline.clone(), vec![]),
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
fn judge(name: &str, built: &Built, options: &MeshOptions, exact: f64) -> Mesh {
    let mesh = draw(name, built, options);
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let (mut volume, mut area) = (0.0, 0.0);
    for report in &mesh.faces {
        assert!(
            report.max_chord_error <= options.chord_tolerance,
            "{name}: face {} misses the accuracy",
            report.face.index()
        );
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
            area += twice / 2.0;
            let inward = outward.is_some_and(|m| dot(n, m) < -1e-9 * twice.max(1e-9));
            assert!(
                !inward,
                "{name}: a facet of face {} faces in",
                report.face.index()
            );
        }
    }
    let reach = area * options.chord_tolerance.to_f64_nearest();
    assert!(
        (volume - exact).abs() <= reach + 1e-3,
        "{name}: volume {volume}, not {exact}"
    );
    mesh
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
            judge(last, &built, &options, exact);
        }
    }
}

fn bar() -> Vec<Value> {
    let outline = [[0.0, 0.0], [20.0, 0.0], [20.0, 40.0], [0.0, 40.0]];
    (0..4)
        .map(|i| line(outline[i], outline[(i + 1) % 4]))
        .collect()
}
fn ball() -> Vec<Value> {
    vec![
        arc([0.0, 20.0], [0.0, 0.0], [0.0, 40.0]),
        line([0.0, 40.0], [0.0, 0.0]),
    ]
}
/// How high the bar and the ball stand over a point of XY.
fn on_bar([x, _]: P) -> f64 {
    (400.0 - x * x).sqrt()
}
fn on_ball([x, y]: P) -> f64 {
    (400.0 - x * x - (y - 20.0) * (y - 20.0)).max(0.0).sqrt()
}
const BAR: f64 = 16_000.0 * std::f64::consts::PI;
const BALL: f64 = 32_000.0 / 3.0 * std::f64::consts::PI;

#[test]
fn faces_draw_when_their_lines_nearly_touch() {
    for g in [0.03, 0.0001] {
        let far = 50.0 - g - 0.01;
        let (sin, cos) = 0.37f64.sin_cos();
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
                turned(bar(), &[("subtract", [0.0, 37.0 - g], 3.0)]),
                Some(BAR - column([0.0, 37.0 - g], 3.0, on_bar)),
            ),
            (
                "ring on a cylinder",
                turned(
                    bar(),
                    &[
                        ("intersect", [0.0, 20.0], 10.0 + g),
                        ("subtract", [0.5, 20.0], 9.5),
                    ],
                ),
                Some(column([0.0, 20.0], 10.0 + g, on_bar) - column([0.5, 20.0], 9.5, on_bar)),
            ),
            (
                "ring on a ball",
                turned(
                    ball(),
                    &[
                        ("intersect", [0.0, 20.0], 10.0 + g),
                        ("subtract", [0.3, 20.4], 9.5),
                    ],
                ),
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
                judge(name, &built, &options, exact);
            }
        }
    }
}

/// A line and a shallow arc with the same two ends, or two such arcs, are one
/// and the same chord until one of them is split.
#[test]
fn faces_draw_between_lines_with_the_same_ends() {
    let flat = |a: f64, b: f64| line([a, 0.0], [b, 0.0]);
    let square = |a: f64, b: f64| {
        let corners = [[a, a], [b, a], [b, b], [a, b]];
        (0..4)
            .map(|i| line(corners[i], corners[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let x: f64 = 10.0 - 0.005;
    let y = (100.0 - x * x).sqrt();
    let level = 100.0 - (10_000.0_f64 - 2.25).sqrt();
    let lens = vec![
        arc([0.0, 100.0], [-1.5, level], [1.5, level]),
        arc([0.0, 2.0 * level - 100.0], [1.5, level], [-1.5, level]),
    ];
    let sliver = |radius: f64| vec![flat(-1.5, 1.5), over(-1.5, 1.5, radius)];
    // Tools of the same shape leave a hole between two such lines on a curved
    // side. The hole on the ball may not take the ball's place.
    let slot = |width: f64, radius: f64| {
        let half = width / 2.0;
        let below = 20.0 - (radius * radius - half * half).sqrt();
        vec![
            line([-half, 20.0], [half, 20.0]),
            arc([0.0, below], [half, 20.0], [-half, 20.0]),
        ]
    };
    // Two thirds of the width times the rise of the arc, half the body deep.
    let gone = |width: f64, radius: f64| 20.0 * 2.0 / 3.0 * width.powi(3) / (8.0 * radius);
    let cases = [
        ("line and arc of 50", prism(sliver(50.0)), None),
        ("line and arc of 1000", prism(sliver(1000.0)), None),
        ("two arcs", prism(lens), None),
        (
            "sliver as a hole",
            slab(square(-10.0, 10.0), sliver(1000.0)),
            None,
        ),
        (
            "flat on a shaft",
            prism(vec![
                line([x, -y], [x, y]),
                arc([0.0, 0.0], [x, y], [x, -y]),
            ]),
            None,
        ),
        (
            "slot in a bar",
            cut(bar(), &[("subtract", slot(3.0, 100.0))]),
            Some(BAR - gone(3.0, 100.0)),
        ),
        (
            "slot in a ball",
            cut(ball(), &[("subtract", slot(0.5, 8.0))]),
            Some(BALL - gone(0.5, 8.0)),
        ),
    ];
    for (name, steps, known) in cases {
        let built = catallax_features::evaluate(&recipe(steps), &mut Decider::default()).unwrap();
        let exact = known.unwrap_or_else(|| exact_volume(&built));
        for options in [
            options("1", None),
            options("0.364", Some(15)),
            options("0.01", None),
        ] {
            judge(name, &built, &options, exact);
        }
    }
}

/// A pole of a ball lies inside the face, close to its border. The chart ends
/// there, and the face does not.
#[test]
fn faces_draw_when_a_border_passes_close_to_a_pole() {
    for (center, radius) in [
        ([0.0, 20.0], 19.999),
        ([0.0, 20.0], 19.9),
        ([0.0, 33.995], 6.0),
        ([5.001, 40.0], 5.0),
    ] {
        let steps = turned(ball(), &[("subtract", center, radius)]);
        let built = catallax_features::evaluate(&recipe(steps), &mut Decider::default()).unwrap();
        let exact = BALL - column(center, radius, on_ball);
        for options in [
            options("1", None),
            options("0.36446", Some(15)),
            options("0.02277", Some(15)),
            options("0.05", Some(5)),
        ] {
            judge("ball", &built, &options, exact);
        }
    }
}

/// A hole far smaller than the accuracy still goes all round, and a long one
/// takes no more facets than its ends and its turn ask for.
#[test]
fn tiny_long_holes_draw() {
    let center = [3.0, 20.0];
    for radius in [0.05, 0.001] {
        for (outline, whole, height) in [
            (bar(), BAR, on_bar as fn(P) -> f64),
            (ball(), BALL, on_ball),
        ] {
            let steps = turned(outline, &[("subtract", center, radius)]);
            let built =
                catallax_features::evaluate(&recipe(steps), &mut Decider::default()).unwrap();
            let exact = whole - column(center, radius, height);
            let hole = (built.model.faces_of_body(built.result).into_iter())
                .find(|&face| {
                    let surface = built.model.geom().surface(built.model.face(face).surface);
                    matches!(surface, Surface::Cylinder(c) if c.radius_sq.to_f64() < 1.0)
                })
                .unwrap();
            for options in [
                options("1", None),
                options("0.36446", Some(15)),
                options("0.05", Some(5)),
            ] {
                let mesh = judge("tiny hole", &built, &options, exact);
                let report = mesh.faces.iter().find(|report| report.face == hole);
                assert!(report.unwrap().triangles.len() < 20_000);
            }
        }
    }
}
