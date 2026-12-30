//! Ordinary lattices and gyroids print at the accuracy the form offers, within the work
//! one export may use, and hold the right volume at the right size.
use catallax_field::lattice_stage::{GyroidSpec, LatticeSpec, Output, Settings, Stage};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{GyroidKind, LatticeCell, Number, Pose, Recipe};

type V = [f64; 3];

/// One application export's work limit.
const WORK: u64 = 20_000_000;

fn pose(at: [&str; 3]) -> String {
    let [x, y, z] = at;
    format!(r#"{{"rotation":["1","0","0","0"],"translation":["{x}","{y}","{z}"]}}"#)
}
fn part(step: &str) -> Recipe {
    Recipe::parse(&format!(
        r#"{{"format":"catallax-recipe/3","name":"part","steps":[{step}],"result":"b"}}"#
    ))
    .unwrap()
}
fn block(size: [&str; 3], at: [&str; 3]) -> Recipe {
    let [x, y, z] = size;
    part(&format!(
        r#"{{"id":"b","op":"block","size":["{x}","{y}","{z}"],"pose":{}}}"#,
        pose(at)
    ))
}
/// Radius 5 and height 10 on the origin.
fn round() -> Recipe {
    part(&format!(
        r#"{{"id":"b","op":"cylinder","radius":"5","height":"10","pose":{}}}"#,
        pose(["0"; 3])
    ))
}
fn settings() -> Settings {
    Settings {
        accuracy: Rational::parse("0.1").unwrap(),
        minimum_detail: Rational::parse("0.5").unwrap(),
        max_cells: 2_000_000,
        max_vertices: 1_000_000,
    }
}
fn frame() -> Pose {
    serde_json::from_str(&pose(["0"; 3])).unwrap()
}
fn constant(value: &str) -> catallax_recipe::Grade {
    serde_json::from_str(&format!(r#"{{"constant":"{value}"}}"#)).unwrap()
}
/// Beams of radius 1 in cells of 5.
fn lattice(body: &Recipe, cell: LatticeCell) -> Output {
    let spec = LatticeSpec {
        cell,
        size: Number::parse("5").unwrap(),
        frame: frame(),
        radius: constant("1"),
    };
    let (output, work) = with_operation_budget(WORK, || {
        let mut dec = Decider::default();
        Stage::new(body, spec, settings(), &mut dec)?.export(&mut dec)
    });
    assert!(!work.exhausted);
    output.unwrap()
}
/// Period 5 at level zero, which halves space.
fn gyroid(body: &Recipe) -> Output {
    let spec = GyroidSpec {
        period: Number::parse("5").unwrap(),
        level: constant("0"),
        kind: GyroidKind::Network,
        frame: frame(),
    };
    let (output, work) = with_operation_budget(WORK, || {
        let mut dec = Decider::default();
        Stage::new(body, spec, settings(), &mut dec)?.export(&mut dec)
    });
    assert!(!work.exhausted);
    output.unwrap()
}

fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: V, b: V) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn cross(a: V, b: V) -> V {
    std::array::from_fn(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
}
fn facets(output: &Output) -> Vec<[V; 3]> {
    let mesh = output.mesh();
    mesh.triangles
        .iter()
        .map(|t| t.map(|v| mesh.positions[v].map(f64::from)))
        .collect()
}
fn check(name: &str, output: &Output, volume: f64, size: [[f64; 2]; 3]) {
    let verdict = output.verdict();
    assert!(verdict.closed && verdict.connected && verdict.non_self_intersecting);
    assert!(verdict.max_deviation <= Rational::parse("0.1").unwrap());
    let facets = facets(output);
    let found = facets
        .iter()
        .map(|[a, b, c]| dot(*a, cross(*b, *c)) / 6.0)
        .sum::<f64>();
    assert!(
        (found - volume).abs() < 0.01 * volume,
        "{name}: {found} for {volume}"
    );
    for (i, [low, high]) in size.into_iter().enumerate() {
        let on = facets.iter().flatten().map(|p| p[i]);
        let least = on.clone().fold(f64::INFINITY, f64::min);
        let most = on.fold(f64::NEG_INFINITY, f64::max);
        assert!(
            (least - low).abs() < 0.01 && (most - high).abs() < 0.01,
            "{name}: {least} to {most} on axis {i}"
        );
    }
}

/// Three round beams of radius `r` that meet at a point overlap by `8√2 r³` more than
/// once, so that a cubic cell of edge `a` holds `3πr²a - 8√2 r³`. A gyroid at level zero
/// and its complement are the same shape. The other volumes are means over four million
/// evenly spread points of the definition.
#[test]
fn ordinary_lattices_and_gyroids_print_at_a_tenth() {
    let cubic = 3.0 * std::f64::consts::PI * 5.0 - 8.0 * 2.0f64.sqrt();
    let whole = block(["10"; 3], ["0"; 3]);
    let ten = [[0.0, 10.0]; 3];
    check(
        "cubic",
        &lattice(&whole, LatticeCell::Cubic),
        8.0 * cubic,
        ten,
    );
    check(
        "centred",
        &lattice(&whole, LatticeCell::BodyCentred),
        557.08,
        ten,
    );
    check("gyroid", &gyroid(&whole), 500.0, ten);
}

#[test]
fn a_body_that_does_not_follow_the_cells_prints_at_a_tenth() {
    let uneven = block(["9.1", "10", "7.4"], ["-4.7", "-5", "-3.3"]);
    check(
        "uneven",
        &lattice(&uneven, LatticeCell::Cubic),
        138.53,
        [[-4.7, 4.4], [-5.0, 5.0], [-3.3, 4.1]],
    );
}

/// The skin cuts the outer beams 0.95 from their axes, which leaves caps 0.05 thick.
#[test]
fn a_body_that_keeps_only_thin_caps_of_its_outer_beams_prints_at_a_tenth() {
    let capped = block(["9.05"; 3], ["0"; 3]);
    check(
        "capped",
        &lattice(&capped, LatticeCell::Cubic),
        154.8,
        [[0.0, 9.05]; 3],
    );
}

#[test]
fn a_print_is_the_same_in_every_run() {
    let [first, second] = [0, 1].map(|_| lattice(&round(), LatticeCell::Cubic));
    assert_eq!(first.mesh().positions, second.mesh().positions);
    assert_eq!(first.mesh().triangles, second.mesh().triangles);
}

#[test]
fn a_round_body_prints_at_a_tenth_with_its_rim() {
    let size = [[-5.0, 5.0], [-5.0, 5.0], [0.0, 10.0]];
    let output = lattice(&round(), LatticeCell::Cubic);
    check("round", &output, 197.64, size);
    let half = std::f64::consts::PI * 125.0;
    check("round gyroid", &gyroid(&round()), half, size);

    // Points of the true surface, on beams and on the wall, each near a facet.
    let facets = facets(&output);
    let beams = |p: V| {
        let away = p.map(|x| x - 5.0 * (x / 5.0).round());
        (0..3)
            .map(|i| away[(i + 1) % 3].hypot(away[(i + 2) % 3]) - 1.0)
            .fold(f64::INFINITY, f64::min)
    };
    let mut points = Vec::new();
    for i in 0..60 {
        let turn = f64::from(i) * 0.61;
        for k in 0..20 {
            let along = -5.0 + 0.513 * f64::from(k);
            let p = [along, turn.cos(), 5.0 + turn.sin()];
            if p[0].hypot(p[1]) < 5.0 && beams(p) > -1e-9 {
                points.push(p);
            }
            let p = [5.0 * turn.cos(), 5.0 * turn.sin(), 5.0 + along];
            if beams(p) < 0.0 {
                points.push(p);
            }
        }
    }
    assert!(points.len() > 300);
    for p in points {
        let near = facets
            .iter()
            .filter(|t| (0..3).all(|i| t.iter().any(|v| (v[i] - p[i]).abs() < 1.0)))
            .map(|&t| distance(p, t))
            .fold(f64::INFINITY, f64::min);
        assert!(near <= 0.1, "{p:?} is {near} from the mesh");
    }
}

/// The distance from a point to a triangle.
fn distance(p: V, [a, b, c]: [V; 3]) -> f64 {
    let normal = cross(sub(b, a), sub(c, a));
    let size = dot(normal, normal);
    let within = [(a, b), (b, c), (c, a)]
        .into_iter()
        .all(|(s, e)| dot(cross(sub(e, s), sub(p, s)), normal) >= 0.0);
    if within && size > 0.0 {
        return dot(sub(p, a), normal).abs() / size.sqrt();
    }
    [(a, b), (b, c), (c, a)]
        .into_iter()
        .map(|(s, e)| {
            let edge = sub(e, s);
            let share = (dot(sub(p, s), edge) / dot(edge, edge)).clamp(0.0, 1.0);
            let q = sub(p, std::array::from_fn(|i| s[i] + edge[i] * share));
            dot(q, q).sqrt()
        })
        .fold(f64::INFINITY, f64::min)
}
