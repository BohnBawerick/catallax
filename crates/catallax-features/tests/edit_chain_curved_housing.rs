//! The curved housing, a phase-2 edit chain: a smooth loft through three
//! coaxial circles, cut by a prism whose floor is a cubic Bezier arch, then
//! rounded along the cut. The cut's one new edge is where the loft meets the
//! arch's extrusion: a closed curve that winds once round the loft's axis.

use catallax_features::BuildError;
use catallax_numbers::{Decider, Rational, Real, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::{BSplineSurface, Curve, Point3, SplineSupport, Surface};
use catallax_topology::{Loop, Model};
use serde_json::Value;

const HOUSING: &str = include_str!("../../../tools/checkpoint/phase2/curved-housing.json");

/// The checkpoint recipe up to `result`, with the middle circle's radius.
fn steps(result: &str, middle: &str) -> Recipe {
    let mut input: Value = serde_json::from_str(HOUSING).unwrap();
    input["steps"][1]["loops"][0][0]["radius"] = middle.into();
    let steps = input["steps"].as_array().unwrap().clone();
    let end = steps.iter().position(|step| step["id"] == result).unwrap();
    input["steps"] = steps[..=end].to_vec().into();
    input["result"] = result.into();
    Recipe::parse(&input.to_string()).unwrap()
}

fn approx(value: &Real, dec: &Decider) -> f64 {
    dec.enclose_at(value, 64).unwrap().mid().to_f64_nearest()
}

fn rational(value: f64) -> Rational {
    Rational::from_f64_exact(value).unwrap()
}

/// The distance from `target` to `surface`, found by Gauss-Newton on the
/// surface's own B-spline jets from the nearest point of a coarse grid. It
/// shares nothing with the pair tracer, which solves the two surfaces'
/// equations together.
fn distance_to(surface: &BSplineSurface, target: [f64; 3], dec: &Decider) -> f64 {
    let domain = surface.domain();
    let range = |axis: usize| {
        [
            domain[axis][0].to_f64_nearest(),
            domain[axis][1].to_f64_nearest(),
        ]
    };
    let [u_range, v_range] = [range(0), range(1)];
    let jet = |at: [f64; 2]| {
        let [u, v] = at.map(rational);
        let jet = surface.jet_box([&u, &u], [&v, &v], 64, dec).unwrap();
        let mid = |values: &[catallax_numbers::Ball; 3]| {
            values.each_ref().map(|b| b.mid().to_f64_nearest())
        };
        (mid(&jet.value), mid(&jet.first[0]), mid(&jet.first[1]))
    };
    let gap = |point: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| point[i] - target[i]) };
    let norm = |d: [f64; 3]| (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let mut at = [u_range[0], v_range[0]];
    let mut best = f64::INFINITY;
    for i in 0..=32 {
        for j in 0..=32 {
            let candidate = [
                u_range[0] + (u_range[1] - u_range[0]) * f64::from(i) / 32.0,
                v_range[0] + (v_range[1] - v_range[0]) * f64::from(j) / 32.0,
            ];
            let distance = norm(gap(jet(candidate).0));
            if distance < best {
                best = distance;
                at = candidate;
            }
        }
    }
    for _ in 0..40 {
        let (point, su, sv) = jet(at);
        let d = gap(point);
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let (a, b, c) = (dot(su, su), dot(su, sv), dot(sv, sv));
        let (p, q) = (dot(su, d), dot(sv, d));
        let determinant = a * c - b * b;
        let step = [(c * p - b * q) / determinant, (a * q - b * p) / determinant];
        at = [
            (at[0] - step[0]).clamp(u_range[0], u_range[1]),
            (at[1] - step[1]).clamp(v_range[0], v_range[1]),
        ];
    }
    norm(gap(jet(at).0))
}

/// The face of each kind, by its carrier.
struct Faces {
    loft: catallax_topology::FaceId,
    arch: catallax_topology::FaceId,
}

fn faces(model: &Model, body: catallax_topology::BodyId) -> Faces {
    let mut loft = None;
    let mut arch = None;
    let mut planes = 0;
    for face in model.faces_of_body(body) {
        match model.geom().surface(model.face(face).surface) {
            Surface::BSpline(SplineSupport::RationalAtlas(_)) => loft = Some(face),
            Surface::BSpline(SplineSupport::BezierExtrusion(_)) => arch = Some(face),
            Surface::Plane(_) => planes += 1,
            other => panic!("unexpected face carrier {:?}", other.kind()),
        }
    }
    // The bottom cap is the only plane left: the top cap lies wholly above
    // the arch, whose lowest generator is at z = 23.5.
    assert_eq!(planes, 1);
    Faces {
        loft: loft.expect("the loft's side"),
        arch: arch.expect("the arch's floor"),
    }
}

#[test]
fn the_cut_builds_for_both_middle_radii_on_both_surfaces() {
    // On main the cut refuses intersect.unsupported-pair: no rational atlas
    // met a Bezier extrusion. See docs/evidence/edit-chain-curved-housing-cut.md.
    for middle in ["14", "15"] {
        let (built, work) = with_operation_budget(100_000_000, || {
            catallax_features::evaluate(&steps("cut", middle), &mut Decider::default())
        });
        let built = built.unwrap_or_else(|error| panic!("middle {middle}: {work:?}: {error}"));
        assert!(!work.exhausted, "middle {middle}: {work:?}");
        let model = &built.model;
        assert_eq!(
            model.faces_of_body(built.result).len(),
            3,
            "middle {middle}"
        );
        let faces = faces(model, built.result);
        // The arch's floor is bounded by the one closed pair edge, which the
        // loft's side shares with its bottom circle.
        let loops = |face| -> Vec<Vec<catallax_topology::EdgeId>> {
            model
                .face(face)
                .loops
                .iter()
                .map(|boundary| match model.loop_(*boundary) {
                    Loop::Coedges(uses) => uses.iter().map(|c| model.coedge(*c).edge).collect(),
                    other => panic!("unexpected loop {other:?}"),
                })
                .collect()
        };
        let arch_loops = loops(faces.arch);
        let [arch_loop] = arch_loops.as_slice() else {
            panic!("middle {middle}: the arch's floor has one loop");
        };
        let [edge] = arch_loop.as_slice() else {
            panic!("middle {middle}: the arch's floor is bounded by one edge");
        };
        assert_eq!(loops(faces.loft).len(), 2, "middle {middle}");
        assert!(loops(faces.loft).iter().flatten().any(|e| e == edge));
        let Curve::PatchPair(branch) = model.geom().curve(model.edge(*edge).curve) else {
            panic!("middle {middle}: the cut edge is a pair curve");
        };
        assert!(branch.is_closed());
        // The witness: points of the edge lie on both source surfaces by an
        // independent inverse of each, and the edge winds once round the
        // loft's axis.
        let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) =
            model.geom().surface(model.face(faces.loft).surface)
        else {
            unreachable!("checked above")
        };
        let Surface::BSpline(SplineSupport::BezierExtrusion(extrusion)) =
            model.geom().surface(model.face(faces.arch).surface)
        else {
            unreachable!("checked above")
        };
        let mut dec = Decider::default();
        let mut angles = Vec::new();
        for piece in branch.pieces() {
            for k in 0..8 {
                let t = Rational::from_ratio(k, 8).unwrap();
                let point: Point3 = piece.point_at(&t, &mut dec).unwrap();
                let target = [&point.x, &point.y, &point.z].map(|value| approx(value, &dec));
                for (name, surface) in [("loft", atlas.source()), ("arch", extrusion.carrier())] {
                    let distance = distance_to(surface, target, &dec);
                    assert!(
                        distance < 1e-9,
                        "middle {middle}: {target:?} is {distance:e} mm from the {name}"
                    );
                }
                angles.push(target[1].atan2(target[0]));
            }
        }
        let mut turn = 0.0;
        for pair in angles.windows(2) {
            let mut step = pair[1] - pair[0];
            step -= (step / std::f64::consts::TAU).round() * std::f64::consts::TAU;
            assert!(step.abs() < 1.0, "middle {middle}: samples jump {step}");
            turn += step;
        }
        let closing = angles[0] - angles[angles.len() - 1];
        turn += closing - (closing / std::f64::consts::TAU).round() * std::f64::consts::TAU;
        assert!(
            (turn.abs() - std::f64::consts::TAU).abs() < 1e-9,
            "middle {middle}: the edge turns {turn} round the axis"
        );
    }
}

#[test]
fn the_round_along_the_cut_is_the_next_step() {
    // The fillet between the loft and the arch has no construction yet; the
    // chain stops there, after the cut, for both radii.
    for middle in ["14", "15"] {
        let (built, work) = with_operation_budget(100_000_000, || {
            catallax_features::evaluate(&steps("rounded", middle), &mut Decider::default())
        });
        assert!(!work.exhausted, "middle {middle}: {work:?}");
        match built {
            Err(BuildError::Geometry { step, refusal }) => {
                assert_eq!(step.as_str(), "rounded");
                assert_eq!(refusal.code, "fillet.unsupported-topology", "{refusal}");
            }
            Err(other) => panic!("middle {middle}: {other}"),
            Ok(_) => panic!("middle {middle}: the round built; update this test"),
        }
    }
}
