//! Bodies laid out as tables and measured: which are taken, with what tolerances, and
//! which are refused.
mod common {
    pub mod analytic;
    pub mod cones;
    pub mod native_annulus;
    pub mod notched_prism;
    pub mod rings;
    pub mod tent;
    pub mod toroids;
    pub mod tube;
    pub mod unit_circle;
    pub(super) use cones::periodic as fixture;
}
#[path = "common/parts.rs"]
mod parts;

use catallax_numbers::{
    Ball, Decider, NumericalRepair, Rational, Real, Refusal, with_operation_budget,
};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Circle, Curve, Cylinder, Ellipse, EllipticCylinder, Line, Point3,
    RVector3, RationalPatch, SplineSupport, Surface, Vector3,
};
use catallax_topology::numerical::{
    CopyRule, CopySource, CopyTag, FittedBody, NumericalOptions, audit_traces, sewn,
};
use catallax_topology::{BodyKind, Sense};
use common::native_annulus::native_annulus;
use common::rings::{self, cap, hole, rim, wall};
use common::tube::{perforated, tube};
use common::{analytic::quarter, cones, cones::periodic, notched_prism as notched, tent, toroids};
use parts::{PartCopy, PartEdge, PartFace, PartUse, PartVertex, Parts, within};
use periodic::q;

fn solid(parts: &Parts) -> Result<FittedBody, Refusal> {
    parts.solid(within("0.01"), &mut Decider::default())
}

fn sheet(parts: &Parts) -> Result<FittedBody, Refusal> {
    parts.sheet(within("0.01"), &mut Decider::default())
}

/// Faces, edges and vertices.
fn counts(body: &FittedBody) -> [usize; 3] {
    let counts = body.model.counts(body.body);
    [counts.faces, counts.edges, counts.vertices]
}

/// What an edge stores.
fn stored(body: &FittedBody, key: &str) -> Option<Rational> {
    let mut edges = body.model.edges_of_body(body.body).into_iter();
    let edge = edges.find(|edge| body.model.edge_key(*edge) == Some(key));
    let tolerance = body.model.edge(edge.expect("the edge")).tolerance.as_ref();
    tolerance.map(|t| t.mm().clone())
}

/// What the vertices store at most.
fn widest_vertex(body: &FittedBody) -> Rational {
    let vertices = body.model.vertices_of_body(body.body).into_iter();
    let own = vertices.filter_map(|v| body.model.vertex(v).tolerance.as_ref());
    own.map(|t| t.mm().clone()).max().unwrap()
}

/// Two rims a hair apart, whose corner is not where the axes put it.
fn turned_annulus() -> Parts {
    let mut definition = periodic::annulus("1.03");
    let reference = catallax_shapes::RVector3::new(q("3/5"), q("4/5"), q("0")).to_real();
    for vertex in &mut definition.vertices[..2] {
        vertex.position[0] = q("3/5");
        vertex.position[1] = q("4/5");
    }
    for edge in &mut definition.edges[..2] {
        let catallax_shapes::Curve::Circle(circle) = &mut edge.curve else {
            unreachable!()
        };
        circle.ref_dir = reference.clone();
    }
    let catallax_shapes::Curve::Line(seam) = &mut definition.edges[2].curve else {
        unreachable!()
    };
    seam.origin = catallax_shapes::RPoint3::new(q("3/5"), q("4/5"), q("0")).to_real();
    for cap in &mut definition.faces[..2] {
        cap.loops[1][0].uv = [[q("3/5"), q("4/5")], [q("3/5"), q("4/5")]];
    }
    let catallax_shapes::Surface::Cylinder(wall) = &mut definition.faces[2].surface else {
        unreachable!()
    };
    wall.ref_dir = reference;
    definition
}

/// A bore whose wall's seam leans by this much over its height.
fn leaning_seam(lean: &str) -> Parts {
    let mut parts = periodic::bore();
    for uv in (parts.faces.last_mut().unwrap().loops.iter_mut().flatten()).flat_map(|t| &mut t.uv) {
        uv[0] = &uv[0] + &(&uv[1] * &q(lean));
    }
    parts
}

/// A bore that is an ellipse by a hair, and one of whose rims is two half circles.
fn elliptic_bore(split: bool) -> Parts {
    let mut parts = periodic::bore();
    let wall = parts.faces.len() - 1;
    let [lower, upper] = [0, 2].map(|i| parts.faces[wall].loops[0][i].edge);
    let round = parts.edges[upper].clone();
    let minor_sq = &q("0.9999999") * &q("0.9999999");
    let Surface::Cylinder(cylinder) = &parts.faces[wall].surface else {
        panic!("expected a cylinder");
    };
    parts.faces[wall].surface = Surface::EllipticCylinder(EllipticCylinder {
        origin: cylinder.origin.clone(),
        axis: cylinder.axis.clone(),
        major_dir: cylinder.ref_dir.clone(),
        major_sq: cylinder.radius_sq.clone(),
        minor_sq: minor_sq.clone().into(),
    });
    for index in [lower, upper] {
        let edge = &mut parts.edges[index];
        let Curve::Circle(circle) = &edge.curve else {
            panic!("expected a circular rim");
        };
        edge.curve = Curve::Ellipse(Ellipse {
            center: circle.center.clone(),
            normal: circle.normal.clone(),
            major_dir: circle.ref_dir.clone(),
            major_sq: circle.radius_sq.clone(),
            minor_sq: minor_sq.clone().into(),
        });
    }
    if !split {
        return parts;
    }
    let period = round.parameters[1].clone();
    let half = &period / &q("2");
    let anchor = round.vertices[0];
    let opposite = parts.vertices.len();
    parts.vertices.push(PartVertex {
        key: "opposite-upper-anchor".into(),
        position: [q("-1"), q("0"), q("1")],
    });
    parts.edges[upper] = PartEdge {
        parameters: [q("0"), half.clone()],
        vertices: [anchor, opposite],
        ..round.clone()
    };
    let second_upper = parts.edges.len();
    parts.edges.push(PartEdge {
        key: "second-upper-semicircle".into(),
        parameters: [half.clone(), period],
        vertices: [opposite, anchor],
        ..round
    });
    let boundary = &mut parts.faces[wall].loops[0];
    let mut second = boundary[2].clone();
    second.edge = second_upper;
    boundary[2].uv[1] = [half, q("1")];
    second.uv[0] = boundary[2].uv[1].clone();
    boundary.insert(3, second);
    let cap = &mut parts.faces[1].loops[1];
    let mut second = cap[0].clone();
    second.edge = second_upper;
    cap[0].uv[0] = [q("-1"), q("0")];
    second.uv[1] = cap[0].uv[0].clone();
    cap.insert(0, second);
    parts
}

const PLATE: [[i64; 2]; 4] = [[0, 0], [8, 0], [8, 8], [0, 8]];

#[test]
fn sound_bodies_are_taken_as_they_are() {
    let two = [
        [[1, 1], [1, 3], [3, 3], [3, 1]],
        [[5, 1], [5, 3], [7, 3], [7, 1]],
    ];
    for (name, parts, expected) in [
        ("quarter cylinder", quarter(), [5, 9, 6]),
        ("bore", periodic::bore(), [7, 15, 10]),
        (
            "bore 0.005 from a side",
            periodic::bore_with_radius("399/200"),
            [7, 15, 10],
        ),
        (
            "two bores",
            periodic::bores(&["-0.5", "0.5"], "0.4"),
            [8, 18, 12],
        ),
        (
            "bores 0.005 apart",
            periodic::bores(&["-0.4025", "0.4025"], "0.4"),
            [8, 18, 12],
        ),
        ("ring", periodic::annulus("2"), [4, 6, 4]),
        ("ring 0.015 wide", periodic::annulus("1.015"), [4, 6, 4]),
        ("turned ring", turned_annulus(), [4, 6, 4]),
        ("tapered bore", cones::positive_bore(), [7, 15, 10]),
        ("leaning seam", leaning_seam("1/100000000"), [7, 15, 10]),
        ("elliptic bore", elliptic_bore(false), [7, 15, 10]),
        (
            "elliptic bore with two half rims",
            elliptic_bore(true),
            [7, 16, 11],
        ),
        ("square tube", tube(), [10, 24, 16]),
        (
            "plate with two holes",
            perforated(PLATE, &two),
            [14, 36, 24],
        ),
        ("notch beside a side", notched::prism("1.01"), [11, 27, 18]),
    ] {
        let body = solid(&parts).unwrap_or_else(|refusal| panic!("{name}: {refusal:?}"));
        assert_eq!(counts(&body), expected, "{name}");
        assert_eq!(body.model.check(body.body), Vec::new(), "{name}");
        // Every vertex is a rounded point and stores a tolerance.
        let vertices = body.model.vertices_of_body(body.body).into_iter();
        assert!(
            vertices
                .into_iter()
                .all(|v| body.model.vertex(v).tolerance.is_some())
        );
    }
}

/// The rims of the bore store 0.0088 mm, and the outer rims nothing. The pair rule
/// asks for a wall of twice that, so these are sound, and a line through the narrow
/// flats tells it although it passes nearer to the outer rim than to the bore.
#[test]
fn a_wall_little_thicker_than_its_bore_is_off_is_a_solid() {
    for outer in ["1.022", "1.025", "1.03", "1.035", "1.05"] {
        let mut parts = periodic::annulus(outer);
        let Surface::Cylinder(wall) = &mut parts.faces[2].surface else {
            panic!("the bore is a cylinder")
        };
        wall.radius_sq = (q("1.008") * q("1.008")).into();
        let body = solid(&parts).unwrap_or_else(|refusal| panic!("{outer}: {refusal:?}"));
        assert!(body.largest_mm() > q("0.0087"), "{outer}");
    }
    let mut thin = periodic::annulus("1.015");
    let Surface::Cylinder(wall) = &mut thin.faces[2].surface else {
        panic!("the bore is a cylinder")
    };
    wall.radius_sq = (q("1.008") * q("1.008")).into();
    solid(&thin).unwrap_err();
}

#[test]
fn a_rod_without_its_side_is_refused_for_the_edge_that_shows_it() {
    // The two flats alone are two shells, and no line says which lies in which.
    let mut parts = periodic::annulus("2");
    parts.faces.truncate(2);
    let refusal = solid(&parts).unwrap_err();
    assert_eq!(refusal.code, "topology.edge-use");
    assert!(refusal.detail.contains("rim-0 "), "{refusal:?}");
}

/// One fault each in a body that is sound without it.
#[test]
fn bodies_that_bound_no_solid_are_refused() {
    let bad = |change: &dyn Fn(&mut Parts), mut parts: Parts| {
        change(&mut parts);
        parts
    };
    let rim = |parts: &Parts| parts.edges.iter().position(|e| e.key == "rim-0").unwrap();
    let on_wall = |change: &dyn Fn(&mut PartUse)| {
        let change = |parts: &mut Parts| {
            let wall = parts.faces.last_mut().unwrap();
            wall.loops.iter_mut().flatten().for_each(change);
        };
        bad(&change, periodic::bore())
    };
    let circles = |parts: &mut Parts, change: &dyn Fn(&mut Circle)| {
        for edge in &mut parts.edges {
            if let Curve::Circle(circle) = &mut edge.curve {
                change(circle);
            }
        }
    };
    let holes = |holes: [[[i64; 2]; 4]; 2]| perforated(PLATE, &holes);
    let first = [[1, 1], [1, 3], [3, 3], [3, 1]];
    let cases: Vec<(&str, Parts, &str)> = vec![
        (
            "a wall that looks the other way",
            bad(&|p| p.faces[4].sense = Sense::Reversed, quarter()),
            "topology.out-of-turn",
        ),
        (
            "an arc on the wall that goes round twice",
            bad(
                &|p| p.faces[4].loops[0][0].uv[1][0] = Ball::pi(128).hi() * q("2"),
                quarter(),
            ),
            "numbers.numerical-tolerance-exceeded",
        ),
        (
            "arcs that lean off the wall",
            bad(
                &|p| {
                    circles(p, &|c| {
                        c.normal = RVector3::new(q("0"), q("0.02"), q("1")).to_real();
                    });
                },
                quarter(),
            ),
            "numbers.numerical-tolerance-exceeded",
        ),
        (
            "a corner off its edges",
            bad(&|p| p.vertices[1].position[2] = q("-0.02"), quarter()),
            "numbers.numerical-tolerance-exceeded",
        ),
        (
            "a rim that does not close",
            bad(
                &|p| {
                    let rim = rim(p);
                    p.edges[rim].parameters[1] = q("1");
                },
                periodic::bore(),
            ),
            "numbers.numerical-tolerance-exceeded",
        ),
        (
            "a rim that goes round twice",
            bad(
                &|p| {
                    let rim = rim(p);
                    p.edges[rim].parameters[1] = &p.edges[rim].parameters[1] * &q("2");
                },
                periodic::bore(),
            ),
            "numbers.numerical-tolerance-exceeded",
        ),
        (
            "a rim between two corners in one place",
            bad(
                &|p| {
                    let (rim, mut twin) = (rim(p), p.vertices[8].clone());
                    twin.key = "twin".into();
                    p.edges[rim].vertices[1] = p.vertices.len();
                    p.vertices.push(twin);
                },
                periodic::bore(),
            ),
            "topology.loop-not-closed",
        ),
        (
            "two edges where one is the seam",
            bad(
                &|p| {
                    let mut twin = p.edges.last().unwrap().clone();
                    twin.key = "twin".into();
                    p.faces.last_mut().unwrap().loops[0][3].edge = p.edges.len();
                    p.edges.push(twin);
                },
                periodic::bore(),
            ),
            "topology.edge-use",
        ),
        (
            "a seam used twice the same way",
            bad(
                &|p| p.faces.last_mut().unwrap().loops[0][3].sense = Sense::Same,
                periodic::bore(),
            ),
            "topology.loop-not-closed",
        ),
        (
            "a wall twice round",
            on_wall(&|own| own.uv.iter_mut().for_each(|uv| uv[0] = &uv[0] * &q("2"))),
            "numbers.numerical-tolerance-exceeded",
        ),
        (
            "a wall below the tip of its cone",
            cones::negative_height_bore(),
            "topology.copy-apart",
        ),
        (
            "two bores in one place",
            periodic::bores(&["0", "0"], "0.4"),
            "numerical.tolerance-pair",
        ),
        (
            "bores that run into each other",
            periodic::bores(&["-0.2", "0.2"], "0.4"),
            "topology.faces-cross",
        ),
        (
            "a bore that runs out of the side",
            periodic::bores(&["0", "2"], "0.4"),
            "topology.faces-cross",
        ),
        (
            "holes with a wall between them in one place",
            holes([first, [[3, 1], [3, 3], [5, 3], [5, 1]]]),
            "topology.edge-use",
        ),
        (
            "holes that run into each other",
            holes([first, [[2, 1], [2, 3], [4, 3], [4, 1]]]),
            "numerical.tolerance-pair",
        ),
        (
            "a hole in a hole",
            holes([
                [[1, 1], [1, 5], [5, 5], [5, 1]],
                [[2, 2], [2, 3], [3, 3], [3, 2]],
            ]),
            "topology.out-of-turn",
        ),
        (
            "a notch through the side between two places",
            notched::prism("0.99"),
            "topology.faces-cross",
        ),
    ];
    for (name, parts, code) in cases {
        let refusal = solid(&parts).map(drop).expect_err(name);
        assert_eq!(refusal.code, code, "{name}: {}", refusal.detail);
    }
}

/// A sheet has only the boundaries of its faces to say what it is.
#[test]
fn sheets_are_judged_by_their_boundaries() {
    for (name, parts, expected) in [
        ("part of a ring", toroids::quarter(), Ok([1, 4, 4])),
        ("a band round a ring", toroids::band(), Ok([1, 3, 2])),
        (
            "a notch beside a side",
            notched::face("1.01"),
            Ok([1, 9, 9]),
        ),
        (
            "a notch through a side",
            notched::face("0.99"),
            Err("topology.ill-bounded"),
        ),
        (
            "a hole in a hole",
            nested_ellipse(),
            Err("topology.ill-bounded"),
        ),
        (
            "a seam that touches itself",
            toroids::unpaired_wrapped_contact(),
            Err("numerical.tolerance-pair"),
        ),
    ] {
        let found = sheet(&parts).map(|body| counts(&body));
        let found = found.map_err(|refusal| (refusal.code, refusal.detail));
        let codes = found.as_ref().map_err(|(code, _)| *code);
        assert_eq!(codes.copied(), expected, "{name}: {found:?}");
    }
    // The same edge on both sides of a quarter of the way round is no seam.
    let mut partial = toroids::band();
    let period = toroids::period();
    for uv in partial.faces[0].loops[0].iter_mut().flat_map(|t| &mut t.uv) {
        if uv[0] == period {
            uv[0] = &period / &Rational::from_i64(4);
        }
    }
    let refusal = sheet(&partial).unwrap_err();
    assert_eq!(refusal.code, "numbers.numerical-tolerance-exceeded");
}

/// The bottom of the bored plate, whose round hole is two half circles, with a small
/// elliptic hole inside the round one.
fn nested_ellipse() -> Parts {
    let mut definition = periodic::bore();
    definition.faces.truncate(1);
    let mut rim = definition.edges[definition.faces[0].loops[1][0].edge].clone();
    let trim = definition.faces[0].loops[1][0].clone();
    definition.vertices.truncate(4);
    definition.edges.truncate(4);
    let minus = [q("-1"), q("0")];
    let plus = [q("1"), q("0")];
    let center = [&q("99/100") * &q("99/101"), &q("99/100") * &q("20/101")];
    let major = q("3/2000");
    let minor = q("1/1000");
    let anchor = [&center[0] + &major, center[1].clone()];
    for (index, [x, y]) in [plus.clone(), minus.clone(), anchor.clone()]
        .into_iter()
        .enumerate()
    {
        definition.vertices.push(PartVertex {
            key: format!("rim-anchor-{index}"),
            position: [x, y, 0.into()],
        });
    }
    let pi = Ball::pi(128).mid();
    let period = &pi * &q("2");
    rim.vertices = [4, 5];
    rim.parameters = [0.into(), pi.clone()];
    definition.edges.push(rim.clone());
    rim.key = "second semicircle".into();
    rim.vertices = [5, 4];
    rim.parameters = [pi, period.clone()];
    definition.edges.push(rim);
    definition.edges.push(PartEdge {
        key: "nested ellipse".into(),
        curve: Curve::Ellipse(Ellipse {
            center: Point3::new(center[0].clone().into(), center[1].clone().into(), 0.into()),
            normal: Vector3::new(0.into(), 0.into(), 1.into()),
            major_dir: Vector3::new(1.into(), 0.into(), 0.into()),
            major_sq: (&major * &major).into(),
            minor_sq: (&minor * &minor).into(),
        }),
        vertices: [6, 6],
        parameters: [0.into(), period],
    });
    let boundary = |edge, uv| PartUse {
        edge,
        uv,
        ..trim.clone()
    };
    definition.faces[0].loops[1] = vec![
        boundary(4, [plus.clone(), minus.clone()]),
        boundary(5, [minus, plus]),
    ];
    definition.faces[0]
        .loops
        .push(vec![boundary(6, [anchor.clone(), anchor])]);
    definition
}

/// The stored tolerance is 1.1 times the measured gap (rule T4), so a gap of 0.009 mm
/// stores 0.0099 mm and one of 0.0092 mm stores 0.01012 mm. Where that lies within the
/// rounding of binary64 of the limit it is decided at 128 bits (decision Q6, section 4.2
/// step 7): a gap of 1/110 mm stores exactly the limit of 0.01 mm.
#[test]
fn a_gap_is_stored_with_its_margin_and_decided_exactly_at_the_limit() {
    let at_limit = &q("1") + &q("1/110");
    for (radius, stores) in [
        (q("1.009"), Some("0.0099")),
        (q("1.0092"), None),
        (&at_limit - &q("1e-16"), Some("0.01")),
        (&at_limit + &q("1e-16"), None),
    ] {
        let mut parts = quarter();
        let Surface::Cylinder(cylinder) = &mut parts.faces[4].surface else {
            unreachable!()
        };
        cylinder.radius_sq = (&radius * &radius).into();
        match (solid(&parts), stores) {
            (Ok(body), Some(expected)) => {
                let largest = body.largest_mm();
                assert!(largest <= q("0.01"));
                assert!(
                    (&largest - &q(expected)).abs() < q("1e-12"),
                    "{radius}: {largest}"
                );
                assert_eq!(widest_vertex(&body), largest);
            }
            (Err(refusal), None) => {
                assert_eq!(refusal.code, "numbers.numerical-tolerance-exceeded");
            }
            (found, _) => panic!("{radius}: {:?}", found.map(|body| body.largest_mm())),
        }
    }
}

/// Rule T1: the floor of a body under 10 m is 1e-7 mm, and of a larger one 1e-11 of its
/// coordinates.
#[test]
fn the_floor_of_a_tolerance_grows_with_the_body() {
    assert_eq!(solid(&quarter()).unwrap().floor_mm, q("1e-7"));
    let large = common::analytic::scaled(quarter(), &q("1500000"));
    let body = solid(&large).unwrap();
    assert!(
        body.floor_mm >= q("1.5e-5") && body.floor_mm < q("3e-5"),
        "{}",
        body.floor_mm
    );
    assert!(widest_vertex(&body) >= body.floor_mm);
}

/// Rule T3 by class: an imported vertex may store up to 0.02 mm while edges keep 0.01 mm.
#[test]
fn a_vertex_may_have_a_wider_cap_than_its_edges() {
    let options = NumericalOptions {
        vertex_tolerance_mm: Some(q("0.02")),
        ..within("0.01")
    };
    for (off, stores) in [("0.015", true), ("0.019", false)] {
        let mut parts = quarter();
        parts.vertices[0].position[2] = q(off);
        let found = parts.solid(options.clone(), &mut Decider::default());
        match found {
            Ok(body) => {
                assert!(stores, "{off}");
                assert!((widest_vertex(&body) - q("0.0165")).abs() < q("1e-12"));
                assert_eq!(stored(&body, "e0"), None);
            }
            Err(refusal) => {
                assert!(!stores, "{off}: {refusal:?}");
                assert_eq!(refusal.code, "numbers.numerical-tolerance-exceeded");
            }
        }
        parts.vertices[0].position[2] = q("0.015");
        assert!(solid(&parts).is_err(), "no cap of its own");
    }
}

/// A curve that touches its side face at nine places and leaves it by more than 2 mm
/// between them.
#[test]
fn a_curve_off_its_face_between_nine_places_is_refused() {
    let mut dec = Decider::default();
    let mut input = tube();
    let edge_index = input.faces[0].loops[1][0].edge;
    let edge = &input.edges[edge_index];
    let ends = edge
        .vertices
        .map(|index| input.vertices[index].position.clone());

    // The excursion vanishes at all nine checked nodes but leaves the
    // outer rectangle at 1/16. Controls come from its full polynomial.
    let mut polynomial = vec![q("1")];
    for node in 0..=8 {
        let root = Rational::from_ratio(node, 8).unwrap();
        let mut next = vec![q("0"); polynomial.len() + 1];
        for (power, coefficient) in polynomial.iter().enumerate() {
            next[power] = &next[power] - &(coefficient * &root);
            next[power + 1] = &next[power + 1] + coefficient;
        }
        polynomial = next;
    }
    let at = q("1/16");
    let value = polynomial
        .iter()
        .rev()
        .fold(q("0"), |sum, coefficient| &(&sum * &at) + coefficient);
    let scale = -(&q("2") / &value);
    let degree = polynomial.len() - 1;
    let mut controls = Vec::new();
    for k in 0..=degree {
        let share = Rational::from_ratio(k as i64, degree as i64).unwrap();
        let mut position: [Rational; 3] = std::array::from_fn(|axis| {
            &ends[0][axis] + &(&share * &(&ends[1][axis] - &ends[0][axis]))
        });
        let mut factor = q("1");
        let mut bump = q("0");
        for (power, coefficient) in polynomial.iter().enumerate().take(k + 1) {
            if power > 0 {
                factor = &factor
                    * &Rational::from_ratio((k - power + 1) as i64, (degree - power + 1) as i64)
                        .unwrap();
            }
            bump = &bump + &(coefficient * &factor);
        }
        position[0] = &position[0] + &(&scale * &bump);
        let [x, y, z] = position;
        controls.push(Point3::new(x.into(), y.into(), z.into()));
    }
    let curve = BSplineCurve::new(
        degree,
        std::iter::repeat_n(q("0"), degree + 1)
            .chain(std::iter::repeat_n(q("1"), degree + 1))
            .collect(),
        controls,
        vec![Real::one(); degree + 1],
        &mut dec,
    )
    .unwrap();
    let witness = curve.point_at(&Real::from_rational(at), &mut dec).unwrap();
    assert_eq!(witness.x.as_rational(), Some(q("-1")));
    input.edges[edge_index].curve = Curve::BSpline(curve);
    let refusal = solid(&input).unwrap_err();
    assert_eq!(refusal.code, "numbers.numerical-tolerance-exceeded");
}

/// A copy that ends outside the surface of its face, by a hair.
#[test]
fn a_copy_that_leaves_its_surface_is_refused() {
    let mut input = tube();
    let face = &input.faces[2];
    let points: Vec<_> = face.loops[0]
        .iter()
        .map(|trim| {
            let edge = &input.edges[trim.edge];
            let vertex = edge.vertices[usize::from(trim.sense == Sense::Reversed)];
            let [x, y, z] = input.vertices[vertex].position.clone().map(Real::from);
            Point3::new(x, y, z)
        })
        .collect();
    let hi = q("894427191/400000000");
    let mut dec = Decider::default();
    let carrier = BSplineSurface::new(
        [1, 1],
        [
            vec![q("0"), q("0"), hi.clone(), hi.clone()],
            vec![q("0"), q("0"), q("1"), q("1")],
        ],
        [2, 2],
        [0, 3, 1, 2].map(|i| points[i].clone()).to_vec(),
        vec![Real::one(); 4],
        &mut dec,
    )
    .unwrap();
    input.faces[2].surface = Surface::BSpline(SplineSupport::RationalPatch(
        RationalPatch::new(carrier, &mut dec).unwrap(),
    ));
    let corners = [
        [q("0"), q("0")],
        [hi.clone(), q("0")],
        [hi.clone(), q("1")],
        [q("0"), q("1")],
    ];
    for (i, trim) in input.faces[2].loops[0].iter_mut().enumerate() {
        trim.uv = [corners[i].clone(), corners[(i + 1) % 4].clone()];
    }
    solid(&input).unwrap();
    let outside = &hi + &q("1/1000000");
    input.faces[2].loops[0][0].uv[1][0] = outside.clone();
    input.faces[2].loops[0][1].uv[0][0] = outside;
    assert_eq!(solid(&input).unwrap_err().code, "numerical.invalid-trim");
}

/// Rule T3 says how wide a tolerance may be, and the pair rule T5 that two things that do
/// not meet are more than twice their tolerances apart. Each rim of the ring stores about
/// 0.008 mm.
#[test]
fn two_rims_are_told_apart_by_their_tolerances() {
    let refusal = native_annulus("1.03", false).unwrap_err();
    assert_eq!(refusal.code, "numerical.tolerance-pair");
    for (outer, atlas) in [("1.05", false), ("1.1", false), ("1.1", true)] {
        let body = native_annulus(outer, atlas).unwrap();
        assert_eq!(counts(&body), [4, 6, 4], "{outer}");
        assert!(body.largest_mm() > q("0.007"), "{outer}");
    }
}

/// The apex of a tent above the middle of its wide base, which it does not touch.
#[test]
fn a_vertex_near_the_inside_of_a_face_is_a_pair() {
    let refusal = solid(&tent::tent("0.001", "0.002")).unwrap_err();
    assert_eq!(refusal.code, "numerical.tolerance-pair");
    solid(&tent::tent("1", "0.002")).unwrap();
}

/// The top and bottom faces of the square stock.
const BOTTOM: usize = 0;
const TOP: usize = 1;

/// The 4 by 4 by 1 mm square stock of the periodic fixture without its
/// bore: `f0` is the bottom at z = 0 and `f1` the top at z = 1.
fn block() -> Parts {
    let mut d = periodic::bore();
    d.faces.pop();
    d.faces[BOTTOM].loops.truncate(1);
    d.faces[TOP].loops.truncate(1);
    d.edges.truncate(12);
    d.vertices.truncate(8);
    d
}

/// A disc of radius 2 and height 1 with a blind bore of radius 1 from below
/// whose ceiling is at `ceiling`. Every planar face is bounded by complete
/// circles only. The web between the ceiling and the top is `1 - ceiling`
/// thick, and the ceiling's rim lies under the middle of the top face, a
/// whole millimetre from the top face's own rim.
fn drilled_disc(ceiling: &str) -> Parts {
    let mut d = rings::empty();
    let outer_0 = rim(&mut d, "outer-0", ["0", "0", "0"], "2");
    let outer_1 = rim(&mut d, "outer-1", ["0", "0", "1"], "2");
    let bore_0 = rim(&mut d, "bore-0", ["0", "0", "0"], "1");
    let bore_1 = rim(&mut d, "bore-1", ["0", "0", ceiling], "1");
    cap(&mut d, "bottom", false, &outer_0, &[&bore_0]);
    cap(&mut d, "top", true, &outer_1, &[]);
    cap(&mut d, "ceiling", false, &bore_1, &[]);
    wall(&mut d, "outer-wall", &outer_0, &outer_1, true);
    wall(&mut d, "bore-wall", &bore_0, &bore_1, false);
    d
}

/// The square stock with a pocket of radius 1 and depth 0.5 in its top, and
/// in the pocket a pin of radius `pin_radius` whose top is at `pin_top`. The
/// pin's top rim lies inside the hole of the stock's top face.
fn pinned_pocket(pin_radius: &str, pin_top: &str) -> Parts {
    let mut d = block();
    let pocket_1 = rim(&mut d, "pocket-1", ["0", "0", "1"], "1");
    let pocket_0 = rim(&mut d, "pocket-0", ["0", "0", "0.5"], "1");
    let pin_0 = rim(&mut d, "pin-0", ["0", "0", "0.5"], pin_radius);
    let pin_1 = rim(&mut d, "pin-1", ["0", "0", pin_top], pin_radius);
    hole(&mut d, TOP, true, &pocket_1);
    wall(&mut d, "pocket-wall", &pocket_0, &pocket_1, false);
    cap(&mut d, "pocket-floor", true, &pocket_0, &[&pin_0]);
    wall(&mut d, "pin-wall", &pin_0, &pin_1, true);
    cap(&mut d, "pin-top", true, &pin_1, &[]);
    d
}

/// The square stock with a bore of radius 0.5 from below whose ceiling is at
/// `ceiling`. Above 1 the bore breaks through the top face, which its
/// topology does not know: the seam of the bore's wall passes through the
/// top face at (0.5, 0, 1).
fn bored_block(ceiling: &str) -> Parts {
    let mut d = block();
    let bore_0 = rim(&mut d, "bore-0", ["0", "0", "0"], "0.5");
    let bore_1 = rim(&mut d, "bore-1", ["0", "0", ceiling], "0.5");
    hole(&mut d, BOTTOM, false, &bore_0);
    wall(&mut d, "bore-wall", &bore_0, &bore_1, false);
    cap(&mut d, "ceiling", false, &bore_1, &[]);
    d
}

/// The square stock with two blind bores of radius 0.5 that meet at half
/// height: one from below about `lower`, one from above about `upper`, both
/// given as x and y. The rim of the first bore's ceiling and the rim of the
/// second bore's floor are two circles in the plane z = 0.5.
fn meeting_bores(lower: [&str; 2], upper: [&str; 2]) -> Parts {
    let mut d = block();
    let lower_0 = rim(&mut d, "lower-0", [lower[0], lower[1], "0"], "0.5");
    let lower_1 = rim(&mut d, "lower-1", [lower[0], lower[1], "0.5"], "0.5");
    hole(&mut d, BOTTOM, false, &lower_0);
    wall(&mut d, "lower-wall", &lower_0, &lower_1, false);
    cap(&mut d, "lower-ceiling", false, &lower_1, &[]);
    let upper_0 = rim(&mut d, "upper-0", [upper[0], upper[1], "0.5"], "0.5");
    let upper_1 = rim(&mut d, "upper-1", [upper[0], upper[1], "1"], "0.5");
    hole(&mut d, TOP, true, &upper_1);
    wall(&mut d, "upper-wall", &upper_0, &upper_1, false);
    cap(&mut d, "upper-floor", true, &upper_0, &[]);
    d
}

#[test]
fn things_that_do_not_meet_are_kept_apart() {
    let crossing = Err("topology.faces-cross");
    for (name, parts, expected) in [
        // The rim of the ceiling stores 1e-7 mm, under the inside of the top.
        ("a web of 4e-7", drilled_disc("0.9999996"), Ok(())),
        (
            "a web of 1.5e-7",
            drilled_disc("0.99999985"),
            Err("numerical.tolerance-pair"),
        ),
        // The pin lies in the hole of the top face and not on the face.
        ("a flush pin", pinned_pocket("0.5", "1"), Ok(())),
        (
            "a pin a hair under",
            pinned_pocket("0.5", "0.9999996"),
            Ok(()),
        ),
        (
            "a groove of 0.01 round a pin",
            pinned_pocket("0.99", "1"),
            Ok(()),
        ),
        // The seam goes through the top between two of its places.
        ("a bore through the top", bored_block("1.5"), crossing),
        ("a bore short of the top", bored_block("0.75"), Ok(())),
        (
            "rims that cross far from a corner",
            meeting_bores(["0", "0.49"], ["0", "-0.49"]),
            crossing,
        ),
        (
            "rims that cross by a corner",
            meeting_bores(["0", "0"], ["0.5", "-0.502"]),
            crossing,
        ),
    ] {
        let found = solid(&parts).map(drop);
        let codes = found.as_ref().map_err(|refusal| refusal.code);
        assert_eq!(codes.copied(), expected, "{name}: {found:?}");
    }
}

fn derived(bound: &str) -> CopyTag {
    CopyTag::Derived {
        from: CopySource::Edge3d,
        rule: CopyRule::ExactComposition,
        bound: q(bound),
    }
}

/// A copy made by a rule with a known bound is not measured, which the audit does. The
/// checker is asked of every body, so a bound that is wrong does not pass.
#[test]
fn a_derived_copy_states_a_bound_that_has_to_hold() {
    let tagged = |bound: &str, radius: &str| {
        let mut parts = quarter();
        let Surface::Cylinder(cylinder) = &mut parts.faces[4].surface else {
            unreachable!()
        };
        cylinder.radius_sq = (&q(radius) * &q(radius)).into();
        for own in parts.faces[4].loops.iter_mut().flatten() {
            own.tag = derived(bound);
        }
        solid(&parts)
    };
    let body = tagged("1/1000", "1").unwrap();
    assert_eq!(body.largest_mm(), q("1/1000"));
    let audit = audit_traces(&body.model, body.body, &mut Decider::default()).unwrap();
    assert_eq!(audit.len(), 4);
    assert!(audit.iter().all(|row| row.holds()), "{audit:?}");
    for (bound, radius, code) in [
        ("1/50", "1", "numbers.numerical-tolerance-exceeded"),
        ("-1/1000", "1", "numerical.invalid-definition"),
        ("0", "1.05", "topology.copy-apart"),
    ] {
        let refusal = tagged(bound, radius).unwrap_err();
        assert_eq!(refusal.code, code, "{bound}: {}", refusal.detail);
    }
}

/// A wall that goes nearly once round, with a copy whose middle goes past a whole turn by
/// a hair.
#[test]
fn a_copy_may_pass_a_whole_turn_within_the_tolerance() {
    for steps in [0, 2, 3] {
        let parts = nearly_round(steps);
        let body = parts.sheet(within("0.000001"), &mut Decider::default());
        assert_eq!(counts(&body.unwrap()), [1, 8, 8], "{steps}");
    }
}

fn nearly_round(steps: i64) -> Parts {
    let q = Rational::from_i64;
    let epsilon = Rational::parse("0.00000001").unwrap();
    let u = &Ball::pi(128).mid().mul_pow2(1) - &epsilon;
    // Put the left and right generators at disjoint heights. Their physical
    // separation then satisfies T5 independently of the angular trim test.
    let uv = [
        [q(0), q(0)],
        [q(3), q(0)],
        [q(3), q(2)],
        [u.clone(), q(2)],
        [u.clone(), q(3)],
        [q(2), q(3)],
        [q(2), q(1)],
        [q(0), q(1)],
    ];
    let vertices: Vec<_> = uv
        .iter()
        .enumerate()
        .map(|(i, [angle, z])| {
            let phase = Ball::from_rational(angle, 128);
            PartVertex {
                key: format!("v{i}"),
                position: [phase.cos().mid(), phase.sin().mid(), z.clone()],
            }
        })
        .collect();
    let z_axis = Vector3::new(0.into(), 0.into(), 1.into());
    let x_axis = Vector3::new(1.into(), 0.into(), 0.into());
    let mut edges = Vec::new();
    let mut trims = Vec::new();
    for i in 0..uv.len() {
        let j = (i + 1) % uv.len();
        let (curve, parameters) = if uv[i][1] == uv[j][1] {
            (
                Curve::Circle(Circle {
                    center: Point3::new(0.into(), 0.into(), uv[i][1].clone().into()),
                    normal: z_axis.clone(),
                    radius_sq: 1.into(),
                    ref_dir: x_axis.clone(),
                }),
                [uv[i][0].clone(), uv[j][0].clone()],
            )
        } else {
            let p = &vertices[i].position;
            (
                Curve::Line(Line {
                    origin: Point3::new(p[0].clone().into(), p[1].clone().into(), 0.into()),
                    dir: z_axis.clone(),
                }),
                [uv[i][1].clone(), uv[j][1].clone()],
            )
        };
        edges.push(PartEdge {
            key: format!("e{i}"),
            curve,
            parameters,
            vertices: [i, j],
        });
        trims.push(PartUse::new(i, Sense::Same, [uv[i].clone(), uv[j].clone()]));
    }
    let face = PartFace {
        key: "wall".into(),
        surface: Surface::Cylinder(Cylinder {
            origin: Point3::new(0.into(), 0.into(), 0.into()),
            axis: z_axis,
            radius_sq: 1.into(),
            ref_dir: x_axis,
        }),
        sense: Sense::Same,
        loops: vec![trims],
    };
    let source = Parts {
        vertices,
        edges,
        faces: vec![face],
    };
    let curve = |offset: i64| {
        let controls = [
            u.clone(),
            &u + &(&epsilon * &q(offset)),
            u.clone(),
            u.clone(),
        ]
        .into_iter()
        .enumerate()
        .map(|(j, angle)| {
            Point3::new(
                angle.into(),
                Rational::from_ratio(6 + j as i64, 3).unwrap().into(),
                0.into(),
            )
        })
        .collect();
        BSplineCurve::new(
            3,
            [2, 2, 2, 2, 3, 3, 3, 3].map(q).to_vec(),
            controls,
            vec![Real::one(); 4],
            &mut Decider::default(),
        )
        .unwrap()
    };
    let binding = PartCopy {
        face: source.faces[0].key.clone(),
        boundary: 0,
        use_index: 3,
        edge: source.edges[3].key.clone(),
        curve: curve(steps),
        tag: CopyTag::Independent,
    };
    source.with(vec![binding])
}

/// Puts one end of the first edge on a corner of its own, this far off.
fn split(parts: &mut Parts, gap: &str) -> [usize; 2] {
    let keeper = parts.edges[0].vertices[0];
    let removed = parts.vertices.len();
    let mut vertex = parts.vertices[keeper].clone();
    vertex.key = "split-endpoint".into();
    vertex.position[0] = &vertex.position[0] + &q(gap);
    parts.vertices.push(vertex);
    parts.edges[0].vertices[0] = removed;
    [keeper, removed]
}

#[test]
fn named_corners_are_sewn_within_the_tolerance() {
    let tolerance = q("0.01");
    let sew = |parts: &Parts, pairs: &[[usize; 2]]| {
        sewn(
            &parts.laid(false)?,
            pairs,
            &tolerance,
            &mut Decider::default(),
        )
    };
    for gap in ["0", "0.005"] {
        let mut parts = tube();
        let pair = split(&mut parts, gap);
        assert!(solid(&parts).is_err());
        let (edit, repairs) = sew(&parts, &[pair]).unwrap();
        assert_eq!(repairs.len(), usize::from(gap != "0"));
        if let Some(NumericalRepair::VertexMoved {
            vertex,
            before,
            after,
            distance_upper_mm,
        }) = repairs.first()
        {
            assert_eq!(vertex, "split-endpoint");
            assert_ne!(before, after);
            assert!(*distance_upper_mm >= q(gap) && *distance_upper_mm <= tolerance);
        }
        let dec = &mut Decider::default();
        let shells = edit.solid_shells(dec).unwrap();
        let body = FittedBody::measured(edit, BodyKind::Solid, &shells, within("0.01"), dec);
        assert_eq!(counts(&body.unwrap()), [10, 24, 16]);
    }
    let mut parts = tube();
    let pair = split(&mut parts, "0.02");
    let refusal = sew(&parts, &[pair]).unwrap_err();
    assert_eq!(refusal.code, "numerical.repair-tolerance-exceeded");
    let mut parts = tube();
    let pair = split(&mut parts, "0");
    for pairs in [vec![pair, pair], vec![[0, 0]], vec![[0, usize::MAX]]] {
        let refusal = sew(&parts, &pairs).unwrap_err();
        assert_eq!(refusal.code, "numerical.invalid-definition");
    }
    let (found, work) = with_operation_budget(1, || sew(&parts, &[pair]));
    assert!(found.is_err() && work.exhausted);
}

/// Corners of the outside and of the hole of a tiny plate sewn into one leave two walls in
/// one place there.
#[test]
fn a_hole_sewn_to_the_outside_is_refused() {
    let parts = common::analytic::scaled(tube(), &q("0.001"));
    solid(&parts).unwrap();
    let find = |position: [&str; 3]| {
        let at = position.map(q);
        parts
            .vertices
            .iter()
            .position(|v| v.position == at)
            .unwrap()
    };
    let pairs = [
        [find(["0", "0", "0.001"]), find(["0.001", "0.001", "0.001"])],
        [
            find(["0.004", "0", "0.001"]),
            find(["0.003", "0.001", "0.001"]),
        ],
    ];
    let dec = &mut Decider::default();
    let edit = parts.laid(false).unwrap();
    let body = sewn(&edit, &pairs, &q("0.01"), dec).and_then(|(edit, _)| {
        let shells = edit.solid_shells(dec)?;
        FittedBody::measured(edit, BodyKind::Solid, &shells, within("0.01"), dec)
    });
    assert!(body.is_err());
}
