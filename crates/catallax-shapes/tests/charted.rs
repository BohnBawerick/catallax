//! Curves and surfaces known by their parameters: the binary64 form of each
//! against its exact enclosure, the image under a motion, the nearest point and
//! what a record gives back.

use catallax_numbers::{Ball, Decider, Rational, Real, transfer};
use catallax_shapes::binary64::vector::{V, cross, dot, length, sub, unit};
use catallax_shapes::binary64::{CurveForm, SurfaceForm, SurfaceSide};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, ChartedCurve, ChartedSurface, Circle, Curve, Cylinder,
    ExtrudedSurface, Hyperbola, Isometry, OffsetCurve, OffsetSurface, Parabola, Point3, RPoint3,
    RVector3, RevolvedSurface, Surface, TorusInside, Vector3,
};
use std::f64::consts::TAU;

fn q(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}
fn r(text: &str) -> Real {
    q(text).into()
}
fn p(x: &str, y: &str, z: &str) -> Point3 {
    Point3::new(r(x), r(y), r(z))
}
fn v(x: &str, y: &str, z: &str) -> Vector3 {
    Vector3::new(r(x), r(y), r(z))
}

fn spline(dec: &mut Decider) -> BSplineCurve {
    BSplineCurve::new(
        2,
        ["0", "0", "0", "1", "3", "3", "3"].map(q).to_vec(),
        vec![
            p("1", "0", "0"),
            p("2", "1", "0.5"),
            p("3", "0", "2"),
            p("5", "1", "3"),
        ],
        ["1", "0.8", "1.5", "1"].map(r).to_vec(),
        dec,
    )
    .unwrap()
}

fn circle(dec: &mut Decider) -> Curve {
    Curve::Circle(
        Circle::new(
            p("7", "0.5", "1"),
            v("0.1", "1", "0"),
            r("2.25"),
            v("1", "-0.1", "0"),
            dec,
        )
        .unwrap(),
    )
}

/// Every kind of curve, tilted and off the origin, with where to look at it.
fn curves(dec: &mut Decider) -> Vec<(&'static str, Curve, [f64; 2])> {
    let parabola = Parabola::new(
        p("1", "2", "3"),
        v("1", "2", "2"),
        v("2", "-1", "0"),
        r("0.7"),
        dec,
    );
    let hyperbola = Hyperbola::new(
        p("-1", "2", "3"),
        v("1", "2", "2"),
        v("2", "-1", "0"),
        r("2"),
        r("3"),
        dec,
    );
    let basis = Curve::BSpline(spline(dec));
    let offset = OffsetCurve::new(basis, v("0", "0.2", "1"), r("-0.25"), dec);
    vec![
        (
            "parabola",
            Curve::Charted(ChartedCurve::Parabola(parabola.unwrap())),
            [-1.5, 2.0],
        ),
        (
            "hyperbola",
            Curve::Charted(ChartedCurve::Hyperbola(hyperbola.unwrap())),
            [-1.0, 1.5],
        ),
        (
            "offset",
            Curve::Charted(ChartedCurve::Offset(offset.unwrap())),
            [0.0, 3.0],
        ),
    ]
}

/// Every kind of surface, with a rectangle of its parameters.
fn surfaces(dec: &mut Decider) -> Vec<(&'static str, Surface, [[f64; 2]; 2])> {
    let mut controls = Vec::new();
    for (i, x) in ["0", "2", "4"].iter().enumerate() {
        for (j, y) in ["0", "1.5", "3", "5"].iter().enumerate() {
            controls.push(p(x, y, if (i + j) % 2 == 0 { "1" } else { "1.6" }));
        }
    }
    let net = BSplineSurface::new(
        [2, 2],
        [
            ["0", "0", "0", "1", "1", "1"].map(q).to_vec(),
            ["0", "0", "0", "0.5", "1", "1", "1"].map(q).to_vec(),
        ],
        [3, 4],
        controls,
        [
            "1", "0.9", "1", "1.1", "1", "1.3", "1", "1", "0.8", "1", "1", "1",
        ]
        .map(r)
        .to_vec(),
        dec,
    )
    .unwrap();
    let net = ChartedSurface::Spline(net.into());
    let turned = RevolvedSurface::new(circle(dec), p("0", "0", "0"), v("0.2", "0", "1"), dec);
    let swept = ExtrudedSurface::new(Curve::BSpline(spline(dec)), v("0.3", "-2", "0.1"), dec);
    let inside = TorusInside::new(
        p("1", "1", "1"),
        v("1", "2", "2"),
        r("1"),
        r("3"),
        v("2", "-1", "0"),
        dec,
    );
    let beside = OffsetSurface::new(Surface::Charted(net.clone()), r("0.3"), dec);
    let wall = Cylinder::new(
        p("1", "0", "0"),
        v("1", "2", "2"),
        r("3"),
        v("2", "-1", "0"),
        dec,
    );
    let wall = OffsetSurface::new(Surface::Cylinder(wall.unwrap()), r("0.5"), dec);
    let end = (-1.0f64 / 3.0).acos();
    vec![
        ("spline", Surface::Charted(net), [[0.0, 1.0]; 2]),
        (
            "revolved",
            Surface::Charted(ChartedSurface::Revolved(turned.unwrap())),
            [[0.0, TAU]; 2],
        ),
        (
            "extruded",
            Surface::Charted(ChartedSurface::Extruded(swept.unwrap())),
            [[0.0, 3.0], [-1.0, 2.0]],
        ),
        (
            "inside",
            Surface::Charted(ChartedSurface::TorusInside(inside.unwrap())),
            [[0.0, TAU], [end, TAU - end]],
        ),
        (
            "offset",
            Surface::Charted(ChartedSurface::Offset(beside.unwrap())),
            [[0.0, 1.0]; 2],
        ),
        (
            "offset wall",
            Surface::Charted(ChartedSurface::Offset(wall.unwrap())),
            [[0.0, TAU], [-2.0, 2.0]],
        ),
    ]
}

fn mid(ball: [Ball; 3]) -> V {
    ball.map(|x| x.mid().to_f64_nearest())
}
fn ball(t: f64) -> Ball {
    Ball::from_rational(&Rational::from_f64_exact(t).unwrap(), 128)
}
fn grid([low, high]: [f64; 2], count: u32) -> impl Iterator<Item = f64> {
    (0..=count).map(move |k| low + (high - low) * f64::from(k) / f64::from(count))
}
fn close(a: V, b: V, by: f64, what: &str) {
    assert!(length(sub(a, b)) <= by, "{what}: {a:?} and {b:?}");
}

#[test]
fn a_form_is_where_the_definition_encloses_it() {
    let mut dec = Decider::default();
    for (name, curve, range) in curves(&mut dec) {
        let form = CurveForm::of(&curve, &mut dec).unwrap().unwrap();
        for t in grid(range, 13) {
            if let Some(exact) = curve.evaluate(&ball(t), &dec).unwrap() {
                close(form.point(t), mid(exact), 1e-13, name);
            } else {
                assert_eq!(name, "offset");
            }
            // The slope is what the points do.
            let h = 1e-5;
            let [_, d, _] = form.jet(t.clamp(range[0] + h, range[1] - h));
            let t = t.clamp(range[0] + h, range[1] - h);
            let step = sub(form.point(t + h), form.point(t - h)).map(|x| x / (2.0 * h));
            close(d, step, 1e-6 * (1.0 + length(d)), name);
        }
    }
    for (name, surface, [us, vs]) in surfaces(&mut dec) {
        let form = SurfaceForm::of(&surface, &mut dec).unwrap();
        for u in grid(us, 7) {
            for w in grid(vs, 9) {
                match surface.evaluate(&ball(u), &ball(w), &dec) {
                    Ok(exact) => close(form.point([u, w]), mid(exact), 1e-13, name),
                    Err(refusal) => {
                        assert!(name.starts_with("offset"));
                        assert_eq!(refusal.code, "shapes.no-enclosure");
                    }
                }
            }
        }
    }
}

#[test]
fn an_offset_is_square_to_what_it_is_beside() {
    let mut dec = Decider::default();
    let (basis, beside) = (
        CurveForm::of(&Curve::BSpline(spline(&mut dec)), &mut dec),
        &curves(&mut dec)[2].1,
    );
    let (basis, beside) = (
        basis.unwrap().unwrap(),
        CurveForm::of(beside, &mut dec).unwrap().unwrap(),
    );
    for t in grid([0.0, 3.0], 11) {
        let ([p, d, _], q) = (basis.jet(t), beside.point(t));
        assert!((length(sub(q, p)) - 0.25).abs() < 1e-13 && dot(sub(q, p), d).abs() < 1e-12);
        assert!(dot(sub(q, p), [0.0, 0.2, 1.0]).abs() < 1e-13);
        // A negative distance is against slope cross reference.
        assert!(dot(sub(q, p), cross(d, [0.0, 0.2, 1.0])) < 0.0);
    }
    let all = surfaces(&mut dec);
    let (basis, beside) = (
        SurfaceForm::of(&all[0].1, &mut dec).unwrap(),
        SurfaceForm::of(&all[4].1, &mut dec).unwrap(),
    );
    for u in grid([0.0, 1.0], 5) {
        for w in grid([0.0, 1.0], 5) {
            let way = sub(beside.point([u, w]), basis.point([u, w]));
            close(
                way,
                basis.normal([u, w]).unwrap().map(|x| 0.3 * x),
                1e-13,
                "offset",
            );
        }
    }
}

#[test]
fn a_motion_keeps_every_parameter_or_says_which_turn() {
    let mut dec = Decider::default();
    let map = Isometry::reflection(
        &RPoint3::new(q("1"), q("-2"), q("0.5")),
        &RVector3::new(q("1"), q("2"), q("-2")),
    )
    .unwrap();
    let n = unit([1.0, 2.0, -2.0]).unwrap();
    let image = |p: V| {
        let far = 2.0 * dot(sub(p, [1.0, -2.0, 0.5]), n);
        [p[0] - far * n[0], p[1] - far * n[1], p[2] - far * n[2]]
    };
    for (name, curve, range) in curves(&mut dec) {
        let moved = map.curve(&curve).unwrap();
        let (form, moved) = (
            CurveForm::of(&curve, &mut dec),
            CurveForm::of(&moved, &mut dec),
        );
        let (form, moved) = (form.unwrap().unwrap(), moved.unwrap().unwrap());
        for t in grid(range, 9) {
            close(moved.point(t), image(form.point(t)), 1e-12, name);
        }
    }
    let mut all = surfaces(&mut dec);
    let SurfaceForm::Round(..) = SurfaceForm::of(&all[5].1, &mut dec).unwrap() else {
        panic!("a wall beside a cylinder is a cylinder")
    };
    let Surface::Charted(ChartedSurface::Offset(wall)) = &all[5].1 else {
        unreachable!()
    };
    all.push(("cylinder", wall.basis().clone(), [[0.0, TAU], [-2.0, 2.0]]));
    for (name, surface, [us, vs]) in all {
        let turned = surface
            .mirrored_parameters()
            .map(|on| if on { -1.0 } else { 1.0 });
        let turns = ["inside", "cylinder", "offset wall"].contains(&name);
        assert_eq!(turned[0] < 0.0, turns, "{name}");
        let moved = SurfaceForm::of(&map.surface(&surface), &mut dec).unwrap();
        let form = SurfaceForm::of(&surface, &mut dec).unwrap();
        for u in grid(us, 5) {
            for w in grid(vs, 5) {
                let there = [turned[0] * u, turned[1] * w];
                close(moved.point(there), image(form.point([u, w])), 1e-12, name);
            }
        }
    }
}

#[test]
fn no_place_is_nearer_than_the_nearest() {
    let mut dec = Decider::default();
    let targets = [
        [0.0, 0.0, 0.0],
        [4.0, 1.0, -2.0],
        [-3.0, 6.0, 5.0],
        [2.0, 2.0, 1.0],
    ];
    for (name, curve, range) in curves(&mut dec) {
        let form = CurveForm::of(&curve, &mut dec).unwrap().unwrap();
        for target in targets {
            let found = form.nearest(range, target, || true).unwrap();
            assert!((range[0]..=range[1]).contains(&found.t), "{name}");
            let least = grid(range, 4000)
                .map(|t| length(sub(form.point(t), target)))
                .fold(f64::INFINITY, f64::min);
            assert!(
                found.gap <= least + 1e-9,
                "{name} {target:?}: {} over {least}",
                found.gap
            );
        }
    }
    for (name, surface, region) in surfaces(&mut dec) {
        let form = SurfaceForm::of(&surface, &mut dec).unwrap();
        for target in targets {
            let found = form.nearest(region, target, None, || true).unwrap().at;
            close(found.p, form.point(found.uv), 1e-12, name);
            // A swept surface has no end across, so its grid is only a part.
            let least = grid(region[0], 160)
                .flat_map(|u| grid(region[1], 160).map(move |w| [u, w]))
                .map(|uv| length(sub(form.point(uv), target)))
                .fold(f64::INFINITY, f64::min);
            assert!(
                found.gap <= least + 1e-9,
                "{name} {target:?}: {} over {least}",
                found.gap
            );
        }
    }
}

#[test]
fn a_surface_says_what_its_sides_are() {
    let mut dec = Decider::default();
    let near = [[0.0, 1.0]; 2];
    let all = surfaces(&mut dec);
    let sides =
        |i: usize, dec: &mut Decider| SurfaceForm::of(&all[i].1, dec).unwrap().sides(1e-9, near);
    assert_eq!(sides(0, &mut dec), [[SurfaceSide::Open; 2]; 2]);
    assert_eq!(sides(1, &mut dec), [[SurfaceSide::Joined(0.0); 2]; 2]);
    assert_eq!(sides(2, &mut dec), [[SurfaceSide::Open; 2]; 2]);
    let [around, over] = sides(3, &mut dec);
    assert_eq!(around, [SurfaceSide::Joined(0.0); 2]);
    assert!(
        over.iter()
            .all(|side| matches!(side, SurfaceSide::Point(size) if *size < 1e-12)),
        "{over:?}"
    );
    // A half circle that ends on the axis, given as a spline, turns to a ball.
    let arc = BSplineCurve::new(
        2,
        ["0", "0", "0", "1", "1", "1"].map(q).to_vec(),
        vec![p("0", "0", "-1"), p("2", "0", "0"), p("0", "0", "1")],
        ["1", "1", "1"].map(r).to_vec(),
        &mut dec,
    )
    .unwrap();
    let bulb = RevolvedSurface::new(
        Curve::BSpline(arc),
        p("0", "0", "0"),
        v("0", "0", "1"),
        &mut dec,
    );
    let bulb = Surface::Charted(ChartedSurface::Revolved(bulb.unwrap()));
    let [_, over] = SurfaceForm::of(&bulb, &mut dec).unwrap().sides(1e-9, near);
    assert_eq!(over, [SurfaceSide::Point(0.0); 2]);
}

#[test]
fn a_record_gives_every_kind_back() {
    let mut dec = Decider::default();
    for (name, curve, _) in curves(&mut dec) {
        let record = transfer::encode(&curve, &mut dec).unwrap();
        let read: Curve = transfer::decode(&record, &mut dec).unwrap();
        assert!(
            read.same_definition(&curve) && read.kind() == curve.kind(),
            "{name}"
        );
    }
    for (name, surface, _) in surfaces(&mut dec) {
        let record = transfer::encode(&surface, &mut dec).unwrap();
        let read: Surface = transfer::decode(&record, &mut dec).unwrap();
        assert!(
            read.same_definition(&surface) && read.kind() == surface.kind(),
            "{name}"
        );
    }
}

#[test]
fn a_definition_that_is_none_is_refused() {
    let mut dec = Decider::default();
    let code = |refusal: catallax_numbers::Refusal| refusal.code;
    let zero = || v("0", "0", "0");
    let line = || Curve::BSpline(spline(&mut Decider::default()));
    assert_eq!(
        code(ExtrudedSurface::new(line(), zero(), &mut dec).unwrap_err()),
        "shapes.zero-vector"
    );
    assert_eq!(
        code(RevolvedSurface::new(line(), p("0", "0", "0"), zero(), &mut dec).unwrap_err()),
        "shapes.zero-vector"
    );
    let ring = TorusInside::new(
        p("0", "0", "0"),
        v("0", "0", "1"),
        r("3"),
        r("1"),
        v("1", "0", "0"),
        &mut dec,
    );
    assert_eq!(code(ring.unwrap_err()), "shapes.torus-has-no-inside");
    let mut deep = line();
    let refused = (0..64).find_map(|_| {
        match OffsetCurve::new(deep.clone(), v("0", "0", "1"), r("0.1"), &mut dec) {
            Ok(next) => {
                deep = Curve::Charted(ChartedCurve::Offset(next));
                None
            }
            Err(refusal) => Some(refusal.code),
        }
    });
    assert_eq!(refused, Some("shapes.nested-definition"));
}
