//! Hidden-line views and viewer edges of several placed parts, checked by an
//! independent judge that knows the parts only as boxes, cylinders and rings.

use std::collections::BTreeSet;
use std::num::NonZeroUsize;

use catallax_app::DEFAULT_BUILD_WORK;
use catallax_app::views::{
    AssemblyView, DrawingCurve, DrawingPlacement, EdgeKind, PartDefinition, PartInstance,
    StrokeSource, VIEW_SAMPLED_MARK, VIEW_SPLIT_MARK, VIEW_UNCERTAIN_MARK, Visibility,
    assembly_drawing, assembly_edges, assembly_view, hidden_line_view,
};
use catallax_features::evaluate;
use catallax_numbers::{Answer, Decider, OperationWork, Real, set_threads, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Rotation};
use catallax_topology::{BodyId, Model, block, cylinder, torus};

const TARGET: u64 = 20_000_000;

type V3 = [f64; 3];

fn vector(x: i64, y: i64, z: i64) -> RVector3 {
    RVector3::new(x.into(), y.into(), z.into())
}

/// Turned about z by the rational quaternion `(w, 0, 0, k)`, then moved.
fn at(definition: usize, (w, k): (i64, i64), t: [i64; 3]) -> PartInstance {
    let turn = Rotation::from_quaternion(w.into(), 0.into(), 0.into(), k.into()).unwrap();
    let pose = Pose::from_rational(turn, vector(t[0], t[1], t[2]));
    PartInstance {
        definition,
        placement: Isometry::from(&pose),
    }
}

/// A part as the judge knows it, in part coordinates.
#[derive(Clone, Copy)]
enum Solid {
    /// From the origin to this corner.
    Box(V3),
    /// About z, by radius and height.
    Cylinder(f64, f64),
    /// About z, by the radii of its circle and of its tube.
    Ring(f64, f64),
}

/// Shrinks every solid, so that a ray along a face or an edge passes by.
const SKIN: f64 = 1e-6;

/// How deep in a ring a ray must pass to count: a fitted outline starts it a
/// few nanometres off the ring.
const RING_SKIN: f64 = 1e-5;

/// Whether the ray passes inside a ring. The depth in the tube changes no
/// faster than the ray runs, which rules out whole stretches at once.
fn meets_ring([around, tube]: [f64; 2], p: V3, d: V3) -> bool {
    let mut left = vec![(0.0, 100.0)];
    while let Some((from, to)) = left.pop() {
        let (middle, half) = ((from + to) / 2.0, (to - from) / 2.0);
        let q: V3 = std::array::from_fn(|k| p[k] + middle * d[k]);
        let depth = tube - (q[0].hypot(q[1]) - around).hypot(q[2]);
        if depth > RING_SKIN {
            return true;
        }
        if depth + half > RING_SKIN {
            left.extend([(from, middle), (middle, to)]);
        }
    }
    false
}

impl Solid {
    /// Whether the ray from `p` along `d` passes inside.
    fn meets(self, p: V3, d: V3) -> bool {
        if let Solid::Ring(around, tube) = self {
            return meets_ring([around, tube], p, d);
        }
        let (mut near, mut far) = (0.0_f64, f64::INFINITY);
        let mut slab = |p: f64, d: f64, lo: f64, hi: f64| {
            if d.abs() < 1e-12 {
                if p <= lo || p >= hi {
                    far = f64::NEG_INFINITY;
                }
            } else {
                let (a, b) = ((lo - p) / d, (hi - p) / d);
                near = near.max(a.min(b));
                far = far.min(a.max(b));
            }
        };
        match self {
            Solid::Box(size) => {
                for k in 0..3 {
                    slab(p[k], d[k], SKIN, size[k] - SKIN);
                }
            }
            Solid::Cylinder(radius, height) => {
                slab(p[2], d[2], SKIN, height - SKIN);
                let r = radius - SKIN;
                let a = d[0] * d[0] + d[1] * d[1];
                let b = p[0] * d[0] + p[1] * d[1];
                let c = p[0] * p[0] + p[1] * p[1] - r * r;
                if a < 1e-12 {
                    if c >= 0.0 {
                        return false;
                    }
                } else {
                    let root = b * b - a * c;
                    if root <= 0.0 {
                        return false;
                    }
                    near = near.max((-b - root.sqrt()) / a);
                    far = far.min((-b + root.sqrt()) / a);
                }
            }
            Solid::Ring(..) => unreachable!("answered above"),
        }
        far > near + SKIN
    }
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A point or direction carried back into part coordinates.
fn back(m: &DrawingPlacement, p: V3, point: bool) -> V3 {
    let q: V3 = std::array::from_fn(|k| p[k] - if point { m.translation[k] } else { 0.0 });
    std::array::from_fn(|c| (0..3).map(|r| m.matrix[r][c] * q[r]).sum())
}

/// A B-spline basis function by its definition (Piegl and Tiller, "The NURBS
/// Book", equation 2.5).
fn basis(knots: &[f64], i: usize, degree: usize, u: f64) -> f64 {
    if degree == 0 {
        return f64::from(u8::from(knots[i] <= u && u < knots[i + 1]));
    }
    let share = |part: f64, whole: f64| if whole > 0.0 { part / whole } else { 0.0 };
    share(u - knots[i], knots[i + degree] - knots[i]) * basis(knots, i, degree - 1, u)
        + share(
            knots[i + degree + 1] - u,
            knots[i + degree + 1] - knots[i + 1],
        ) * basis(knots, i + 1, degree - 1, u)
}

/// The point of a drawn curve a fraction `s` of the way along.
fn along(curve: &DrawingCurve, s: f64) -> V3 {
    let turn = |c: &V3, n: &V3, x: V3, r: f64, angle: f64| {
        let y = [
            n[1] * x[2] - n[2] * x[1],
            n[2] * x[0] - n[0] * x[2],
            n[0] * x[1] - n[1] * x[0],
        ];
        let (sin, cos) = angle.sin_cos();
        std::array::from_fn(|k| c[k] + r * (cos * x[k] + sin * y[k]))
    };
    match curve {
        DrawingCurve::Line { a, b } => std::array::from_fn(|k| a[k] + s * (b[k] - a[k])),
        DrawingCurve::Arc {
            center,
            normal,
            x_axis,
            radius,
            start_deg,
            end_deg,
        } => {
            let angle = (start_deg + s * (end_deg - start_deg)).to_radians();
            turn(center, normal, *x_axis, *radius, angle)
        }
        DrawingCurve::Circle {
            center,
            normal,
            radius,
        } => {
            let k = usize::from(normal[0].abs() > 0.9);
            let side: V3 =
                std::array::from_fn(|c| f64::from(u8::from(c == k)) - normal[k] * normal[c]);
            let size = dot(side, side).sqrt();
            let angle = std::f64::consts::TAU * s;
            turn(center, normal, side.map(|x| x / size), *radius, angle)
        }
        DrawingCurve::Nurbs {
            degree,
            knots,
            points,
            weights,
        } => {
            assert!(weights.is_empty());
            let (lo, hi) = (knots[*degree], knots[points.len()]);
            let u = lo + s * (hi - lo);
            let shares: Vec<f64> = (0..points.len())
                .map(|i| basis(knots, i, *degree, u))
                .collect();
            std::array::from_fn(|k| shares.iter().zip(points).map(|(n, p)| n * p[k]).sum())
        }
    }
}

/// Every decided stroke agrees with the judge along its whole length.
fn agrees(view: &AssemblyView, solids: &[Solid], instances: &[PartInstance], d: V3) -> usize {
    let standing: Vec<_> = view
        .instances
        .iter()
        .zip(instances)
        .map(|(shown, i)| (solids[i.definition], shown.placement))
        .collect();
    // Fractions off the round coordinates where one part's outline meets
    // another's and a single ray slips between them.
    judged(view, &standing, d, &[0.013, 0.31, 0.47, 0.83, 0.991])
}

/// As [`agrees`], with each solid and where it stands, at these fractions of
/// every stroke.
fn judged(
    view: &AssemblyView,
    standing: &[(Solid, DrawingPlacement)],
    d: V3,
    steps: &[f64],
) -> usize {
    let n = dot(d, d).sqrt();
    let d = d.map(|x| x / n);
    let drawn = assembly_drawing(view, &mut Decider::default())
        .unwrap()
        .value;
    assert_eq!(drawn.len(), view.strokes.len());
    let mut judged = 0;
    for (s, drawn) in view.strokes.iter().zip(&drawn) {
        if s.stroke.visibility == Visibility::Uncertain {
            continue;
        }
        let curve = &drawn.as_ref().unwrap().curve;
        for &step in steps {
            let p = along(curve, step);
            let by = standing
                .iter()
                .position(|(solid, m)| solid.meets(back(m, p, true), back(m, d, false)));
            assert_eq!(
                by.is_some(),
                s.stroke.visibility == Visibility::Hidden,
                "instance {} {:?} at {p:?}, hidden by {by:?}",
                s.instance,
                s.stroke.source
            );
        }
        judged += 1;
    }
    judged
}

fn run(
    definitions: &[PartDefinition],
    instances: &[PartInstance],
    d: &RVector3,
    allowance: u64,
) -> (Answer<AssemblyView>, OperationWork) {
    let (answer, work) = with_operation_budget(allowance, || {
        assembly_view(definitions, instances, d, TARGET, &mut Decider::default())
    });
    (answer.unwrap(), work)
}

/// The view at 1 and 4 threads, the same in every handle and unit of work.
fn steady(
    definitions: &[PartDefinition],
    instances: &[PartInstance],
    d: &RVector3,
) -> (Answer<AssemblyView>, OperationWork) {
    let record = |view: &AssemblyView| format!("{:?}", view.strokes);
    set_threads(NonZeroUsize::new(1));
    let started = std::time::Instant::now();
    let (first, work) = run(definitions, instances, d, TARGET);
    let took = started.elapsed();
    set_threads(NonZeroUsize::new(4));
    let (second, again) = run(definitions, instances, d, TARGET);
    set_threads(None);
    assert_eq!(record(&first.value), record(&second.value));
    assert_eq!(first.marks, second.marks);
    assert_eq!(work.used, again.used);
    assert!(!work.exhausted);
    eprintln!(
        "{d:?}: {} strokes, {} views, {} work, {took:?}",
        first.value.strokes.len(),
        first.value.views.len(),
        work.used
    );
    (first, work)
}

fn marked(answer: &Answer<AssemblyView>, code: &str) -> bool {
    answer.marks.iter().any(|m| m.code == code)
}

/// A plate, two sizes of block and a pin.
fn parts(model: &mut Model) -> ([BodyId; 4], [Solid; 4]) {
    let pose = Pose::identity();
    let bodies = [
        block(model, [40.into(), 40.into(), 10.into()], &pose).unwrap(),
        block(model, [10.into(), 10.into(), 10.into()], &pose).unwrap(),
        block(model, [8.into(), 6.into(), 14.into()], &pose).unwrap(),
        cylinder(model, 4.into(), 30.into(), &pose).unwrap(),
    ];
    let solids = [
        Solid::Box([40.0, 40.0, 10.0]),
        Solid::Box([10.0, 10.0, 10.0]),
        Solid::Box([8.0, 6.0, 14.0]),
        Solid::Cylinder(4.0, 30.0),
    ];
    (bodies, solids)
}

/// On the plate: a block at the back left, a pin, and the same block a quarter
/// turn round in front of the pin's right half, over x 30 to 40. Under it, a
/// third copy flush with its front left corner, and beside it the pin's mirror
/// image.
fn stack() -> [PartInstance; 6] {
    let mirror = Isometry::reflection(&RPoint3::origin(), &vector(1, 0, 0)).unwrap();
    [
        at(0, (1, 0), [0, 0, 0]),
        at(1, (1, 0), [5, 25, 10]),
        at(1, (1, 1), [40, 2, 10]),
        at(3, (1, 0), [30, 20, 10]),
        at(1, (1, 0), [0, 0, -10]),
        PartInstance {
            definition: 3,
            placement: mirror.then(&at(3, (1, 0), [50, -10, 0]).placement),
        },
    ]
}

/// What each instance shows: its strokes' sources and visibility.
fn shown(view: &AssemblyView) -> Vec<(usize, StrokeSource, Visibility)> {
    let strokes = view.strokes.iter();
    strokes
        .map(|s| (s.instance, s.stroke.source, s.stroke.visibility))
        .collect()
}

#[test]
fn touching_and_overlapping_parts_hide_each_other_exactly() {
    let mut model = Model::new();
    let (bodies, solids) = parts(&mut model);
    let definitions = bodies.map(|body| PartDefinition {
        model: &model,
        body,
    });
    let instances = stack();
    let front = vector(0, -1, 0);
    let (answer, _) = steady(&definitions, &instances, &front);
    let view = &answer.value;
    assert!(answer.marks.is_empty(), "{:?}", answer.marks);
    agrees(view, &solids, &instances, [0.0, -1.0, 0.0]);
    // The turned block is seen from another side; its two other copies share
    // one view.
    assert_eq!(view.views.len(), 4);
    assert_eq!(view.instances[1].view, view.instances[4].view);
    // The pin's left outline is whole; its right one is hidden exactly as high
    // as the block stands, 10 of its 30.
    let pin = &view.views[view.instances[3].view];
    let mut outline: Vec<(f64, String, String, Visibility)> = view
        .strokes
        .iter()
        .filter(|s| s.instance == 3 && matches!(s.stroke.source, StrokeSource::Contour(_)))
        .map(|s| {
            let [a, b] = [s.stroke.start, s.stroke.end]
                .map(|p| pin.model.geom().position(p.unwrap()).as_rational().unwrap());
            assert_eq!(s.faces.len(), 1);
            let (lo, hi) = if a.z < b.z {
                (&a.z, &b.z)
            } else {
                (&b.z, &a.z)
            };
            (
                a.x.to_f64_nearest(),
                lo.to_string(),
                hi.to_string(),
                s.stroke.visibility,
            )
        })
        .collect();
    outline.sort_by(|a, b| (a.0, &a.1).partial_cmp(&(b.0, &b.1)).unwrap());
    let known = |x: f64, lo: &str, hi: &str, v| (x, lo.to_string(), hi.to_string(), v);
    assert_eq!(
        outline,
        [
            known(-4.0, "0", "30", Visibility::Visible),
            known(4.0, "0", "10", Visibility::Hidden),
            known(4.0, "10", "30", Visibility::Visible),
        ]
    );

    for (d, d64) in [
        (vector(0, 0, 1), [0.0, 0.0, 1.0]),
        (vector(1, -1, 1), [1.0, -1.0, 1.0]),
        (vector(-2, 3, 1), [-2.0, 3.0, 1.0]),
        (vector(1, 2, -2), [1.0, 2.0, -2.0]),
    ] {
        let (answer, _) = steady(&definitions, &instances, &d);
        assert!(!marked(&answer, VIEW_UNCERTAIN_MARK));
        assert!(!marked(&answer, VIEW_SPLIT_MARK), "{d:?}");
        let judged = agrees(&answer.value, &solids, &instances, d64);
        assert_eq!(judged, answer.value.strokes.len());
        // A part by itself gives its own view, stroke for stroke.
        let alone = run(&definitions, &instances[..1], &d, TARGET).0.value;
        let own = hidden_line_view(&model, bodies[0], &d, &mut Decider::default())
            .unwrap()
            .value;
        let strokes: Vec<_> = alone.strokes.iter().map(|s| &s.stroke).collect();
        assert_eq!(
            format!("{strokes:?}"),
            format!("{:?}", own.strokes.iter().collect::<Vec<_>>())
        );
    }
}

#[test]
fn scattered_parts_that_run_into_each_other_agree_with_the_judge() {
    let mut model = Model::new();
    let (bodies, solids) = parts(&mut model);
    let definitions = bodies.map(|body| PartDefinition {
        model: &model,
        body,
    });
    let turns = [(1, 0), (2, 1), (3, 1), (1, 1)];
    // In the last scene a visible stretch of a pin's rim passes the rim's own
    // start, and a part nearer the viewer hides some of it.
    for scene in [0_i64, 1, 8] {
        let mut instances = Vec::new();
        for (k, turn) in (0..9).zip([0, 1, 3].iter().cycle()) {
            let height = [0, 32, -31][usize::try_from(k % 3).unwrap()];
            let place = [(7 * k + 3 * scene) % 31, (11 * k + 5 * scene) % 29, height];
            instances.push(at(3, turns[*turn], place));
        }
        for k in 0..6_i64 {
            let turn = turns[usize::try_from((k + scene) % 4).unwrap()];
            let place = [
                (13 * k + 7 * scene) % 37 - 4,
                (17 * k + scene) % 33 - 6,
                (19 * k + 4 * scene) % 60 - 20,
            ];
            instances.push(at(1 + usize::try_from(k % 2).unwrap(), turn, place));
        }
        for (d, d64) in [
            (vector(3, 2, -1), [3.0, 2.0, -1.0]),
            (vector(1, -2, 1), [1.0, -2.0, 1.0]),
            (vector(-2, -3, 5), [-2.0, -3.0, 5.0]),
        ] {
            let (answer, _) = run(&definitions, &instances, &d, DEFAULT_BUILD_WORK);
            let judged = agrees(&answer.value, &solids, &instances, d64);
            assert_eq!(judged, answer.value.strokes.len());
        }
    }
}

/// Rings whose outlines and edges turn back, cross and touch on the sheet.
#[test]
fn rings_hide_and_show_exactly_what_the_judge_sees() {
    let pose = |[w, x, y, z]: [i64; 4], t: [i64; 3]| {
        let turn = Rotation::from_quaternion(w.into(), x.into(), y.into(), z.into()).unwrap();
        Pose::from_rational(turn, vector(t[0], t[1], t[2]))
    };
    let ring = Solid::Ring;
    let scenes = [
        // The pin's lower rim is seen edge on and turns back in front of the
        // ring, which hides part of it.
        (
            vec![
                (Solid::Cylinder(3.0, 25.0), [1, 0, 0, 1], [-12, -4, -8]),
                (ring(8.0, 2.0), [1, 0, 1, 0], [0, -4, -8]),
            ],
            [3, 4, 0],
            8,
        ),
        // The hole's outline crosses itself between its cusps.
        (
            vec![(ring(6.0, 3.0), [2, 1, 0, 0], [-7, -6, 9])],
            [1, 1, 0],
            5,
        ),
        // The hole just closes: its near and far outlines touch at one point.
        (
            vec![(ring(3.0, 1.0), [1, 1, 0, 0], [12, -3, 12])],
            [2, -1, 2],
            3,
        ),
        // The far outline is hidden on both sides of a touch, as one stroke.
        (
            vec![(ring(3.0, 2.0), [1, 0, 0, 0], [-1, 0, -11])],
            [2, -1, 2],
            3,
        ),
    ];
    let steps: Vec<f64> = (0..20).map(|k| (f64::from(k) + 0.37) / 20.0).collect();
    for (parts, d, strokes) in scenes {
        let mut model = Model::new();
        let mut bodies = Vec::new();
        let mut standing = Vec::new();
        for (solid, turn, t) in parts {
            let place = pose(turn, t);
            #[allow(clippy::cast_possible_truncation)]
            let size = |x: f64| (x as i64).into();
            bodies.push(
                match solid {
                    Solid::Ring(around, tube) => {
                        torus(&mut model, size(around), size(tube), &place)
                    }
                    Solid::Cylinder(radius, height) => {
                        cylinder(&mut model, size(radius), size(height), &place)
                    }
                    Solid::Box(_) => unreachable!("no box here"),
                }
                .unwrap(),
            );
            let turned = Isometry::from(&place);
            let stands = DrawingPlacement {
                matrix: turned
                    .matrix()
                    .each_ref()
                    .map(|row| row.each_ref().map(Real::to_f64)),
                translation: t.map(|x| x as f64),
                reversing: false,
            };
            standing.push((solid, stands));
        }
        // The parts stand in place already: the search runs where they are.
        let definitions: Vec<PartDefinition> = bodies
            .iter()
            .map(|&body| PartDefinition {
                model: &model,
                body,
            })
            .collect();
        let instances: Vec<PartInstance> =
            (0..bodies.len()).map(|k| at(k, (1, 0), [0; 3])).collect();
        let (answer, _) = steady(&definitions, &instances, &vector(d[0], d[1], d[2]));
        let decided = judged(&answer.value, &standing, d.map(|x| x as f64), &steps);
        assert_eq!(decided, answer.value.strokes.len(), "{d:?}");
        // A stray piece at a touch can be too shallow for the judge to see.
        assert_eq!(decided, strokes, "{d:?}");
    }
}

/// A ring's far outline touches itself where its stroke starts and ends: it
/// is one hidden stroke there, with no dash between two cuts at the touch.
#[test]
fn a_touch_at_the_start_of_a_closed_outline_is_one_cut() {
    for (around, tube, d) in [
        (15_i64, 9_i64, [4, 0, 3]),
        (20, 12, [4, 0, 3]),
        (25, 20, [3, 0, 4]),
        (30, 24, [3, 0, 4]),
        (17, 8, [15, 0, 8]),
    ] {
        let mut model = Model::new();
        let body = torus(&mut model, around.into(), tube.into(), &Pose::identity()).unwrap();
        let definitions = [PartDefinition {
            model: &model,
            body,
        }];
        let (answer, _) = steady(
            &definitions,
            &[at(0, (1, 0), [0; 3])],
            &vector(d[0], d[1], d[2]),
        );
        let seen: Vec<Visibility> = answer
            .value
            .strokes
            .iter()
            .map(|s| s.stroke.visibility)
            .collect();
        // The near outline, then the far one in its hidden and visible parts.
        assert_eq!(
            seen,
            [Visibility::Visible, Visibility::Hidden, Visibility::Visible],
            "ring {around}/{tube} along {d:?}"
        );
    }
}

/// A 200-part assembly: one plate, 99 blocks of two sizes in four turns and
/// 100 pins, some standing on blocks and some on the plate.
fn generated() -> Vec<PartInstance> {
    let mut instances = vec![at(0, (1, 0), [0, 0, 0])];
    let turns = [(1, 0), (2, 1), (1, 1), (3, 1)];
    for k in 0..99_i64 {
        let (x, y) = (k % 10, k / 10);
        let turn = turns[usize::try_from((x + 3 * y) % 4).unwrap()];
        let size = 1 + usize::from((x + y) % 3 == 0);
        instances.push(at(size, turn, [24 * x + 14, 24 * y + 2, 10]));
    }
    for k in 0..100_i64 {
        let (x, y) = (k % 10, k / 10);
        instances.push(at(3, (1, 0), [24 * x + 2, 24 * y + 18, 10]));
    }
    instances
}

#[test]
fn a_generated_assembly_of_200_parts_fits_the_target() {
    let mut model = Model::new();
    let (mut bodies, mut solids) = parts(&mut model);
    bodies[0] = block(
        &mut model,
        [260.into(), 260.into(), 10.into()],
        &Pose::identity(),
    )
    .unwrap();
    solids[0] = Solid::Box([260.0, 260.0, 10.0]);
    let definitions = bodies.map(|body| PartDefinition {
        model: &model,
        body,
    });
    let instances = generated();
    assert_eq!(instances.len(), 200);
    let named = |view: &AssemblyView| -> BTreeSet<(usize, StrokeSource)> {
        let strokes = view.strokes.iter();
        strokes.map(|s| (s.instance, s.stroke.source)).collect()
    };
    for (d, d64) in [
        (vector(1, -2, 1), [1.0, -2.0, 1.0]),
        (vector(0, -1, 0), [0.0, -1.0, 0.0]),
    ] {
        let (answer, work) = steady(&definitions, &instances, &d);
        let view = &answer.value;
        assert!(!marked(&answer, VIEW_UNCERTAIN_MARK));
        assert!(view.views.len() <= 1 + 2 * 4 + 1);
        agrees(view, &solids, &instances, d64);

        // A quarter of that work: every stroke is still there, the undecided
        // ones marked, and what is decided is right.
        let (short, _) = run(&definitions, &instances, &d, work.used / 4);
        assert!(marked(&short, VIEW_UNCERTAIN_MARK));
        assert_eq!(named(view), named(&short.value));
        let judged = agrees(&short.value, &solids, &instances, d64);
        assert!(judged > 0 && judged < short.value.strokes.len());
    }
}

fn built(source: &str) -> (Model, BodyId) {
    let recipe = Recipe::parse(source).unwrap();
    let (built, _) = with_operation_budget(DEFAULT_BUILD_WORK, || {
        evaluate(&recipe, &mut Decider::default())
    });
    let built = built.unwrap();
    (built.model, built.result)
}

#[test]
fn a_part_with_unknown_outlines_is_drawn_from_its_mesh() {
    // The housing's fillet bands have no contour generators yet. Along z its
    // flange spans |x| < 22 at 0 < y < 5 and its boss |x| < 12 up to y = 30.
    let (housing, body) = built(include_str!("../../../parts/P5-flanged-housing.json"));
    let mut model = Model::new();
    let size = [120.into(), 12.into(), 2.into()];
    let bar = block(&mut model, size, &Pose::identity()).unwrap();
    let definitions = [
        PartDefinition {
            model: &housing,
            body,
        },
        PartDefinition {
            model: &model,
            body: bar,
        },
    ];
    // One bar behind the housing, and one beside it.
    let instances = [
        at(0, (1, 0), [0, 0, 0]),
        at(1, (1, 0), [-60, 2, -40]),
        at(1, (1, 0), [-60, 40, -40]),
    ];
    let up = vector(0, 0, 1);
    // With no allowance around the call, each part has its own.
    let alone = |threads, part_work| {
        set_threads(NonZeroUsize::new(threads));
        let mut dec = Decider::default();
        let answer = assembly_view(&definitions, &instances, &up, part_work, &mut dec).unwrap();
        set_threads(None);
        answer
    };
    let answer = alone(1, DEFAULT_BUILD_WORK);
    let again = alone(4, DEFAULT_BUILD_WORK);
    assert_eq!(answer.marks, again.marks);
    let strokes = |a: &Answer<AssemblyView>| format!("{:?}", a.value.strokes);
    assert_eq!(strokes(&answer), strokes(&again));
    // Too little for the housing's own view, enough for the bars'.
    let short = alone(1, 100_000);
    let missing = short.value.instances[0].refused.as_ref().unwrap();
    assert_eq!(missing.code, "application.work-limit");
    // The housing is still there: each of its edges, undecided.
    let housing_strokes: Vec<_> = short
        .value
        .strokes
        .iter()
        .filter(|s| s.instance == 0)
        .collect();
    let edges: Vec<_> = housing
        .edges_of_body(body)
        .into_iter()
        .map(StrokeSource::Edge)
        .collect();
    assert_eq!(
        housing_strokes
            .iter()
            .map(|s| s.stroke.source)
            .collect::<Vec<_>>(),
        edges
    );
    assert!(
        housing_strokes
            .iter()
            .all(|s| s.stroke.visibility == Visibility::Uncertain && !s.faces.is_empty())
    );
    let drawn = assembly_drawing(&short.value, &mut Decider::default()).unwrap();
    assert!(drawn.value.iter().all(Result::is_ok));

    for (answer, whole) in [(&answer, true), (&short, false)] {
        // With the work to finish, nothing is left undecided.
        assert_eq!(marked(answer, VIEW_SAMPLED_MARK), whole);
        assert_eq!(marked(answer, VIEW_UNCERTAIN_MARK), !whole);
        let drawn = assembly_drawing(&answer.value, &mut Decider::default()).unwrap();
        let mut found = BTreeSet::new();
        for (s, drawn) in answer.value.strokes.iter().zip(&drawn.value) {
            if s.instance == 0 {
                continue;
            }
            for step in [0.013, 0.47, 0.991] {
                let [x, y, _] = along(&drawn.as_ref().unwrap().curve, step);
                let behind = s.instance == 1 && x.abs() < if y < 4.9 { 21.9 } else { 11.9 };
                if behind {
                    assert_ne!(s.stroke.visibility, Visibility::Visible, "{x} {y}");
                } else if s.instance == 2 || x.abs() > 22.1 {
                    assert_ne!(s.stroke.visibility, Visibility::Hidden, "{x} {y}");
                }
            }
            found.insert((s.instance, s.stroke.visibility));
        }
        if whole {
            assert!(found.contains(&(1, Visibility::Visible)));
            assert!(!found.contains(&(2, Visibility::Uncertain)), "{found:?}");
        } else {
            assert!(found.contains(&(1, Visibility::Uncertain)));
        }
    }
}

#[test]
fn a_viewer_gets_each_parts_edges_once() {
    let (model, body) = built(include_str!("../../../parts/P1-bracket.json"));
    let definitions = [PartDefinition {
        model: &model,
        body,
    }];
    let instances: Vec<PartInstance> = (0..50).map(|k| at(0, (2, 1), [200 * k, 0, 7])).collect();
    let edges = |instances: &[PartInstance]| {
        let (answer, work) = with_operation_budget(TARGET, || {
            assembly_edges(&definitions, instances, &mut Decider::default())
        });
        (answer.unwrap().value, work.used)
    };
    let (one, single) = edges(&instances[..1]);
    let (all, work) = edges(&instances);
    assert_eq!(work, single);
    assert_eq!((all.definitions.len(), all.instances.len()), (1, 50));
    let part = &all.definitions[0];
    assert_eq!(part.len(), one.definitions[0].len());
    let listed: Vec<_> = part.iter().map(|e| e.edge).collect();
    assert_eq!(listed, model.edges_of_body(body));
    assert!(part.iter().all(|e| e.drawn.is_ok() && e.faces.len() == 2));
    // The slot's ends run smoothly into its walls along four edges.
    let count = |kind| part.iter().filter(|e| e.kind == kind).count();
    assert_eq!(count(EdgeKind::Smooth), 4);
    assert_eq!(count(EdgeKind::Sharp), part.len() - 4);
    let placed = all.instances[49].placement;
    let moved = placed.point([5.0, 0.0, 1.0]);
    for (x, y) in moved.iter().zip([9803.0, 4.0, 8.0]) {
        assert!((x - y).abs() < 1e-9, "{moved:?}");
    }
}

#[test]
fn each_part_view_and_instance_has_the_allowance_to_itself() {
    let mut model = Model::new();
    let (bodies, _) = parts(&mut model);
    let definitions = bodies.map(|body| PartDefinition {
        model: &model,
        body,
    });
    let instances = stack();
    let d = vector(1, -1, 1);
    let (shared, work) = run(&definitions, &instances, &d, TARGET);
    // With no allowance around the call, a third of the work the whole view
    // takes is enough for every part view and instance.
    let part_work = work.used / 3;
    let mut dec = Decider::default();
    let alone = assembly_view(&definitions, &instances, &d, part_work, &mut dec).unwrap();
    assert!(!marked(&alone, VIEW_UNCERTAIN_MARK));
    assert_eq!(shown(&alone.value), shown(&shared.value));
}

#[test]
fn a_shared_allowance_of_any_size_still_gives_every_instance_its_edges() {
    let mut model = Model::new();
    let (bodies, _) = parts(&mut model);
    let definitions = bodies.map(|body| PartDefinition {
        model: &model,
        body,
    });
    // Turned 30 degrees: placing each instance then takes work too.
    let mut dec = Decider::default();
    let turn =
        Isometry::around_axis(&RPoint3::origin(), &vector(0, 0, 1), &30.into(), &mut dec).unwrap();
    let instances = stack().map(|i| PartInstance {
        definition: i.definition,
        placement: i.placement.then(&turn),
    });
    let d = vector(1, -2, 1);
    let (full, work) = run(&definitions, &instances, &d, u64::MAX / 2);
    let edges = |view: &AssemblyView| -> BTreeSet<(usize, StrokeSource)> {
        let strokes = view.strokes.iter().map(|s| (s.instance, s.stroke.source));
        strokes
            .filter(|s| matches!(s.1, StrokeSource::Edge(_)))
            .collect()
    };
    let limits = [0, 1, 100, 1_000].into_iter();
    for limit in limits.chain((1..40).map(|k| work.used / 40 * k)) {
        let (short, spent) = run(&definitions, &instances, &d, limit);
        assert!(!spent.exhausted, "{limit}");
        assert!(
            edges(&full.value).is_subset(&edges(&short.value)),
            "{limit}"
        );
        for (a, b) in full.value.instances.iter().zip(&short.value.instances) {
            for (x, y) in a
                .placement
                .point([10.0; 3])
                .iter()
                .zip(b.placement.point([10.0; 3]))
            {
                assert!((x - y).abs() < 1e-9, "{limit}");
            }
        }
        if limit == 0 {
            let strokes = short.value.strokes.iter();
            assert!({ strokes }.all(|s| s.stroke.visibility == Visibility::Uncertain));
        }
    }
}

#[test]
fn an_instance_that_runs_out_leaves_the_next_its_try() {
    let mut model = Model::new();
    let (bodies, _) = parts(&mut model);
    let definitions = bodies.map(|body| PartDefinition {
        model: &model,
        body,
    });
    // The stack, and after it a block behind another well away from it.
    let mut instances = stack().to_vec();
    instances.push(at(1, (1, 0), [500, 0, 0]));
    instances.push(at(2, (1, 0), [501, 20, 0]));
    let d = vector(1, -2, 1);
    let (full, work) = run(&definitions, &instances, &d, u64::MAX / 2);
    let (short, _) = run(&definitions, &instances, &d, work.used / 2);
    let pair =
        |view: &AssemblyView| -> Vec<_> { shown(view).into_iter().filter(|s| s.0 >= 6).collect() };
    let uncertain = |s: &(usize, StrokeSource, Visibility)| s.2 == Visibility::Uncertain;
    assert!(shown(&short.value).iter().any(|s| s.0 < 6 && uncertain(s)));
    assert!(pair(&full.value).iter().any(|s| s.2 == Visibility::Hidden));
    assert_eq!(pair(&short.value), pair(&full.value));
}
