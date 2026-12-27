//! Gaps between parts in any position: gears stacked, on tilted and on crossed
//! shafts, and turned by angles with roots in them. Every gap is compared with
//! distances sampled on formulas that share nothing with the kernel.

mod spline_parts;

use catallax_app::queries::{BodyRelation, body_relation};
use catallax_features::evaluate;
use catallax_measure::Accuracy;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Rotation, Vector3};
use catallax_topology::transformed_body;
use serde_json::Value;
use spline_parts::*;

type V = [f64; 3];
/// A face as a map of the unit square.
type Face = Box<dyn Fn(f64, f64) -> V>;

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

/// The walls and caps of an upright part whose outline can be seen whole from
/// the origin.
fn upright(outline: &[Value], height: f64) -> Vec<Face> {
    let mut faces: Vec<Face> = Vec::new();
    for segment in outline {
        let own = segment.clone();
        faces.push(Box::new(move |u, v| {
            let p = place(&own, u).0;
            [p[0], p[1], height * v]
        }));
        for z in [0.0, height] {
            let own = segment.clone();
            faces.push(Box::new(move |u, v| {
                let p = place(&own, u).0;
                [p[0] * v, p[1] * v, z]
            }));
        }
    }
    faces
}

fn moved(faces: Vec<Face>, matrix: [V; 3], to: V) -> Vec<Face> {
    faces
        .into_iter()
        .map(|face| -> Face {
            Box::new(move |u, v| {
                let p = face(u, v);
                std::array::from_fn(|i| (0..3).map(|k| matrix[i][k] * p[k]).sum::<f64>() + to[i])
            })
        })
        .collect()
}

fn far(p: V, q: V) -> f64 {
    ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
}

/// The least distance of two sets of faces: a grid on every face, then ever
/// finer steps from the nearest places of the nearest pairs of faces.
fn sampled(a: &[Face], b: &[Face]) -> f64 {
    const N: usize = 8;
    type Places = Vec<([f64; 2], V)>;
    let grid = |faces: &[Face]| -> Vec<(Places, [V; 2])> {
        let mut out = Vec::new();
        for face in faces {
            let mut places = Vec::new();
            for i in 0..=N {
                for j in 0..=N {
                    let at = [i as f64 / N as f64, j as f64 / N as f64];
                    places.push((at, face(at[0], at[1])));
                }
            }
            let ends = [f64::min, f64::max].map(|pick: fn(f64, f64) -> f64| {
                [0, 1, 2].map(|k| places.iter().map(|p| p.1[k]).reduce(pick).unwrap())
            });
            out.push((places, ends));
        }
        out
    };
    let (ga, gb) = (grid(a), grid(b));
    let boxes = |p: &[V; 2], q: &[V; 2]| {
        let gap = |k: usize| (q[0][k] - p[1][k]).max(p[0][k] - q[1][k]).max(0.0);
        (gap(0).powi(2) + gap(1).powi(2) + gap(2).powi(2)).sqrt()
    };
    let mut order: Vec<(f64, usize, usize)> = Vec::new();
    for (i, p) in ga.iter().enumerate() {
        for (j, q) in gb.iter().enumerate() {
            order.push((boxes(&p.1, &q.1), i, j));
        }
    }
    order.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut least = f64::INFINITY;
    let mut near: Vec<(f64, usize, usize, [f64; 4])> = Vec::new();
    for (apart, i, j) in order {
        // A face bends past the box of its grid by less than this.
        if apart > least + 0.2 {
            break;
        }
        let mut best = (f64::INFINITY, [0.0; 4]);
        for p in &ga[i].0 {
            for q in &gb[j].0 {
                let d = far(p.1, q.1);
                if d < best.0 {
                    best = (d, [p.0[0], p.0[1], q.0[0], q.0[1]]);
                }
            }
        }
        least = least.min(best.0);
        near.push((best.0, i, j, best.1));
    }
    near.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut best = least;
    for (mut d, i, j, mut x) in near.into_iter().take(40) {
        let value = |x: [f64; 4]| far(a[i](x[0], x[1]), b[j](x[2], x[3]));
        let mut step = 1.0 / N as f64;
        while step > 1e-10 {
            let from = x;
            let before = d;
            for k in 0..5_usize.pow(4) {
                let mut y = from;
                for (axis, value) in y.iter_mut().enumerate() {
                    let by = (k / 5_usize.pow(axis as u32)) % 5;
                    *value = (*value + step * (by as f64 - 2.0) / 2.0).clamp(0.0, 1.0);
                }
                let e = value(y);
                if e < d {
                    (d, x) = (e, y);
                }
            }
            if d >= before {
                step /= 3.0;
            }
        }
        best = best.min(d);
    }
    best
}

/// Relates two equal upright parts, the second moved, and checks the gap.
fn gap_is(name: &str, outline: &[Value], height: f64, map: &Isometry) {
    let mut steps = prism("a", height, outline, &[]).to_vec();
    steps.extend(prism("b", height, outline, &[]));
    let recipe = catallax_app::soliddraft::convert(&part(steps, "b"))
        .unwrap()
        .recipe;
    let mut built = evaluate(&recipe, &mut Decider::default()).unwrap();
    let [a, b] = ["a", "b"].map(|name| built.bodies[&StepId::new(name.to_string()).unwrap()]);
    let b = transformed_body(&mut built.model, b, map, Clone::clone);
    let column = |k: usize| {
        let unit = [0, 1, 2].map(|i| Rational::from_i64(i64::from(i == k)));
        let v = map.apply_vector(
            &RVector3::new(unit[0].clone(), unit[1].clone(), unit[2].clone()).to_real(),
        );
        [v.x.to_f64(), v.y.to_f64(), v.z.to_f64()]
    };
    let columns = [column(0), column(1), column(2)];
    let matrix = [0, 1, 2].map(|i| [0, 1, 2].map(|k| columns[k][i]));
    let to = &map.translation;
    let to = [to.x.to_f64(), to.y.to_f64(), to.z.to_f64()];
    let expected = sampled(
        &upright(outline, height),
        &moved(upright(outline, height), matrix, to),
    );
    let start = std::time::Instant::now();
    let (answer, work) = with_operation_budget(WORK, || {
        body_relation(
            &built.model,
            a,
            b,
            &Accuracy::default(),
            &mut Decider::default(),
        )
    });
    eprintln!("{name}: answered in {:?}, {work:?}", start.elapsed());
    let value = answer
        .unwrap_or_else(|error| panic!("{name}: {error:?}, sampled {expected}"))
        .value;
    let BodyRelation::Clear { gap } = value else {
        panic!("{name}: {value:?}, sampled {expected}");
    };
    let (lo, hi) = (gap.lo.to_f64_nearest(), gap.hi.to_f64_nearest());
    eprintln!("{name}: {lo} to {hi}, sampled {expected}");
    assert!(lo <= expected + 1e-11, "{name}: {lo} is above {expected}");
    close(name, lo, expected, 1e-7);
    close(name, hi, expected, 1e-7);
}

fn posed(turn: [&str; 4], to: [&str; 3]) -> Isometry {
    let [w, x, y, z] = turn.map(q);
    let [a, b, c] = to.map(q);
    Isometry::from(&Pose::from_rational(
        Rotation::from_quaternion(w, x, y, z).unwrap(),
        RVector3::new(a, b, c),
    ))
}

fn turned(axis: [i64; 3], degrees: &str, to: [&str; 3]) -> Isometry {
    let [x, y, z] = axis.map(Rational::from_i64);
    let zero = Rational::zero;
    let mut map = Isometry::around_axis(
        &RPoint3::new(zero(), zero(), zero()),
        &RVector3::new(x, y, z),
        &q(degrees),
        &mut Decider::default(),
    )
    .unwrap();
    let [a, b, c] = to.map(q);
    map.translation = map
        .translation
        .plus(&Vector3::new(a.into(), b.into(), c.into()));
    map
}

#[test]
fn gears_in_any_position_keep_their_gap() {
    let teeth = gear(2.0, 20, 0.05);
    let still = ["1", "0", "0", "0"];
    for (name, map) in [
        ("a thousandth above", posed(still, ["0", "0", "20.001"])),
        (
            "above and turned",
            posed(["8", "0", "0", "1"], ["1.5", "-2", "20.3"]),
        ),
        (
            "tilted shafts",
            posed(["6", "1", "0", "0"], ["70", "0", "3"]),
        ),
        (
            "tilted shafts, close",
            posed(["12", "1", "1", "0"], ["48", "3", "-2"]),
        ),
        (
            "crossed shafts",
            posed(["1", "1", "0", "0"], ["47", "20", "11"]),
        ),
        (
            "leaning over",
            posed(["5", "2", "1", "0"], ["3", "4", "52"]),
        ),
        (
            "side by side at 15 degrees",
            turned([0, 0, 1], "15", ["46", "1", "0"]),
        ),
        (
            "tilted by 30 degrees",
            turned([1, 1, 0], "30", ["55", "0", "8"]),
        ),
    ] {
        gap_is(name, &teeth, 20.0, &map);
    }
}

/// Blocks that share less than machine numbers can show are not clear, and the
/// same step the other way is.
#[test]
fn a_step_below_rounding_still_tells_clash_from_clear() {
    use catallax_topology::{Model, block};
    let size = || [q("10"), q("10"), q("10")];
    for (shift, clear) in [
        ("9.99999999999999999999", false),
        ("10.00000000000000000001", true),
    ] {
        let mut model = Model::new();
        let a = block(&mut model, size(), &Pose::identity()).unwrap();
        let to = Pose::from_rational(
            Rotation::identity(),
            RVector3::new(q(shift), Rational::from_i64(3), Rational::zero()),
        );
        let b = block(&mut model, size(), &to).unwrap();
        let answer = body_relation(&model, a, b, &Accuracy::default(), &mut Decider::default());
        match answer.unwrap().value {
            BodyRelation::Clear { gap } => assert!(clear && gap.lo == q("1e-20"), "{gap:?}"),
            BodyRelation::Clash { overlap } => assert!(!clear, "{overlap:?}"),
            BodyRelation::Contact => panic!("{shift}: contact"),
        }
    }
}
