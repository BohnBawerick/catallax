//! Two spline patches of several knot spans each that do not meet are proved
//! apart from their control nets, and two that meet are not.
//!
//! A face read from a file has as many spans as its designer gave it, and the
//! two faces of a plate are such patches a thickness apart. The proof is what
//! spares such a pair the complete search for the curves two patches share.

use catallax_numbers::{Decider, Rational, Real, with_operation_budget};
use catallax_shapes::{BSplineSurface, Point3, RationalPatch};

type Q = Rational;
fn r(text: &str) -> Q {
    Q::parse(text).unwrap()
}
fn q(n: usize) -> Q {
    Q::from_i64(n as i64)
}

/// What one operation may spend.
const ALLOWANCE: u64 = 20_000_000;

#[derive(Clone, Copy, Debug)]
enum Pose {
    Base,
    Far,
    Turned,
    Scaled,
}
const POSES: [Pose; 4] = [Pose::Base, Pose::Far, Pose::Turned, Pose::Scaled];

impl Pose {
    fn apply(self, [x, y, z]: [Q; 3]) -> [Q; 3] {
        match self {
            Pose::Base => [x, y, z],
            Pose::Far => [&x + &q(1000), &y - &q(2000), &z + &r("2/7")],
            Pose::Turned => [
                &(&r("3/5") * &x) + &(&r("4/5") * &z),
                y,
                &(&r("-4/5") * &x) + &(&r("3/5") * &z),
            ],
            Pose::Scaled => {
                let s = r("7/3");
                [&s * &x, &s * &y, &s * &z]
            }
        }
    }
}

/// A cubic sheet of `n` by `n` controls a unit apart at a level, `n - 3`
/// knot spans each way, moved `along` its first direction. One control may
/// lie lower by a depth: a dent, two thirds of that deep on the sheet.
fn sheet(
    n: usize,
    level: &Q,
    dent: Option<([usize; 2], &Q)>,
    along: &Q,
    pose: Pose,
    dec: &mut Decider,
) -> RationalPatch {
    let inner = n - 3;
    let mut knots = vec![q(0); 4];
    knots.extend((1..inner).map(q));
    knots.extend(vec![q(inner); 4]);
    let mut controls = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            let low = match dent {
                Some((at, depth)) if at == [i, j] => depth.clone(),
                _ => q(0),
            };
            let [x, y, z] = pose.apply([&q(i) + along, q(j), level - &low]);
            controls.push(Point3::new(x.into(), y.into(), z.into()));
        }
    }
    let carrier = BSplineSurface::new(
        [3, 3],
        [knots.clone(), knots],
        [n, n],
        controls,
        vec![Real::one(); n * n],
        dec,
    )
    .unwrap();
    RationalPatch::new(carrier, dec).unwrap()
}

/// A dented sheet and its copy above it, by more than the dent is deep, by
/// less, and by a twentieth of a span: nowhere do they meet, at any number of
/// spans and in any pose, and the proof says so either way round for a small
/// share of what an operation may spend.
#[test]
fn a_copy_of_a_dented_sheet_above_it_is_proved_apart() {
    let dec = &mut Decider::default();
    let depth = r("3/2");
    for n in [8, 24] {
        for lift in ["5", "1/2", "1/20"] {
            for pose in POSES {
                let name = format!("{n} controls, lifted {lift}, {pose:?}");
                let dent = Some(([n / 2, n / 2], &depth));
                let low = sheet(n, &q(10), dent, &q(0), pose, dec);
                let high = sheet(n, &(&q(10) + &r(lift)), dent, &q(0), pose, dec);
                let (apart, work) = with_operation_budget(ALLOWANCE, || {
                    [
                        low.proves_apart_from(&high, dec).unwrap(),
                        high.proves_apart_from(&low, dec).unwrap(),
                    ]
                });
                assert_eq!(apart, [true, true], "{name}");
                assert!(work.used < ALLOWANCE / 10, "{name}: {}", work.used);
            }
        }
    }
}

/// The proof never says apart of two sheets that meet: a sheet and itself, a
/// flat sheet that passes through its dent, a flat sheet at its own level,
/// which it lies in everywhere but at the dent, and its copy moved half a
/// span along. Saying nothing costs a small share of an allowance too.
#[test]
fn sheets_that_meet_are_not_proved_apart() {
    let dec = &mut Decider::default();
    let depth = r("3/2");
    for n in [8, 24] {
        for pose in POSES {
            let dent = Some(([n / 2, n / 2], &depth));
            let dented = sheet(n, &q(10), dent, &q(0), pose, dec);
            let others = [
                ("itself", sheet(n, &q(10), dent, &q(0), pose, dec)),
                (
                    "a flat sheet through its dent",
                    sheet(n, &r("39/4"), None, &q(0), pose, dec),
                ),
                (
                    "a flat sheet at its level",
                    sheet(n, &q(10), None, &q(0), pose, dec),
                ),
                (
                    "its copy half a span along",
                    sheet(n, &q(10), dent, &r("1/2"), pose, dec),
                ),
            ];
            for (what, other) in &others {
                for [a, b] in [[&dented, other], [other, &dented]] {
                    let name = format!("{n} controls, {pose:?}, {what}");
                    let (apart, work) =
                        with_operation_budget(ALLOWANCE, || a.proves_apart_from(b, dec).unwrap());
                    assert!(!apart, "{name}");
                    assert!(work.used < ALLOWANCE / 10, "{name}: {}", work.used);
                }
            }
        }
    }
}

/// A patch of one span is proved apart as it was: the same answer for the
/// same work as two patches of several spans that are that one span each.
#[test]
fn a_patch_of_one_span_is_proved_as_before() {
    let dec = &mut Decider::default();
    for lift in ["5", "1/2"] {
        let low = sheet(
            4,
            &q(10),
            Some(([1, 2], &r("3/2"))),
            &q(0),
            Pose::Turned,
            dec,
        );
        let high = sheet(
            4,
            &(&q(10) + &r(lift)),
            Some(([1, 2], &r("3/2"))),
            &q(0),
            Pose::Turned,
            dec,
        );
        assert!(low.proves_apart_from(&high, dec).unwrap(), "lifted {lift}");
        assert!(!low.proves_apart_from(&low.clone(), dec).unwrap());
    }
}
