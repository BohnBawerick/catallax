//! Corners written a last digit off their edges, in STEP files.

use catallax_import::{ImportRefusal, apply};
use catallax_numbers::{Decider, Rational};
use catallax_shapes::{Pose, RVector3, Rotation, Surface};
use catallax_step::{StepOptions, write_step};
use catallax_topology::{Model, cylinder};

/// A cylinder of radius 2 and height 5, with its ring vertices moved by `y`.
fn noisy(y: &str) -> Vec<u8> {
    let mut m = Model::new();
    let body = cylinder(
        &mut m,
        Rational::from_i64(2),
        Rational::from_i64(5),
        &Pose::identity(),
    )
    .unwrap();
    let mut bytes = Vec::new();
    write_step(
        &m,
        &[body],
        &StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let text = String::from_utf8(bytes).unwrap();
    let moved = text
        .replace("(2.,0.,0.)", &format!("(2.,{y},0.)"))
        .replace("(2.,0.,5.)", &format!("(2.,{y},5.)"));
    assert_ne!(moved, text);
    moved.into_bytes()
}

#[test]
fn a_corner_moves_onto_its_edge_by_what_it_was_off_and_no_surface_does() {
    // Sideways by a trace, by the widest written offset that is still on the
    // rim to 1 nm, and by one that is not.
    for (y, most) in [
        ("-7.3478807948841188E-16", Some("0.000000000001")),
        ("0.0015", Some("0.000001")),
        ("0.01", None),
    ] {
        let bytes = noisy(y);
        let mut m = Model::new();
        let imported = apply(&mut m, &bytes, "noisy.step", &Default::default(), &[], None);
        let Some(most) = most else {
            let error = imported.unwrap_err();
            assert!(matches!(error, ImportRefusal::NotSolid { .. }), "{error:?}");
            continue;
        };
        let imported = imported.unwrap();
        assert!(imported.derivative.is_none(), "{y}");
        let radii: Vec<_> = m
            .faces_of_body(imported.bodies[0].1)
            .into_iter()
            .filter_map(|face| match m.geom().surface(m.face(face).surface) {
                Surface::Cylinder(cylinder) => cylinder.radius_sq.as_rational(),
                _ => None,
            })
            .collect();
        assert_eq!(radii, [Rational::from_i64(4)], "{y}");
        for tolerance in &imported.record.face_tolerances {
            let upper = Rational::parse(&tolerance.deviation_upper_mm).unwrap();
            assert!(
                upper <= Rational::parse(most).unwrap(),
                "{y}: {tolerance:?}"
            );
        }
    }
}

/// Two cylinders written as one file: the first exact at the origin, the
/// second translated by (10, 0, 0) with its ring vertices moved by `y`.
fn two_noisy(y: &str) -> Vec<u8> {
    let mut m = Model::new();
    let first = cylinder(
        &mut m,
        Rational::from_i64(2),
        Rational::from_i64(5),
        &Pose::identity(),
    )
    .unwrap();
    let second = cylinder(
        &mut m,
        Rational::from_i64(2),
        Rational::from_i64(5),
        &Pose::from_rational(
            Rotation::identity(),
            RVector3::new(Rational::from_i64(10), Rational::zero(), Rational::zero()),
        ),
    )
    .unwrap();
    let mut bytes = Vec::new();
    write_step(
        &m,
        &[first, second],
        &StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let text = String::from_utf8(bytes).unwrap();
    let moved = text
        .replace("(12.,0.,0.)", &format!("(12.,{y},0.)"))
        .replace("(12.,0.,5.)", &format!("(12.,{y},5.)"));
    assert_ne!(moved, text);
    moved.into_bytes()
}

/// A caller body plus an exact first solid and a noisy second solid: the
/// failed exact attempt may leave nothing behind, and the fitted one commits
/// exactly the returned imported bodies.
#[test]
fn a_failed_exact_attempt_leaves_no_partial_geometry() {
    let bytes = two_noisy("-7.3478807948841188E-16");
    let mut m = Model::new();
    let caller = cylinder(
        &mut m,
        Rational::from_i64(2),
        Rational::from_i64(5),
        &Pose::identity(),
    )
    .unwrap();
    let imported = apply(&mut m, &bytes, "two.step", &Default::default(), &[], None).unwrap();
    assert_eq!(imported.bodies.len(), 2);
    assert!(m.check(caller).is_empty());
    for (i, (_, body)) in imported.bodies.iter().enumerate() {
        assert_eq!(body.index(), caller.index() + 1 + i as u32, "{i}");
        assert!(m.check(*body).is_empty());
    }
}

/// An overall refusal after a retry-eligible failure: no solid of the failed
/// exact attempt may remain in the caller's model.
#[test]
fn a_refused_retry_leaves_the_caller_model_unchanged() {
    // The second solid's seam sits 0.01 mm off its rim, further than the fit
    // moves anything.
    let bytes = two_noisy("0.0100000000000");
    let mut m = Model::new();
    let caller = cylinder(
        &mut m,
        Rational::from_i64(2),
        Rational::from_i64(5),
        &Pose::identity(),
    )
    .unwrap();
    let error = apply(&mut m, &bytes, "two.step", &Default::default(), &[], None).unwrap_err();
    assert!(matches!(error, ImportRefusal::NotSolid { .. }), "{error:?}");
    assert!(m.check(caller).is_empty());
    // The caller's body is still the last one in the model: the failed exact
    // attempt committed no body of its own.
    let probe = cylinder(
        &mut m,
        Rational::from_i64(2),
        Rational::from_i64(5),
        &Pose::identity(),
    )
    .unwrap();
    assert_eq!(probe.index(), 1);
}
