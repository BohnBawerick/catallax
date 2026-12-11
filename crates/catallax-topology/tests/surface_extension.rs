//! Exact G1 ruled extension of a spline sheet keeps the old patch exactly.
use catallax_numbers::{Decider, NumericalCheck, Rational, with_operation_budget};
use catallax_shapes::spline_tools::RationalSplineSurface;
use catallax_topology::numerical::{NumericalOptions, surface::SplineSurfaceBody};

fn q(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

const SAMPLED: &str = "surface.extension-retained-source-samples";

fn sampled(sheet: &SplineSurfaceBody) -> bool {
    sheet
        .body()
        .evidence()
        .checks()
        .iter()
        .any(|check| matches!(check, NumericalCheck::Samples { name, .. } if name == SAMPLED))
}

/// The biquadratic saddle of the test below with the given weights.
fn saddle(weight: impl Fn(i64, i64) -> Rational, dec: &mut Decider) -> SplineSurfaceBody {
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    for i in 0..4i64 {
        for j in 0..3i64 {
            let z = Rational::from_ratio(i * j, 8).unwrap();
            controls.push([Rational::from_i64(i), Rational::from_i64(j), z]);
            weights.push(weight(i, j));
        }
    }
    let knots = [
        ["0", "0", "0", "1/2", "1", "1", "1"].map(q).to_vec(),
        ["0", "0", "0", "1", "1", "1"].map(q).to_vec(),
    ];
    let source = RationalSplineSurface::new([2, 2], knots, [4, 3], controls, weights, dec).unwrap();
    let options = NumericalOptions {
        tolerance_mm: q("1/100000"),
        vertex_tolerance_mm: None,
    };
    SplineSurfaceBody::new("panel", source, options, dec).unwrap()
}

// These sheets built at base a8341f34, whose extension was the binary64
// candidate with sampled checks. Their exact strips have a weight that is not
// positive, so the extension falls back to that candidate.
#[test]
fn a_strip_without_positive_weights_falls_back_to_the_sampled_candidate() {
    let light = |i: i64, _: i64| q(if i == 3 { "1/2" } else { "1" });
    let heavy = |i: i64, _: i64| q(if i == 2 { "3/2" } else { "1" });
    for (weight, target) in [
        (&light as &dyn Fn(i64, i64) -> Rational, q("5/4")),
        (&light, q("3")),
        (&heavy, q("3/2")),
    ] {
        with_operation_budget(100_000_000, || {
            let mut dec = Decider::default();
            let sheet = saddle(weight, &mut dec);
            let extended = sheet.extend(0, target.clone(), &mut dec).unwrap();
            assert_eq!(extended.surface().domain()[0][1], &target);
            assert!(sampled(&extended));
        });
    }
}

#[test]
fn an_extended_sheet_keeps_its_old_patch_exactly_and_continues_its_last_leg() {
    with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        // A rational biquadratic saddle with an interior knot along u and
        // one heavier control.
        let mut controls = Vec::new();
        let mut weights = Vec::new();
        for i in 0..4i64 {
            for j in 0..3i64 {
                let z = Rational::from_ratio(i * j, 8).unwrap();
                controls.push([Rational::from_i64(i), Rational::from_i64(j), z]);
                weights.push(Rational::from_i64(if (i, j) == (1, 1) { 2 } else { 1 }));
            }
        }
        let knots = [
            ["0", "0", "0", "1/2", "1", "1", "1"].map(q).to_vec(),
            ["0", "0", "0", "1", "1", "1"].map(q).to_vec(),
        ];
        let source =
            RationalSplineSurface::new([2, 2], knots, [4, 3], controls, weights, &dec).unwrap();
        let options = NumericalOptions {
            tolerance_mm: q("1/100000"),
            vertex_tolerance_mm: None,
        };
        let sheet = SplineSurfaceBody::new("panel", source.clone(), options, &mut dec).unwrap();
        let (zero, one) = (q("0"), q("1"));
        let samples = ["0", "1/7", "1/2", "3/4", "1"].map(q);
        for (axis, target) in [(0, q("3/2")), (0, q("-1/8")), (1, q("5/4")), (1, q("-1/4"))] {
            let extended = sheet.extend(axis, target.clone(), &mut dec).unwrap();
            assert!(!sampled(&extended));
            let surface = extended.surface();
            let mut domain = [[&zero, &one], [&zero, &one]];
            assert_eq!(surface.domain()[1 - axis], domain[1 - axis]);
            domain[axis][usize::from(target > one)] = &target;
            assert_eq!(surface.domain(), domain);
            // Equal on the old domain at every sample, exactly.
            for u in &samples {
                for v in &samples {
                    assert_eq!(
                        surface.point_at(u, v, &dec).unwrap(),
                        source.point_at(u, v, &dec).unwrap()
                    );
                }
            }
        }
        // The far corner continues the last leg of the v = 0 row, from
        // (2, 0, 0) to (3, 0, 0). SMLib's step is the degree times
        // (3/2 - 1) / (1 - 1/2), two legs, so the corner is (5, 0, 0).
        let extended = sheet.extend(0, q("3/2"), &mut dec).unwrap();
        assert_eq!(
            extended.surface().point_at(&q("3/2"), &zero, &dec).unwrap(),
            [q("5"), q("0"), q("0")]
        );
        // Across the heavier control the continued leg's weight falls to zero
        // at v = 3/2, so the exact strip refuses. Base a8341f34 refused this
        // extension too, and so does the sampled candidate it falls back to.
        assert!(sheet.extend(1, q("3/2"), &mut dec).is_err());
    });
}
