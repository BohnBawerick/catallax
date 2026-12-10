//! Exact G1 ruled extension of a spline sheet keeps the old patch exactly.
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_shapes::spline_tools::RationalSplineSurface;
use catallax_topology::numerical::{NumericalOptions, surface::SplineSurfaceBody};

fn q(text: &str) -> Rational {
    Rational::parse(text).unwrap()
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
        // at v = 3/2, so a strip that far refuses.
        let refusal = sheet.extend(1, q("3/2"), &mut dec).unwrap_err();
        assert_eq!(
            refusal.code, "surface-body.construction",
            "{}",
            refusal.detail
        );
    });
}
