//! One piecewise Bezier carrier for a multi-chart atlas, as the exact STEP
//! writer uses it: on each chart's rectangle it is that chart.

use catallax_numbers::{Decider, Rational, Real, with_operation_budget};
use catallax_shapes::{BSplineSurface, Point3, RationalAtlas};

fn q(numerator: i64, denominator: i64) -> Rational {
    Rational::from_ratio(numerator, denominator).unwrap()
}

fn point(x: i64, y: i64, z: i64) -> Point3 {
    Point3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z))
}

#[test]
fn a_chart_grid_gives_one_carrier_equal_to_each_chart() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut dec = Decider::default();
        // A curved quadratic sheet over two knot spans in u, swept in z.
        let rows = [
            point(0, 0, 0),
            point(1, 0, 0),
            point(2, 1, 0),
            point(2, 2, 0),
        ];
        let mut controls = Vec::new();
        for row in &rows {
            controls.push(row.clone());
            controls.push(row.plus(&catallax_shapes::Vector3::new(
                Real::zero(),
                Real::zero(),
                Real::one(),
            )));
        }
        let source = BSplineSurface::new(
            [2, 1],
            [
                vec![
                    q(0, 1),
                    q(0, 1),
                    q(0, 1),
                    q(1, 2),
                    q(1, 1),
                    q(1, 1),
                    q(1, 1),
                ],
                vec![q(0, 1), q(0, 1), q(1, 1), q(1, 1)],
            ],
            [4, 2],
            controls,
            vec![Real::one(); 8],
            &mut dec,
        )
        .unwrap();
        let atlases = RationalAtlas::partition(source, [false, false], &mut dec).unwrap();
        assert_eq!(atlases.len(), 1);
        let atlas = &atlases[0];
        assert!(atlas.charts().len() >= 2, "{} charts", atlas.charts().len());
        let (carrier, enclosed) = atlas.piecewise_carrier(&mut dec).unwrap().unwrap();
        assert_eq!(enclosed.len(), carrier.controls().len());
        let narrow = q(1, 1 << 40);
        for chart in atlas.charts() {
            let domain = chart.patch().domain();
            for i in 0..=4 {
                for j in 0..=4 {
                    let at = |axis: usize, k: i64| {
                        let [lo, hi] = &domain[axis];
                        lo + &(&(hi - lo) * &q(k, 4))
                    };
                    let (u, v) = (at(0, i), at(1, j));
                    let ours = carrier.evaluate_box([&u, &u], [&v, &v], 128, &dec).unwrap();
                    let theirs = chart
                        .patch()
                        .carrier()
                        .evaluate_box([&u, &u], [&v, &v], 128, &dec)
                        .unwrap();
                    for axis in 0..3 {
                        let gap = &ours[axis] - &theirs[axis];
                        assert!(gap.contains(&Rational::zero()), "{u} {v} {axis}");
                        assert!(&gap.hi() - &gap.lo() < narrow, "{u} {v} {axis}");
                    }
                }
            }
        }
    });
    assert!(!work.exhausted);
}
