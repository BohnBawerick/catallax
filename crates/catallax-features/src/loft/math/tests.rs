use super::*;

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

fn half_root() -> Real {
    Real::from_rational(q("1/2")).sqrt()
}

/// The equal-angle quarter circle of RECIPE 4.12 at one station height.
fn quarter(radius: i64, height: i64) -> Vec<H> {
    let w = half_root();
    let r = Real::from_i64(radius);
    let z = Real::from_i64(height);
    vec![
        [r.clone(), Real::zero(), z.clone(), Real::one()],
        [&r * &w, &r * &w, &z * &w, w.clone()],
        [Real::zero(), r, z, Real::one()],
    ]
}

fn point(net: &[H], t: &Real) -> [Real; 3] {
    let s = &Real::one() - t;
    let basis = [s.square(), &(&s * t) * &Real::from_i64(2), t.square()];
    let h: [Real; 4] = std::array::from_fn(|axis| {
        basis
            .iter()
            .zip(net)
            .fold(Real::zero(), |sum, (b, control)| sum + b * &control[axis])
    });
    std::array::from_fn(|axis| &h[axis] / &h[3])
}

fn coincide(a: &Real, b: &Real, dec: &mut Decider) -> bool {
    matches!(dec.sign(&(a - b)), Outcome::ProvenCoincident(_))
}

#[test]
fn one_common_mobius_map_makes_quarter_circles_rational_without_moving_them() {
    let original = vec![quarter(1, 0), quarter(2, 1), quarter(1, 2)];
    let mut inputs = original.clone();
    let mut dec = Decider::default();
    rational_interval(&mut inputs, &mut dec).unwrap();
    for (old, new) in original.iter().zip(&inputs) {
        for (old, new) in old.iter().zip(new) {
            assert!(new.iter().all(|x| x.rational_ref().is_some()));
            // Euclidean controls are unchanged.
            for axis in 0..3 {
                assert!(coincide(
                    &(&old[axis] / &old[3]),
                    &(&new[axis] / &new[3]),
                    &mut dec
                ));
            }
        }
        let weights: Vec<_> = new
            .iter()
            .map(|control| control[3].rational_ref().unwrap().clone())
            .collect();
        assert_eq!(weights, [q("1"), q("1/2"), q("1/2")]);
    }
    // The new chart at t is the old chart at lambda t / ((1 - t) + lambda t),
    // with the same lambda for every section.
    let lambda = half_root();
    for t in ["0", "1/3", "1/2", "4/5", "1"] {
        let t = Real::from_rational(q(t));
        let mapped = &(&lambda * &t) / &(&(&Real::one() - &t) + &(&lambda * &t));
        for (old, new) in original.iter().zip(&inputs) {
            let expected = point(old, &mapped);
            let actual = point(new, &t);
            for (a, e) in actual.iter().zip(&expected) {
                assert!(coincide(a, e, &mut dec));
            }
        }
    }
}

#[test]
fn a_closed_circle_loop_ends_at_the_weight_it_starts_with() {
    // Three coaxial circles, radii 1, 2 and 1, each of four equal-angle
    // quarters. The running scale alone ends the loop at weight 1/16.
    let mut dec = Decider::default();
    let turn = |radius: i64, height: i64, quarter_index: usize| {
        let w = half_root();
        let r = Real::from_i64(radius);
        let z = Real::from_i64(height);
        let corner = [[1, 1], [-1, 1], [-1, -1], [1, -1]][quarter_index];
        let from = [[1, 0], [0, 1], [-1, 0], [0, -1]][quarter_index];
        let to = [[0, 1], [-1, 0], [0, -1], [1, 0]][quarter_index];
        let at = |xy: [i64; 2]| [&r * &Real::from_i64(xy[0]), &r * &Real::from_i64(xy[1])];
        let [fx, fy] = at(from);
        let [cx, cy] = at(corner);
        let [tx, ty] = at(to);
        vec![
            [fx, fy, z.clone(), Real::one()],
            [&cx * &w, &cy * &w, &z * &w, w.clone()],
            [tx, ty, z, Real::one()],
        ]
    };
    let mut intervals = Vec::new();
    for quarter_index in 0..4 {
        let mut inputs = vec![
            turn(1, 0, quarter_index),
            turn(2, 1, quarter_index),
            turn(1, 2, quarter_index),
        ];
        rational_interval(&mut inputs, &mut dec).unwrap();
        let bounds = [
            Rational::from_ratio(quarter_index as i64, 4).unwrap(),
            Rational::from_ratio(quarter_index as i64 + 1, 4).unwrap(),
        ];
        intervals.push(common(bounds, inputs, &mut dec).unwrap());
    }
    let surface = surface(&intervals, LoftShape::Smooth, &mut dec).unwrap();
    let [nu, nv] = surface.control_count();
    let weight = |i: usize, j: usize| {
        surface.weights()[i * nv + j]
            .rational_ref()
            .unwrap()
            .clone()
    };
    for j in 0..nv {
        assert_eq!(weight(0, j), weight(nu - 1, j));
    }
    // Each quarter ends at half or twice its starting weight: the loop
    // alternates the two normal forms of its Mobius map.
    let ratios: Vec<_> = (0..4)
        .map(|quarter_index| weight(2 * quarter_index + 2, 0) / weight(2 * quarter_index, 0))
        .collect();
    assert_eq!(ratios, [q("1/2"), q("2"), q("1/2"), q("2")]);
    // The last quarter is still a quarter of each station circle.
    for (station, radius) in [(0, "1"), (1, "2"), (2, "1")] {
        let v = Rational::from_i64(station);
        for u in ["3/4", "13/16", "7/8", "15/16", "1"] {
            let u = q(u);
            let p = surface.evaluate_box([&u, &u], [&v, &v], 128, &dec).unwrap();
            let r2 = &p[0].mid() * &p[0].mid() + &p[1].mid() * &p[1].mid();
            let error = (r2.to_f64_nearest().sqrt() - q(radius).to_f64_nearest()).abs();
            assert!(
                error < 1e-12,
                "radius error {error:e} at u {u} on station {station}"
            );
        }
    }
}

#[test]
fn intervals_without_a_common_rational_map_are_unchanged() {
    // One map cannot make a quarter circle and a straight quadratic chart
    // rational together, so neither is reparameterized.
    let straight: Vec<H> = [["2", "0"], ["1", "1"], ["0", "2"]]
        .iter()
        .map(|[x, y]| {
            [
                Real::from_rational(q(x)),
                Real::from_rational(q(y)),
                Real::one(),
                Real::one(),
            ]
        })
        .collect();
    let original = vec![quarter(1, 0), straight];
    let mut inputs = original.clone();
    rational_interval(&mut inputs, &mut Decider::default()).unwrap();
    for (old, new) in original.iter().flatten().zip(inputs.iter().flatten()) {
        for (old, new) in old.iter().zip(new) {
            assert!(old.same_definition(new));
        }
    }
}
