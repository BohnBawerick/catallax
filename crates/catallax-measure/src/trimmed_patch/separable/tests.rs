use super::*;
use catallax_numbers::{BudgetPolicy, Decider};

fn r(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

/// The integral of `1 / (1 + u^2)` from the middle is `atan(u) - atan(m)`;
/// the expansion and its Cauchy tail must hold it at every sampled point.
#[test]
fn an_expansion_and_its_tail_hold_the_arctangent() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 256, policy.max_work, &dec).unwrap();
    let radius = radius();
    for middle in ["0", "1/4", "-3/8"] {
        let middle = r(middle);
        let at = work.rational(&middle).unwrap();
        let weight: Vec<Ball> = ["1", "0", "1"]
            .iter()
            .map(|c| work.rational(&r(c)).unwrap())
            .collect();
        let numerator = vec![work.rational(&Rational::one()).unwrap()];
        let weight = shifted(&weight, &at, &mut work).unwrap();
        let numerator = shifted(&numerator, &at, &mut work).unwrap();
        let least = least_on_disk(&weight, &radius).unwrap();
        let bound = bound_on_disk(&numerator, &least, 1, &radius).unwrap();
        let order = 40;
        let series = inverse_power(&weight, 1, order, &mut work)
            .unwrap()
            .unwrap();
        let integral = integral_coefficients(&numerator, &series, order, &mut work).unwrap();
        let m = middle.to_f64_nearest();
        for offset in ["-1/8", "1/16", "1/8", "1/4"] {
            let offset = r(offset);
            let x = work.rational(&offset).unwrap();
            let value = evaluate(&integral, &x, &mut work).unwrap();
            let rest = tail(&bound, &offset.abs(), &radius, order).unwrap();
            let exact = (m + offset.to_f64_nearest()).atan() - m.atan();
            let slack = rest.to_f64_nearest() + 1e-15;
            assert!(
                (value.mid().to_f64_nearest() - exact).abs() <= slack,
                "middle {m}, offset {offset:?}: {value:?} against {exact}"
            );
            // Forty terms at a quarter of the radius leave a tail below 1e-12.
            assert!(rest < r("1e-12"), "{rest:?}");
        }
    }
}

/// A weight that vanishes near the disk has no least modulus on it.
#[test]
fn a_weight_with_a_root_on_the_disk_has_no_expansion() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    // 1 + 16 u^2 vanishes at u = i/4, inside the disk of radius 1/2.
    let weight: Vec<Ball> = ["1", "0", "16"]
        .iter()
        .map(|c| work.rational(&r(c)).unwrap())
        .collect();
    assert!(least_on_disk(&weight, &radius()).is_none());
}
