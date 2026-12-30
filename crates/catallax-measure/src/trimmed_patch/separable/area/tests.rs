use super::super::{Entry, evaluate, tail};
use super::*;
use crate::integrate::Coefficients;
use catallax_numbers::{BudgetPolicy, Decider, MPoly};

fn r(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

fn poly(coefficients: &[&str]) -> Poly {
    coefficients.iter().map(|c| r(c)).collect()
}

/// `(3 + u/2 + u^2) (2 - v/3 + v^2)` and what bends it away from a product.
fn square(bend: &str) -> RealPoly {
    let [u, v] = [0, 1].map(|axis| MPoly::var(2, axis));
    let c = |text: &str| MPoly::constant(2, r(text));
    let first = &(&c("3") + &(&c("1/2") * &u)) + &(&u * &u);
    let second = &(&c("2") - &(&c("1/3") * &v)) + &(&v * &v);
    let bent = &(&(&u * &v) + &(&u * &(&u * &(&v * &v)))) * &c(bend);
    RealPoly::from(&(&first * &second) + &bent)
}

fn weights() -> [Factor; 2] {
    [
        vec![(0, r("1")), (1, r("-1/5")), (2, r("1/5"))],
        vec![(0, r("1")), (2, r("1/7"))],
    ]
}

fn value(poly: &[f64], x: f64) -> f64 {
    poly.iter().rev().fold(0., |sum, c| sum * x + c)
}

/// The products and their inner integrals together give the form's integral
/// along `u`, to within the bound they state.
#[test]
fn the_products_hold_the_integral_of_the_root() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    let base = r("0");
    let square = square("1/50");
    let [a, b] = weights();
    let split = Split::new(&square, [&a, &b], &base, 40, &mut work)
        .unwrap()
        .expect("products");
    assert!(split.len() > 1 && split.serves(40, &work) && !split.serves(41, &work));
    assert!(split.error < r("1e-11"), "{:?}", split.error);
    let (middle, radius, order) = (r("5/16"), r("1/2"), 72);
    let entries: Vec<Entry> = split
        .entries(&a, &middle, &radius, order, &mut work)
        .unwrap()
        .expect("expansions");
    let k = Builder::default();
    let v = k.input(0);
    let weight = super::super::factor(&k, &b, v);
    let program = k.finish(&split.outer(&k, v, weight, k.k(1)));
    let form = |u: f64, v: f64| {
        let q = (3. + u / 2. + u * u) * (2. - v / 3. + v * v) + (u * v + u * u * v * v) / 50.;
        q.sqrt() / (value(&[1., -0.2, 0.2], u) * value(&[1., 0., 1. / 7.], v)).powi(3)
    };
    let from = middle.to_f64_nearest();
    for v in ["0", "3/10", "1"] {
        let v = r(v);
        let input = [[work.rational(&v).unwrap()]];
        let outer = program
            .evaluate(&input, Coefficients::All, &mut work)
            .unwrap();
        for offset in ["-1/16", "1/20", "1/8"] {
            let offset = r(offset);
            let x = work.rational(&offset).unwrap();
            let mut found = 0.;
            let mut rest = split.error.to_f64_nearest();
            for ((_, coefficients, bound), outer) in entries.iter().zip(&outer) {
                let inner = evaluate(coefficients, &x, &mut work).unwrap();
                let outer = outer[0].mid().to_f64_nearest();
                found += inner.mid().to_f64_nearest() * outer;
                rest += tail(bound, &offset.abs(), &radius, order)
                    .unwrap()
                    .to_f64_nearest()
                    * outer.abs();
            }
            assert!(rest < 1e-11, "{rest:e}");
            // Simpson's rule on 200 steps is good to rounding here.
            let (v, step) = (v.to_f64_nearest(), offset.to_f64_nearest() / 200.);
            let exact = (0..=200)
                .map(|i| {
                    let share = match i {
                        0 | 200 => 1.,
                        i if i % 2 == 1 => 4.,
                        _ => 2.,
                    };
                    share * form(from + f64::from(i) * step, v)
                })
                .sum::<f64>()
                * step
                / 3.;
            assert!(
                (found - exact).abs() <= rest + 1e-13,
                "v {v}, offset {offset:?}: {found} against {exact}"
            );
        }
    }
}

/// A form far from any product is left to the panels across the reach.
#[test]
fn a_form_far_from_a_product_has_no_products() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    let [a, b] = weights();
    let found = Split::new(&square("6"), [&a, &b], &r("0"), 52, &mut work).unwrap();
    assert!(found.is_none());
}

/// The least modulus is a lower bound near a root and none past it, where
/// the lead less the other terms would already have given up.
#[test]
fn a_least_modulus_ends_at_a_root() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    // (1 + z^2)^4 vanishes at i alone in the upper half.
    let factor = poly(&["1", "0", "4", "0", "6", "0", "4", "0", "1"]);
    assert!(reach(&factor, 1, &r("1/2")) > Rational::one());
    let least = least_modulus(&factor, &r("1/2"), &work).unwrap().unwrap();
    // The least is (3/4)^4 at i/2.
    assert!(least <= r("81/256") && least > r("1/16"), "{least:?}");
    assert!(least_modulus(&factor, &r("1"), &work).unwrap().is_none());
}

/// `sqrt(4 + 4 x + x^2) = 2 + x`, and `1 / (1 - x)` is the geometric series.
#[test]
fn a_root_and_a_quotient_have_their_series() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    let whole = balls(&poly(&["4", "4", "1"]), &mut work).unwrap();
    let root = root_series(&whole, 5, &mut work).unwrap();
    for (found, expected) in root.iter().zip(["2", "1", "0", "0", "0", "0"]) {
        assert!(
            (&found.mid() - &r(expected)).abs() < r("1e-30"),
            "{found:?}"
        );
    }
    let one = balls(&poly(&["1", "0", "0", "0"]), &mut work).unwrap();
    let less = balls(&poly(&["1", "-1"]), &mut work).unwrap();
    for found in quotient(&one, &less, &mut work).unwrap() {
        assert!(
            (&found.mid() - &Rational::one()).abs() < r("1e-30"),
            "{found:?}"
        );
    }
}
