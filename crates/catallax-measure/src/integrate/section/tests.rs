use super::*;
use catallax_numbers::{BudgetPolicy, Decider};

fn r(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

#[test]
fn the_sixteen_point_rule_integrates_every_power_through_31() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 256, policy.max_work, &dec).unwrap();
    let rule = GaussRule::wide(&mut work).unwrap();
    assert_eq!(rule.points.len(), 16);
    for power in 0..32u32 {
        let mut sum = work.rational(&Rational::zero()).unwrap();
        for (point, weight) in &rule.points {
            let mut value = weight.clone();
            for _ in 0..power {
                value = work.mul(&value, point).unwrap();
            }
            sum = work.add(&sum, &value).unwrap();
        }
        let exact = if power % 2 == 0 {
            Rational::from_ratio(2, i64::from(power) + 1).unwrap()
        } else {
            Rational::zero()
        };
        assert!(
            sum.lo() <= exact && exact <= sum.hi(),
            "x^{power}: {sum:?} excludes {exact:?}"
        );
        assert!(sum.rad() < r("1e-60"), "x^{power}: {sum:?}");
    }
}

#[test]
fn partial_evaluation_agrees_with_whole_evaluation() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    let k = Builder::default();
    let (a, b) = (k.input(0), k.input(1));
    let program = k.finish(&[
        (a + b) * a / (k.k(1) + b * b) + (k.k(2) + a).sqrt(),
        a * a - k.k(3),
    ]);
    let fixed = work.rational(&r("3/7")).unwrap();
    let values: Vec<Ball> = ["-1/2", "0", "5/9", "2"]
        .iter()
        .map(|value| work.rational(&r(value)).unwrap())
        .collect();
    let rows = program
        .evaluate_varying(&[fixed.clone(), fixed.clone()], 1, &values, &mut work)
        .unwrap();
    for (value, row) in values.iter().zip(rows) {
        let input = [[fixed.clone()], [value.clone()]];
        let whole = program
            .evaluate(&input, Coefficients::All, &mut work)
            .unwrap();
        for (part, [whole]) in row.iter().zip(whole) {
            assert!(
                part.lo() <= whole.hi() && whole.lo() <= part.hi(),
                "{part:?} and {whole:?} are disjoint"
            );
            assert!(part.rad() < r("1e-30"), "{part:?}");
        }
    }
}

#[test]
fn a_panel_bound_falls_with_the_ellipse_and_the_rule() {
    // At rho = 4 the sixteen-point bound is near 1e-20 of h M.
    let error = ellipse_error(&r("1/2"), &r("1"), &r("4"), 16);
    assert!(error < r("1e-20") && error > r("1e-21"), "{error:?}");
    // The disk that holds the ellipse 2 round [-1, 1] has radius 5/4.
    assert_eq!(ellipse_radius(&r("1"), &r("2")), r("5/4"));
}
