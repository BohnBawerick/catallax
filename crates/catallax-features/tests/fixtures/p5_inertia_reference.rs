use catallax_measure::Enclosure;
use catallax_numbers::{Ball, Rational};

pub fn assert_axial_inertia(tensor_entry: &Enclosure) {
    let q = Rational::from_i64;
    let ratio = |numerator, denominator| Rational::from_ratio(numerator, denominator).unwrap();
    let annuli = ratio(
        5 * (22_i64.pow(4) - 8_i64.pow(4)) + 25 * (12_i64.pow(4) - 8_i64.pow(4)),
        2,
    );
    let holes = q(4) * (q(17 * 17) * ratio(92, 3) + ratio(616, 5));
    let base_per_pi = annuli - holes;

    let step = ratio(1, 64);
    let at = |i| {
        let radius = q(12) + &step * &q(i);
        let u = &q(14) - &radius;
        let cap = Ball::from_rational(&(q(4) - &u * &u), 96).sqrt().unwrap();
        let height = &Ball::from_rational(&q(2), 96) - &cap;
        (&radius * &radius * radius, height)
    };
    let mut lower = Rational::zero();
    let mut upper = Rational::zero();
    let mut left = at(0);
    for i in 1..=128 {
        let right = at(i);
        lower = lower + &left.0 * &right.1.lo();
        upper = upper + &right.0 * &left.1.hi();
        left = right;
    }
    let pi = Ball::pi(96);
    let sector_remainder_per_pi = q(16_i64.pow(4) - 12_i64.pow(4));
    let reference_lo = pi.lo() * (&base_per_pi + &(&step * &lower));
    let reference_hi = pi.hi() * (base_per_pi + &step * &upper + sector_remainder_per_pi);
    assert!(
        reference_lo <= tensor_entry.hi && tensor_entry.lo <= reference_hi,
        "P5 axial inertia {tensor_entry:?} mm^5 misses [{reference_lo}, {reference_hi}]"
    );
}
