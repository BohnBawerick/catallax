use super::*;
use crate::integrate::Builder;
use catallax_numbers::{BudgetPolicy, Decider};

/// Complex numbers in binary64, only to sample the disk's boundary.
#[derive(Clone, Copy)]
struct C(f64, f64);

impl C {
    fn add(self, o: C) -> C {
        C(self.0 + o.0, self.1 + o.1)
    }
    fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: C) -> C {
        let d = o.0 * o.0 + o.1 * o.1;
        C(
            (self.0 * o.0 + self.1 * o.1) / d,
            (self.1 * o.0 - self.0 * o.1) / d,
        )
    }
    fn sqrt(self) -> C {
        let r = self.0.hypot(self.1);
        let re = ((r + self.0) / 2.).sqrt();
        let im = ((r - self.0) / 2.).sqrt().copysign(self.1);
        C(re, im)
    }
    fn abs(self) -> f64 {
        self.0.hypot(self.1)
    }
}

fn r(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

/// `sqrt(2 + s) (1 + s) / (3 - s^2)` as a program of `s`.
fn program() -> Program {
    let k = Builder::default();
    let s = k.input(0);
    let value = (k.k(2) + s).sqrt() * (k.k(1) + s) / (k.k(3) - s * s);
    k.finish(&[value])
}

fn exact(s: C) -> C {
    C(2. + s.0, s.1)
        .sqrt()
        .mul(C(1. + s.0, s.1))
        .div(C(3., 0.).add(s.mul(s).mul(C(-1., 0.))))
}

#[test]
fn a_bound_holds_on_the_disk_and_follows_the_function() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    for radius in ["1/8", "1/2", "1"] {
        let radius = r(radius);
        let disk = Disk::new(&radius, &mut work).unwrap();
        let zero = work.rational(&Rational::zero()).unwrap();
        let one = work.rational(&Rational::one()).unwrap();
        let s = disk.affine(zero, one);
        let bound = program().disk_bounds(&[s], &disk, &mut work).unwrap()[0].to_f64_nearest();
        let size = radius.to_f64_nearest();
        let largest = (0..256)
            .map(|i| {
                let angle = f64::from(i) * std::f64::consts::TAU / 256.;
                exact(C(size * angle.cos(), size * angle.sin())).abs()
            })
            .fold(0., f64::max);
        // The modulus is largest on the boundary. The bound holds there and
        // stays within a small factor of it.
        assert!(largest <= bound, "{radius:?}: {largest} > {bound}");
        assert!(bound <= 3. * largest, "{radius:?}: {bound} vs {largest}");
    }
}

#[test]
fn a_model_contains_the_function_at_every_sampled_point() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    let radius = r("1/2");
    let disk = Disk::new(&radius, &mut work).unwrap();
    let zero = work.rational(&Rational::zero()).unwrap();
    let one = work.rational(&Rational::one()).unwrap();
    let s = disk.affine(zero, one);
    let two = disk.constant(work.rational(&Rational::from_i64(2)).unwrap());
    let three = disk.constant(work.rational(&Rational::from_i64(3)).unwrap());
    let unit = disk.constant(work.rational(&Rational::one()).unwrap());
    let root = disk
        .sqrt(&disk.add(&two, &s, &mut work).unwrap(), &mut work)
        .unwrap();
    let square = disk.mul(&s, &s, &mut work).unwrap();
    let denominator = disk
        .add(&three, &disk.neg(&square, &mut work).unwrap(), &mut work)
        .unwrap();
    let numerator = disk
        .mul(&root, &disk.add(&unit, &s, &mut work).unwrap(), &mut work)
        .unwrap();
    let value = disk.div(&numerator, &denominator, &mut work).unwrap();
    let rest = value.rest.to_f64_nearest();
    let coefficients: Vec<f64> = value
        .coefficients
        .iter()
        .map(|c| c.mid().to_f64_nearest())
        .collect();
    for i in 0..64 {
        for scale in [0.25, 0.5, 1.] {
            let angle = f64::from(i) * std::f64::consts::TAU / 64.;
            let point = C(0.5 * scale * angle.cos(), 0.5 * scale * angle.sin());
            let mut polynomial = C(0., 0.);
            let mut power = C(1., 0.);
            for c in &coefficients {
                polynomial = polynomial.add(power.mul(C(*c, 0.)));
                power = power.mul(point);
            }
            let gap = exact(point).add(polynomial.mul(C(-1., 0.))).abs();
            assert!(gap <= rest + 1e-12, "{gap} > {rest} at {i} {scale}");
        }
    }
}

#[test]
fn a_disk_that_reaches_a_pole_or_a_branch_cut_asks_for_a_smaller_one() {
    let policy = BudgetPolicy::default();
    let dec = Decider::new(policy);
    let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
    let k = Builder::default();
    let s = k.input(0);
    let pole = k.finish(&[k.k(1) / (k.k(1) - k.k(2) * s)]);
    let k = Builder::default();
    let s = k.input(0);
    let cut = k.finish(&[(k.k(1) + s).sqrt()]);
    for (program, reach, inside) in [(&pole, "1/2", "1/4"), (&cut, "1", "1/2")] {
        for (radius, closes) in [(reach, false), (inside, true)] {
            let disk = Disk::new(&r(radius), &mut work).unwrap();
            let zero = work.rational(&Rational::zero()).unwrap();
            let one = work.rational(&Rational::one()).unwrap();
            let s = disk.affine(zero, one);
            let found = program.disk_bounds(&[s], &disk, &mut work);
            assert_eq!(found.is_ok(), closes, "{radius}");
            if !closes {
                assert!(matches!(found, Err(Stop::Split)));
            }
        }
    }
}
