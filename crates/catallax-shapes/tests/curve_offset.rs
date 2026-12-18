//! Certified curve offsets (RECIPE.md section 4.27, roadmap 6.10): a seeded
//! generated set of planar rational splines, each offset by a distance short
//! of its tightest bend, must certify within every stated tolerance. An
//! independent binary64 evaluation, written here from the Bernstein basis
//! and sharing no code with the fit, checks each fitted piece against the
//! true offset at matching parameters and against the curve's distance.

use catallax_numbers::{Decider, Rational};
use catallax_shapes::curve_offset::{
    self, OFFSET_ALONG_DIRECTION, OFFSET_FOLDS, OffsetSpan, certify_point, certify_regular,
    fit_span, round_point,
};

struct Seeded(u64);

impl Seeded {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    /// A rational in [lo, hi] with denominator 16.
    fn between(&mut self, lo: i64, hi: i64) -> Rational {
        let steps = (hi - lo) * 16;
        Rational::from_ratio(lo * 16 + (self.next() % (steps as u64 + 1)) as i64, 16).unwrap()
    }
}

fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// The curve, its first and second derivatives in u, from the Bernstein
/// basis directly.
fn jet(h: &[[f64; 4]], u: f64) -> [[f64; 3]; 3] {
    let n = h.len() - 1;
    let basis = |n: usize, i: usize, u: f64| -> f64 {
        binomial(n, i) * u.powi(i as i32) * (1.0 - u).powi((n - i) as i32)
    };
    let mut value = [0.0; 4];
    let mut first = [0.0; 4];
    let mut second = [0.0; 4];
    for i in 0..=n {
        let b = basis(n, i, u);
        for k in 0..4 {
            value[k] += b * h[i][k];
        }
    }
    for i in 0..n {
        let b = basis(n - 1, i, u) * n as f64;
        for k in 0..4 {
            first[k] += b * (h[i + 1][k] - h[i][k]);
        }
    }
    for i in 0..n.saturating_sub(1) {
        let b = basis(n - 2, i, u) * (n * (n - 1)) as f64;
        for k in 0..4 {
            second[k] += b * (h[i + 2][k] - 2.0 * h[i + 1][k] + h[i][k]);
        }
    }
    let w = value[3];
    let c: [f64; 3] = std::array::from_fn(|k| value[k] / w);
    let c1: [f64; 3] = std::array::from_fn(|k| (first[k] - first[3] * c[k]) / w);
    let c2: [f64; 3] =
        std::array::from_fn(|k| (second[k] - 2.0 * first[3] * c1[k] - second[3] * c[k]) / w);
    [c, c1, c2]
}

/// The true offset in the plane z = 0 along +z: c + s (y', -x') / |c'|.
fn offset(h: &[[f64; 4]], u: f64, s: f64) -> [f64; 2] {
    let [c, c1, _] = jet(h, u);
    let l = c1[0].hypot(c1[1]);
    [c[0] + s * c1[1] / l, c[1] - s * c1[0] / l]
}

fn cubic(p: &[[f64; 3]; 4], v: f64) -> [f64; 3] {
    let b = [
        (1.0 - v).powi(3),
        3.0 * v * (1.0 - v).powi(2),
        3.0 * v * v * (1.0 - v),
        v.powi(3),
    ];
    std::array::from_fn(|k| (0..4).map(|i| b[i] * p[i][k]).sum())
}

/// A seeded planar span: degree 3 or 5, weights 1 or in [1, 2].
fn generated(rng: &mut Seeded) -> OffsetSpan {
    let degree = if rng.next().is_multiple_of(2) { 3 } else { 5 };
    let rational = rng.next().is_multiple_of(3);
    let mut x = Rational::zero();
    let controls = (0..=degree)
        .map(|_| {
            x = &x + &rng.between(2, 6);
            let y = rng.between(-4, 4);
            let w = if rational {
                rng.between(1, 2)
            } else {
                Rational::one()
            };
            [&x * &w, &y * &w, Rational::zero(), w]
        })
        .collect();
    OffsetSpan::new(controls).unwrap()
}

fn approx(span: &OffsetSpan) -> Vec<[f64; 4]> {
    span.controls()
        .iter()
        .map(|c| c.each_ref().map(Rational::to_f64_nearest))
        .collect()
}

/// The smallest radius of curvature on the side the offset moves to, sampled.
fn fold_radius(h: &[[f64; 4]], s: f64) -> f64 {
    let mut least = f64::INFINITY;
    for i in 0..=4000 {
        let [_, c1, c2] = jet(h, i as f64 / 4000.0);
        let cross = c1[0] * c2[1] - c1[1] * c2[0];
        let speed = c1[0].hypot(c1[1]);
        // The offset folds where 1 + s k = 0 with k = cross / speed^3.
        if cross * s < 0.0 {
            least = least.min(speed.powi(3) / cross.abs());
        }
    }
    least
}

#[test]
fn a_generated_set_of_splines_offsets_within_each_tolerance() {
    let up = [Rational::zero(), Rational::zero(), Rational::one()];
    let mut rng = Seeded(0x6f66_6673_6574_2d63);
    let mut pieces = 0;
    let mut worst = 0.0f64;
    for case in 0..200 {
        let span = generated(&mut rng);
        let h = approx(&span);
        let sign = if rng.next().is_multiple_of(2) {
            1.0
        } else {
            -1.0
        };
        let room = fold_radius(&h, sign).min(8.0);
        // Half of the room, rounded down to a sixteenth.
        let s =
            Rational::from_ratio(((room * 8.0).floor() as i64).max(1) * sign as i64, 16).unwrap();
        let s64 = s.to_f64_nearest();
        let mut dec = Decider::default();
        certify_regular(
            &span,
            [&Rational::zero(), &Rational::one()],
            &up,
            &s,
            &mut dec,
        )
        .unwrap_or_else(|r| panic!("case {case}: {r:?}"));
        for tolerance in ["1/100", "1/10000", "1/1000000"] {
            let tolerance = Rational::parse(tolerance).unwrap();
            let t64 = tolerance.to_f64_nearest();
            let k = curve_offset::grid_exponent(&tolerance);
            let end = |u: f64| {
                let (o, _) = curve_offset::offset_at(&span, u, &[0.0, 0.0, 1.0], s64);
                round_point(o, k)
            };
            let (a, b) = (end(0.0), end(1.0));
            let eighth = tolerance.checked_div(&Rational::from_i64(8)).unwrap();
            for (u, p) in [(Rational::zero(), &a), (Rational::one(), &b)] {
                assert!(certify_point(&span, &u, p, &up, &s, &eighth, &mut dec).unwrap());
            }
            let fit = fit_span(
                &span,
                [&Rational::zero(), &Rational::one()],
                &a,
                &b,
                &up,
                &s,
                &tolerance,
                &mut dec,
            )
            .unwrap_or_else(|r| panic!("case {case} at {t64}: {r:?}"));
            pieces += fit.pieces.len();
            for (j, piece) in fit.pieces.iter().enumerate() {
                let p: [[f64; 3]; 4] =
                    std::array::from_fn(|i| piece[i].each_ref().map(Rational::to_f64_nearest));
                let (u0, u1) = (
                    fit.nodes[j].to_f64_nearest(),
                    fit.nodes[j + 1].to_f64_nearest(),
                );
                for i in 0..=40 {
                    let v = i as f64 / 40.0;
                    let f = cubic(&p, v);
                    let o = offset(&h, u0 + v * (u1 - u0), s64);
                    let error = (f[0] - o[0]).hypot(f[1] - o[1]).hypot(f[2]);
                    worst = worst.max(error / t64);
                    assert!(error <= t64 * (1.0 + 1e-9), "case {case} at {t64}: {error}");
                }
            }
        }
    }
    println!("generated offsets: {pieces} pieces, largest error {worst:.3} of the tolerance");
}

#[test]
fn an_offset_past_the_tightest_bend_or_along_the_curve_refuses() {
    let mut dec = Decider::default();
    let q = |s: &str| Rational::parse(s).unwrap();
    // A quadratic turning left, its tightest radius about 7.07 at its middle.
    let arc = OffsetSpan::new(vec![
        [q("10"), q("0"), q("0"), q("1")],
        [q("10"), q("10"), q("0"), q("1")],
        [q("0"), q("10"), q("0"), q("1")],
    ])
    .unwrap();
    let up = [q("0"), q("0"), q("1")];
    let whole = [&Rational::zero(), &Rational::one()];
    // Turning left, the offset along +z moves right, away from the centre.
    certify_regular(&arc, whole, &up, &q("20"), &mut dec).unwrap();
    let inward = certify_regular(&arc, whole, &up, &q("-20"), &mut dec).unwrap_err();
    assert_eq!(inward.code, OFFSET_FOLDS);
    // The direction along the line itself.
    let line = OffsetSpan::line(&[q("0"), q("0"), q("0")], &[q("0"), q("0"), q("5")]);
    let along = certify_regular(&line, whole, &up, &q("1"), &mut dec).unwrap_err();
    assert_eq!(along.code, OFFSET_ALONG_DIRECTION);
}
