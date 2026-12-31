//! Quadrature and interpolation on one stretch, in binary64.

use std::sync::OnceLock;

/// The rule of Kronrod with fifteen points on `[-1, 1]`, from the middle out, with
/// the weights of the rule of Gauss with seven points inside it. Piessens and others,
/// "QUADPACK", 1983.
const KRONROD: [[f64; 3]; 8] = [
    [0.0, 0.209_482_141_084_727_82, 0.417_959_183_673_469_4],
    [0.207_784_955_007_898_48, 0.204_432_940_075_298_9, 0.0],
    [
        0.405_845_151_377_397_2,
        0.190_350_578_064_785_4,
        0.381_830_050_505_118_9,
    ],
    [0.586_087_235_467_691_1, 0.169_004_726_639_267_9, 0.0],
    [
        0.741_531_185_599_394_3,
        0.140_653_259_715_525_92,
        0.279_705_391_489_276_64,
    ],
    [0.864_864_423_359_769_1, 0.104_790_010_322_250_19, 0.0],
    [
        0.949_107_912_342_758_5,
        0.063_092_092_629_978_56,
        0.129_484_966_168_869_7,
    ],
    [0.991_455_371_120_812_6, 0.022_935_322_010_529_224, 0.0],
];

/// The points of that rule in order, each with its two weights.
pub(super) fn kronrod() -> [[f64; 3]; 15] {
    std::array::from_fn(|i| {
        if i < 7 {
            let [x, w, g] = KRONROD[7 - i];
            [-x, w, g]
        } else {
            KRONROD[i - 7]
        }
    })
}

/// The points and weights of a rule of Gauss on `[-1, 1]`: the roots of a Legendre
/// polynomial by Newton's steps from Tricomi's start.
pub(super) fn gauss(count: usize) -> Vec<[f64; 2]> {
    let n = count as f64;
    // The polynomial and its derivative, by the recurrence of three terms.
    let legendre = |x: f64| {
        let (mut before, mut own) = (1.0, x);
        for k in 2..=count {
            let k = k as f64;
            (before, own) = (own, ((2.0 * k - 1.0) * x * own - (k - 1.0) * before) / k);
        }
        (own, n * (x * own - before) / (x * x - 1.0))
    };
    (0..count)
        .map(|i| {
            let mut x = -(std::f64::consts::PI * (i as f64 + 0.75) / (n + 0.5)).cos();
            for _ in 0..8 {
                let (value, slope) = legendre(x);
                x -= value / slope;
            }
            let slope = legendre(x).1;
            [x, 2.0 / ((1.0 - x * x) * slope * slope)]
        })
        .collect()
}

/// Values at the points of Chebyshev on `[-1, 1]`, and what each counts for between
/// them (Berrut and Trefethen, "Barycentric Lagrange interpolation", 2004).
pub(super) struct Nodes(Vec<[f64; 2]>);

impl Nodes {
    fn new(count: usize) -> Self {
        let angle = |k: usize| std::f64::consts::PI * (2 * k + 1) as f64 / (2 * count) as f64;
        let side = |k: usize| if k.is_multiple_of(2) { 1.0 } else { -1.0 };
        Self(
            (0..count)
                .map(|k| [angle(k).cos(), side(k) * angle(k).sin()])
                .collect(),
        )
    }
    pub(super) fn points(&self) -> impl Iterator<Item = f64> + '_ {
        self.0.iter().map(|[x, _]| *x)
    }
    /// What each value counts for at `x`.
    pub(super) fn shares(&self, x: f64) -> Vec<f64> {
        if let Some(own) = self.0.iter().position(|[at, _]| (x - at).abs() < 1e-15) {
            return (0..self.0.len())
                .map(|k| if k == own { 1.0 } else { 0.0 })
                .collect();
        }
        let parts: Vec<f64> = self.0.iter().map(|[at, w]| w / (x - at)).collect();
        let sum: f64 = parts.iter().sum();
        parts.into_iter().map(|part| part / sum).collect()
    }
}

/// The most points of Gauss in one stretch.
pub(super) const MOST: usize = 12;

/// How finely a face is summed.
pub(super) struct Rule {
    /// Points of Gauss across a stretch.
    pub gauss: Vec<[f64; 2]>,
    /// Points along a stretch between which whole stretches across it are known.
    pub nodes: Nodes,
    /// How often every stretch is halved.
    pub halved: u32,
}

/// The rules in turn. The first two differ in order alone. They agree to the last
/// digits where the surface is smooth on each stretch, and what they differ by is far
/// more than what the second is off.
pub(super) fn rules() -> &'static [Rule] {
    static RULES: OnceLock<Vec<Rule>> = OnceLock::new();
    RULES.get_or_init(|| {
        [
            (5, 8, 0),
            (8, 11, 0),
            (12, 16, 0),
            (12, 16, 1),
            (12, 16, 2),
            (12, 16, 3),
            (12, 16, 4),
        ]
        .into_iter()
        .map(|(across, along, halved)| Rule {
            gauss: gauss(across),
            nodes: Nodes::new(along),
            halved,
        })
        .collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_rule_sums_the_powers_it_has_to() {
        let whole = |power: i32| {
            if power % 2 == 0 {
                2.0 / f64::from(power + 1)
            } else {
                0.0
            }
        };
        for power in 0..=22 {
            let sum: f64 = kronrod().iter().map(|[x, w, _]| w * x.powi(power)).sum();
            assert!(
                (sum - whole(power)).abs() < 1e-15,
                "Kronrod, {power}: {sum}"
            );
        }
        for power in 0..=13 {
            let sum: f64 = kronrod().iter().map(|[x, _, g]| g * x.powi(power)).sum();
            assert!((sum - whole(power)).abs() < 1e-15, "Gauss, {power}: {sum}");
        }
        for count in [8, 12] {
            let rule = gauss(count);
            for power in 0..2 * count as i32 {
                let sum: f64 = rule.iter().map(|[x, w]| w * x.powi(power)).sum();
                assert!(
                    (sum - whole(power)).abs() < 1e-14,
                    "{count}, {power}: {sum}"
                );
            }
        }
        let nodes = Nodes::new(16);
        for x in [-1.0, -0.3, 0.0, 0.77, 1.0] {
            let shares = nodes.shares(x);
            let sum: f64 = nodes
                .points()
                .zip(&shares)
                .map(|(at, s)| at.powi(9) * s)
                .sum();
            assert!((sum - f64::powi(x, 9)).abs() < 1e-14, "{x}: {sum}");
        }
    }
}
