//! A linear map that takes the stretch out of a set of vectors.
//!
//! Whether a plane parts two hulls, whether vectors have a common side and
//! whether a surface meets itself do not change under a linear map. A search
//! in binary64 does: vectors stretched along one axis lie so close together
//! that it stalls. So such a question is asked after this map, where the
//! vectors point every way alike, and only the answer is checked on the
//! vectors as they are.

use crate::float_vector::V;

/// The map, as the columns of a lower triangle with a positive diagonal. Its
/// inverse is what is applied.
pub(crate) struct Even([[f64; 3]; 3]);

impl Even {
    /// The map of these vectors. `grain` is the rounding in them. A direction
    /// that they fill no further than a thousand times that is not stretched to
    /// the full width, so that rounding stays a thousandth of it.
    pub(crate) fn of(vectors: impl Iterator<Item = V>, grain: f64) -> Option<Self> {
        let mut sums = [[0.0; 3]; 3];
        let mut count = 0.0;
        for v in vectors {
            count += 1.0;
            for i in 0..3 {
                for j in 0..3 {
                    sums[i][j] += v[i] * v[j];
                }
            }
        }
        let size = (0..3).map(|i| sums[i][i]).fold(0.0, f64::max);
        // Flat sets have no third direction. Sums of squares keep sixteen
        // digits, so they tell a width down to about a millionth of another.
        let floor = (count * (1e3 * grain).powi(2)).max(size * 1e-12);
        let mut low = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..=i {
                let known: f64 = (0..j).map(|k| low[i][k] * low[j][k]).sum();
                let left = sums[i][j] - known;
                low[i][j] = if i == j {
                    left.max(floor).sqrt()
                } else {
                    left / low[j][j]
                };
            }
        }
        (count > 0.0 && size > 0.0 && low.iter().flatten().all(|x| x.is_finite()))
            .then_some(Self(low))
    }

    pub(crate) fn apply(&self, v: V) -> V {
        let mut out = [0.0; 3];
        for i in 0..3 {
            let known: f64 = (0..i).map(|k| self.0[i][k] * out[k]).sum();
            out[i] = (v[i] - known) / self.0[i][i];
        }
        out
    }

    /// The vector that `apply` takes to `v`.
    pub(crate) fn undo(&self, v: V) -> V {
        std::array::from_fn(|i| (0..=i).map(|k| self.0[i][k] * v[k]).sum())
    }

    /// The direction whose product with a cross product is that of `normal`
    /// with the cross product of the mapped vectors, up to a positive factor.
    pub(crate) fn normal(&self, normal: V) -> V {
        self.undo(normal)
    }

    /// The direction whose product with a vector is that of `way` with the
    /// mapped vector.
    pub(crate) fn way(&self, way: V) -> V {
        let mut out = [0.0; 3];
        for i in (0..3).rev() {
            let known: f64 = (i + 1..3).map(|k| self.0[k][i] * out[k]).sum();
            out[i] = (way[i] - known) / self.0[i][i];
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::float_vector::{cross, dot};
    use crate::independent::common_side;

    /// Two directions alone, in a slanted plane, have a side. It need not be
    /// square to them, but it clears the rounding by far.
    #[test]
    fn a_flat_patch_has_a_side() {
        let a = [
            -1.8127677901224023e-12,
            1.2606883934439005e-10,
            -1.6054542971925098e-13,
        ];
        let b = [
            -5.399975974198684e-15,
            1.2818699111054453e-13,
            1.0072023254119855e-10,
        ];
        for noise in [0.0, 6e-24] {
            let side = common_side(&[(a, noise); 12], &[(b, noise); 12]).unwrap();
            assert!(dot(side, cross(a, b)) > 1e-8 * 1.26e-10 * 1.0e-10);
        }
    }

    #[test]
    fn products_carry_over_and_the_stretch_goes() {
        let long: Vec<V> = (0..12)
            .map(|i| {
                let t = f64::from(i);
                [
                    1000.0 * t.cos(),
                    0.3 * t.cos() + (2.0 * t).sin(),
                    0.01 * (3.0 * t).cos(),
                ]
            })
            .collect();
        let even = Even::of(long.iter().copied(), 0.0).unwrap();
        let mapped: Vec<V> = long.iter().map(|v| even.apply(*v)).collect();
        for i in 0..3 {
            for j in 0..3 {
                let sum: f64 = mapped.iter().map(|v| v[i] * v[j]).sum();
                assert!(
                    (sum - f64::from(u8::from(i == j))).abs() < 1e-9,
                    "{i} {j} {sum}"
                );
            }
        }
        let n = [0.3, -0.5, 0.8];
        let (way, normal) = (even.way(n), even.normal(n));
        for (k, (v, m)) in long.iter().zip(&mapped).enumerate() {
            assert!((dot(way, *v) - dot(n, *m)).abs() < 1e-9);
            assert!(
                even.undo(*m)
                    .iter()
                    .zip(v)
                    .all(|(a, b)| (a - b).abs() < 1e-9)
            );
            let (w, l) = (long[(k + 5) % 12], mapped[(k + 5) % 12]);
            let (raw, own) = (dot(normal, cross(*v, w)), dot(n, cross(*m, l)));
            // One factor for all: the product of the diagonal.
            let factor: f64 = (0..3).map(|i| even.0[i][i]).product();
            assert!(
                (raw - factor * own).abs() <= 1e-9 * raw.abs().max(1e-3),
                "{raw} {own}"
            );
        }
    }
}
