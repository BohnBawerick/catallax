//! Small binary64 vector and matrix helpers for surface fitting.

pub(super) type V = [f64; 3];

pub(super) fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
pub(super) fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
pub(super) fn mul(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
pub(super) fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(super) fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub(super) fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
/// The unit vector along `a`, or `None` when it has no usable direction.
pub(super) fn unit(a: V) -> Option<V> {
    let n = norm(a);
    (n.is_finite() && n > 1e-300).then(|| mul(a, 1.0 / n))
}
/// A unit vector normal to the unit vector `a`: a coordinate axis when `a` is one.
pub(super) fn perpendicular(a: V) -> V {
    let least = (0..3)
        .min_by(|&i, &j| a[i].abs().total_cmp(&a[j].abs()))
        .expect("three axes");
    let mut e = [0.0; 3];
    e[least] = 1.0;
    unit(sub(e, mul(a, a[least]))).expect("the least component is not the direction")
}

/// Solves a dense square system by elimination with partial pivoting.
pub(super) fn solve(mut m: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs()))?;
        if m[p][c].is_nan() || m[p][c].abs() <= 1e-300 {
            return None;
        }
        m.swap(c, p);
        b.swap(c, p);
        for r in c + 1..n {
            let f = m[r][c] / m[c][c];
            if f != 0.0 {
                let (upper, lower) = m.split_at_mut(r);
                for (x, y) in lower[0][c..].iter_mut().zip(&upper[c][c..]) {
                    *x -= f * y;
                }
                b[r] -= f * b[c];
            }
        }
    }
    for c in (0..n).rev() {
        let tail: f64 = (c + 1..n).map(|k| m[c][k] * b[k]).sum();
        b[c] = (b[c] - tail) / m[c][c];
    }
    b.iter().all(|x| x.is_finite()).then_some(b)
}

/// Eigenvalues, ascending, and unit eigenvectors of a symmetric 3 by 3 matrix.
pub(super) fn eigen(mut a: [[f64; 3]; 3]) -> [(f64, V); 3] {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..60 {
        let off = a[0][1].abs() + a[0][2].abs() + a[1][2].abs();
        if off <= 1e-300 {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q].abs() <= 1e-300 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let t = if theta == 0.0 { 1.0 } else { t };
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            for k in 0..3 {
                let (x, y) = (a[k][p], a[k][q]);
                a[k][p] = c * x - s * y;
                a[k][q] = s * x + c * y;
            }
            for k in 0..3 {
                let (x, y) = (a[p][k], a[q][k]);
                a[p][k] = c * x - s * y;
                a[q][k] = s * x + c * y;
            }
            for row in &mut v {
                let (x, y) = (row[p], row[q]);
                row[p] = c * x - s * y;
                row[q] = s * x + c * y;
            }
        }
    }
    let mut out: [(f64, V); 3] = std::array::from_fn(|i| (a[i][i], [v[0][i], v[1][i], v[2][i]]));
    out.sort_by(|x, y| x.0.total_cmp(&y.0));
    out
}
