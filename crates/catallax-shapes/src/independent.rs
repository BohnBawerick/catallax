//! Whether the derivatives of a surface part are never parallel, whatever
//! means of them are taken.
//!
//! Take a map from a rectangle and go from one of its points to another, first
//! along u and then along v. The way in space is the sum of a mean of the
//! derivatives by u and a mean of those by v, each times a distance. If no such
//! means are ever parallel, the sum is zero only for one point and itself: the
//! map reaches no point twice. If one direction has a positive product with
//! the cross product of every pair, they never are, and the map followed by
//! the projection along that direction reaches no point twice either.
//!
//! The derivatives of a polynomial spline are means of its control
//! differences, so the control differences decide. Their lengths do not
//! matter, and neither does a linear map of the whole part: a thin wall is
//! settled by as few parts as a thick one of the same shape.

use crate::float_vector::{V, add, cross, dot, length, scaled, sub, unit};

/// The least sine of an angle that counts as one.
const LEAST: f64 = 1e-11;

/// A vector and how far rounding may have moved it.
pub(crate) type Rounded = (V, f64);

/// The vector along that reaches furthest to one side, and to the other, and
/// the pair whose cross product has the least part along `normal`, as a part
/// of its two lengths and less what rounding may take. `Err` when the vectors
/// along do not all point ahead.
fn least(along: &[Rounded], across: &[Rounded], normal: V) -> Result<(f64, V), ()> {
    let first = along.iter().fold([0.0; 3], |sum, (v, _)| add(sum, *v));
    let ahead = unit(sub(first, scaled(normal, dot(first, normal)))).ok_or(())?;
    let left = cross(normal, ahead);
    let slope = |v: &V| dot(left, *v) / dot(ahead, *v);
    let mut ends = [along[0].0; 2];
    let mut own = 0.0f64;
    for (v, noise) in along {
        if dot(ahead, *v) <= LEAST + noise {
            return Err(());
        }
        if slope(v) < slope(&ends[0]) {
            ends[0] = *v;
        }
        if slope(v) > slope(&ends[1]) {
            ends[1] = *v;
        }
        own = own.max(*noise);
    }
    // Square to the normal, every other vector along is a sum of positive
    // parts of the two ends, so the ends decide.
    let mut worst = (f64::INFINITY, [0.0; 3]);
    for end in ends {
        for (v, noise) in across {
            let area = cross(end, *v);
            let room = dot(normal, area) - own - noise;
            if room < worst.0 {
                worst = (room, area);
            }
        }
    }
    Ok(worst)
}

/// A linear map, as the columns of a lower triangle, after which the vectors
/// point every way alike.
struct Even([[f64; 3]; 3]);

impl Even {
    fn of(vectors: impl Iterator<Item = V>) -> Option<Self> {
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
        let mut low = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..=i {
                let known: f64 = (0..j).map(|k| low[i][k] * low[j][k]).sum();
                let left = sums[i][j] - known;
                low[i][j] = if i == j {
                    // Flat sets have no third direction.
                    left.max(count * 1e-24).sqrt()
                } else {
                    left / low[j][j]
                };
            }
        }
        low.iter()
            .flatten()
            .all(|x| x.is_finite())
            .then_some(Self(low))
    }

    fn apply(&self, v: V) -> V {
        let mut out = [0.0; 3];
        for i in 0..3 {
            let known: f64 = (0..i).map(|k| self.0[i][k] * out[k]).sum();
            out[i] = (v[i] - known) / self.0[i][i];
        }
        out
    }

    /// The direction whose product with a cross product is that of `normal`
    /// with the cross product of the mapped vectors, up to a positive factor.
    fn normal(&self, normal: V) -> V {
        std::array::from_fn(|i| (0..3).map(|k| self.0[i][k] * normal[k]).sum())
    }
}

/// A direction that has a positive product with the cross product of every
/// vector along and every vector across, where one is found.
pub(crate) fn common_side(along: &[Rounded], across: &[Rounded]) -> Option<V> {
    /// Tries at a better direction.
    const TURNS: usize = 24;
    // Unit vectors, each with what rounding may have turned it by.
    let units = |set: &[Rounded]| -> Option<Vec<Rounded>> {
        set.iter()
            .map(|(v, noise)| {
                let long = length(*v);
                (long > 4.0 * noise && long.is_finite())
                    .then(|| (scaled(*v, 1.0 / long), noise / long))
            })
            .collect()
    };
    let (along, across) = (units(along)?, units(across)?);
    let even = Even::of(along.iter().chain(&across).map(|(v, _)| *v))?;
    let mapped = |set: &[Rounded]| -> Option<Vec<Rounded>> {
        set.iter()
            .map(|(v, _)| Some((unit(even.apply(*v))?, 0.0)))
            .collect()
    };
    let (a, b) = (mapped(&along)?, mapped(&across)?);
    let middle = |set: &[Rounded]| set.iter().fold([0.0; 3], |sum, (v, _)| add(sum, *v));
    let mut normal = unit(cross(middle(&a), middle(&b)))?;
    for _ in 0..TURNS {
        let (room, area) = least(&a, &b, normal).ok()?;
        if room > LEAST {
            // The vectors as they are have the last word.
            let normal = unit(even.normal(normal))?;
            let (room, _) = least(&along, &across, normal).ok()?;
            return (room > LEAST).then_some(normal);
        }
        // Turn towards the pair that fails.
        let by = 1e-3 - 1.5 * dot(normal, area);
        normal = unit(add(normal, scaled(unit(area)?, by)))?;
    }
    None
}
