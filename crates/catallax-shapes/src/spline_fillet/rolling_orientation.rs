//! Cone separation for both surfaces and their straight-line homotopy.
//! If two parameter pairs have the same image, a station secant at fixed w
//! must cancel a sector secant at fixed station. Bound the first over the
//! possible collision window and the second on its own station interval. A strict separating
//! minor excludes cancellation, folds and reversals, including at seams.
use super::*;

type Vector = [Ball; 3];
fn hull<const N: usize>(a: &[Ball; N], b: &[Ball; N]) -> [Ball; N] {
    std::array::from_fn(|i| a[i].hull(&b[i]))
}

#[derive(Debug)]
pub(super) struct Cone {
    velocity: Vector,
    sector: [Vector; 2],
}

impl Cone {
    pub(super) fn hull(&self, other: &Self) -> Self {
        Self {
            velocity: hull(&self.velocity, &other.velocity),
            sector: std::array::from_fn(|i| hull(&self.sector[i], &other.sector[i])),
        }
    }

    pub(super) fn bound(
        net: &[[Rational; 4]],
        h: &Rational,
        origin: &[Rational; 3],
        rows: &[[Jet; 4]; 3],
        start: &[[Jet; 4]; 3],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.charge_work(2800)?;
        let shifted = |i: usize, k: usize| -> Ball {
            if k == 3 {
                ball(&net[i][3])
            } else {
                ball(&(&net[i][k] - &(&origin[k] * &net[i][3])))
            }
        };
        let mut position: [Vector; 3] = std::array::from_fn(|j| {
            std::array::from_fn(|k| ball(&(&net[j][k] / &net[j][3] - origin[k].clone())))
        });
        // Use Taylor enclosures about the isolated endpoint, not the
        // unrestricted Newton box. Retain the weight correlation under
        // translation before bounding the derivative.
        let dt = ball(h).hull(&ball(&Rational::zero()));
        let shifted_jet = |jets: &[Jet; 4], k: usize, d: usize| {
            if k == 3 {
                jets[k].0[d].clone()
            } else {
                &jets[k].0[d] - &(&ball(&origin[k]) * &jets[3].0[d])
            }
        };
        let mut derivative: [[Ball; 4]; 3] = std::array::from_fn(|j| {
            std::array::from_fn(|k| {
                let tangent = shifted_jet(&start[j], k, 1);
                let delta = &dt * &shifted_jet(&rows[j], k, 2);
                let local = tangent + (&delta + &delta);
                let whole = shifted_jet(&rows[j], k, 1);
                ball(&local.lo().max(whole.lo())).hull(&ball(&local.hi().min(whole.hi())))
            })
        });
        let scale = ball(&(&Rational::from_i64(3) / h));
        for j in 0..3 {
            for k in 0..3 {
                let at = |i: usize| shifted_jet(&start[j], i, 0) + &dt * &derivative[j][i];
                let p = at(k)
                    .checked_div(&at(3))
                    .ok_or_else(|| fail("unresolved arc weight"))?;
                position[j][k] = position[j][k].hull(&p);
                for i in 1..4 {
                    let row = 3 * i + j;
                    position[j][k] = position[j][k]
                        .hull(&ball(&(&net[row][k] / &net[row][3] - origin[k].clone())));
                }
            }
            for k in 0..4 {
                let mut left = shifted(j, k);
                for i in 1..4 {
                    let right = shifted(3 * i + j, k);
                    derivative[j][k] = derivative[j][k].hull(&(&(&right - &left) * &scale));
                    left = right;
                }
            }
        }
        // H_tau is a positive combination of Q'_xyz - H Q'_weight.
        // H_w is in the positive cone of its two adjacent Euclidean
        // control differences (the outer chord is their sum).
        let points = hull(&hull(&position[0], &position[1]), &position[2]);
        let velocity = std::array::from_fn(|k| {
            let v = |j: usize| &derivative[j][k] - &(&points[k] * &derivative[j][3]);
            v(0).hull(&v(1)).hull(&v(2))
        });
        let sector =
            std::array::from_fn(|j| std::array::from_fn(|k| &position[j + 1][k] - &position[j][k]));
        let cone = Self { velocity, sector };
        cone.separated(&cone.velocity, dec)?;
        Ok(cone)
    }

    fn separated(&self, v: &Vector, dec: &mut Decider) -> Result<(), Refusal> {
        dec.charge_work(560)?;
        let [a, b] = &self.sector;
        let cross = |p: &Vector| -> Vector {
            std::array::from_fn(|i| {
                let j = (i + 1) % 3;
                let k = (i + 2) % 3;
                &(&v[j] * &p[k]) - &(&v[k] * &p[j])
            })
        };
        let [first, second] = [cross(a), cross(b)];
        if (0..3).any(|k| !first[k].hull(&second[k]).contains_zero()) {
            return Ok(());
        }
        // Select a normal from the midpoints, but check both entire boxes.
        let normal: Vector = std::array::from_fn(|k| {
            ball(&(first[k].lo() + first[k].hi() + second[k].lo() + second[k].hi()))
        });
        for c in [first, second] {
            let dot = (0..3).fold(ball(&Rational::zero()), |s, k| s + &c[k] * &normal[k]);
            if dot.lo().sign() != Sign::Positive {
                return Err(fail(
                    "separation of stored and defining tangent cones is unproved",
                ));
            }
        }
        Ok(())
    }
}

pub(super) fn separate(
    cells: &[Cell],
    axis: usize,
    radius: &Rational,
    error: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    // If any interpolated images coincide, the defining points P,Q
    // are at most 2e apart. Thus |P-C(t)|²-r² <= 4e(r+e). The graph
    // bound proves a lower bound m |z(s)-z(t)|² for that difference.
    let margin = cells
        .iter()
        .map(|c| &c.motion.separation)
        .min()
        .ok_or_else(|| fail("empty station graph"))?;
    let limit = (error * &(radius + error)).mul_pow2(2);
    for (i, cell) in cells.iter().enumerate() {
        let z = &cell.motion.centre[axis];
        let mut v = cell.cone.velocity.clone();
        for other in &cells[i + 1..] {
            dec.charge_work(72)?;
            let gap = (&other.motion.centre[axis] - z).pow_u32(2).lo();
            if &gap * margin > limit {
                break;
            }
            v = hull(&v, &other.cone.velocity);
        }
        cell.cone.separated(&v, dec)?;
    }
    Ok(())
}
