//! Exact unit directions near the written ones.
//!
//! Numbers a file can hold are unit directions only along the axes (Bahrdt and
//! Seybold 2017, "Rational Points on the Unit Sphere", Theorem 3), so a tilted
//! wall can never touch another exactly as written. Each direction is taken
//! here as the image of a rational point under stereographic projection (their
//! Algorithm 1), which has length exactly 1. Parallel directions are one class
//! and square ones are built square, so both survive exactly. A flat that no
//! distance is measured from needs no length, only a ratio, and the simplest one
//! is what its designer drew: a chamfer's is (1, 1, 0).

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Rational, Sign};

use crate::Vec3;
use crate::exact::{cross, dot, rational_sqrt};

pub(super) type V = [f64; 3];

pub(super) fn add64(a: V, b: V, by: f64) -> V {
    std::array::from_fn(|i| a[i] + b[i] * by)
}
pub(super) fn dot64(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(super) fn cross64(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub(super) fn length64(a: V) -> f64 {
    dot64(a, a).sqrt()
}
pub(super) fn unit64(a: V) -> V {
    let length = length64(a);
    a.map(|value| value / length)
}
pub(super) fn near(v: &Vec3) -> V {
    v.each_ref().map(Rational::to_f64_nearest)
}

/// How far a direction may turn, in radians.
const TURN: f64 = 1e-11;

/// The simplest rational this close to a number.
fn simple(value: f64) -> Rational {
    let value = Rational::from_f64_exact(value).unwrap_or_else(Rational::zero);
    let turn = Rational::from_f64_exact(TURN).expect("finite");
    Rational::simplest_between(&(&value - &turn), &(&value + &turn)).unwrap_or(value)
}

/// The rational point of the unit circle nearest a written one.
pub(super) fn circle(cos: f64, sin: f64) -> [Rational; 2] {
    let length = libm::hypot(cos, sin);
    let (c, s) = ((cos / length).abs(), (sin / length).abs());
    let turned = s > c;
    let (c, s) = if turned { (s, c) } else { (c, s) };
    let t = simple(s / (1.0 + c));
    let tt = &t * &t;
    let one = Rational::one();
    let all = &one + &tt;
    let (c, s) = (&(&one - &tt) / &all, &(&t + &t) / &all);
    let (c, s) = if turned { (s, c) } else { (c, s) };
    [
        if cos < 0.0 { -c } else { c },
        if sin < 0.0 { -s } else { s },
    ]
}

/// The rational unit vector nearest a written one.
fn sphere(direction: V) -> Vec3 {
    let i = largest(direction);
    let (j, k) = ((i + 1) % 3, (i + 2) % 3);
    let below = 1.0 + direction[i].abs();
    let (a, b) = (simple(direction[j] / below), simple(direction[k] / below));
    let one = Rational::one();
    let squares = &(&a * &a) + &(&b * &b);
    let all = &one + &squares;
    let mut found = [Rational::zero(), Rational::zero(), Rational::zero()];
    found[j] = &(&a + &a) / &all;
    found[k] = &(&b + &b) / &all;
    let along = &(&one - &squares) / &all;
    found[i] = if direction[i] < 0.0 { -along } else { along };
    found
}

fn largest(direction: V) -> usize {
    (0..3)
        .max_by(|&a, &b| direction[a].abs().total_cmp(&direction[b].abs()))
        .expect("three axes")
}

pub(super) fn is_unit(a: &Vec3) -> bool {
    dot(a, a) == Rational::one()
}

pub(super) fn scaled(a: &Vec3, by: &Rational) -> Vec3 {
    a.each_ref().map(|value| value * by)
}

pub(super) fn sum(a: &Vec3, b: &Vec3) -> Vec3 {
    std::array::from_fn(|i| &a[i] + &b[i])
}

pub(super) fn negated(a: &Vec3) -> Vec3 {
    a.each_ref().map(|value| -value)
}

/// Two exact directions square to one, and to each other with length 1 where
/// the given one has length 1: the images of two axes under the reflection that
/// takes the third to it.
pub(super) fn frame(axis: &Vec3) -> [Vec3; 2] {
    let i = largest(near(axis));
    let (j, k) = ((i + 1) % 3, (i + 2) % 3);
    let along = |n: usize| -> Vec3 {
        std::array::from_fn(|m| {
            if m == n {
                Rational::one()
            } else {
                Rational::zero()
            }
        })
    };
    if !is_unit(axis) {
        return [cross(axis, &along(j)), cross(axis, &along(k))];
    }
    let mut u = axis.clone();
    u[i] = if u[i].sign() == Sign::Negative {
        &u[i] - &Rational::one()
    } else {
        &u[i] + &Rational::one()
    };
    let uu = dot(&u, &u);
    [j, k].map(|n| {
        let by = &(&u[n] + &u[n]) / &uu;
        let mut image = scaled(&u, &-by);
        image[n] = &image[n] + &Rational::one();
        image
    })
}

/// The exact direction of a class that others fix.
#[derive(Clone, Copy, Debug)]
pub(super) enum Follows {
    /// Square to an axis, at an angle from a direction square to it. Two that
    /// lie as mirror images about that direction stay mirror images.
    Turned { from: usize, about: usize },
    /// Where a flat touches a cone: square to the cone's axis, in the plane of
    /// the axis and the flat's normal.
    Touching {
        flat: usize,
        same: bool,
        cone: usize,
    },
}

struct Class {
    /// The written direction, of length 1.
    near: V,
    /// Whether the file writes it, as a surface's axis or normal.
    written: bool,
    /// Whether it is the axis of a round wall.
    round: bool,
    /// Whether a distance is measured along it, which takes a length of 1.
    measured: bool,
    follows: Option<Follows>,
    /// The class this one joined, and whether they point the same way.
    joined: Option<(usize, bool)>,
    exact: Option<Vec3>,
}

/// Classes of parallel directions and how they lie to each other.
#[derive(Default)]
pub(super) struct Directions {
    classes: Vec<Class>,
    square: Vec<[usize; 2]>,
    /// Classes the file writes square though no edge says so.
    aligned: Vec<[usize; 2]>,
    /// A flat's normal, a cone's axis, and the cosine and sine of its half angle.
    leans: Vec<(usize, usize, [Rational; 2])>,
}

impl Directions {
    pub fn add(&mut self, near: V, written: bool) -> usize {
        self.classes.push(Class {
            near: unit64(near),
            written,
            round: false,
            measured: !written,
            follows: None,
            joined: None,
            exact: None,
        });
        self.classes.len() - 1
    }

    /// Adds the axis of a round wall.
    pub fn round(&mut self, near: V) -> usize {
        let class = self.add(near, true);
        self.classes[class].round = true;
        self.measure(class);
        class
    }

    pub fn follow(&mut self, near: V, follows: Follows) -> usize {
        let class = self.add(near, false);
        self.classes[class].follows = Some(follows);
        class
    }

    fn head(&self, mut class: usize) -> (usize, bool) {
        let mut same = true;
        while let Some((next, agrees)) = self.classes[class].joined {
            same = same == agrees;
            class = next;
        }
        (class, same)
    }

    /// Makes two classes parallel.
    pub fn join(&mut self, a: usize, b: usize) {
        let same = dot64(self.classes[a].near, self.classes[b].near) > 0.0;
        let ((mut a, sa), (mut b, sb)) = (self.head(a), self.head(b));
        if a == b {
            return;
        }
        let rank = |c: &Class| (axis(c.near).is_some() && c.written, c.written);
        if rank(&self.classes[b]) > rank(&self.classes[a]) {
            std::mem::swap(&mut a, &mut b);
        }
        self.classes[a].round |= self.classes[b].round;
        self.classes[b].joined = Some((a, (sa == sb) == same));
    }

    pub fn square(&mut self, a: usize, b: usize) {
        self.square.push([a, b]);
        self.measure(a);
        self.measure(b);
    }

    /// Has a class take a length of exactly 1.
    pub fn measure(&mut self, class: usize) {
        self.classes[class].measured = true;
    }

    /// Makes every two written directions this close to parallel one class, and
    /// notes those this close to square.
    pub fn align(&mut self, slack: f64) {
        let mut heads: Vec<usize> = Vec::new();
        for class in 0..self.classes.len() {
            if !self.classes[class].written || self.classes[class].joined.is_some() {
                continue;
            }
            let near = self.classes[class].near;
            let known = heads
                .iter()
                .copied()
                .find(|&head| length64(cross64(self.classes[head].near, near)) < slack);
            match known {
                Some(head) => self.join(head, class),
                None => heads.push(class),
            }
        }
        // A flat along a round wall may touch it.
        let mut round = Vec::new();
        for (at, &a) in heads.iter().enumerate() {
            for &b in &heads[at + 1..] {
                if dot64(self.classes[a].near, self.classes[b].near).abs() < slack {
                    self.aligned.push([a, b]);
                    round.extend(
                        [[a, b], [b, a]]
                            .into_iter()
                            .filter_map(|[from, to]| self.classes[from].round.then_some(to)),
                    );
                }
            }
        }
        for class in round {
            self.measure(class);
        }
    }

    pub fn lean(&mut self, flat: usize, axis: usize, half: [Rational; 2]) {
        self.leans.push((flat, axis, half));
        self.measure(flat);
        self.measure(axis);
    }

    /// The exact direction of a class, once they are settled.
    pub fn exact(&self, class: usize) -> Option<Vec3> {
        if let Some(Follows::Touching { flat, same, cone }) = self.classes[class].follows {
            let [cos, sin] = self
                .leans
                .iter()
                .find(|lean| lean.0 == flat && lean.1 == cone)
                .map(|lean| &lean.2)?;
            let normal = self.exact(flat)?;
            let normal = if same { normal } else { negated(&normal) };
            let across = sum(&normal, &scaled(&self.exact(cone)?, sin));
            return Some(scaled(&across, &cos.recip()?));
        }
        let (head, same) = self.head(class);
        let exact = self.classes[head].exact.as_ref()?;
        Some(if same { exact.clone() } else { negated(exact) })
    }

    /// The exact direction, if its length is exactly 1.
    pub fn unit(&self, class: usize) -> Option<Vec3> {
        self.exact(class).filter(is_unit)
    }

    /// Settles every class: the axes first, then those that two others fix, then
    /// the ones most others read.
    pub fn settle(&mut self) {
        let mut members: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for class in 0..self.classes.len() {
            if !matches!(self.classes[class].follows, Some(Follows::Touching { .. })) {
                members.entry(self.head(class).0).or_default().push(class);
            }
        }
        let around = |pairs: &[[usize; 2]]| {
            let mut square: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
            for [a, b] in pairs {
                let (a, b) = (self.head(*a).0, self.head(*b).0);
                if a != b {
                    square.entry(a).or_default().insert(b);
                    square.entry(b).or_default().insert(a);
                }
            }
            square
        };
        let square = around(&self.square);
        let aligned = around(&self.aligned);
        let mut leans: BTreeMap<usize, Vec<(usize, [Rational; 2])>> = BTreeMap::new();
        for (flat, axis, half) in &self.leans {
            let (flat, axis) = (self.head(*flat).0, self.head(*axis).0);
            leans.entry(flat).or_default().push((axis, half.clone()));
            leans.entry(axis).or_default().push((flat, half.clone()));
        }
        let mean: BTreeMap<usize, V> = members
            .iter()
            .map(|(&head, all)| {
                let mut total = [0.0; 3];
                for &class in all {
                    let near = self.classes[class].near;
                    let sign = if self.head(class).1 { 1.0 } else { -1.0 };
                    let weight = if self.classes[class].written {
                        1.0
                    } else {
                        1e-3
                    };
                    total = add64(total, near, sign * weight);
                }
                (head, unit64(total))
            })
            .collect();
        let none = BTreeSet::new();
        let mut mirrors: BTreeMap<(usize, usize, i64), [Rational; 2]> = BTreeMap::new();
        let mut settled: BTreeSet<usize> = BTreeSet::new();
        let ready = |classes: &[Class], settled: &BTreeSet<usize>, head: usize| {
            let around = square.get(&head).unwrap_or(&none);
            (
                axis(classes[head].near).is_some() && classes[head].written,
                members[&head].iter().any(|&c| classes[c].written),
                around
                    .iter()
                    .filter(|other| settled.contains(other))
                    .take(2)
                    .count(),
                leans
                    .get(&head)
                    .is_none_or(|all| all.iter().any(|(other, _)| settled.contains(other))),
                around.len(),
                std::cmp::Reverse(head),
            )
        };
        let mut waiting: BTreeMap<usize, _> = members
            .keys()
            .map(|&head| (head, ready(&self.classes, &settled, head)))
            .collect();
        let mut order: BTreeSet<_> = waiting.values().copied().collect();
        while let Some(next) = order.pop_last() {
            let head = next.5.0;
            waiting.remove(&head);
            settled.insert(head);
            let beside = |of: &BTreeMap<usize, BTreeSet<usize>>| -> Vec<Vec3> {
                of.get(&head)
                    .unwrap_or(&none)
                    .iter()
                    .filter_map(|other| self.classes[*other].exact.clone())
                    .collect()
            };
            let known = beside(&square);
            let toward = mean[&head];
            let exact = if let Some(axis) =
                axis(self.classes[head].near).filter(|_| self.classes[head].written)
            {
                axis
            } else if let Some(found) = self.leaning(leans.get(&head), &known, toward) {
                found
            } else if let Some(found) = self.turned(&members[&head], toward, &mut mirrors) {
                found
            } else {
                // Square to what an edge asks for first, then to what the file
                // writes square to its last digits.
                let measured = members[&head].iter().any(|&c| self.classes[c].measured);
                let mut all = known.clone();
                // A direction to measure along keeps square only to others such:
                // square to two with no length of their own it may have none.
                let mut beside = beside(&aligned);
                beside.retain(|other| !measured || is_unit(other));
                all.extend(beside);
                let both = squared(&all, toward, measured);
                if length64(cross64(unit64(near(&both)), toward)) < 1e-8 {
                    both
                } else {
                    squared(&known, toward, measured)
                }
            };
            self.classes[head].exact = Some(exact);
            let touched = square.get(&head).into_iter().flatten().copied().chain(
                leans
                    .get(&head)
                    .into_iter()
                    .flatten()
                    .map(|(other, _)| *other),
            );
            for other in touched {
                if let Some(held) = waiting.get_mut(&other) {
                    order.remove(held);
                    *held = ready(&self.classes, &settled, other);
                    order.insert(*held);
                }
            }
        }
    }

    /// A direction at a cone's half angle from one already settled.
    fn leaning(
        &self,
        leans: Option<&Vec<(usize, [Rational; 2])>>,
        known: &[Vec3],
        toward: V,
    ) -> Option<Vec3> {
        let (from, [cos, sin]) = leans?.iter().find_map(|(other, half)| {
            Some((
                self.classes[*other].exact.clone().filter(is_unit)?,
                half.clone(),
            ))
        })?;
        let across = match known {
            [] => {
                let [x, y] = frame(&from);
                let [c, s] = circle(dot64(toward, near(&x)), dot64(toward, near(&y)));
                sum(&scaled(&x, &c), &scaled(&y, &s))
            }
            [other] if is_unit(other) && dot(other, &from).is_zero() => {
                let side = cross(other, &from);
                if dot64(near(&side), toward) > 0.0 {
                    side
                } else {
                    negated(&side)
                }
            }
            _ => return None,
        };
        let sin = if dot64(near(&from), toward) > 0.0 {
            sin
        } else {
            -sin
        };
        Some(sum(&scaled(&from, &sin), &scaled(&across, &cos)))
    }

    fn turned(
        &self,
        members: &[usize],
        toward: V,
        mirrors: &mut BTreeMap<(usize, usize, i64), [Rational; 2]>,
    ) -> Option<Vec3> {
        let [class] = members else { return None };
        let Some(Follows::Turned { from, about }) = self.classes[*class].follows else {
            return None;
        };
        let (from, about) = (self.head(from).0, self.head(about).0);
        let normal = self.classes[from].exact.clone().filter(is_unit)?;
        let axis = self.classes[about].exact.clone().filter(is_unit)?;
        if !dot(&normal, &axis).is_zero() {
            return None;
        }
        let side = cross(&axis, &normal);
        let (c, s) = (dot64(toward, near(&normal)), dot64(toward, near(&side)));
        // A key only: which written directions are mirror images.
        #[allow(clippy::cast_possible_truncation)]
        let key = (from, about, (s.abs() * 1e10).round() as i64);
        let [cos, sin] = mirrors
            .entry(key)
            .or_insert_with(|| circle(c.abs(), s.abs()))
            .clone();
        let cos = if c < 0.0 { -cos } else { cos };
        let sin = if s < 0.0 { -sin } else { sin };
        Some(sum(&scaled(&normal, &cos), &scaled(&side, &sin)))
    }
}

/// The exact turn nearest a rounded one, or `None` for a reflection. Its columns
/// are the images of the axes under a rational quaternion.
pub(crate) fn turn(rows: &[Vec3; 3]) -> Option<[Vec3; 3]> {
    let m = rows.each_ref().map(near);
    if dot64(cross64(m[0], m[1]), m[2]) < 0.0 {
        return None;
    }
    // Each product of two parts of the quaternion, times four. The row of its
    // largest part gives the others in proportion.
    let square = [
        1.0 + m[0][0] + m[1][1] + m[2][2],
        1.0 + m[0][0] - m[1][1] - m[2][2],
        1.0 - m[0][0] + m[1][1] - m[2][2],
        1.0 - m[0][0] - m[1][1] + m[2][2],
    ];
    let (wx, wy, wz) = (m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1]);
    let (xy, xz, yz) = (m[0][1] + m[1][0], m[0][2] + m[2][0], m[1][2] + m[2][1]);
    let parts = [
        [square[0], wx, wy, wz],
        [wx, square[1], xy, xz],
        [wy, xy, square[2], yz],
        [wz, xz, yz, square[3]],
    ];
    let most = (0..4).max_by(|&a, &b| square[a].total_cmp(&square[b]))?;
    let [w, x, y, z] = parts[most].map(|part| simple(part / square[most]));
    let two = Rational::from_i64(2);
    let product = |a: &Rational, b: &Rational| &(a * b) * &two;
    let [ww, xx, yy, zz] = [&w, &x, &y, &z].map(|part| part * part);
    let all = &(&ww + &xx) + &(&yy + &zz);
    let rows = [
        [
            &(&ww + &xx) - &(&yy + &zz),
            &product(&x, &y) - &product(&w, &z),
            &product(&x, &z) + &product(&w, &y),
        ],
        [
            &product(&x, &y) + &product(&w, &z),
            &(&ww + &yy) - &(&xx + &zz),
            &product(&y, &z) - &product(&w, &x),
        ],
        [
            &product(&x, &z) - &product(&w, &y),
            &product(&y, &z) + &product(&w, &x),
            &(&ww + &zz) - &(&xx + &yy),
        ],
    ];
    Some(rows.map(|row| row.map(|value| &value / &all)))
}

/// The direction along a coordinate axis, for one written exactly along it.
fn axis(direction: V) -> Option<Vec3> {
    let i = largest(direction);
    (direction[(i + 1) % 3] == 0.0 && direction[(i + 2) % 3] == 0.0).then(|| {
        std::array::from_fn(|n| {
            if n != i {
                Rational::zero()
            } else if direction[i] < 0.0 {
                -Rational::one()
            } else {
                Rational::one()
            }
        })
    })
}

/// The exact direction nearest a written one and square to those given, of
/// length 1 if it is measured along.
fn squared(known: &[Vec3], toward: V, measured: bool) -> Vec3 {
    let Some(first) = known.first() else {
        return if measured {
            sphere(toward)
        } else {
            ratio(toward)
        };
    };
    let second = known[1..]
        .iter()
        .find(|other| length64(cross64(unit64(near(first)), unit64(near(other)))) > 1e-6);
    if let Some(second) = second {
        let both = cross(first, second);
        let both = if dot64(near(&both), toward) < 0.0 {
            negated(&both)
        } else {
            both
        };
        let length = rational_sqrt(&dot(&both, &both)).and_then(|length| length.recip());
        return match length {
            Some(length) => scaled(&both, &length),
            None => both,
        };
    }
    let [x, y] = frame(first);
    let (u, v) = (near(&x), near(&y));
    if is_unit(first) && measured {
        let [c, s] = circle(dot64(toward, u), dot64(toward, v));
        return sum(&scaled(&x, &c), &scaled(&y, &s));
    }
    // Two directions that span the plane, not square to each other.
    let (uu, uv, vv) = (dot64(u, u), dot64(u, v), dot64(v, v));
    let (du, dv) = (dot64(toward, u), dot64(toward, v));
    let below = uu * vv - uv * uv;
    let (a, b) = ((du * vv - dv * uv) / below, (dv * uu - du * uv) / below);
    let [a, b, _] = ratio([a, b, 0.0]);
    sum(&scaled(&x, &a), &scaled(&y, &b))
}

/// The simplest numbers in proportion to those written.
fn ratio(direction: V) -> Vec3 {
    let most = direction[largest(direction)].abs();
    direction.map(|part| simple(part / most))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_rounded_turn_becomes_the_exact_one_beside_it() {
        let (c, s) = (0.3_f64.cos(), 0.3_f64.sin());
        let rows = [[c, -s, 0.0], [s, c, 2.4e-16], [0.0, 0.0, 1.0]]
            .map(|row| row.map(|value| Rational::from_f64_exact(value).unwrap()));
        let exact = turn(&rows).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                let unit = Rational::from_i64(i64::from(i == j));
                assert_eq!(dot(&exact[i], &exact[j]), unit);
                let off = (&exact[i][j] - &rows[i][j]).to_f64_nearest().abs();
                assert!(off < 2.0 * TURN, "{off}");
            }
        }
        let mirrored = [rows[1].clone(), rows[0].clone(), rows[2].clone()];
        assert!(turn(&mirrored).is_none());
    }

    #[test]
    fn a_flat_that_nothing_is_measured_from_takes_the_ratio_it_was_drawn_with() {
        let mut all = Directions::default();
        let (a, b) = (0.577350269189621, 0.577350269189637);
        let corner = all.add([-a, b, -a], true);
        let bevel = all.add([0.707106781186538, 0.707106781186558, 0.0], true);
        let mill = all.round([0.0, 0.0, 1.0]);
        let along = all.add([0.6, 0.800000000000001, 0.0], true);
        all.align(1e-9);
        all.settle();
        let int = |v: [i64; 3]| v.map(Rational::from_i64);
        assert_eq!(all.exact(corner), Some(int([-1, 1, -1])));
        // A flat along a round wall may touch it, so its length counts.
        assert!(all.unit(bevel).is_some() && all.unit(along).is_some());
        assert_eq!(all.exact(mill), Some(int([0, 0, 1])));
    }

    #[test]
    fn settled_directions_keep_length_square_and_mirror() {
        let mut all = Directions::default();
        let tilt = unit64([0.3, 0.4, 0.83]);
        let axis = all.add(tilt, true);
        let flat = all.add(cross64(tilt, [0.0, 0.0, 1.0]), true);
        all.square(axis, flat);
        let side = cross64(tilt, unit64(cross64(tilt, [0.0, 0.0, 1.0])));
        let normal = unit64(cross64(tilt, [0.0, 0.0, 1.0]));
        let lines = [0.6, -0.6].map(|by| {
            let class = all.follow(
                add64(normal.map(|v| v * 0.8), side, by),
                Follows::Turned {
                    from: flat,
                    about: axis,
                },
            );
            all.square(class, axis);
            class
        });
        all.settle();
        let [axis, flat] = [axis, flat].map(|class| all.unit(class).unwrap());
        assert!(dot(&axis, &flat).is_zero());
        let [a, b] = lines.map(|class| all.unit(class).unwrap());
        assert!(dot(&axis, &a).is_zero() && dot(&axis, &b).is_zero());
        assert_eq!(dot(&flat, &a), dot(&flat, &b));
        let [x, y] = frame(&axis);
        assert!(is_unit(&x) && is_unit(&y) && dot(&x, &y).is_zero() && dot(&x, &axis).is_zero());
    }
}
