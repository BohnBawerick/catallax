//! Where a STEP file puts something: a turn, a uniform scale, perhaps a mirror,
//! and a shift, in exact numbers and millimetres.
//!
//! The readers after this one take geometry only from a frame that is exactly
//! square, so every place here is. A file's directions are decimals and most
//! turns have none, so a frame whose directions have rational lengths is taken
//! as written, and any other becomes the nearest unit quaternion of doubles,
//! whose matrix is exactly a turn whatever its last digits are.

use catallax_numbers::{Decider, Rational};
use catallax_recipe::{Number, Pose};

use super::tree::{Frame, Placement};
use crate::Vec3;
use crate::exact::{cross, dot, unit};
use crate::geometry_source::{Geometry, ParsedStep, rules};

/// How far a scale may be from 1 and still be the rounding of a rigid motion.
const RIGID: f64 = 1e-9;
/// Direction components below this are the rounding of a zero.
const NOISE: f64 = 1e-14;
/// Numbers past this many limbs are rounded to doubles again, so a deeply
/// nested part does not carry every digit of every frame above it.
const LIMBS: u64 = 8;

/// `p -> scale * rows * p + shift`.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub(crate) struct Place {
    /// An exactly orthonormal matrix, of determinant -1 for a mirror.
    pub rows: [Vec3; 3],
    /// Millimetres.
    pub shift: Vec3,
    /// Positive.
    pub scale: Rational,
}

/// A place in doubles, to compare many.
#[derive(Clone, Copy)]
pub(crate) struct PlaceNumbers {
    turn: [[f64; 3]; 3],
    shift: [f64; 3],
    scale: f64,
}

impl PlaceNumbers {
    /// Whether two places put a part in one position, but for the digits their
    /// records leave out.
    pub fn is_near(&self, other: &Self) -> bool {
        let near = |a: &[f64], b: &[f64], by| a.iter().zip(b).all(|(a, b)| (a - b).abs() <= by);
        near(&self.shift, &other.shift, 1e-4)
            && near(self.turn.as_flattened(), other.turn.as_flattened(), 1e-6)
            && (self.scale - other.scale).abs() <= 1e-6
    }
}

fn axis(index: usize) -> Vec3 {
    std::array::from_fn(|i| Rational::from_i64(i64::from(i == index)))
}

fn doubles(v: &Vec3) -> [f64; 3] {
    v.each_ref().map(Rational::to_f64_nearest)
}

/// The shortest decimal of a finite double.
fn decimal(value: f64) -> Rational {
    Rational::parse(&format!("{value}")).expect("a finite double is a decimal")
}

/// The unit quaternion `[w, x, y, z]` of a turn, with `w >= 0`.
pub(super) fn quaternion(columns: &[[f64; 3]; 3]) -> [f64; 4] {
    let m = |row: usize, column: usize| columns[column][row];
    let trace = m(0, 0) + m(1, 1) + m(2, 2);
    let q = if trace > 0. {
        [
            1. + trace,
            m(2, 1) - m(1, 2),
            m(0, 2) - m(2, 0),
            m(1, 0) - m(0, 1),
        ]
    } else if m(0, 0) >= m(1, 1) && m(0, 0) >= m(2, 2) {
        [
            m(2, 1) - m(1, 2),
            1. + m(0, 0) - m(1, 1) - m(2, 2),
            m(0, 1) + m(1, 0),
            m(0, 2) + m(2, 0),
        ]
    } else if m(1, 1) >= m(2, 2) {
        [
            m(0, 2) - m(2, 0),
            m(0, 1) + m(1, 0),
            1. - m(0, 0) + m(1, 1) - m(2, 2),
            m(1, 2) + m(2, 1),
        ]
    } else {
        [
            m(1, 0) - m(0, 1),
            m(0, 2) + m(2, 0),
            m(1, 2) + m(2, 1),
            1. - m(0, 0) - m(1, 1) + m(2, 2),
        ]
    };
    let length = q.iter().map(|c| c * c).sum::<f64>().sqrt();
    let sign = if q[0] < 0. { -1. } else { 1. };
    q.map(|c| {
        let c = sign * c / length;
        if c.abs() < NOISE { 0. } else { c }
    })
}

/// A quaternion of short numbers within the last digit of one in doubles. A turn
/// about a coordinate axis is the ratio of two components, which a continued
/// fraction gives in half the digits of a double (Hardy and Wright, theorem
/// 171: a convergent `p/q` is within `1/q^2`), so its matrix is as long as one.
fn short(q: [f64; 4]) -> [Rational; 4] {
    let mut told: Vec<usize> = (0..4).filter(|&i| q[i] != 0.).collect();
    let [a, b] = told.as_mut_slice() else {
        return q.map(decimal);
    };
    if q[*a].abs() > q[*b].abs() {
        std::mem::swap(a, b);
    }
    let ratio = q[*a] / q[*b];
    let (mut last, mut now) = ([1_i64, 0], [0_i64, 1]);
    let mut rest = ratio.abs();
    while (now[0] as f64 / now[1] as f64 - ratio.abs()).abs() > f64::EPSILON / 4. {
        rest = 1. / rest;
        let whole = rest.floor();
        rest -= whole;
        let next = [0, 1].map(|i| (whole as i64).checked_mul(now[i])?.checked_add(last[i]));
        let [Some(p), Some(r)] = next else {
            return q.map(decimal);
        };
        (last, now) = (now, [p, r]);
    }
    let mut out = [0; 4].map(Rational::from_i64);
    out[*a] = Rational::from_i64(if ratio < 0. { -now[0] } else { now[0] });
    out[*b] = Rational::from_i64(now[1]);
    out
}

/// The matrix with the given columns.
fn matrix(columns: &[Vec3; 3]) -> [Vec3; 3] {
    std::array::from_fn(|row| std::array::from_fn(|column| columns[column][row].clone()))
}

/// The square frame of columns that are square and of any length: theirs, or
/// the nearest one where their lengths are not rational.
fn squared(columns: &[Vec3; 3]) -> Option<[Vec3; 3]> {
    if let [Some(x), Some(y), Some(z)] = columns.each_ref().map(unit) {
        return Some(matrix(&[x, y, z]));
    }
    nearest(columns)
}

fn nearest(columns: &[Vec3; 3]) -> Option<[Vec3; 3]> {
    let mirrored = dot(&cross(&columns[0], &columns[1]), &columns[2]) < Rational::zero();
    let mut near = [[0.; 3]; 3];
    for (near, column) in near.iter_mut().zip(columns) {
        let v = doubles(column);
        let length = v.iter().map(|c| c * c).sum::<f64>().sqrt();
        if !(length.is_finite() && length > 0.) {
            return None;
        }
        *near = v.map(|c| {
            if (c / length).abs() < NOISE {
                0.
            } else {
                c / length
            }
        });
    }
    let along = |v: &[f64; 3]| v.iter().filter(|c| **c != 0.).count() == 1;
    if near.iter().all(along) {
        let sign = |c: f64| Rational::from_i64(i64::from(c > 0.) - i64::from(c < 0.));
        return Some(matrix(&near.map(|v| v.map(sign))));
    }
    if mirrored {
        near[1] = near[1].map(|c| -c);
    }
    let mut pose = Pose::identity();
    pose.rotation = short(quaternion(&near)).map(Number::new);
    let mut rows = crate::scan::rotation(&pose).ok()?;
    if mirrored {
        for row in &mut rows {
            row[1] = -&row[1];
        }
    }
    Some(rows)
}

impl Place {
    pub fn identity() -> Self {
        Self {
            rows: [axis(0), axis(1), axis(2)],
            shift: std::array::from_fn(|_| Rational::zero()),
            scale: Rational::one(),
        }
    }

    pub fn is_identity(&self) -> bool {
        *self == Self::identity()
    }

    pub fn numbers(&self) -> PlaceNumbers {
        let (turn, shift) = self.to_doubles();
        PlaceNumbers {
            turn,
            shift,
            scale: self.scale.to_f64_nearest(),
        }
    }

    pub fn is_near(&self, other: &Self) -> bool {
        self.numbers().is_near(&other.numbers())
    }

    pub fn mirrored(&self) -> bool {
        let [x, y, z] = &self.rows;
        dot(&cross(x, y), z) < Rational::zero()
    }

    fn turned(&self, v: &Vec3) -> Vec3 {
        self.rows.each_ref().map(|row| &dot(row, v) * &self.scale)
    }

    /// This place followed by `next`.
    pub fn then(&self, next: &Self) -> Self {
        let columns = matrix(&self.rows);
        let shift = next.turned(&self.shift);
        Self {
            rows: next
                .rows
                .each_ref()
                .map(|row| columns.each_ref().map(|column| dot(row, column))),
            shift: std::array::from_fn(|i| &shift[i] + &next.shift[i]),
            scale: &self.scale * &next.scale,
        }
        .settled()
    }

    pub fn inverse(&self) -> Self {
        let mut back = Self {
            rows: matrix(&self.rows),
            shift: std::array::from_fn(|_| Rational::zero()),
            scale: &Rational::one() / &self.scale,
        };
        back.shift = back.turned(&self.shift).map(|c| -&c);
        back
    }

    /// The place with overlong numbers rounded.
    fn settled(mut self) -> Self {
        if self.rows.iter().flatten().any(|c| c.limbs() > LIMBS)
            && let Some(rows) = nearest(&matrix(&self.rows))
        {
            self.rows = rows;
        }
        for c in &mut self.shift {
            if c.limbs() > LIMBS {
                *c = decimal(c.to_f64_nearest());
            }
        }
        self
    }

    /// The mirror and scale of this place alone, and the rigid motion left once
    /// those are done first.
    pub fn split(&self) -> (Self, Self) {
        let mut shape = Self::identity();
        shape.scale = self.scale.clone();
        if self.mirrored() {
            shape.rows[0][0] = Rational::from_i64(-1);
        }
        let motion = shape.inverse().then(self);
        (shape, motion)
    }

    /// The columns of the turn and the shift, as doubles.
    pub fn to_doubles(&self) -> ([[f64; 3]; 3], [f64; 3]) {
        (
            matrix(&self.rows).each_ref().map(doubles),
            doubles(&self.shift),
        )
    }

    /// The place a frame or a transformation operator describes, in the units
    /// of `unit_mm` millimetres. `None` where it cannot be read.
    pub fn of(
        source: &ParsedStep,
        item: u64,
        unit_mm: &Rational,
        dec: &mut Decider,
    ) -> Option<Self> {
        let read = source.geometry(item, dec).ok()?;
        let mut ratios = |id: Option<u64>| match id {
            Some(id) => source.direction_ratios(id, dec).ok().map(Some),
            None => Some(None),
        };
        let (origin, columns, scale) = match read {
            Geometry::Axis2Placement3d(origin, z, x) => {
                let z = ratios(z)?.unwrap_or_else(|| axis(2));
                let x = crate::recognize::placement_reference(&z, ratios(x)?)?;
                let y = cross(&z, &x);
                (origin, [x, y, z], Rational::one())
            }
            Geometry::Transformation(operator) if operator.dimension == Some(3) => {
                let uneven = |kind: &&str| kind.contains("NON_UNIFORM");
                if source.entity_types(item).ok()?.iter().any(uneven) {
                    return None;
                }
                let [x, y, z] = operator.axes;
                let columns = rules::moved_axes([ratios(x)?, ratios(y)?, ratios(z)?])?;
                let [scale, ..] = operator.scales;
                let scale = scale.unwrap_or_else(Rational::one);
                if scale <= Rational::zero() {
                    return None;
                }
                let rigid = (scale.to_f64_nearest() - 1.).abs() <= RIGID;
                let scale = if rigid { Rational::one() } else { scale };
                (operator.origin, columns, scale)
            }
            _ => return None,
        };
        let units = std::array::from_fn(|_| unit_mm.clone());
        Some(Self {
            rows: squared(&columns)?,
            shift: source.cartesian_point(origin, &units, dec).ok()?,
            scale,
        })
    }

    /// The place of a child in its parent.
    pub fn of_child(
        source: &ParsedStep,
        placement: Placement,
        unit_mm: impl Fn(u64) -> Rational,
        dec: &mut Decider,
    ) -> Option<Self> {
        let mut frame =
            |frame: Frame| Self::of(source, frame.item, &unit_mm(frame.representation), dec);
        let second = frame(placement.second)?;
        let place = match placement.first {
            Some(first) => frame(first)?.inverse().then(&second),
            None => second,
        };
        Some(if placement.inverted {
            place.inverse()
        } else {
            place
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn turn(w: i64, x: i64, y: i64, z: i64) -> Place {
        let mut pose = Pose::identity();
        pose.rotation = [w, x, y, z].map(Number::from);
        Place {
            rows: crate::scan::rotation(&pose).unwrap(),
            ..Place::identity()
        }
    }

    #[test]
    fn a_frame_of_rounded_directions_is_exactly_square_and_nearly_what_was_written() {
        let v = |v: [&str; 3]| v.map(|c| Rational::parse(c).unwrap());
        let (x, z) = (
            v(["0.866025403784", "0.5", "0"]),
            v(["-0.25", "0.433012701892", "0.866025403784"]),
        );
        let x = crate::recognize::placement_reference(&z, Some(x)).unwrap();
        for mirrored in [false, true] {
            let mut y = cross(&z, &x);
            if mirrored {
                y = y.map(|c| -&c);
            }
            let rows = squared(&[x.clone(), y, z.clone()]).unwrap();
            let place = Place {
                rows,
                ..Place::identity()
            };
            assert_eq!(place.mirrored(), mirrored);
            assert!(place.then(&place.inverse()).is_identity());
            let (columns, _) = place.to_doubles();
            assert!((columns[2][1] - 0.433_012_701_892).abs() < 1e-11);
        }
        // A turn about an axis has short numbers and is the turn that was meant.
        for degrees in [30_f64, 45., 1e-3, 12.345_678, 179.] {
            let (s, c) = degrees.to_radians().sin_cos();
            let [s, c] = [s, c].map(decimal);
            let rows = squared(&[
                [c.clone(), s.clone(), Rational::zero()],
                [-&s, c.clone(), Rational::zero()],
                axis(2),
            ]);
            let rows = rows.unwrap();
            assert!(rows.iter().flatten().all(|c| c.limbs() == 2));
            assert!((&rows[1][0] - &s).to_f64_nearest().abs() < 4e-16);
            assert!((&rows[0][0] - &c).to_f64_nearest().abs() < 4e-16);
        }
        // The rounding of a direction along an axis is that axis.
        let rounded = squared(&[v(["1", "2e-16", "0"]), v(["-2e-16", "1", "0"]), axis(2)]);
        assert_eq!(rounded, Some(Place::identity().rows));
    }

    #[test]
    fn a_deep_nest_keeps_short_numbers_and_a_mirror_splits_off() {
        let mut place = turn(9, 2, 5, 1);
        place.shift = [3, 4, 5].map(Rational::from_i64);
        let step = place.clone();
        for _ in 0..40 {
            place = place.then(&step);
        }
        assert!(place.rows.iter().flatten().all(|c| c.limbs() <= 2 * LIMBS));
        assert!(place.then(&place.inverse()).rows == Place::identity().rows);
        let mut mirror = step.clone();
        mirror.rows[1] = mirror.rows[1].each_ref().map(|c| -c);
        mirror.scale = Rational::from_i64(3);
        let (shape, motion) = mirror.split();
        assert!(shape.mirrored() && !motion.mirrored() && motion.scale == Rational::one());
        assert_eq!(shape.then(&motion), mirror);
    }
}
