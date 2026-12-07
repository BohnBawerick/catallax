//! The moved, turned and scaled copies of a case, as exact rational maps.

use catallax_numbers::{Rational, Real};
use catallax_shapes::Point3;

/// `p -> scale * rotation * p + shift`, with an exact orthogonal rotation.
pub struct Pose {
    pub name: &'static str,
    rotation: [[Rational; 3]; 3],
    shift: [Rational; 3],
    scale: Rational,
    rotation_f: [[f64; 3]; 3],
    shift_f: [f64; 3],
    scale_f: f64,
}

fn q(text: &str) -> Rational {
    Rational::parse(text).expect("literal rational")
}

impl Pose {
    /// One of `as-given`, `moved`, `turned` or `scaled`.
    pub fn named(name: &str) -> Option<Self> {
        let identity = || -> [[Rational; 3]; 3] {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    if i == j {
                        Rational::one()
                    } else {
                        Rational::zero()
                    }
                })
            })
        };
        let zero = || -> [Rational; 3] { std::array::from_fn(|_| Rational::zero()) };
        let (name, rotation, shift, scale) = match name {
            "as-given" => ("as-given", identity(), zero(), Rational::one()),
            // A shift a part might sit at, written in decimals.
            "moved" => (
                "moved",
                identity(),
                [q("125.4"), q("-80.2"), q("40.6")],
                Rational::one(),
            ),
            // The unit quaternion (4, 1, 2, 2) / 5 turns about no frame axis.
            "turned" => ("turned", quaternion([4, 1, 2, 2]), zero(), Rational::one()),
            // Millimetres from inches.
            "scaled" => ("scaled", identity(), zero(), q("25.4")),
            _ => return None,
        };
        let rotation_f = rotation
            .each_ref()
            .map(|row| row.each_ref().map(Rational::to_f64_nearest));
        let shift_f = shift.each_ref().map(Rational::to_f64_nearest);
        let scale_f = scale.to_f64_nearest();
        Some(Self {
            name,
            rotation,
            shift,
            scale,
            rotation_f,
            shift_f,
            scale_f,
        })
    }

    /// A direction, turned but not scaled.
    pub fn direction(&self, d: &[Rational; 3]) -> [Rational; 3] {
        std::array::from_fn(|i| {
            &(&(&self.rotation[i][0] * &d[0]) + &(&self.rotation[i][1] * &d[1]))
                + &(&self.rotation[i][2] * &d[2])
        })
    }

    /// A point.
    pub fn point(&self, p: &[Rational; 3]) -> [Rational; 3] {
        let turned = self.direction(p);
        std::array::from_fn(|i| &(&self.scale * &turned[i]) + &self.shift[i])
    }

    /// A length.
    pub fn length(&self, l: &Rational) -> Rational {
        &self.scale * l
    }

    /// A posed point back in the case's own frame, in doubles.
    pub fn back_point(&self, p: [f64; 3]) -> [f64; 3] {
        self.back_vector([0, 1, 2].map(|i| p[i] - self.shift_f[i]))
    }

    pub fn back_point_exact(&self, p: &Point3) -> [Real; 3] {
        let offset = [&p.x, &p.y, &p.z];
        let offset =
            std::array::from_fn::<_, 3, _>(|i| offset[i] - &Real::from(self.shift[i].clone()));
        let scale = Real::from(self.scale.clone());
        std::array::from_fn(|j| {
            let a = &offset[0] * &Real::from(self.rotation[0][j].clone());
            let b = &offset[1] * &Real::from(self.rotation[1][j].clone());
            let c = &offset[2] * &Real::from(self.rotation[2][j].clone());
            (a + b + c) / scale.clone()
        })
    }

    /// A point of the case's own frame, posed, in doubles.
    pub fn forward_point(&self, p: [f64; 3]) -> [f64; 3] {
        let r = &self.rotation_f;
        [0, 1, 2].map(|i| {
            self.scale_f * (r[i][0] * p[0] + r[i][1] * p[1] + r[i][2] * p[2]) + self.shift_f[i]
        })
    }

    /// A length of the case's own frame, posed, in doubles.
    pub fn forward_length(&self, l: f64) -> f64 {
        self.scale_f * l
    }

    /// A posed vector back in the case's own frame, in doubles.
    pub fn back_vector(&self, v: [f64; 3]) -> [f64; 3] {
        let r = &self.rotation_f;
        [0, 1, 2].map(|j| (r[0][j] * v[0] + r[1][j] * v[1] + r[2][j] * v[2]) / self.scale_f)
    }
}

fn quaternion(q: [i64; 4]) -> [[Rational; 3]; 3] {
    let [a, b, c, d] = q;
    let n = a * a + b * b + c * c + d * d;
    let m = [
        [
            a * a + b * b - c * c - d * d,
            2 * (b * c - a * d),
            2 * (b * d + a * c),
        ],
        [
            2 * (b * c + a * d),
            a * a - b * b + c * c - d * d,
            2 * (c * d - a * b),
        ],
        [
            2 * (b * d - a * c),
            2 * (c * d + a * b),
            a * a - b * b - c * c + d * d,
        ],
    ];
    m.map(|row| row.map(|x| Rational::from_ratio(x, n).expect("nonzero norm")))
}
