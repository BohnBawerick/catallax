//! Polynomials in two variables on the unit square, by their Bernstein
//! coefficients. A polynomial is nowhere outside the range of its
//! coefficients, and the quotient of two is nowhere outside the range of the
//! coefficient quotients where the lower ones are positive.

use catallax_shapes::binary64::{UNIT_ROUNDOFF, roundings};

pub(super) type V = [f64; 3];

/// How far directions may be out of one plane. The surface about a pole whose
/// directions are that far out may fold within the wall times this of it.
const LEVEL: f64 = 1e-6;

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
pub(super) fn unit(a: V) -> Option<V> {
    let n = norm(a);
    (n > 1e-300 && n.is_finite()).then(|| mul(a, 1.0 / n))
}

/// The binomial coefficients of one degree.
pub(super) fn choose(n: usize) -> Vec<f64> {
    let mut row = vec![1.0; n + 1];
    for k in 1..n {
        row[k] = row[k - 1] * (n + 1 - k) as f64 / k as f64;
    }
    row
}

/// One polynomial of degree `deg`, with its coefficients in rows along the
/// second variable.
#[derive(Clone, Debug)]
pub(super) struct Net {
    pub deg: [usize; 2],
    pub c: Vec<f64>,
}

/// A vector polynomial.
pub(super) type VNet = [Net; 3];

impl Net {
    pub fn constant(value: f64) -> Self {
        Self {
            deg: [0; 2],
            c: vec![value],
        }
    }
    /// The way from one end of a variable.
    pub fn way(axis: usize, end: usize) -> Self {
        let mut deg = [0; 2];
        deg[axis] = 1;
        let c = if end == 0 { [0.0, 1.0] } else { [1.0, 0.0] };
        Self { deg, c: c.to_vec() }
    }
    pub fn plain(&self) -> bool {
        self.deg == [0; 2]
    }
    fn wide(&self) -> usize {
        self.deg[1] + 1
    }
    pub fn times(&self, other: &Self) -> Self {
        if other.plain() {
            return self.scaled(other.c[0]);
        }
        if self.plain() {
            return other.scaled(self.c[0]);
        }
        let deg = [self.deg[0] + other.deg[0], self.deg[1] + other.deg[1]];
        let wide = deg[1] + 1;
        let mut c = vec![0.0; (deg[0] + 1) * wide];
        let weigh = |net: &Self| -> Vec<f64> {
            let (rows, columns) = (choose(net.deg[0]), choose(net.deg[1]));
            net.c
                .iter()
                .enumerate()
                .map(|(k, x)| x * rows[k / net.wide()] * columns[k % net.wide()])
                .collect()
        };
        let (a, b) = (weigh(self), weigh(other));
        for (i, row) in a.chunks(self.wide()).enumerate() {
            for (j, x) in row.iter().enumerate() {
                for (k, low) in b.chunks(other.wide()).enumerate() {
                    let out = &mut c[(i + k) * wide + j..][..other.wide()];
                    for (target, y) in out.iter_mut().zip(low) {
                        *target += x * y;
                    }
                }
            }
        }
        let (rows, columns) = (choose(deg[0]), choose(deg[1]));
        for (k, x) in c.iter_mut().enumerate() {
            *x /= rows[k / wide] * columns[k % wide];
        }
        Self { deg, c }
    }
    pub fn scaled(&self, s: f64) -> Self {
        Self {
            deg: self.deg,
            c: self.c.iter().map(|x| x * s).collect(),
        }
    }
    /// The same polynomial with the coefficients of a higher degree.
    pub fn raised(&self, deg: [usize; 2]) -> Self {
        if deg == self.deg {
            return self.clone();
        }
        let more = [deg[0] - self.deg[0], deg[1] - self.deg[1]];
        if self.plain() {
            return Self {
                deg,
                c: vec![self.c[0]; (deg[0] + 1) * (deg[1] + 1)],
            };
        }
        self.times(&Self {
            deg: more,
            c: vec![1.0; (more[0] + 1) * (more[1] + 1)],
        })
    }
    /// This polynomial plus `s` times another.
    pub fn plus(&self, other: &Self, s: f64) -> Self {
        let deg = [self.deg[0].max(other.deg[0]), self.deg[1].max(other.deg[1])];
        let mut out = self.raised(deg);
        let other = other.raised(deg);
        for (x, y) in out.c.iter_mut().zip(&other.c) {
            *x += s * y;
        }
        out
    }
    pub fn derivative(&self, axis: usize) -> Self {
        if self.deg[axis] == 0 {
            return Self::constant(0.0);
        }
        let mut deg = self.deg;
        deg[axis] -= 1;
        let (wide, step) = (self.wide(), if axis == 0 { self.wide() } else { 1 });
        let mut c = Vec::with_capacity((deg[0] + 1) * (deg[1] + 1));
        for i in 0..=deg[0] {
            for j in 0..=deg[1] {
                let k = i * wide + j;
                c.push(self.deg[axis] as f64 * (self.c[k + step] - self.c[k]));
            }
        }
        Self { deg, c }
    }
    /// The polynomial over the part from `a` to `b` of one variable, on the
    /// unit square again.
    pub fn part(&self, axis: usize, [a, b]: [f64; 2]) -> Self {
        let degree = self.deg[axis];
        let mut out = self.clone();
        if degree == 0 {
            return out;
        }
        let (step, lines, stride) = if axis == 0 {
            (self.wide(), self.wide(), 1)
        } else {
            (1, self.deg[0] + 1, self.wide())
        };
        // Coefficient k is the blossom at a (degree - k times) and b (k times).
        // Equal values stay equal: each step adds a multiple of a difference.
        let mut row = vec![0.0; degree + 1];
        for line in 0..lines {
            let at = |k: usize| line * stride + k * step;
            for k in 0..=degree {
                for (i, x) in row.iter_mut().enumerate() {
                    *x = self.c[at(i)];
                }
                for round in 0..degree {
                    let t = if round < k { b } else { a };
                    for i in 0..degree - round {
                        row[i] += t * (row[i + 1] - row[i]);
                    }
                }
                out.c[at(k)] = row[0];
            }
        }
        out
    }
    pub fn at(&self, [u, v]: [f64; 2]) -> f64 {
        let along = |row: &mut Vec<f64>, t: f64| {
            for round in 1..row.len() {
                for i in 0..row.len() - round {
                    row[i] += t * (row[i + 1] - row[i]);
                }
            }
            row[0]
        };
        let mut column: Vec<f64> = self
            .c
            .chunks(self.wide())
            .map(|row| along(&mut row.to_vec(), v))
            .collect();
        along(&mut column, u)
    }
    pub fn size(&self) -> f64 {
        self.c.iter().fold(0.0, |m, x| m.max(x.abs()))
    }
    /// The largest size of this polynomial over a positive one: `None` where
    /// the lower one is not shown to be positive. Coefficients that are zero
    /// in both, within rounding, say nothing.
    pub fn over(&self, low: &Self) -> Option<f64> {
        let deg = [self.deg[0].max(low.deg[0]), self.deg[1].max(low.deg[1])];
        let (up, low) = (self.raised(deg), low.raised(deg));
        let tiny = 1e-13 * low.size();
        let mut most = 0.0f64;
        for (x, y) in up.c.iter().zip(&low.c) {
            if *y > tiny {
                most = most.max(x.abs() / y);
            } else if x.abs() > tiny || *y < -tiny {
                return None;
            }
        }
        Some(most)
    }
    /// The polynomial of the other variable at one border.
    fn border(&self, axis: usize, end: usize) -> Self {
        let mut deg = self.deg;
        let at = end * deg[axis];
        deg[axis] = 0;
        let c = match axis {
            0 => self.c[at * self.wide()..][..self.wide()].to_vec(),
            _ => self.c.chunks(self.wide()).map(|row| row[at]).collect(),
        };
        Self { deg, c }
    }
    /// The quotient by the variable that is zero at one border, for a
    /// polynomial that is zero there.
    fn divided(&self, axis: usize, end: usize) -> Self {
        let degree = self.deg[axis];
        let mut deg = self.deg;
        deg[axis] -= 1;
        let mut c = Vec::with_capacity((deg[0] + 1) * (deg[1] + 1));
        for i in 0..=deg[0] {
            for j in 0..=deg[1] {
                let mut from = [i, j];
                let k = from[axis];
                let factor = if end == 0 {
                    from[axis] += 1;
                    degree as f64 / (k + 1) as f64
                } else {
                    degree as f64 / (degree - k) as f64
                };
                c.push(self.c[from[0] * self.wide() + from[1]] * factor);
            }
        }
        Self { deg, c }
    }
}

pub(super) fn vector(f: impl FnMut(usize) -> Net) -> VNet {
    std::array::from_fn(f)
}
pub(super) fn along(a: &VNet, b: V) -> Net {
    a[0].scaled(b[0]).plus(&a[1], b[1]).plus(&a[2], b[2])
}
pub(super) fn crosses(a: &VNet, b: &VNet) -> VNet {
    vector(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j].times(&b[k]).plus(&a[k].times(&b[j]), -1.0)
    })
}
pub(super) fn point(a: &VNet, at: [f64; 2]) -> V {
    [a[0].at(at), a[1].at(at), a[2].at(at)]
}

/// A Bezier piece of a rational surface: `x / w`.
#[derive(Clone, Debug)]
pub(super) struct Bezier {
    pub x: VNet,
    pub w: Net,
}

/// A side of a piece that is one point.
#[derive(Clone, Debug)]
pub(super) struct Pole {
    /// The parameter that is constant along the side, and at which end.
    pub axis: usize,
    pub end: usize,
    pub at: V,
    /// The piece is `at + h rest`, with `h` the way from the side in the
    /// parameter, from 0 to 1.
    pub rest: Bezier,
}

impl Pole {
    /// The rest is `side + h slope`, with `side` what it is at the pole.
    pub fn split(&self) -> [Bezier; 2] {
        let (axis, end) = (self.axis, self.end);
        let border = |net: &Net| net.border(axis, end);
        let low = border(&self.rest.w);
        let side = self.rest.x.each_ref().map(border);
        let slope = vector(|i| {
            let mut net = self.rest.x[i]
                .times(&low)
                .plus(&side[i].times(&self.rest.w), -1.0);
            if net.deg[axis] == 0 {
                return Net::constant(0.0);
            }
            let wide = net.wide();
            let at = end * net.deg[axis];
            for (k, x) in net.c.iter_mut().enumerate() {
                if [k / wide, k % wide][axis] == at {
                    *x = 0.0;
                }
            }
            net.divided(axis, end)
        });
        let w = low.times(&self.rest.w);
        [Bezier { x: side, w: low }, Bezier { x: slope, w }]
    }
}

impl Bezier {
    /// The piece over a part of one variable.
    pub fn part(&self, axis: usize, range: [f64; 2]) -> Self {
        Self {
            x: vector(|i| self.x[i].part(axis, range)),
            w: self.w.part(axis, range),
        }
    }
    pub fn at(&self, uv: [f64; 2]) -> V {
        mul(point(&self.x, uv), 1.0 / self.w.at(uv))
    }
    /// The derivatives along both variables.
    pub fn slopes(&self, uv: [f64; 2]) -> [V; 2] {
        let one = 1.0 / self.w.at(uv);
        let p = mul(point(&self.x, uv), one);
        [0, 1].map(|k| {
            let along = self.x.each_ref().map(|x| x.derivative(k));
            let turned = self.w.derivative(k).at(uv);
            mul(sub(point(&along, uv), mul(p, turned)), one)
        })
    }
    /// The piece as seen from a point, along three axes.
    pub fn seen(&self, from: V, axes: &[V; 3]) -> Self {
        let x = vector(|i| self.x[i].plus(&self.w, -from[i]));
        Self {
            x: vector(|k| along(&x, axes[k])),
            w: self.w.clone(),
        }
    }
    /// The control points.
    pub fn hull(&self) -> impl Iterator<Item = V> + '_ {
        let w = &self.w;
        (0..self.x[0].c.len()).map(move |k| {
            let weight = if w.plain() { w.c[0] } else { w.c[k] };
            std::array::from_fn(|i| self.x[i].c[k] / weight)
        })
    }
    /// Whether its points and the origin are in one plane.
    pub fn level(&self) -> bool {
        let [side, other] = self.slopes([0.5; 2]);
        let along = if norm(side) > norm(other) {
            side
        } else {
            other
        };
        let Some(m) = unit(cross(self.at([0.5; 2]), along)) else {
            return false;
        };
        let size = |f: &dyn Fn(V) -> f64| self.hull().map(|p| f(p).abs()).fold(0.0, f64::max);
        size(&|p| dot(p, m)) <= LEVEL * size(&norm)
    }
    /// The sides that are one point.
    pub fn poles(&self) -> Vec<Pole> {
        let hull: Vec<V> = self.hull().collect();
        let [m, n] = self.x[0].deg;
        let size = hull
            .iter()
            .map(|p| norm(sub(*p, hull[0])))
            .fold(0.0, f64::max);
        // What cutting the piece out of its surface may have rounded.
        let lost = UNIT_ROUNDOFF * (roundings(m) + roundings(n));
        let rounding = 1e-11 * size + lost * norm(hull[0]);
        let mut out = Vec::new();
        for (axis, end) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            let side = |k: usize| match axis {
                0 => end * m * (n + 1) + k,
                _ => k * (n + 1) + end * n,
            };
            let count = if axis == 0 { n } else { m };
            let at = hull[side(0)];
            if self.x[0].deg[axis] == 0
                || (0..=count).any(|k| norm(sub(hull[side(k)], at)) > rounding)
            {
                continue;
            }
            let rest = vector(|i| {
                let mut net = self.x[i].plus(&self.w, -at[i]);
                for k in 0..=count {
                    net.c[side(k)] = 0.0;
                }
                net.divided(axis, end)
            });
            out.push(Pole {
                axis,
                end,
                at,
                rest: Self {
                    x: rest,
                    w: self.w.clone(),
                },
            });
        }
        out
    }
}
