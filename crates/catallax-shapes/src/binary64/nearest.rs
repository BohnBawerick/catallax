//! The nearest point of a carrier, with no part of it passed over.
//!
//! A start and Newton's steps find a nearest point, not the nearest. So the
//! steps only improve an answer, and what ends the search is a bound: a part
//! of the carrier is left out once nothing in it can be nearer than the best
//! point found. Parts are taken with the least bound first and are halved.
//!
//! A part's bound comes from its controls. In the form
//! `|C - w T|^2 / w^2` the squared distance of a rational piece is a quotient of
//! two polynomials, and no quotient is under the least ratio of their Bernstein
//! coefficients. This is the exclusion of Chen, Xu, Yong, Wang and Paul,
//! "Computing the minimum distance between a point and a clamped B-spline
//! surface", Graphical Models 71 (2009), theorem 1, taken to weights. It closes
//! on the distance with the square of the part's size. A ball round the
//! controls is asked first, since it costs less, and then the plane through the
//! best point square to the way to it.
//!
//! The part that holds the best point has points as near as one likes, so no
//! bound of that kind closes it before it is tiny. It is closed whole where the
//! squared distance only grows away from that point ([`Piece::grows_from`]).

use super::{Frame, Jet, Net, Uv, basis::bernstein, vector::*};
use std::{cmp::Ordering, collections::BinaryHeap, sync::OnceLock};

/// Room for some numbers on the stack, or on the heap where there are many.
macro_rules! room {
    ($name:ident, $zero:expr, $few:expr, $count:expr) => {
        let (mut few, mut many);
        let count = $count;
        let $name = if count <= $few {
            few = [$zero; $few];
            &mut few[..count]
        } else {
            many = vec![$zero; count];
            &mut many[..]
        };
    };
}

/// Newton steps of one climb.
const STEPS: usize = 40;
/// Parts one search looks at. A point as far from a whole stretch of the
/// carrier as from its nearest place, such as the centre of a ball, would
/// take any number of them. The answer then says how much nearer another
/// could be ([`Nearest::short`]).
const PARTS: usize = 2048;

/// Where steps from a start led.
#[derive(Clone, Copy, Debug)]
pub struct Climb {
    /// The place.
    pub uv: Uv,
    /// Its point.
    pub p: V,
    /// How far that is from the target.
    pub gap: f64,
    /// Whether it ended where no small step comes nearer.
    pub settled: bool,
}

/// Where steps led, with its place on the spline that was searched, where that
/// is known. A curve or surface made from the spline has places of its own.
pub type Found = (Climb, Option<Uv>);

/// The nearest point of a carrier.
#[derive(Clone, Copy, Debug)]
pub struct Nearest {
    /// The place and its distance.
    pub at: Climb,
    /// By how much a point elsewhere could still be nearer. Zero, but for a
    /// search that reached its limit.
    pub short: f64,
}

/// Newton's method on the squared distance from a start, inside the limits.
/// Where the distance bends the wrong way for it, or the step comes no nearer,
/// the step is that of Gauss and Newton, shortened as Levenberg and Marquardt
/// do. `round` marks a direction whose two limits are one place. `stop` is the
/// length under which a move says nothing. `None` once `jet` gives none.
pub fn climb(
    mut jet: impl FnMut(Uv) -> Option<Jet>,
    target: V,
    start: Uv,
    limits: [Option<[f64; 2]>; 2],
    round: [bool; 2],
    stop: f64,
) -> Option<Climb> {
    let inside = |uv: Uv| -> Uv {
        std::array::from_fn(|i| match limits[i] {
            Some([low, high]) if round[i] && !(low..=high).contains(&uv[i]) => {
                low + (uv[i] - low).rem_euclid(high - low)
            }
            Some([low, high]) => uv[i].max(low).min(high),
            None => uv[i],
        })
    };
    // How each direction still pulls toward the target, which are held at a
    // limit, and how long a move the greatest pull asks for.
    let pulls = |uv: Uv, at: &Jet| {
        let r = sub(target, at.p);
        let mut pull = at.d.map(|d| dot(r, d));
        let held: [bool; 2] = std::array::from_fn(|i| {
            !round[i]
                && limits[i].is_some_and(|[low, high]| {
                    (uv[i] <= low && pull[i] < 0.0) || (uv[i] >= high && pull[i] > 0.0)
                })
        });
        let mut most = 0.0_f64;
        for i in 0..2 {
            let square = dot(at.d[i], at.d[i]);
            if held[i] {
                pull[i] = 0.0;
            } else if square > 0.0 {
                most = most.max(pull[i].abs() / square.sqrt());
            }
        }
        (pull, held, most)
    };
    let mut uv = inside(start);
    let mut at = jet(uv)?;
    let mut gap = length(sub(target, at.p));
    let (mut pull, mut held, mut most) = pulls(uv, &at);
    let (mut damping, mut settled) = (0.0_f64, false);
    for _ in 0..STEPS {
        if most <= stop {
            settled = true;
            break;
        }
        let r = sub(target, at.p);
        let ([a, c], b) = (at.d.map(|d| dot(d, d)), dot(at.d[0], at.d[1]));
        // What the bend of the surface takes from the squares.
        let bent = at.dd.map(|d| dot(r, d));
        let [p, q, s] = [a - bent[0], b - bent[1], c - bent[2]];
        let alone = |i: usize, square: f64, bent: f64| {
            let mut step = [0.0; 2];
            step[i] = pull[i]
                / if damping == 0.0 && bent > 0.1 * square {
                    bent
                } else {
                    square * (1.0 + damping)
                };
            step
        };
        let step = if held[0] || a <= 0.0 {
            if c <= 0.0 { break } else { alone(1, c, s) }
        } else if held[1] || c <= 0.0 {
            alone(0, a, p)
        } else {
            let whole = p * s - q * q;
            if damping == 0.0 && p > 0.0 && whole > 1e-6 * a * c {
                [
                    (pull[0] * s - pull[1] * q) / whole,
                    (pull[1] * p - pull[0] * q) / whole,
                ]
            } else {
                let (d, e) = (a * (1.0 + damping), c * (1.0 + damping));
                let whole = d * e - b * b;
                if whole > 1e-14 * d * e {
                    [
                        (pull[0] * e - pull[1] * b) / whole,
                        (pull[1] * d - pull[0] * b) / whole,
                    ]
                } else {
                    [pull[0] / (2.0 * d), pull[1] / (2.0 * e)]
                }
            }
        };
        let next = inside([uv[0] + step[0], uv[1] + step[1]]);
        let there = jet(next)?;
        let reached = length(sub(target, there.p));
        let after = pulls(next, &there);
        // Near the foot of a point off the carrier the distance turns so slowly
        // that rounding hides a move. There the pull tells which place is it.
        let nearer = reached < gap - stop;
        let blind = !nearer && reached <= gap + stop;
        if nearer || blind && after.2 < most {
            (uv, at, gap) = (next, there, reached);
            (pull, held, most) = after;
            damping = if damping < 1e-3 { 0.0 } else { 0.1 * damping };
        } else if blind {
            // No nearer than rounding tells.
            settled = true;
            break;
        } else {
            damping = (8.0 * damping).max(0.01);
        }
    }
    Some(Climb {
        uv,
        p: at.p,
        gap,
        settled,
    })
}

/// The jet of a surface that is only known by its points: slopes by steps
/// forward of half the digits (Dennis and Schnabel, "Numerical Methods for
/// Unconstrained Optimization", 1983, section 5.4), and no bends. `None` once
/// `map` gives none.
pub fn differenced(mut map: impl FnMut(Uv) -> Option<V>, uv: Uv) -> Option<Jet> {
    let p = map(uv)?;
    let mut d = [[0.0; 3]; 2];
    for (i, slope) in d.iter_mut().enumerate() {
        let step = f64::EPSILON.sqrt() * uv[i].abs().max(1.0);
        let mut beside = uv;
        beside[i] += step;
        *slope = scaled(sub(map(beside)?, p), 1.0 / step);
    }
    Some(Jet {
        p,
        d,
        ..Jet::default()
    })
}

/// What the distance to a place depends on, for a carrier made from a spline.
#[derive(Clone, Copy, Debug)]
pub enum Law {
    /// The spline itself.
    Own(V),
    /// The spline swept along a unit vector, as far as it takes.
    Swept(V, V),
    /// The spline turned about the frame's axis: how far out the target is, and
    /// how high.
    Turned(Frame, [f64; 2]),
}

impl Law {
    /// How far the target is from what a point of the spline makes. It changes
    /// by no more than the point moves.
    pub fn gap(&self, p: V) -> f64 {
        match self {
            Self::Own(target) => length(sub(p, *target)),
            Self::Swept(target, way) => {
                let d = sub(p, *target);
                length(along(d, *way, -dot(d, *way)))
            }
            Self::Turned(f, [out, up]) => {
                let l = f.local(p);
                (l[0].hypot(l[1]) - out).hypot(l[2] - up)
            }
        }
    }
    /// The unit vector from the target to a point, in what the distance is
    /// measured in. `None` for a law that is no distance from a point.
    fn away(&self, p: V) -> Option<(V, V)> {
        let (target, d) = match self {
            Self::Own(target) => (*target, sub(p, *target)),
            Self::Swept(target, way) => {
                let d = sub(p, *target);
                (*target, along(d, *way, -dot(d, *way)))
            }
            Self::Turned(..) => return None,
        };
        unit(d).map(|n| (target, n))
    }
    /// A lower bound of the distance over a piece with these controls.
    fn floor(&self, piece: &Piece, shares: &[Vec<f64>; 2]) -> f64 {
        let own = |c: &[f64; 4], target: V| sub([c[0], c[1], c[2]], scaled(target, c[3]));
        match self {
            Self::Own(target) => piece.least(
                |c| {
                    let [x, y, z] = own(c, *target);
                    [x, y, z, 0.0]
                },
                [1.0; 4],
                shares,
            ),
            Self::Swept(target, way) => piece.least(
                |c| {
                    let d = own(c, *target);
                    let [x, y, z] = along(d, *way, -dot(d, *way));
                    [x, y, z, 0.0]
                },
                [1.0; 4],
                shares,
            ),
            Self::Turned(f, [out, up]) => {
                // The distance r from the axis is a root, so it is taken from
                // above by (r^2 / m + m) / 2, which is r at m.
                let local = |c: &[f64; 4]| {
                    let d = own(c, f.o);
                    [dot(d, f.x), dot(d, f.y), dot(d, f.z)]
                };
                let most = piece
                    .controls
                    .iter()
                    .map(|c| {
                        let l = local(c);
                        l[0].hypot(l[1]) / c[3]
                    })
                    .fold(0.0, f64::max);
                if most <= 0.0 {
                    return 0.0;
                }
                let square = 1.0 - out / most;
                piece.least(
                    |c| {
                        let l = local(c);
                        [l[0], l[1], l[2] - up * c[3], c[3]]
                    },
                    [square, square, 1.0, out * (out - most)],
                    shares,
                )
            }
        }
    }
}

/// A Bezier piece of a spline: its part of the parameters, and its controls
/// times their weight with the weight, the second direction running fastest.
#[derive(Clone, Debug)]
pub(super) struct Piece {
    pub part: [[f64; 2]; 2],
    pub degree: [usize; 2],
    pub controls: Vec<[f64; 4]>,
    /// A ball that holds it.
    ball: (V, f64),
}

/// A piece with its halves, which one search after another asks for.
#[derive(Clone, Debug)]
pub(super) struct Kept {
    pub piece: Piece,
    /// How often its span was halved for it.
    depth: u8,
    halves: OnceLock<Box<[Kept; 2]>>,
}
/// Halvings of a span that are kept. Pieces that small are nearly flat, and a
/// search seldom needs a smaller one.
const KEPT: u8 = 8;

impl Kept {
    pub fn new(piece: Piece) -> Self {
        Self {
            piece,
            depth: 0,
            halves: OnceLock::new(),
        }
    }
    /// The halves, where they are kept.
    fn halves(&self) -> Option<&[Self; 2]> {
        (self.depth < KEPT).then(|| {
            &**self.halves.get_or_init(|| {
                Box::new(self.piece.halves().map(|piece| Self {
                    piece,
                    depth: self.depth + 1,
                    halves: OnceLock::new(),
                }))
            })
        })
    }
}

/// The shares `C(n, i) C(n, j) / C(2n, i + j)` of a product of two Bernstein
/// forms.
pub(super) fn shares(n: usize) -> Vec<f64> {
    let row = |n: usize| {
        let mut row = vec![1.0; n + 1];
        for k in 1..=n {
            row[k] = row[k - 1] * (n + 1 - k) as f64 / k as f64;
        }
        row
    };
    let (own, both) = (row(n), row(2 * n));
    (0..=n)
        .flat_map(|i| (0..=n).map(move |j| (i, j)))
        .map(|(i, j)| own[i] * own[j] / both[i + j])
        .collect()
}

impl Piece {
    pub fn new(part: [[f64; 2]; 2], degree: [usize; 2], controls: Vec<[f64; 4]>) -> Self {
        Self {
            part,
            degree,
            ball: ball(&controls),
            controls,
        }
    }
    /// The root of the least ratio of the Bernstein coefficients of a square
    /// form in the controls to those of the squared weight.
    fn least(
        &self,
        map: impl Fn(&[f64; 4]) -> [f64; 4],
        form: [f64; 4],
        [us, vs]: &[Vec<f64>; 2],
    ) -> f64 {
        let [m, n] = self.degree;
        room!(mapped, [0.0; 4], 36, self.controls.len());
        for (own, c) in mapped.iter_mut().zip(&self.controls) {
            *own = map(c);
        }
        let wide = 2 * n + 1;
        room!(sums, 0.0_f64, 121, (2 * m + 1) * wide);
        // Where every weight is one number, so is the square of their sum.
        let first = self.controls[0][3];
        let even = self
            .controls
            .iter()
            .all(|c| c[3].to_bits() == first.to_bits());
        room!(weights, first * first, 121, sums.len());
        if !even {
            weights.fill(0.0);
        }
        // A product counts once for either order of its rows.
        for i in 0..=m {
            for k in i..=m {
                let across = us[i * (m + 1) + k] * if k > i { 2.0 } else { 1.0 };
                for j in 0..=n {
                    let a = i * (n + 1) + j;
                    let p: [f64; 4] = std::array::from_fn(|x| form[x] * mapped[a][x]);
                    let own = (i + k) * wide + j;
                    let row = k * (n + 1);
                    let shares = &vs[j * (n + 1)..][..=n];
                    let others = &mapped[row..][..=n];
                    for ((sum, share), q) in sums[own..][..=n].iter_mut().zip(shares).zip(others) {
                        let square = p[0] * q[0] + p[1] * q[1] + p[2] * q[2] + p[3] * q[3];
                        *sum += across * share * square;
                    }
                    if !even {
                        let weight = across * self.controls[a][3];
                        let others = &self.controls[row..][..=n];
                        for ((sum, share), c) in
                            weights[own..][..=n].iter_mut().zip(shares).zip(others)
                        {
                            *sum += weight * share * c[3];
                        }
                    }
                }
            }
        }
        sums.iter()
            .zip(weights.iter())
            .map(|(square, weight)| square / weight)
            .fold(f64::INFINITY, f64::min)
            .max(0.0)
            .sqrt()
    }
    /// How far the piece is at least from `target` along the unit vector `n`.
    fn ahead(&self, target: V, n: V) -> f64 {
        self.controls
            .iter()
            .map(|c| dot(sub([c[0], c[1], c[2]], scaled(target, c[3])), n) / c[3])
            .fold(f64::INFINITY, f64::min)
    }
    /// Whether no point of the piece is nearer to `target` than the one at
    /// `place` by more than `slack`, shown for the piece as a whole.
    ///
    /// With `p` that point, `r` the way from it to the target and `M = N - w p` for
    /// a point `N / w` of the piece, the squared distance is more than at `p` by
    /// `(|M|^2 - 2 w M . r) / w^2`. From `p` the piece goes on by `A du + B dv`, with
    /// `A` and `B` means of the slopes of `M`, which lie in the hulls of its
    /// control differences. `M . r` has no slope at `p` that leads nearer, so it
    /// is no more than half its second derivatives' greatest values times the
    /// squares. That leaves a form in `du` and `dv` with constant coefficients.
    /// It is never negative where its determinant is not.
    fn grows_from(&self, at: &Climb, place: Uv, target: V, slack: f64) -> bool {
        const BESIDE: f64 = 1e-9;
        let [m, n] = self.degree;
        let inside: Uv = std::array::from_fn(|i| {
            let [low, high] = self.part[i];
            (place[i] - low) / (high - low)
        });
        if inside.iter().any(|s| !(-BESIDE..=1.0 + BESIDE).contains(s)) {
            return false;
        }
        let inside = inside.map(|s| s.clamp(0.0, 1.0));
        let r = sub(target, at.p);
        room!(moved, [0.0; 3], 36, self.controls.len());
        room!(height, 0.0, 36, self.controls.len());
        for ((d, h), c) in moved.iter_mut().zip(height.iter_mut()).zip(&self.controls) {
            *d = sub([c[0], c[1], c[2]], scaled(at.p, c[3]));
            *h = dot(*d, r);
        }
        let (light, heavy) = self
            .controls
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), c| {
                (a.min(c[3]), b.max(c[3]))
            });
        // The piece at the place, which has to be the point's own, and the slopes
        // of the height there.
        let [along, turned] = bernstein::<2>(m + 1, inside[0]);
        let [across, tilted] = bernstein::<2>(n + 1, inside[1]);
        let (mut beside, mut climbs) = ([0.0; 3], [0.0; 2]);
        for i in 0..=m {
            for j in 0..=n {
                let k = i * (n + 1) + j;
                let share = along[i] * across[j];
                beside = add(beside, scaled(moved[k], share));
                climbs[0] += turned[i] * across[j] * height[k];
                climbs[1] += along[i] * tilted[j] * height[k];
            }
        }
        if length(beside) > 0.25 * slack * light {
            return false;
        }
        let gain: f64 = climbs
            .into_iter()
            .zip(inside)
            .map(|(slope, s)| (slope * (1.0 - s)).max(-slope * s))
            .sum();
        if heavy * gain > 0.5 * slack * at.gap * light * light {
            return false;
        }
        // For each direction, by the step to the next control and to the next row
        // of them: the mean of the slopes, how far any is from it, and the most
        // that the height's second derivative is.
        let ways = [[m, n + 1, n], [n, 1, m]].map(|[degree, step, rows]| {
            let other = if step == 1 { n + 1 } else { 1 };
            let at = |s: usize, r: usize| s * step + r * other;
            let times = degree as f64;
            let mut mean = [0.0; 3];
            for r in 0..=rows {
                mean = add(mean, sub(moved[at(degree, r)], moved[at(0, r)]));
            }
            let mean = scaled(mean, 1.0 / (rows + 1) as f64);
            let (mut far, mut bend) = (0.0_f64, 0.0_f64);
            for r in 0..=rows {
                for s in 0..degree {
                    let slope = scaled(sub(moved[at(s + 1, r)], moved[at(s, r)]), times);
                    far = far.max(length(sub(slope, mean)));
                    if s + 1 < degree {
                        let h = |s: usize| height[at(s, r)];
                        bend = bend.max(h(s + 2) - 2.0 * h(s + 1) + h(s));
                    }
                }
            }
            (mean, far, heavy * times * (times - 1.0) * bend)
        });
        let mut twist = 0.0_f64;
        for i in 0..m {
            for j in 0..n {
                let k = i * (n + 1) + j;
                let [a, b] = [k, k + n + 1].map(|k| height[k + 1] - height[k]);
                twist = twist.max((b - a).abs());
            }
        }
        let uv = heavy * (m * n) as f64 * twist;
        let [(a, far_a, uu), (b, far_b, vv)] = ways;
        let (long_a, long_b) = (length(a), length(b));
        let square = |long: f64, far: f64, bend: f64| {
            let least = long - far;
            if least > 0.0 {
                least * least - bend
            } else {
                -1.0
            }
        };
        let (first, second) = (square(long_a, far_a, uu), square(long_b, far_b, vv));
        let mixed = dot(a, b).abs() + long_a * far_b + long_b * far_a + far_a * far_b + uv;
        match self.degree {
            [_, 0] => first >= 0.0,
            [0, _] => second >= 0.0,
            _ => first > 0.0 && second > 0.0 && first * second >= mixed * mixed,
        }
    }
    fn middle(&self) -> Uv {
        self.part.map(|[low, high]| low + 0.5 * (high - low))
    }
    /// The two halves across the direction the controls reach farther in.
    fn halves(&self) -> [Self; 2] {
        let [m, n] = self.degree;
        let at = |i: usize, j: usize| {
            let c = &self.controls[i * (n + 1) + j];
            [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
        };
        let long = |steps: usize, rows: usize, at: &dyn Fn(usize, usize) -> V| {
            (0..=rows)
                .map(|r| {
                    (0..steps)
                        .map(|s| length(sub(at(s + 1, r), at(s, r))))
                        .sum::<f64>()
                })
                .fold(0.0, f64::max)
        };
        let way = usize::from(long(m, n, &at) < long(n, m, &|s, r| at(r, s)));
        let (steps, rows) = ([m, n][way], [n, m][way]);
        let place = |s: usize, r: usize| {
            if way == 0 {
                s * (n + 1) + r
            } else {
                r * (n + 1) + s
            }
        };
        let mut out = [self.clone(), self.clone()];
        for r in 0..=rows {
            // De Casteljau's algorithm at the middle.
            for round in 0..=steps {
                out[0].controls[place(round, r)] = out[1].controls[place(0, r)];
                for s in 0..steps - round {
                    let next = out[1].controls[place(s + 1, r)];
                    let own = &mut out[1].controls[place(s, r)];
                    *own = std::array::from_fn(|x| 0.5 * (own[x] + next[x]));
                }
            }
        }
        let middle = self.middle()[way];
        out[0].part[way][1] = middle;
        out[1].part[way][0] = middle;
        for half in &mut out {
            half.ball = ball(&half.controls);
        }
        out
    }
}

/// A ball round the points of controls: the middle of their box, and how far
/// the farthest is.
pub(super) fn ball<'a>(controls: impl IntoIterator<Item = &'a [f64; 4]> + Clone) -> (V, f64) {
    let point = |c: &[f64; 4]| [c[0] / c[3], c[1] / c[3], c[2] / c[3]];
    let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for c in controls.clone() {
        for (x, value) in point(c).into_iter().enumerate() {
            ends[0][x] = ends[0][x].min(value);
            ends[1][x] = ends[1][x].max(value);
        }
    }
    let middle = scaled(add(ends[0], ends[1]), 0.5);
    let far = controls
        .into_iter()
        .map(|c| length(sub(point(c), middle)))
        .fold(0.0, f64::max);
    (middle, far)
}

/// A part still to look at.
pub(super) enum Part<'a> {
    /// A group of spans of the net's tree.
    Group(usize),
    /// A piece of the tree.
    Kept(&'a Kept),
    /// One too small to keep, or cut by the border of the region.
    Loose(Piece),
}
impl Part<'_> {
    fn piece(&self) -> Option<&Piece> {
        match self {
            Self::Group(_) => None,
            Self::Kept(kept) => Some(&kept.piece),
            Self::Loose(piece) => Some(piece),
        }
    }
}

struct Waiting<'a> {
    floor: f64,
    /// How many answers there had been when the best was tried on it.
    tried: usize,
    /// Parts as near in the order they came, so that every run is the same.
    turn: usize,
    part: Part<'a>,
}
impl PartialEq for Waiting<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Waiting<'_> {}
impl PartialOrd for Waiting<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Waiting<'_> {
    /// The least bound is the greatest, for a heap that gives the greatest.
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .floor
            .total_cmp(&self.floor)
            .then(other.turn.cmp(&self.turn))
    }
}

/// The nearest place of what `law` makes of a net, or of its points set off by a
/// length between the two in `off`, inside a `region` of the net's parameters.
/// `reach` climbs from a place of the net and gives `None` once the work is not
/// paid for. `best` is an answer already known. A point nearer by less than
/// `slack` is not looked for.
pub(super) fn search(
    net: &Net,
    law: &Law,
    off: [f64; 2],
    region: [[f64; 2]; 2],
    mut best: Option<Found>,
    slack: f64,
    mut reach: impl FnMut(Uv, Option<f64>) -> Option<Option<Found>>,
) -> Option<Nearest> {
    let tree = net.tree();
    // A point set off by a distance is at least the difference away.
    let set_off = off[1] > 0.0;
    let bound = |near: f64, far: f64| {
        if set_off {
            (near - off[1]).max(off[0] - far).max(0.0)
        } else {
            near
        }
    };
    let round = |(middle, far): (V, f64)| {
        let gap = law.gap(middle);
        bound((gap - far).max(0.0), gap + far)
    };
    let enough = |best: &Option<Found>, floor: f64| {
        best.as_ref().is_some_and(|(at, _)| floor >= at.gap - slack)
    };
    // Whether the best point itself shows that a piece has none nearer.
    let settles = |best: &Option<Found>, piece: &Piece| {
        let Some((at, place)) = best.as_ref().filter(|_| !set_off) else {
            return false;
        };
        let Some((target, n)) = law.away(at.p) else {
            return false;
        };
        piece.ahead(target, n) >= at.gap - slack
            || matches!(law, Law::Own(_))
                && place.is_some_and(|place| piece.grows_from(at, place, target, slack))
    };
    let meets = |part: &[[f64; 2]; 2]| {
        (0..2).all(|i| part[i][0] < region[i][1] && part[i][1] > region[i][0])
    };
    let mut heap = BinaryHeap::new();
    let (mut turn, mut answers) = (0, 0);
    heap.push(Waiting {
        floor: round(tree.groups[0].ball),
        tried: 0,
        turn,
        part: Part::Group(0),
    });
    let mut looked = 0;
    while let Some(Waiting {
        floor, tried, part, ..
    }) = heap.pop()
    {
        if enough(&best, floor) {
            break;
        }
        looked += 1;
        if looked > PARTS
            && let Some((at, _)) = best
        {
            return Some(Nearest {
                at,
                short: at.gap - floor,
            });
        }
        if let Some(piece) = part.piece() {
            // Neighbours in binary64 have nothing between them.
            let done = |[low, high]: [f64; 2]| {
                let middle = low + 0.5 * (high - low);
                middle <= low || middle >= high
            };
            // The best point may have come since the piece did.
            if piece.part.into_iter().any(done) || tried < answers && settles(&best, piece) {
                continue;
            }
        }
        let parts = match part {
            Part::Group(index) => match tree.groups[index].halves {
                Some(halves) => {
                    for half in halves {
                        if !meets(&tree.groups[half].part) {
                            continue;
                        }
                        let floor = floor.max(round(tree.groups[half].ball));
                        if !enough(&best, floor) {
                            turn += 1;
                            heap.push(Waiting {
                                floor,
                                tried: 0,
                                turn,
                                part: Part::Group(half),
                            });
                        }
                    }
                    continue;
                }
                None => [tree.piece(net, index, region), None],
            },
            Part::Kept(kept) => match kept.halves() {
                Some(halves) => halves.each_ref().map(|half| Some(Part::Kept(half))),
                None => kept.piece.halves().map(|half| Some(Part::Loose(half))),
            },
            Part::Loose(piece) => piece.halves().map(|half| Some(Part::Loose(half))),
        };
        for part in parts.into_iter().flatten() {
            let piece = part.piece().expect("a piece");
            let mut floor = floor.max(round(piece.ball));
            // The first place is looked for before any bound of its piece is.
            if best.is_none() {
                best = reach(piece.middle(), None)?;
                answers += 1;
            }
            if enough(&best, floor) || settles(&best, piece) {
                continue;
            }
            let far = law.gap(piece.ball.0) + piece.ball.1;
            // The plane square to the way to the piece's middle costs a product
            // for each control, where the bound of the square costs one for each
            // pair of them.
            if let Some((target, n)) = law.away(piece.ball.0) {
                floor = floor.max(bound(piece.ahead(target, n).max(0.0), far));
                if enough(&best, floor) {
                    continue;
                }
            }
            floor = floor.max(bound(law.floor(piece, &tree.shares), far));
            if enough(&best, floor) {
                continue;
            }
            let mut tried = answers;
            if let Some(found) = reach(piece.middle(), best.map(|(at, _)| at.gap))?
                && best.is_none_or(|(at, _)| found.0.gap < at.gap)
            {
                best = Some(found);
                answers += 1;
                if enough(&best, floor) || settles(&best, piece) {
                    continue;
                }
                tried = answers;
            }
            turn += 1;
            heap.push(Waiting {
                floor,
                tried,
                turn,
                part,
            });
        }
    }
    // Nothing is nearer, at a crease too, where no step says so.
    best.map(|(at, _)| Nearest {
        at: Climb {
            settled: true,
            ..at
        },
        short: 0.0,
    })
}
