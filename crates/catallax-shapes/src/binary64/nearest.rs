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
//! on the distance with the square of the part's size. A box that lies along the
//! part is asked first, since it costs less, and then the plane through the
//! best point square to the way to it.
//!
//! The part that holds the best point has points as near as one likes, so no
//! bound of that kind closes it before it is tiny. It is closed whole where the
//! squared distance only grows away from that point. That follows from how the
//! slopes and bends of a part vary, which no target changes. They are read once
//! for each group of spans and kept, so one short test closes as much of the
//! carrier round the point as bends little enough ([`Slopes::grows_from`]).
//! For a smaller part its own controls say it more closely
//! ([`Piece::grows_from`]).
//!
//! What is set off from a spline by a length has the normals to go by as well
//! ([`Aside`]). They keep the points set off from a part near one place on each
//! side, thin toward a target that lies along the normal. And where the part
//! bends less than the length allows, each such point is just that length away
//! from the part. Past a border the slopes of what is set off count, taken with
//! the turn of the normals ([`Turning`]).

use super::{Frame, Jet, Knot, Net, UNIT_ROUNDOFF, Uv, basis::bernstein, vector::*};
use std::{cmp::Ordering, collections::BinaryHeap, rc::Rc, sync::OnceLock};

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
/// Angles about a pole that steps look along for the way on.
const ANGLES: usize = 8;
/// The least share of the slopes' squares that is left once the bends are taken
/// off, for a step to trust it. Below it the figures may not tell its sign.
const LEAST: f64 = 1e-9;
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
    /// Its slopes in both directions.
    pub d: [V; 2],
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
/// Where the distance bends the wrong way for it the step is that of Gauss and
/// Newton. A step that comes no nearer is shortened as Levenberg and Marquardt
/// do. `round` marks a direction whose two limits are one place. A place there
/// has two names, and is given the one beside the start. `stop` is the length
/// under which a move says nothing: a direction that moves the point by less
/// from one limit to the other, as at a pole, keeps what the start has, unless
/// the target lies off the pole another way: the steps then turn to it.
/// `None` once `jet` gives none.
///
/// A pole is one point under every angle, so the turn costs nothing there. A
/// slope also stands still where the surface is no pole, as along the cusp of
/// an offset, and there another angle is another place. Where the turn ends
/// farther from the target than the place it left, it was no way on, and the
/// steps are those without it.
pub fn climb(
    mut jet: impl FnMut(Uv) -> Option<Jet>,
    target: V,
    start: Uv,
    limits: [Option<[f64; 2]>; 2],
    round: [bool; 2],
    stop: f64,
) -> Option<Climb> {
    let (found, left) = steps(&mut jet, target, start, limits, round, stop, true)?;
    match left {
        Some(gap) if found.gap > gap + stop => {
            Some(steps(&mut jet, target, start, limits, round, stop, false)?.0)
        }
        _ => Some(found),
    }
}

/// The steps of [`climb`], with the turn at a pole or without it, and how far
/// from the target the place was that a turn left.
fn steps(
    mut jet: impl FnMut(Uv) -> Option<Jet>,
    target: V,
    start: Uv,
    limits: [Option<[f64; 2]>; 2],
    round: [bool; 2],
    stop: f64,
    turn: bool,
) -> Option<(Climb, Option<f64>)> {
    let inside = |uv: Uv| -> Uv {
        std::array::from_fn(|i| match limits[i] {
            Some([low, high]) if round[i] && !(low..=high).contains(&uv[i]) => {
                low + (uv[i] - low).rem_euclid(high - low)
            }
            Some([low, high]) => uv[i].max(low).min(high),
            None => uv[i],
        })
    };
    let wide = limits.map(|limit| limit.map_or(1.0, |[low, high]| high - low));
    // How each direction still pulls toward the target, which are held at a
    // limit or by a pole, and how long a move the greatest pull asks for.
    let pulls = |uv: Uv, at: &Jet| {
        let r = sub(target, at.p);
        let mut pull = at.d.map(|d| dot(r, d));
        let held: [bool; 2] = std::array::from_fn(|i| {
            length(at.d[i]) * wide[i] <= stop
                || !round[i]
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
    let (mut damping, mut settled, mut turned) = (0.0_f64, false, !turn);
    let mut left = None;
    for _ in 0..STEPS {
        let r = sub(target, at.p);
        let ([a, c], b) = (at.d.map(|d| dot(d, d)), dot(at.d[0], at.d[1]));
        // What the bend of the surface takes from the squares.
        let bent = at.dd.map(|d| dot(r, d));
        let [p, q, s] = [a - bent[0], b - bent[1], c - bent[2]];
        let free: [bool; 2] = std::array::from_fn(|i| !held[i] && [a, c][i] > 0.0);
        // At a pole the way into the surface is that of the angle the start had,
        // and the target may lie another way. Then nothing pulls on, short of it.
        // One of a few angles leads nearer.
        let pole = (0..2).find(|i| length(at.d[*i]) * wide[*i] <= stop);
        if !turned
            && most <= stop
            && gap > stop
            && let Some(i) = pole
            && let Some([low, high]) = limits[i]
        {
            turned = true;
            let mut best = None;
            let mut least = stop;
            for k in 0..ANGLES {
                let mut next = uv;
                next[i] = low + (high - low) * (k as f64 + 0.5) / ANGLES as f64;
                let there = jet(next)?;
                let after = pulls(next, &there);
                if after.2 > least {
                    least = after.2;
                    best = Some((next, there, after));
                }
            }
            if let Some((next, there, after)) = best {
                left = Some(gap);
                (uv, at, gap) = (next, there, length(sub(target, there.p)));
                (pull, held, most) = after;
                damping = 0.0;
                continue;
            }
        }
        if free == [false; 2] {
            settled = most <= stop;
            break;
        }
        // The bends lead on where they have a least place, damped or not. Past
        // the middle of a hollow they have none, and the slopes alone are tried.
        // For a point farther off than the surface bends, steps of the slopes go
        // past the foot by more than they came from before it, so no damping of
        // those ever ends there.
        let bends = match free {
            [true, true] => p > 0.0 && p * s - q * q > LEAST * a * c,
            [true, false] => p > LEAST * a,
            _ => s > LEAST * c,
        };
        let [e, g, h] = if bends {
            [p, q, s]
        } else if damping > 0.0 && free == [true; 2] {
            // A step of the slopes came no nearer there. The bends are kept then,
            // and raised by just what gives them a least place (Nocedal and
            // Wright, "Numerical Optimization", 2006, section 3.4): the lesser of
            // their two sizes, in shares of the slopes' squares, comes to a tenth.
            let (x, y, z) = (p / a, q / (a * c).sqrt(), s / c);
            let raise = 0.1 - 0.5 * (x + z) + (0.5 * (x - z)).hypot(y);
            [p + raise * a, q, s + raise * c]
        } else {
            [a, b, c]
        };
        let (e, h) = (e + damping * a, h + damping * c);
        let step = match free {
            [true, false] => [pull[0] / e, 0.0],
            [false, _] => [0.0, pull[1] / h],
            [true, true] => {
                let whole = e * h - g * g;
                if whole > 1e-14 * e * h {
                    [
                        (pull[0] * h - pull[1] * g) / whole,
                        (pull[1] * e - pull[0] * g) / whole,
                    ]
                } else {
                    [pull[0] / (2.0 * e), pull[1] / (2.0 * h)]
                }
            }
        };
        // Done where the pull and the move it asks for are both under what
        // rounding tells. The pull alone does not say so: about as far off as
        // the surface bends, a pull that small still asks for a long move.
        let way = add(scaled(at.d[0], step[0]), scaled(at.d[1], step[1]));
        if most <= stop && length(way) <= stop {
            settled = true;
            break;
        }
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
        } else if blind && damping > 0.0 {
            // The shortened step tells nothing more. The full one may.
            damping = 0.0;
        } else if blind {
            // No nearer than rounding tells.
            settled = true;
            break;
        } else {
            damping = (8.0 * damping).max(0.01);
        }
    }
    for i in 0..2 {
        let (Some([low, high]), true) = (limits[i], round[i]) else {
            continue;
        };
        let aside = (uv[i] - low).min(high - uv[i]);
        let side = if start[i] - low < high - start[i] {
            low
        } else {
            high
        };
        if (uv[i] - side).abs() > 0.0 && aside < 1e-3 * wide[i] && aside * length(at.d[i]) <= stop {
            uv[i] = side;
            at = jet(uv)?;
            gap = length(sub(target, at.p));
        }
    }
    let found = Climb {
        uv,
        p: at.p,
        d: at.d,
        gap,
        settled,
    };
    Some((found, left))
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
            Self::Own(target) => piece.least(|c| own(c, *target), [1.0; 3], shares),
            Self::Swept(target, way) => piece.least(
                |c| {
                    let d = own(c, *target);
                    along(d, *way, -dot(d, *way))
                },
                [1.0; 3],
                shares,
            ),
            Self::Turned(f, [out, up]) => {
                // How far a control is out along one direction and across it, and
                // how high.
                let ahead = {
                    let [x, y, _] = f.local(piece.hold.middle);
                    unit([x, y, 0.0]).unwrap_or([1.0, 0.0, 0.0])
                };
                let local = |c: &[f64; 4]| {
                    let d = own(c, f.o);
                    let [x, y] = [dot(d, f.x), dot(d, f.y)];
                    let [e, g, _] = ahead;
                    [x * e + y * g, y * e - x * g, dot(d, f.z)]
                };
                let (mut most, mut off) = (0.0_f64, 0.0_f64);
                for c in &piece.controls {
                    let l = local(c);
                    most = most.max(l[0].hypot(l[1]) / c[3]);
                    off = off.max((l[0] / c[3] - out).abs());
                }
                if most <= 0.0 {
                    return 0.0;
                }
                // The distance r from the axis is a root, so it is taken from
                // above by (r^2 / m + m) / 2, which is r at m and more elsewhere.
                // With k = 1 - out / m the square of the distance is then at
                // least k (r^2 - out m) + (height - up)^2. Both numbers in the
                // first bracket are large where the axis is far, so it is
                // written about the target: with r^2 = (out + a)^2 + b^2 it is
                // a^2 + b^2 + 2 out a - out (m - out). The product of a and the
                // weight is a difference of two squares.
                let k = (most - out) / most;
                let size = if off > 0.0 { off } else { 1.0 };
                let twice = 0.5 * k * out / size;
                piece.least(
                    |c| {
                        let [a, b, h] = local(c);
                        let a = a - out * c[3];
                        [a, b, h - up * c[3], c[3], a + size * c[3], a - size * c[3]]
                    },
                    [k, k, 1.0, -k * out * (most - out), twice, -twice],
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
    hold: Hold,
}

/// How the slopes and bends of a part of a spline vary. The part is `N / w`, and
/// `N` is taken about a point near it.
#[derive(Clone, Debug)]
pub(super) struct Slopes {
    about: V,
    /// A ball round the slopes of `N` in each direction, and the most that the
    /// slope of the weight is.
    first: [(V, f64, f64); 2],
    /// The same for the second derivatives: twice by the first parameter, once
    /// by each, twice by the second.
    second: [(V, f64, f64); 3],
    /// The least and the greatest weight.
    weight: [f64; 2],
    /// Half the widths of the part, where it is one polynomial.
    half: Option<[f64; 2]>,
}

/// The least share of a product of two squares that a difference from it has to
/// be: far above what rounding leaves of one that is none.
const SURE: f64 = 1e-12;

/// The middle of the box of some vectors, how far the farthest is from it, and
/// the most that their fourth numbers are.
fn spread(vectors: &[[f64; 4]]) -> (V, f64, f64) {
    let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for c in vectors {
        for x in 0..3 {
            ends[0][x] = ends[0][x].min(c[x]);
            ends[1][x] = ends[1][x].max(c[x]);
        }
    }
    let middle = scaled(add(ends[0], ends[1]), 0.5);
    let (far, most) = vectors.iter().fold((0.0_f64, 0.0_f64), |(far, most), c| {
        (
            far.max(length(sub([c[0], c[1], c[2]], middle))),
            most.max(c[3].abs()),
        )
    });
    (middle, far, most)
}

impl Slopes {
    /// From the controls of a part, the second direction running fastest, and
    /// what the difference of two neighbours counts for in the first and in the
    /// second derivative of each direction. Every derivative is then a mean of
    /// such differences ("The NURBS Book", equation 3.4). `None` where a slope
    /// jumps inside the part.
    pub fn new(
        about: V,
        controls: &[[f64; 4]],
        across: usize,
        counts: [[&[f64]; 2]; 2],
    ) -> Option<Self> {
        if !counts
            .iter()
            .flatten()
            .all(|row| row.iter().all(|x| x.is_finite()))
        {
            return None;
        }
        let moved: Vec<[f64; 4]> = controls
            .iter()
            .map(|c| {
                let [x, y, z] = sub([c[0], c[1], c[2]], scaled(about, c[3]));
                [x, y, z, c[3]]
            })
            .collect();
        // The differences along one direction of rows of so many. None is left in
        // a direction of too low a degree.
        let differ = |rows: &[[f64; 4]], wide: usize, along: bool, by: &[f64]| {
            let high = rows.len() / wide.max(1);
            let (high, step) = if along {
                (high.saturating_sub(1), wide)
            } else {
                (high, 1)
            };
            let own = wide.saturating_sub(usize::from(!along));
            let mut out: Vec<[f64; 4]> = Vec::with_capacity(high * own);
            for i in 0..high {
                for j in 0..own {
                    let (a, b) = (rows[i * wide + j], rows[i * wide + j + step]);
                    let by = by[if along { i } else { j }];
                    out.push(std::array::from_fn(|x| by * (b[x] - a[x])));
                }
            }
            out
        };
        let read = |rows: &[[f64; 4]]| {
            if rows.is_empty() {
                ([0.0; 3], 0.0, 0.0)
            } else {
                spread(rows)
            }
        };
        let [[first, second], [sideways, twice]] = counts;
        let by_u = differ(&moved, across, true, first);
        let by_v = differ(&moved, across, false, sideways);
        let uu = differ(&by_u, across, true, second);
        let uv = differ(&by_u, across, false, sideways);
        let vv = differ(&by_v, across.saturating_sub(1), false, twice);
        let weight = controls.iter().fold([f64::INFINITY, 0.0_f64], |[a, b], c| {
            [a.min(c[3]), b.max(c[3])]
        });
        Some(Self {
            about,
            first: [read(&by_u), read(&by_v)],
            second: [read(&uu), read(&uv), read(&vv)],
            weight,
            half: None,
        })
    }
    /// Whether no point of the part is nearer to `target` than `at`, its point at
    /// `place`, by more than `slack`.
    ///
    /// With `p` that point, `r` the way from it to the target and `M = N - w p`,
    /// the squared distance is more than at `p` by `(|M|^2 - 2 w M . r) / w^2`.
    /// From `p` the part goes on by `A du + B dv`, with `A` and `B` means of the
    /// slopes of `M`. `M . r` is its slopes at `p` times the steps and half its
    /// second derivatives times their squares. So the difference is no less than
    /// a form in `du` and `dv` with constant coefficients. The form's least value
    /// is known where its determinant is above zero.
    pub fn grows_from(
        &self,
        part: &[[f64; 2]; 2],
        degree: [usize; 2],
        (place, at): &(Uv, Jet),
        target: V,
        slack: f64,
    ) -> bool {
        let r = sub(target, at.p);
        let gap = length(r);
        let off = length(sub(at.p, self.about));
        let [light, heavy] = self.weight;
        // How long a step is at least, and what is taken off for the bends.
        let slope = |i: usize| {
            let (middle, far, weight) = self.first[i];
            let far = far + weight * off;
            (middle, length(middle), far)
        };
        let bend = |i: usize, size: f64| {
            let (_, far, weight) = self.second[i];
            size + (far + weight * off) * gap
        };
        let [(a, long_a, far_a), (b, long_b, far_b)] = [slope(0), slope(1)];
        let own = |long: f64, far: f64, bend: f64| {
            let least = long - far;
            let bend = bend * if bend > 0.0 { heavy } else { light };
            (least > 0.0).then_some(least * least - bend)
        };
        let straight = |i: usize| bend(i, dot(self.second[i].0, r));
        // What leads nearer from the place, where the part goes on that way.
        let pull: [f64; 2] = std::array::from_fn(|i| {
            let pull = dot(at.d[i], r);
            let [low, high] = part[i];
            let open = if pull > 0.0 {
                place[i] < high
            } else {
                place[i] > low
            };
            if open {
                2.0 * heavy * heavy * pull.abs()
            } else {
                0.0
            }
        });
        let allowed = 4.0 * slack * gap * light * light;
        match degree {
            [_, 0] => own(long_a, far_a, straight(0))
                .is_some_and(|x| x > 0.0 && pull[0] * pull[0] <= allowed * x),
            [0, _] => own(long_b, far_b, straight(2))
                .is_some_and(|y| y > 0.0 && pull[1] * pull[1] <= allowed * y),
            _ => {
                let (Some(x), Some(y)) = (
                    own(long_a, far_a, straight(0)),
                    own(long_b, far_b, straight(2)),
                ) else {
                    return false;
                };
                let mixed = dot(a, b).abs()
                    + long_a * far_b
                    + long_b * far_a
                    + far_a * far_b
                    + heavy * bend(1, dot(self.second[1].0, r).abs());
                let whole = x * y - mixed * mixed;
                let drop =
                    pull[0] * pull[0] * y + 2.0 * pull[0] * pull[1] * mixed + pull[1] * pull[1] * x;
                x > 0.0 && y > 0.0 && whole > SURE * x * y && drop <= allowed * whole
            }
        }
    }
}

/// How far what is searched is set off from the spline.
#[derive(Clone, Copy, Debug, Default)]
pub struct SetOff {
    /// The least and the most length, to either side.
    pub by: [f64; 2],
    /// What a curve is set off square to, beside its own slope.
    pub square: Option<V>,
}

impl SetOff {
    /// Set off by a further length, whichever way: two can add up or take from
    /// each other.
    pub fn further(self, by: f64) -> Self {
        let [least, most] = self.by;
        Self {
            by: [(least - by).max(by - most).max(0.0), most + by],
            ..self
        }
    }
}

/// One length set off to either side, seen where the distance is measured.
///
/// A target close to what is set off is as far from a whole ring of the spline
/// as from its nearest place, so the distance from the spline closes nothing
/// there. The normals tell the places of the ring apart.
struct Aside {
    arm: f64,
    /// What points and slopes have no part along: a sweep's way, the way a
    /// point turns, or what a curve is set off square to.
    square: Option<V>,
    /// Whether the distance along that counts too.
    lifted: bool,
    /// The target. For a turned curve that is in the plane of the curve, and
    /// again across the axis.
    targets: [Option<V>; 2],
    /// A point of the axis and the way out from it.
    axis: Option<(V, V)>,
}

impl Aside {
    /// `None` where the length is not one, or where a curve and what it is set
    /// off along are not in one plane.
    fn new(net: &Net, law: &Law, off: &SetOff, slack: f64) -> Option<Self> {
        let [least, most] = off.by;
        if !(most > 0.0 && most - least <= 1e-12 * most) {
            return None;
        }
        let along_it = |way: V| {
            off.square
                .is_none_or(|own| length(cross(own, way)) <= 1e-9 * length(own))
        };
        let own = Self {
            arm: most,
            square: None,
            lifted: false,
            targets: [None; 2],
            axis: None,
        };
        match law {
            Law::Own(target) => {
                let curve = net.degree().contains(&0);
                if curve != off.square.is_some() {
                    return None;
                }
                Some(Self {
                    square: match off.square {
                        Some(own) => Some(unit(own)?),
                        None => None,
                    },
                    lifted: curve,
                    targets: [Some(*target), None],
                    ..own
                })
            }
            Law::Swept(target, way) => along_it(*way).then_some(Self {
                square: Some(*way),
                targets: [Some(*target), None],
                ..own
            }),
            Law::Turned(f, [out, up]) => {
                let points = || {
                    net.controls().iter().map(|c| {
                        let [x, y, _] = f.local(scaled([c[0], c[1], c[2]], 1.0 / c[3]));
                        [x, y]
                    })
                };
                let [x, y] =
                    points().max_by(|a, b| a[0].hypot(a[1]).total_cmp(&b[0].hypot(b[1])))?;
                let [e, g, _] = unit([x, y, 0.0])?;
                if points().any(|[x, y]| (y * e - x * g).abs() > slack) {
                    return None;
                }
                let ahead = add(scaled(f.x, e), scaled(f.y, g));
                let square = cross(f.z, ahead);
                let at = |out: f64| along(along(f.o, f.z, *up), ahead, out);
                along_it(square).then_some(Self {
                    square: Some(square),
                    targets: [Some(at(*out)), Some(at(-out))],
                    axis: Some((f.o, ahead)),
                    ..own
                })
            }
        }
    }
    /// A vector without its part along [`Self::square`].
    fn flat(&self, d: V) -> V {
        self.square.map_or(d, |way| along(d, way, -dot(d, way)))
    }
    /// The least distance of anything set off from a part, and about how near
    /// the middle of it is. `foot` is a place of the spline whose own point is
    /// the nearest known.
    fn floor(
        &self,
        net: &Net,
        foot: &Option<(Uv, Jet)>,
        (part, hold, piece): (&[[f64; 2]; 2], &Hold, Option<&Piece>),
        slopes: &Slopes,
        gap: Option<f64>,
        slack: f64,
    ) -> Option<[f64; 2]> {
        let (arm, degree) = (self.arm, net.degree());
        // Everything is taken about the target, which lies in the plane.
        let from = self.targets[0]?;
        let flat = |p: V| add(from, self.flat(sub(p, from)));
        let seen = Slopes {
            about: flat(slopes.about),
            first: slopes.first.map(|(d, far, w)| (self.flat(d), far, w)),
            second: slopes.second.map(|(d, far, w)| (self.flat(d), far, w)),
            weight: slopes.weight,
            half: slopes.half,
        };
        let middle = flat(hold.middle);
        let within = hold.far + length(sub(middle, seen.about));
        let lean = seen.lean(degree, within, self.square)?;
        let inside = foot
            .as_ref()
            .filter(|(place, _)| (0..2).all(|i| place[i] >= part[i][0] && place[i] <= part[i][1]));
        let far = hold.far + arm * std::f64::consts::SQRT_2 * lean.off;
        let wide = [0, 1].map(|i| seen.wide(i, within));
        let keeps = [arm, -arm].map(|arm| inside.is_some() && seen.keeps_off(&lean, within, arm));
        let (mut least, mut near) = (f64::INFINITY, f64::INFINITY);
        let mut turning = None;
        for (across, target) in self.targets.iter().enumerate() {
            let Some(target) = *target else { continue };
            // Which side of the axis all of it is on.
            if let Some((o, ahead)) = self.axis {
                let out = dot(sub(middle, o), ahead);
                let out = if across == 0 { -out } else { out };
                if out - hold.far > arm {
                    continue;
                }
            }
            // At a place that is nearest, nothing of the part is nearer to the
            // target, so what is set off is no less than the rest away.
            let known = inside.map_or(0.0, |known| {
                let gap = length(sub(target, flat(known.1.p)));
                let grows = || {
                    net.beside(known, part).is_some_and(|(place, at)| {
                        let (p, d) = (flat(at.p), at.d.map(|d| self.flat(d)));
                        let at = Jet {
                            p,
                            d,
                            ..Jet::default()
                        };
                        seen.grows_from(part, degree, &(place, at), target, 0.25 * slack)
                    })
                };
                if gap > arm && grows() {
                    gap - arm - 0.25 * slack
                } else {
                    0.0
                }
            });
            for (side, keeps) in [arm, -arm].into_iter().zip(keeps) {
                let away = sub(along(middle, lean.normal, side), target);
                let there = length(away);
                // How far the part is along the line from the target. What is set
                // off runs square to its normal, so where the target lies along
                // that, the part takes of it no more than its size squared.
                let ahead = unit(away).map_or(0.0, |e| {
                    let own = piece.map_or_else(
                        || {
                            let wide = (0..3).map(|x| dot(hold.axes[x], e).abs() * hold.half[x]);
                            dot(sub(middle, target), e) - wide.sum::<f64>()
                        },
                        |piece| piece.ahead(target, e),
                    );
                    let up = 1.0 - (1.0 - lean.off * lean.off).sqrt();
                    let normal = dot(e, lean.normal);
                    own + side * normal - arm * (lean.aside(e, wide) + up * normal.abs())
                });
                let ahead = ahead.max(there - far);
                near = near.min(0.75 * there + 0.25 * ahead);
                let mut own = ahead.max(known);
                // Each point set off has the one it comes from for its nearest,
                // so it is as far from the target as the length is more than
                // the target's own distance.
                if let (true, Some((_, at))) = (keeps, inside) {
                    own = own.max(arm - length(sub(target, flat(at.p))));
                }
                // Closer, and dearer, so it is only asked where it is needed.
                if gap.is_some_and(|gap| own < gap - slack) {
                    let turning =
                        turning.get_or_insert_with(|| Turning::new(self, net, part, slopes));
                    if let Some(turning) = turning {
                        own = own.max(turning.ahead(target, side));
                    }
                }
                least = least.min(own);
            }
        }
        if let (true, Some(way)) = (self.lifted, self.square) {
            let wide: f64 = (0..3)
                .map(|x| dot(hold.axes[x], way).abs() * hold.half[x])
                .sum();
            let up = (dot(sub(hold.middle, from), way).abs() - wide).max(0.0);
            least = least.max(0.0).hypot(up);
            near = near.max(0.0).hypot(up);
        }
        Some([least, near])
    }
}

/// A vector and how far from it another may be.
#[derive(Clone, Copy)]
struct Near(V, f64);
impl Near {
    fn plus(self, other: Self, times: f64) -> Self {
        Self(
            along(self.0, other.0, times),
            self.1 + times.abs() * other.1,
        )
    }
    fn cross(self, other: Self) -> Self {
        let off = length(self.0) * other.1 + length(other.0) * self.1 + self.1 * other.1;
        Self(cross(self.0, other.0), off)
    }
    /// Over a number that is within `off` of `by`, or `None` where that may be
    /// none.
    fn over(self, by: f64, off: f64) -> Option<Self> {
        let least = by - off;
        let middle = scaled(self.0, 1.0 / by);
        (least > 0.0).then(|| Self(middle, (self.1 + length(middle) * off) / least))
    }
}

/// The middle of a part with the unit normal there, and the slopes of the points
/// and of the normals all over it.
///
/// Past a border the way to the target is not along the normal. What a step
/// along the border adds to a point and what it adds to its normal cancel there
/// as seen from the target, so they are taken together.
struct Turning {
    middle: V,
    normal: V,
    slopes: [Near; 2],
    turns: [Near; 2],
    half: [f64; 2],
}
impl Turning {
    fn new(aside: &Aside, net: &Net, part: &[[f64; 2]; 2], slopes: &Slopes) -> Option<Self> {
        let (own, [weight, along_u, along_v]) = slopes.part(net, part);
        let half = own.half?;
        let lean = [along_u, along_v];
        let from = aside.targets[0]?;
        let flat = |d: V| aside.flat(d);
        // How far a point of the part, a weight and its slopes are from those of
        // the middle.
        let step = |a: f64, b: f64| half[0] * a + half[1] * b;
        let [first, second] = [&own.first[..], &own.second[..]];
        let heavy = step(first[0].2, first[1].2);
        let least = weight - heavy;
        if least <= 0.0 {
            return None;
        }
        let within = step(
            length(first[0].0) + first[0].1,
            length(first[1].0) + first[1].1,
        ) / least;
        let tilt = [
            step(second[0].2, second[1].2),
            step(second[1].2, second[2].2),
        ];
        let bare = |(d, far, weight): (V, f64, f64)| Near(flat(d), far + weight * within);
        let slope = |i: usize| bare(first[i]).over(weight, heavy);
        let s = [slope(0)?, slope(1)?];
        let bend = |k: usize, i: usize, j: usize| {
            let side = |i: usize, j: usize| {
                let Near(d, far) = s[j];
                Near(
                    scaled(d, lean[i]),
                    lean[i].abs() * far + tilt[i] * (length(d) + far),
                )
            };
            bare(second[k])
                .plus(side(i, j), -1.0)
                .plus(side(j, i), -1.0)
                .over(weight, heavy)
        };
        let [uu, uv, vv] = [bend(0, 0, 0)?, bend(1, 0, 1)?, bend(2, 1, 1)?];
        let (normal, turns) = match (net.degree(), aside.square) {
            ([_, 0], Some(way)) => {
                let way = Near(way, 0.0);
                (way.cross(s[0]), [way.cross(uu), Near([0.0; 3], 0.0)])
            }
            ([0, _], Some(way)) => {
                let way = Near(way, 0.0);
                (way.cross(s[1]), [Near([0.0; 3], 0.0), way.cross(vv)])
            }
            _ => (
                s[0].cross(s[1]),
                [
                    uu.cross(s[1]).plus(s[0].cross(uv), 1.0),
                    uv.cross(s[1]).plus(s[0].cross(vv), 1.0),
                ],
            ),
        };
        let long = length(normal.0);
        let least = long - normal.1;
        let middle = unit(normal.0).filter(|_| least > 0.0)?;
        // How far another unit normal is from the middle one, and with it what is
        // left of a vector without its part along the normal.
        let turned = 2.0 * normal.1 / (long + least);
        let rest = |Near(d, far): Near| {
            let flat = along(d, middle, -dot(d, middle));
            Near(flat, far + turned * length(d)).over(long, normal.1)
        };
        Some(Self {
            middle: add(from, flat(sub(own.about, from))),
            normal: middle,
            slopes: s,
            turns: [rest(turns[0])?, rest(turns[1])?],
            half,
        })
    }
    /// The least distance from the target of what is set off to one side.
    fn ahead(&self, target: V, side: f64) -> f64 {
        let away = sub(along(self.middle, self.normal, side), target);
        let Some(e) = unit(away) else { return 0.0 };
        let taken: f64 = (0..2)
            .map(|i| {
                let Near(d, far) = self.slopes[i].plus(self.turns[i], side);
                self.half[i] * (dot(d, e).abs() + far)
            })
            .sum();
        length(away) - taken
    }
}

/// How the normals of a part lie.
struct Lean {
    /// The normal that is square to the middles of the slopes.
    normal: V,
    /// The most that a unit normal of the part has along those middles.
    off: f64,
    /// The middles that count, one for a curve.
    ways: [Option<V>; 2],
}
impl Lean {
    /// The most that a vector has along a normal on the side `side` is the sign
    /// of, for every normal of the part. Below zero where it lies against them.
    fn along(&self, d: V, far: [f64; 2], side: f64) -> f64 {
        let up = side.signum() * dot(d, self.normal);
        let up = if up > 0.0 {
            up
        } else {
            up * (1.0 - self.off * self.off).sqrt()
        };
        up + self.aside(d, far)
    }
    /// The most that a vector has along what a normal of the part has beside the
    /// middle one. That lies along the middles of the slopes, and a normal has
    /// no more along one of them than the slopes are off it.
    fn aside(&self, d: V, far: [f64; 2]) -> f64 {
        match self.ways {
            [Some(a), Some(b)] => {
                let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
                let whole = aa * bb - ab * ab;
                let (p, q) = (dot(d, a), dot(d, b));
                ((p * bb - q * ab) / whole).abs() * far[0]
                    + ((q * aa - p * ab) / whole).abs() * far[1]
            }
            [Some(a), None] => (dot(d, a) / dot(a, a)).abs() * far[0],
            [None, Some(b)] => (dot(d, b) / dot(b, b)).abs() * far[1],
            [None, None] => 0.0,
        }
    }
}

impl Slopes {
    /// How far any slope is from the middle of them, once a point of the part
    /// is taken for the one the part is seen from. `within` is how far any is
    /// from the one the slopes were taken about.
    fn wide(&self, i: usize, within: f64) -> f64 {
        let (_, far, weight) = self.first[i];
        far + weight * within
    }
    /// Those of a part of the one these are of: what the spline has at the
    /// middle of it, and as far to each side as the derivatives after allow. Also
    /// the weight there with its slopes.
    ///
    /// A polynomial of a degree `d` that keeps within a length over a width has
    /// slopes of no more than `d^2` times the length over half the width (A.
    /// Markov, 1889). So the second derivatives vary less in a smaller part.
    fn part(&self, net: &Net, part: &[[f64; 2]; 2]) -> (Self, [f64; 3]) {
        let half = part.map(|[low, high]| 0.5 * (high - low));
        let sums = net.raised(part.map(|[low, high]| low + 0.5 * (high - low)));
        let about: V = std::array::from_fn(|x| sums[0][x] / sums[0][3]);
        let own = |k: usize| -> V { std::array::from_fn(|x| sums[k][x] - sums[k][3] * about[x]) };
        let moved = length(sub(about, self.about));
        let degree = net.degree();
        let share: f64 = self.half.map_or(f64::INFINITY, |wide| {
            (0..2)
                .map(|i| (degree[i] * degree[i]) as f64 * half[i] / wide[i])
                .sum()
        });
        let second: [_; 3] = std::array::from_fn(|i| {
            let (middle, far, weight) = self.second[i];
            let far = far + weight * moved;
            if share < 1.0 {
                (own(i + 3), share * far, weight)
            } else {
                (middle, far, weight)
            }
        });
        let most = second.map(|(middle, far, _)| length(middle) + far);
        let far = [
            half[0] * most[0] + half[1] * most[1],
            half[0] * most[1] + half[1] * most[2],
        ];
        let made = Self {
            about,
            first: std::array::from_fn(|i| (own(i + 1), far[i], self.first[i].2)),
            second,
            weight: self.weight,
            half: Some(half),
        };
        (made, [sums[0][3], sums[1][3], sums[2][3]])
    }
    /// `None` where the normals of the part turn too far to say anything.
    fn lean(&self, degree: [usize; 2], within: f64, square: Option<V>) -> Option<Lean> {
        let (a, b) = (self.first[0].0, self.first[1].0);
        let [far_a, far_b] = [0, 1].map(|i| self.wide(i, within));
        let (long_a, long_b) = (length(a), length(b));
        // A unit vector square to a slope has no more along the middle of the
        // slopes than the slope is off it.
        let (normal, off, ways) = match degree {
            [_, 0] => (cross(square?, a), far_a / long_a, [Some(a), None]),
            [0, _] => (cross(square?, b), far_b / long_b, [None, Some(b)]),
            _ => {
                let (aa, bb, ab) = (long_a * long_a, long_b * long_b, dot(a, b));
                let whole = aa * bb - ab * ab;
                if whole <= SURE * aa * bb {
                    return None;
                }
                let most = far_a * far_a * bb + 2.0 * far_a * far_b * ab.abs() + far_b * far_b * aa;
                (cross(a, b), (most / whole).sqrt(), [Some(a), Some(b)])
            }
        };
        let normal = unit(normal)?;
        (off < 0.7).then_some(Lean { normal, off, ways })
    }
    /// Whether every point set off by `arm` from a point of the part, along its
    /// normal on the side the sign gives, has that point for its nearest in the
    /// part, and so is just `arm` away from the part.
    ///
    /// This is [`Self::grows_from`] for all of them at once. The way to such a
    /// point is square to the slopes, so nothing pulls, and of a second
    /// derivative only what lies along the normal counts.
    fn keeps_off(&self, lean: &Lean, within: f64, arm: f64) -> bool {
        let [light, heavy] = self.weight;
        let far = [0, 1].map(|i| self.wide(i, within));
        let own = |i: usize| {
            let (middle, wide, weight) = self.second[2 * i];
            let bend = (lean.along(middle, far, arm) + wide + weight * within) * arm.abs();
            let bend = bend * if bend > 0.0 { heavy } else { light };
            let least = length(self.first[i].0) - far[i];
            if least > 0.0 {
                least * least - bend
            } else {
                -1.0
            }
        };
        match lean.ways {
            [Some(_), None] => own(0) > 0.0,
            [None, Some(_)] => own(1) > 0.0,
            _ => {
                let (a, b) = (self.first[0].0, self.first[1].0);
                let (middle, wide, weight) = self.second[1];
                let twist = lean
                    .along(middle, far, arm)
                    .max(lean.along(middle, far, -arm));
                let mixed = dot(a, b).abs()
                    + length(a) * far[1]
                    + length(b) * far[0]
                    + far[0] * far[1]
                    + heavy * arm.abs() * (twist + wide + weight * within);
                let (x, y) = (own(0), own(1));
                x > 0.0 && y > 0.0 && x * y - mixed * mixed > SURE * x * y
            }
        }
    }
}

/// A piece with its halves, which one search after another asks for.
#[derive(Clone, Debug)]
pub(super) struct Kept {
    pub piece: Piece,
    slopes: OnceLock<Option<Box<Slopes>>>,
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
            slopes: OnceLock::new(),
            depth: 0,
            halves: OnceLock::new(),
        }
    }
    fn slopes(&self) -> Option<&Slopes> {
        let made = self
            .slopes
            .get_or_init(|| self.piece.slopes().map(Box::new));
        made.as_deref()
    }
    /// The halves, where they are kept.
    fn halves(&self) -> Option<&[Self; 2]> {
        (self.depth < KEPT).then(|| {
            &**self.halves.get_or_init(|| {
                Box::new(self.piece.halves().map(|piece| Self {
                    piece,
                    slopes: OnceLock::new(),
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
            hold: Hold::new(&controls, degree[1] + 1),
            controls,
        }
    }
    /// The root of the least ratio of the Bernstein coefficients of a square
    /// form in the controls to those of the squared weight, less what its terms
    /// may have lost: where the piece is large against its distance they cancel.
    fn least<const N: usize>(
        &self,
        map: impl Fn(&[f64; 4]) -> [f64; N],
        form: [f64; N],
        [us, vs]: &[Vec<f64>; 2],
    ) -> f64 {
        let [m, n] = self.degree;
        room!(mapped, [0.0; N], 36, self.controls.len());
        let (mut terms, mut light) = (0.0_f64, f64::INFINITY);
        for (own, c) in mapped.iter_mut().zip(&self.controls) {
            *own = map(c);
            terms = terms.max((0..N).map(|x| form[x].abs() * own[x] * own[x]).sum());
            light = light.min(c[3]);
        }
        // Each coefficient is a mean of products of two controls, and none is
        // more than the greatest square.
        let lost = UNIT_ROUNDOFF * (2 * (m + n + N) + 8) as f64 * terms / (light * light);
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
                    let p: [f64; N] = std::array::from_fn(|x| form[x] * mapped[a][x]);
                    let own = (i + k) * wide + j;
                    let row = k * (n + 1);
                    let shares = &vs[j * (n + 1)..][..=n];
                    let others = &mapped[row..][..=n];
                    for ((sum, share), q) in sums[own..][..=n].iter_mut().zip(shares).zip(others) {
                        let square: f64 = (0..N).map(|x| p[x] * q[x]).sum();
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
        let least = sums
            .iter()
            .zip(weights.iter())
            .map(|(square, weight)| square / weight)
            .fold(f64::INFINITY, f64::min);
        (least - lost).max(0.0).sqrt()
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
            _ => first > 0.0 && second > 0.0 && (1.0 - SURE) * first * second >= mixed * mixed,
        }
    }
    /// What the slopes of the piece are, by its own parameters.
    fn slopes(&self) -> Option<Slopes> {
        let counts: [[Vec<f64>; 2]; 2] = std::array::from_fn(|i| {
            let (degree, [low, high]) = (self.degree[i], self.part[i]);
            let row = |down: usize| {
                let own = degree.saturating_sub(down);
                vec![own as f64 / (high - low); own]
            };
            [row(0), row(1)]
        });
        let mut made = Slopes::new(
            self.hold.middle,
            &self.controls,
            self.degree[1] + 1,
            counts
                .each_ref()
                .map(|rows| rows.each_ref().map(|row| &**row)),
        )?;
        made.half = Some(self.part.map(|[low, high]| 0.5 * (high - low)));
        Some(made)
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
            half.hold = Hold::new(&half.controls, n + 1);
        }
        out
    }
}

/// What holds a part of a spline: a box that lies along the part, and a ball.
#[derive(Clone, Copy, Debug)]
pub(super) struct Hold {
    /// The middle of the box.
    middle: V,
    /// How far any of the part is from there.
    far: f64,
    axes: [V; 3],
    half: V,
}

impl Hold {
    /// From the controls of the part, in rows of so many. The box has one side
    /// along the way the part goes on in one direction and another square to
    /// both ways, so it is as thin as the part is flat, however it is turned.
    pub fn new(controls: &[[f64; 4]], across: usize) -> Self {
        let point = |c: &[f64; 4]| [c[0] / c[3], c[1] / c[3], c[2] / c[3]];
        let count = controls.len();
        let [a, b, c, d] =
            [0, across - 1, count - across, count - 1].map(|at| point(&controls[at]));
        let along = add(sub(c, a), sub(d, b));
        let aside = add(sub(b, a), sub(d, c));
        let first = unit(along)
            .or_else(|| unit(aside))
            .unwrap_or([1.0, 0.0, 0.0]);
        let least = (0..3)
            .min_by(|i, j| first[*i].abs().total_cmp(&first[*j].abs()))
            .expect("three axes");
        let other: V = std::array::from_fn(|x| f64::from(u8::from(x == least)));
        // Two ways that are nearly one say nothing of the part's plane.
        let normal = unit(aside)
            .map(|aside| cross(first, aside))
            .filter(|n| length(*n) > 1e-3)
            .and_then(unit)
            .or_else(|| unit(cross(first, other)))
            .expect("a direction square to another");
        let axes = [first, cross(normal, first), normal];
        let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for c in controls {
            let p = sub(point(c), a);
            for (x, axis) in axes.iter().enumerate() {
                let value = dot(p, *axis);
                ends[0][x] = ends[0][x].min(value);
                ends[1][x] = ends[1][x].max(value);
            }
        }
        let half: V = std::array::from_fn(|x| 0.5 * (ends[1][x] - ends[0][x]));
        let middle = (0..3).fold(a, |p, x| {
            add(p, scaled(axes[x], 0.5 * (ends[0][x] + ends[1][x])))
        });
        let far = controls
            .iter()
            .map(|c| length(sub(point(c), middle)))
            .fold(0.0, f64::max);
        Self {
            middle,
            far,
            axes,
            half,
        }
    }
    pub fn middle(&self) -> V {
        self.middle
    }
    /// The least that a point of the part can be away from another.
    fn away_from(&self, target: V) -> f64 {
        let d = sub(target, self.middle);
        let out: V = std::array::from_fn(|x| (dot(d, self.axes[x]).abs() - self.half[x]).max(0.0));
        length(out)
    }
}

/// A piece that is not kept.
pub(super) struct Loose {
    pub piece: Piece,
    /// The slopes of the larger piece it is a part of, once it is small.
    from: Option<Rc<Slopes>>,
    /// How often it was halved since it was cut.
    depth: u8,
}
impl Loose {
    pub fn new(piece: Piece) -> Self {
        Self {
            piece,
            from: None,
            depth: 0,
        }
    }
    /// How its slopes vary. Those of a small piece are not read from differences
    /// of its controls, which are mostly rounding there.
    fn slopes(&self, net: &Net) -> Option<Slopes> {
        match &self.from {
            Some(from) => Some(from.part(net, &self.piece.part).0),
            None => self.piece.slopes(),
        }
    }
    fn halves(self, set_off: bool) -> [Self; 2] {
        let depth = self.depth.saturating_add(1).min(KEPT);
        let from = match self.from {
            None if set_off && depth == KEPT => self.piece.slopes().map(Rc::new),
            from => from,
        };
        self.piece.halves().map(|piece| Self {
            piece,
            from: from.clone(),
            depth,
        })
    }
}

/// A part still to look at.
pub(super) enum Part<'a> {
    /// A group of spans of the net's tree.
    Group(usize),
    /// A piece of the tree.
    Kept(&'a Kept),
    /// One too small to keep, or cut by the border of the region.
    Loose(Box<Loose>),
}
/// How often a span is halved before the bound of the square is asked.
const LATE: u8 = 2;

impl Part<'_> {
    /// How often its span was halved for it.
    fn depth(&self) -> u8 {
        match self {
            Self::Group(_) => 0,
            Self::Kept(kept) => kept.depth,
            Self::Loose(_) => KEPT,
        }
    }
    fn piece(&self) -> Option<&Piece> {
        match self {
            Self::Group(_) => None,
            Self::Kept(kept) => Some(&kept.piece),
            Self::Loose(loose) => Some(&loose.piece),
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

/// Whether the best point itself shows that the part it is in has none nearer.
fn grown<'a>(
    net: &Net,
    law: &Law,
    known: &Option<(Uv, Jet)>,
    part: &[[f64; 2]; 2],
    slack: f64,
    slopes: impl FnOnce() -> Option<&'a Slopes>,
) -> bool {
    let (Law::Own(target), Some(known)) = (law, known) else {
        return false;
    };
    let Some(known) = net.beside(known, part) else {
        return false;
    };
    slopes().is_some_and(|slopes| slopes.grows_from(part, net.degree(), &known, *target, slack))
}

/// The nearest place of what `law` makes of a net, or of its points set off as
/// `off` says, inside a `region` of the net's parameters.
/// `reach` climbs from a place of the net and gives `None` once the work is not
/// paid for. `best` is an answer already known. A point nearer by less than
/// `slack` is not looked for.
pub(super) fn search(
    net: &Net,
    law: &Law,
    off: SetOff,
    region: [[f64; 2]; 2],
    mut best: Option<Found>,
    slack: f64,
    mut reach: impl FnMut(Uv, Option<f64>) -> Option<Option<Found>>,
) -> Option<Nearest> {
    let tree = net.tree();
    // A point set off by a distance is at least the difference away.
    let aside = Aside::new(net, law, &off, slack);
    let off = off.by;
    let set_off = off[1] > 0.0;
    // What the normals of a part say of what is set off from it.
    let beside = |foot: &Option<(Uv, Jet)>, best: &Option<Found>, part: &Part| {
        let aside = aside.as_ref()?;
        let own;
        let (range, hold, slopes) = match part {
            Part::Group(index) => {
                let group = &tree.groups[*index];
                (&group.part, &group.hold, tree.slopes(net, *index)?)
            }
            Part::Kept(kept) => (&kept.piece.part, &kept.piece.hold, kept.slopes()?),
            Part::Loose(loose) => {
                own = loose.slopes(net)?;
                (&loose.piece.part, &loose.piece.hold, &own)
            }
        };
        let gap = best.as_ref().map(|(at, _)| at.gap);
        aside.floor(net, foot, (range, hold, part.piece()), slopes, gap, slack)
    };
    // The place of the spline that the best point is set off from.
    let stands = |best: &Option<Found>| -> Option<(Uv, Jet)> {
        let place = best.as_ref().filter(|_| aside.is_some())?.1?;
        Some((place, net.slopes(place, Knot::Starts)))
    };
    let bound = |near: f64, far: f64| {
        if set_off {
            (near - off[1]).max(off[0] - far).max(0.0)
        } else {
            near
        }
    };
    let round = |hold: &Hold| {
        let gap = law.gap(hold.middle);
        let near = match law {
            Law::Own(target) => hold.away_from(*target).max(gap - hold.far),
            Law::Swept(..) | Law::Turned(..) => (gap - hold.far).max(0.0),
        };
        bound(near, gap + hold.far)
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
    // The best point where it is one of the net itself, with its slopes.
    let known = |best: &Option<Found>| -> Option<(Uv, Jet)> {
        let (at, place) = best.as_ref().filter(|_| !set_off)?;
        let place = place.filter(|_| matches!(law, Law::Own(_)))?;
        let (p, d) = (at.p, at.d);
        Some((
            place,
            Jet {
                p,
                d,
                ..Jet::default()
            },
        ))
    };
    let meets = |part: &[[f64; 2]; 2]| {
        (0..2).all(|i| part[i][0] < region[i][1] && part[i][1] > region[i][0])
    };
    let mut heap = BinaryHeap::new();
    let (mut turn, mut answers) = (0, 0);
    // A first answer from the nearest span: down the tree by the least bound.
    if best.is_none() {
        let mut index = 0;
        while let Some(halves) = tree.groups[index].halves {
            let near = |half: &usize| round(&tree.groups[*half].hold);
            index = halves
                .into_iter()
                .filter(|half| meets(&tree.groups[*half].part))
                .min_by(|a, b| near(a).total_cmp(&near(b)))?;
        }
        if let Some(part) = tree.piece(net, index, region) {
            best = reach(part.piece().expect("a piece").middle(), None)?;
            answers += 1;
        }
    }
    let mut own = known(&best);
    let mut foot = stands(&best);
    heap.push(Waiting {
        floor: round(&tree.groups[0].hold),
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
        // What the best point's own slopes show of the part it is in.
        let closed = match &part {
            Part::Group(index) => {
                let part = &tree.groups[*index].part;
                grown(net, law, &own, part, slack, || tree.slopes(net, *index))
            }
            Part::Kept(kept) => grown(net, law, &own, &kept.piece.part, slack, || kept.slopes()),
            Part::Loose(_) => false,
        };
        if closed {
            continue;
        }
        // The best point may have come since the part did.
        if set_off
            && let Some([least, _]) = beside(&foot, &best, &part)
            && enough(&best, least)
        {
            continue;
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
                        let mut floor = floor.max(round(&tree.groups[half].hold));
                        if set_off
                            && let Some([least, _]) = beside(&foot, &best, &Part::Group(half))
                        {
                            floor = floor.max(least);
                        }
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
                None => {
                    let from = kept.slopes().filter(|_| set_off).cloned().map(Rc::new);
                    kept.piece.halves().map(|piece| {
                        let from = from.clone();
                        Some(Part::Loose(Box::new(Loose {
                            piece,
                            from,
                            depth: KEPT,
                        })))
                    })
                }
            },
            Part::Loose(loose) => loose
                .halves(set_off)
                .map(|half| Some(Part::Loose(Box::new(half)))),
        };
        for part in parts.into_iter().flatten() {
            let piece = part.piece().expect("a piece");
            let mut floor = floor.max(round(&piece.hold));
            if enough(&best, floor) || settles(&best, piece) {
                continue;
            }
            let mut near = 0.0;
            if set_off && let Some([least, there]) = beside(&foot, &best, &part) {
                (floor, near) = (floor.max(least), there);
                if enough(&best, floor) {
                    continue;
                }
            }
            let far = law.gap(piece.hold.middle) + piece.hold.far;
            // The plane square to the way to the piece's middle costs a product
            // for each control, where the bound of the square costs one for each
            // pair of them.
            if let Some((target, n)) = law.away(piece.hold.middle) {
                floor = floor.max(bound(piece.ahead(target, n).max(0.0), far));
                if enough(&best, floor) {
                    continue;
                }
            }
            // The bound of the square is the dearest. It is for a part whose halves
            // stay as near as the part itself, such as one round the target.
            if part.depth() >= LATE {
                floor = floor.max(bound(law.floor(piece, &tree.shares), far));
                if enough(&best, floor) {
                    continue;
                }
            }
            let mut tried = answers;
            // A point is only worked out where the part may well have a nearer one.
            let thin = piece.hold.half[2];
            let may = best.is_none_or(|(at, _)| {
                let there = if set_off {
                    near
                } else {
                    law.gap(piece.hold.middle) - thin
                };
                there < at.gap
            });
            if may
                && let Some(found) = reach(piece.middle(), best.map(|(at, _)| at.gap))?
                && best.is_none_or(|(at, _)| found.0.gap < at.gap)
            {
                best = Some(found);
                answers += 1;
                own = known(&best);
                foot = stands(&best);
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
