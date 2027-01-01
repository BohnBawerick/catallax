//! How far a skin can move to one side.
//!
//! A skin moves by every distance up to `d`, without a fold and without two
//! parts of it meeting, exactly when no ball of radius `d` that touches it
//! from that side at a point `p` holds another point `q` of it:
//!
//! `|q - p|^2 - 2 d (q - p).m(p) > 0`, with `m` the unit normal to that side.
//!
//! The largest such `d` is the reach to that side (Federer, "Curvature
//! measures", 1959). A tight radius and two parts that face each other are the
//! two ways it ends (Aamari and others, "Estimating the reach of a manifold",
//! 2019), so one condition serves both.
//!
//! The skin is cut into cells. A cell holds its points and its normals as
//! polynomials of order two, with a bound on the rest ([`super::model`]). For two
//! cells the condition is put together from those before it is bounded, so
//! that what cancels does so first. It cannot decide for cells that touch,
//! where both of its terms go to zero. There a sheet decides: where the skin
//! that goes on from a cell over a rectangle has normals near the cell's, and
//! a curvature `k` with `d k < cos` of the angle between them, and no border
//! of the skin lies over the rectangle, it is one graph over all of it, and a
//! plane section of it is too flat to come back into a circle of radius `d`
//! that touches it (Meusnier; Blaschke's rolling theorem). By a border two
//! cells of one face are compared along the straight way in its parameters, and
//! two of two faces along one that goes through their common edge.
//! Cells that are not decided are halved. A halved cell is kept, so that what
//! is far from a cell is decided once for a large one.
//!
//! How tight the bounds are decides whether the search ends. So a cell is
//! measured from its own middle and in the frame there, a side that is one
//! point is divided out of the curvature, and a cell is halved along the
//! parameter in which its two derivatives change most.

use std::borrow::Cow;
use std::collections::BTreeMap;

use super::carrier::{Carrier, Uv, frame};
use super::model::{Jet, Model, VModel, crosses, dots, scale, sum};
use super::net::{Bezier, Pole, V, add, cross, dot, mul, norm, point, sub, unit};
use super::trim::{Misses, Path, Trims};
use super::{Skin, WallStop};
use catallax_numbers::{Decider, Refusal};

/// Cells of one skin before the search gives up.
const CELLS: usize = 200_000;
const ROUNDS: usize = 80;
/// How near the distance given for a skin that stops is to the true one.
const CLOSE: f64 = 0.95;
/// The share of its terms every decision leaves for the rounding of binary64.
const MARGIN: f64 = 1e-9;

/// Ends a search at a place that lets no wall through at all.
const NO_WALL: &str = "surface-body.no-wall";

/// What a cell's points and normals do over its square, from -1 to 1 in both
/// parameters: for each term of a [`Model`] but the first, how it moves them.
#[derive(Clone, Debug)]
struct Shape {
    /// The middle point, and the frame there: two directions along the
    /// surface and the normal to the side the skin moves to.
    c: V,
    axes: [V; 3],
    a: [V; 5],
    /// What that leaves out along each axis.
    rest: V,
    /// The same for the normal, scaled to have length one along the middle
    /// normal: its two other parts.
    b: [V; 5],
    bent: [f64; 2],
    /// The tangent of the largest angle from the middle normal.
    lean: f64,
    /// The largest curvature to the side, or no less.
    curved: f64,
    /// The largest curvature to the side in the middle.
    middle: f64,
}

#[derive(Clone, Debug)]
struct Cell {
    face: usize,
    part: [[f64; 2]; 2],
    net: Bezier,
    /// Whether the middle is a point of the face.
    inside: bool,
    /// The chords of the face's boundary that touch it.
    chords: Vec<(usize, usize)>,
    /// Whether one of them is a border of the skin.
    border: bool,
    bounds: [V; 2],
    /// `None` where the normals are too far apart to say anything.
    shape: Option<Shape>,
    /// The parameter along which the surface changes most.
    turns: usize,
    proved: bool,
}

/// A place where the skin stops.
#[derive(Clone, Copy, Debug)]
pub(super) struct Stop {
    pub radius: f64,
    pub faces: [usize; 2],
    pub points: [V; 2],
    pub why: WallStop,
}

impl Shape {
    /// All that a box says: its middle, and half its size as what is left out.
    fn boxed(bounds: &[V; 2]) -> Self {
        Self {
            c: mul(add(bounds[0], bounds[1]), 0.5),
            axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            a: [[0.0; 3]; 5],
            rest: mul(sub(bounds[1], bounds[0]), 0.5),
            b: [[0.0; 3]; 5],
            bent: [f64::INFINITY; 2],
            lean: f64::INFINITY,
            curved: f64::INFINITY,
            middle: 0.0,
        }
    }
}

fn read(net: &Bezier, poles: &[Pole], side: f64) -> Option<Shape> {
    // The piece is taken from its middle and in the frame there. A derivative
    // of a rational piece is a difference of terms as large as the way from
    // the origin, and a curvature is the small part of a derivative along the
    // normal. What the models leave out has to be small against those and not
    // depend on where the skin lies and how it is turned.
    let half = [0.5; 2];
    let [su, sv] = net.slopes(half);
    let n0 = mul(cross(su, sv), side);
    if norm(n0) <= 1e-9 * norm(su) * norm(sv) {
        return None;
    }
    let axes = frame(unit(n0)?, su);
    let (from, at, tangents, second) = match poles {
        [] => {
            let from = net.at(half);
            let jet = Jet::of(&net.seen(from, &axes))?;
            let normal = crosses(&jet.first[0], &jet.first[1]).map(|n| n.times(side));
            let bends = jet.second.each_ref().map(|s| dots(s, &normal));
            (from, jet.at, jet.first, Some(bends))
        }
        // The derivative along a side that is one point is divided by the way
        // from it.
        [pole] => {
            let from = pole.rest.at(half);
            let jet = Jet::of(&pole.rest.seen(from, &axes))?;
            let out: VModel =
                std::array::from_fn(|k| jet.at[k].plus(&Model::constant(dot(from, axes[k])), 1.0));
            let way = Model::way(pole.axis, pole.end);
            let sign = if pole.end == 0 { 1.0 } else { -1.0 };
            let bends = bends_at_pole(pole, (&jet, &out), &axes, side);
            let mut first = jet.first;
            first[pole.axis] = sum(&scale(&jet.first[pole.axis], &way), &out, sign);
            (pole.at, scale(&out, &way), first, bends)
        }
        _ => return None,
    };
    let normal = crosses(&tangents[0], &tangents[1]).map(|n| n.times(side));
    // The normal, over its part along the middle one.
    let one = normal[2].over()?;
    let parts = [0, 1].map(|k| normal[k].by(&one));
    let world = |v: V| {
        let flat = add(mul(axes[0], v[0]), mul(axes[1], v[1]));
        add(flat, mul(axes[2], v[2]))
    };
    let term = |k: usize| [at[0].c[k], at[1].c[k], at[2].c[k]];
    let c = add(from, world(term(0)));
    let (curved, middle) = second
        .and_then(|second| curvature(&tangents, second, &normal))
        .unwrap_or((f64::INFINITY, 0.0));
    Some(Shape {
        c,
        axes,
        a: std::array::from_fn(|k| world(term(k + 1))),
        rest: at.each_ref().map(|x| x.rest + 1e-15 * norm(c)),
        b: std::array::from_fn(|k| world([parts[0].c[k + 1], parts[1].c[k + 1], 0.0])),
        bent: parts.map(|p| p.rest + p.c[0].abs()),
        lean: parts[0].spread().hypot(parts[1].spread()),
        curved,
        middle,
    })
}

/// The second derivatives along the normal at a side that is one point.
///
/// With `h` the way from the pole the surface is `at + h R`. The derivative
/// along the side, `h R_b`, is taken over `h`, and so is its part in each of
/// these. `R_b` is square to the normal, so that only `R_bb.n / h` is left to
/// divide. With `R = R0 + h R1` and the normal `(R + h R_h) x R_b` it is a sum
/// of products that hold an `h` each, but for `R0_bb.(R0 x R0_b)`. That is zero
/// where the directions from the pole are in one plane, as they are where the
/// surface has a normal there.
fn bends_at_pole(
    pole: &Pole,
    (jet, out): (&Jet, &VModel),
    axes: &[V; 3],
    side: f64,
) -> Option<[Model; 3]> {
    let (a, b) = (pole.axis, 1 - pole.axis);
    let [zero, one] = pole.split();
    if !zero.level() {
        return None;
    }
    let zero = Jet::of(&zero.seen([0.0; 3], axes))?;
    let one = Jet::of(&one.seen([0.0; 3], axes))?;
    let way = Model::way(pole.axis, pole.end);
    let sign = if pole.end == 0 { 1.0 } else { -1.0 };
    // The parameter falls towards an end, and the axes may be in either order.
    let turned = side * sign * if a == 0 { 1.0 } else { -1.0 };
    let along = jet.first[a].each_ref().map(|x| x.times(sign));
    let ahead = sum(out, &scale(&along, &way), 1.0);
    let normal = crosses(&ahead, &jet.first[b]).map(|n| n.times(turned));
    let twice = 2 * b;
    let ends = [
        dots(&one.second[twice], &crosses(&ahead, &jet.first[b])),
        dots(
            &zero.second[twice],
            &crosses(&sum(&one.at, &along, 1.0), &jet.first[b]),
        ),
        dots(&zero.second[twice], &crosses(&zero.at, &one.first[b])),
    ];
    let round = ends[0]
        .plus(&ends[1], 1.0)
        .plus(&ends[2], 1.0)
        .times(turned);
    let away = sum(&scale(&jet.second[2 * a], &way), &jet.first[a], 2.0 * sign);
    let away = dots(&away, &normal);
    let mixed = dots(&jet.second[1], &normal);
    Some(if a == 0 {
        [away, mixed, round]
    } else {
        [round, mixed, away]
    })
}

/// The largest curvature towards the normal over a cell, from above, and in
/// its middle.
fn curvature(tangents: &[VModel; 2], two: [Model; 3], normal: &VModel) -> Option<(f64, f64)> {
    let up = &normal[2];
    // The two forms. The second is over the normal's length and no less than
    // over its part along the middle one.
    let pairs = [(0, 0), (0, 1), (1, 1)];
    let one = pairs.map(|(i, j)| dots(&tangents[i], &tangents[j]));
    // Parameters in which the first form is the unit in the middle.
    let [e, f, g] = [one[0].c[0], one[1].c[0], one[2].c[0]];
    let det = e * g - f * f;
    if !(e > 0.0 && det > 1e-18 * e * g) {
        return None;
    }
    let u = [1.0 / e.sqrt(), 0.0];
    let s = (e / det).sqrt();
    let v = [-f / e * s, s];
    // Of those, the ones along which the surface is curved most and least.
    let bend = |a: [f64; 2], b: [f64; 2]| {
        two[0].c[0] * a[0] * b[0]
            + two[1].c[0] * (a[0] * b[1] + a[1] * b[0])
            + two[2].c[0] * a[1] * b[1]
    };
    let (sin, cos) = (0.5 * (2.0 * bend(u, v)).atan2(bend(u, u) - bend(v, v))).sin_cos();
    let mix = |a: f64, b: f64| [a * u[0] + b * v[0], a * u[1] + b * v[1]];
    let (u, v) = (mix(cos, sin), mix(-sin, cos));
    let turned = |form: &[Model; 3], a: [f64; 2], b: [f64; 2]| {
        form[0]
            .times(a[0] * b[0])
            .plus(&form[1], a[0] * b[1] + a[1] * b[0])
            .plus(&form[2], a[1] * b[1])
    };
    let share = up.times(1.0 / up.c[0]);
    let ways = [(u, u), (u, v), (v, v)];
    let one = ways.map(|(a, b)| turned(&one, a, b).by(&share));
    let two = ways.map(|(a, b)| turned(&two, a, b).times(1.0 / up.c[0]));
    let wide = |form: &[Model; 3]| form[0].spread().max(form[2].spread()) + form[1].spread();
    let middle = two[0].c[0].max(two[2].c[0]);
    // k I - II is no less than zero in the middle for k as there. What its
    // change over the cell takes below zero is made up by a larger k, as far
    // as I stays near the unit. Along the direction of the smaller curvature
    // there is room for the change.
    let least = middle.max(0.0);
    let left: [Model; 3] = std::array::from_fn(|k| one[k].times(least).plus(&two[k], -1.0));
    let loss = wide(&one);
    let curved = if loss < 0.9 {
        let low = [0, 2].map(|k| left[k].c[0] - left[k].spread());
        let off = left[1].c[0].abs() + left[1].spread();
        let below = (0.5 * (low[0] - low[1])).hypot(off) - 0.5 * (low[0] + low[1]);
        (least + below.max(0.0) / (1.0 - loss)) * (1.0 + 1e-12)
    } else {
        f64::INFINITY
    };
    Some((curved, middle))
}

impl Cell {
    fn new(
        face: usize,
        part: [[f64; 2]; 2],
        net: Bezier,
        side: f64,
        inside: bool,
        chords: Vec<(usize, usize)>,
        border: bool,
    ) -> Self {
        let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for p in net.hull() {
            for k in 0..3 {
                bounds[0][k] = bounds[0][k].min(p[k]);
                bounds[1][k] = bounds[1][k].max(p[k]);
            }
        }
        let poles = net.poles();
        let shape = read(&net, &poles, side);
        // How the surface changes along each middle line: its two derivatives,
        // each against its largest size. A model is as good as those are even,
        // and the normal follows from them. It alone would not do: it may stand
        // still along a line on which both derivatives turn, as on the top
        // circle of a ring or about a pole.
        let slopes = [0, 1].map(|k| {
            (
                net.x.each_ref().map(|x| x.derivative(k)),
                net.w.derivative(k),
            )
        });
        let rows = [0, 1].map(|axis| {
            [0, 1, 2, 3, 4].map(|k| {
                let mut uv = [0.5; 2];
                uv[axis] = 0.02 + 0.24 * f64::from(k);
                let p = net.at(uv);
                let one = 1.0 / net.w.at(uv);
                let slope = |k: usize| {
                    let (x, w) = &slopes[k];
                    // One along a side that is one point is taken over the way
                    // from it.
                    let way = poles
                        .iter()
                        .find(|pole| pole.axis != k)
                        .map_or(1.0, |pole| {
                            let t = uv[pole.axis];
                            if pole.end == 0 { t } else { 1.0 - t }
                        });
                    mul(sub(point(x, uv), mul(p, w.at(uv))), one / way)
                };
                [slope(0), slope(1), p]
            })
        });
        let size = [0, 1].map(|k| {
            let all = rows.iter().flatten().map(|row| norm(row[k]));
            all.fold(1e-300, f64::max)
        });
        let score = rows.map(|row| {
            let change = |k: usize| {
                let steps = row.windows(2).map(|p| norm(sub(p[1][k], p[0][k])));
                steps.sum::<f64>()
            };
            [change(0) / size[0] + change(1) / size[1], change(2)]
        });
        let by = usize::from(score[0][0].max(score[1][0]) <= 1e-3);
        Self {
            face,
            part,
            net,
            inside,
            chords,
            border,
            bounds,
            shape,
            turns: usize::from(score[1][by] > score[0][by]),
            proved: false,
        }
    }

    /// The point of the skin in the middle, its normal to the side and its
    /// largest curvature to it.
    fn sample(&self) -> Option<(V, V, f64)> {
        let shape = self.shape.as_ref().filter(|_| self.inside)?;
        Some((shape.c, shape.axes[2], shape.middle))
    }

    /// What is known of its points: its box, where that is all.
    fn points(&self) -> Cow<'_, Shape> {
        match &self.shape {
            Some(shape) => Cow::Borrowed(shape),
            None => Cow::Owned(Shape::boxed(&self.bounds)),
        }
    }

    fn width(&self) -> f64 {
        norm(sub(self.bounds[1], self.bounds[0]))
    }

    /// The box over which this cell stands in another cell's frame.
    fn shadow(&self, from: &Shape) -> [[f64; 2]; 2] {
        let own = self.points();
        std::array::from_fn(|k| {
            let axis = from.axes[k];
            let middle = dot(sub(own.c, from.c), axis);
            let half = own.a.iter().map(|a| dot(*a, axis).abs()).sum::<f64>()
                + (0..3)
                    .map(|i| dot(own.axes[i], axis).abs() * own.rest[i])
                    .sum::<f64>();
            [middle - half, middle + half]
        })
    }
}

/// How two cells stand to the condition.
struct Weighed {
    /// The condition's left side is no less.
    low: f64,
    /// What each parameter of the first and of the second cell takes off.
    shares: [f64; 4],
}

fn weigh(first: &Cell, second: &Cell, d: f64) -> Weighed {
    let Some(p) = &first.shape else {
        // Only the box is known: a ball about it, to any side.
        let mut shares = [0.0; 4];
        shares[first.turns] = first.width() + d;
        return Weighed {
            low: apart(&first.bounds, &second.bounds) - 4.0 * d * d,
            shares,
        };
    };
    let q = second.points();
    let v = sub(q.c, p.c);
    let m = p.axes[2];
    // From the ball's middle to the second cell.
    let w = sub(v, mul(m, d));
    // With X the move of the second point less that of the first, and t the
    // change of the normal, the condition is
    // |v|^2 - 2 d v.m + 2 w.X - 2 d v.t + |X|^2 - 2 d X.t. Its terms up to the
    // second order are put together one by one.
    let (a, b, c) = (&p.a, &p.b, &q.a);
    let turned = |i: usize, j: usize| dot(a[i], a[j]) + 2.0 * d * dot(a[i], b[j]);
    let line = |k: usize| -2.0 * (dot(w, a[k]) + d * dot(v, b[k]));
    let other = |k: usize| 2.0 * dot(w, c[k]);
    let mut form = Quadratic {
        line: [line(0), line(1), other(0), other(1)],
        square: [[0.0; 4]; 4],
    };
    let mut put = |i: usize, j: usize, x: f64| {
        form.square[i][j] += 0.5 * x;
        form.square[j][i] += 0.5 * x;
    };
    put(0, 0, line(2) + turned(0, 0));
    put(1, 1, line(4) + turned(1, 1));
    put(0, 1, line(3) + turned(0, 1) + turned(1, 0));
    put(2, 2, other(2) + dot(c[0], c[0]));
    put(3, 3, other(4) + dot(c[1], c[1]));
    put(2, 3, other(3) + 2.0 * dot(c[0], c[1]));
    for i in 0..2 {
        for j in 0..2 {
            put(j, 2 + i, -2.0 * (dot(c[i], a[j]) + d * dot(c[i], b[j])));
        }
    }
    let mut shares: [f64; 4] = std::array::from_fn(|i| {
        form.line[i].abs() + form.square[i].iter().map(|x| x.abs()).sum::<f64>()
    });
    // The rest: what the models leave out, and the terms of higher order.
    let rest = |s: &Shape| {
        (0..3)
            .map(|i| dot(w, s.axes[i]).abs() * s.rest[i])
            .sum::<f64>()
    };
    let bent = (0..2)
        .map(|i| dot(v, p.axes[i]).abs() * p.bent[i])
        .sum::<f64>();
    let size = |terms: &[V]| terms.iter().map(|a| norm(*a)).sum::<f64>();
    let low = [size(&a[..2]), size(&c[..2])];
    let high = [
        size(&a[2..]) + p.rest.iter().sum::<f64>(),
        size(&c[2..]) + q.rest.iter().sum::<f64>(),
    ];
    let turn = [size(&b[..2]), size(&b[2..]) + p.bent[0] + p.bent[1]];
    let over = |k: usize| {
        2.0 * high[k] * (low[0] + low[1])
            + 2.0 * d * (low[k] * turn[1] + high[k] * (turn[0] + turn[1]))
    };
    let left = [
        2.0 * rest(p) + 2.0 * d * bent + over(0),
        2.0 * rest(&q) + over(1),
    ];
    // The rounding of the points is in their models. That of the terms is
    // small against them.
    let rounding = MARGIN * dot(v, v) + 4e-15 * d * norm(v);
    let whole = dot(v, v) - 2.0 * d * dot(v, m) - rounding - left[0] - left[1];
    let mut low = whole - shares.iter().sum::<f64>();
    if low <= 0.0 && whole > 0.0 {
        low = low.max(whole + form.least());
    }
    shares[first.turns] += left[0];
    shares[2 + second.turns] += left[1];
    Weighed { low, shares }
}

/// A quadratic without its constant over the parameters of two cells, each
/// from -1 to 1.
struct Quadratic {
    line: [f64; 4],
    square: [[f64; 4]; 4],
}

impl Quadratic {
    /// It is nowhere less than this.
    ///
    /// At any point it is its plane there and a square form of the way from
    /// it. The point is chosen where it is about least, so that the plane
    /// rises from it over the whole box. A square form is no less than each
    /// square times what its row leaves of the diagonal (Gershgorin).
    fn least(&self) -> f64 {
        let slope = |x: &[f64; 4], i: usize| {
            self.line[i] + 2.0 * (0..4).map(|j| self.square[i][j] * x[j]).sum::<f64>()
        };
        let mut x = [0.0f64; 4];
        for _ in 0..6 {
            for i in 0..4 {
                let (down, bend) = (slope(&x, i), 2.0 * self.square[i][i]);
                x[i] = if bend > 0.0 {
                    (x[i] - down / bend).clamp(-1.0, 1.0)
                } else {
                    -down.signum()
                };
            }
        }
        (0..4)
            .map(|i| {
                let down = slope(&x, i);
                let row = &self.square[i];
                let others = row.iter().map(|x| x.abs()).sum::<f64>() - row[i].abs();
                let loss = (others - row[i]).max(0.0);
                // The value at the point, the plane's fall from it, and the
                // square form.
                0.5 * (self.line[i] + down) * x[i]
                    - down * x[i]
                    - down.abs()
                    - loss * (1.0 + x[i].abs()).powi(2)
            })
            .sum()
    }
}

/// The squared distance of two boxes.
fn apart(a: &[V; 2], b: &[V; 2]) -> f64 {
    (0..3)
        .map(|k| (a[0][k] - b[1][k]).max(b[0][k] - a[1][k]).max(0.0))
        .map(|g| g * g)
        .sum()
}

/// A tree of boxes.
struct Tree {
    nodes: Vec<([V; 2], usize, usize)>,
    order: Vec<usize>,
}

impl Tree {
    fn new(cells: &[Cell]) -> Self {
        let mut out = Self {
            nodes: Vec::new(),
            order: (0..cells.len()).collect(),
        };
        let count = cells.len();
        out.grow(cells, 0, count);
        out
    }
    /// A node, and all below it, over a run of the order. A node with more
    /// than a few cells is followed by its first half; its second half is
    /// where the node says.
    fn grow(&mut self, cells: &[Cell], from: usize, to: usize) {
        let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for &i in &self.order[from..to] {
            for k in 0..3 {
                bounds[0][k] = bounds[0][k].min(cells[i].bounds[0][k]);
                bounds[1][k] = bounds[1][k].max(cells[i].bounds[1][k]);
            }
        }
        let own = self.nodes.len();
        self.nodes.push((bounds, from, to));
        if to - from <= 6 {
            return;
        }
        let axis = (0..3)
            .max_by(|a, b| {
                (bounds[1][*a] - bounds[0][*a]).total_cmp(&(bounds[1][*b] - bounds[0][*b]))
            })
            .expect("three axes");
        let at = |i: usize| cells[i].bounds[0][axis] + cells[i].bounds[1][axis];
        self.order[from..to].sort_by(|a, b| at(*a).total_cmp(&at(*b)));
        let middle = from.midpoint(to);
        self.grow(cells, from, middle);
        let second = self.nodes.len();
        self.grow(cells, middle, to);
        self.nodes[own].1 = usize::MAX;
        self.nodes[own].2 = second;
    }
    /// The cells whose boxes are within a distance of a box.
    fn near(&self, cells: &[Cell], bounds: &[V; 2], far: f64, out: &mut Vec<usize>) {
        let mut stack = vec![0];
        while let Some(k) = stack.pop() {
            let (own, from, to) = &self.nodes[k];
            if apart(own, bounds) > far * far {
                continue;
            }
            if *from == usize::MAX {
                stack.push(*to);
                stack.push(k + 1);
            } else {
                out.extend(
                    self.order[*from..*to]
                        .iter()
                        .filter(|i| apart(&cells[**i].bounds, bounds) <= far * far),
                );
            }
        }
    }
}

/// The ways across a rectangle of a surface, straight in the parameters, seen
/// in a cell's frame.
///
/// With `T` the derivatives there and `y` the way, two points are the integral
/// of `T y` apart, and that is off the first one's tangent plane by the
/// integral of `(1 - t) S''[y, y].m`. So the condition is a quadratic in `y`
/// that is bounded from below by the ranges of both.
struct Ways {
    /// The middles of the two derivatives along the frame's plane and up from
    /// it, how far they stray, and their sizes.
    along: [[f64; 2]; 2],
    off: [f64; 2],
    size: [f64; 2],
    up: [f64; 2],
    /// The least and the most of the three second derivatives.
    second: [[[f64; 2]; 3]; 3],
}

fn halfway(r: [f64; 2]) -> f64 {
    0.5 * (r[0] + r[1])
}
fn half(r: [f64; 2]) -> f64 {
    0.5 * (r[1] - r[0])
}

impl Ways {
    fn over(carrier: &Carrier, all: [[f64; 2]; 2], shape: &Shape) -> Option<Self> {
        let whole = all.map(|[a, b]| b - a);
        let counts = carrier.counts();
        let over: [Vec<usize>; 2] = std::array::from_fn(|k| {
            let span = |n: usize| [carrier.breaks[k][n].at, carrier.breaks[k][n + 1].at];
            (0..counts[k])
                .filter(|n| span(*n)[0] < all[k][1] && span(*n)[1] > all[k][0])
                .collect()
        });
        if over[0].len() * over[1].len() > 9 {
            return None;
        }
        let mut first = [[[f64::INFINITY, f64::NEG_INFINITY]; 3]; 2];
        let mut second = [[[f64::INFINITY, f64::NEG_INFINITY]; 3]; 3];
        for &m in &over[0] {
            for &n in &over[1] {
                let span = carrier.span([m, n]);
                let mut net = carrier.pieces[m * counts[1] + n].net.clone();
                let mut scale = [1.0; 2];
                for k in 0..2 {
                    let wide = span[k][1] - span[k][0];
                    let low = all[k][0].max(span[k][0]);
                    let high = all[k][1].min(span[k][1]);
                    net = net.part(k, [(low - span[k][0]) / wide, (high - span[k][0]) / wide]);
                    scale[k] = whole[k] / (high - low);
                }
                let jet = Jet::of(&net.seen(shape.c, &shape.axes))?;
                let widen = |range: &mut [f64; 2], x: &Model, s: f64| {
                    let (middle, half) = (s * x.c[0], s * x.spread());
                    *range = [range[0].min(middle - half), range[1].max(middle + half)];
                };
                for c in 0..3 {
                    for a in 0..2 {
                        widen(&mut first[a][c], &jet.first[a][c], scale[a]);
                    }
                    for (k, (a, b)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() {
                        widen(&mut second[k][c], &jet.second[k][c], scale[a] * scale[b]);
                    }
                }
            }
        }
        let along = first.map(|t| [halfway(t[0]), halfway(t[1])]);
        Some(Self {
            along,
            off: first.map(|t| half(t[0]).hypot(half(t[1]))),
            size: along.map(|t| t[0].hypot(t[1])),
            up: first.map(|t| t[2][0].abs().max(t[2][1].abs())),
            second,
        })
    }

    /// Whether no ball of radius `d` that touches the surface at one end of a
    /// way holds the other, for normals that lean no more than this.
    fn clear(&self, lean: f64, d: f64) -> bool {
        let up = 1.0 / lean.hypot(1.0);
        let form = |a: usize, b: usize| {
            let (s, p, q) = (self.second[a + b], self.along[a], self.along[b]);
            let bend = halfway(s[2]);
            let flat = halfway(s[0]).hypot(halfway(s[1])) + half(s[0]).hypot(half(s[1]));
            let miss = half(s[2]) + bend.abs() * (1.0 - up) + flat * lean;
            let strays = self.size[a] * self.off[b] + self.off[a] * self.size[b];
            (p[0] * q[0] + p[1] * q[1] - d * bend, strays + d * miss)
        };
        let least = |k: usize| {
            let (even, off) = form(k, k);
            even - off - MARGIN * self.size[k] * self.size[k]
        };
        let (even, off) = form(0, 1);
        let mixed = even.abs() + off;
        least(0) > 0.0 && least(1) > 0.0 && least(0) * least(1) > mixed * mixed
    }

    /// The area the two derivatives span in the frame's plane, no more than it
    /// is anywhere.
    fn area(&self) -> f64 {
        let [p, q] = self.along;
        (p[0] * q[1] - p[1] * q[0]).abs()
            - self.size[0] * self.off[1]
            - self.off[0] * self.size[1]
            - self.off[0] * self.off[1]
    }

    /// The tangent of the most a normal leans.
    fn lean(&self) -> Option<f64> {
        let area = self.area();
        let most = |k: usize| self.up[k] * (self.size[1 - k] + self.off[1 - k]);
        (area > 0.0).then(|| (most(0) + most(1)) / area)
    }

    /// How far the derivatives stray against what they are.
    fn strays(&self) -> f64 {
        let area = self.area();
        if area > 0.0 {
            (self.off[0] * self.size[1] + self.off[1] * self.size[0]) / area
        } else {
            f64::INFINITY
        }
    }

    /// The largest curvature either way, or no less.
    fn most_bent(&self) -> f64 {
        let area = self.area();
        if area <= 0.0 {
            return f64::INFINITY;
        }
        let most = self.second.map(|s| {
            let sides = s.map(|r| r[0].abs().max(r[1].abs()));
            sides[0].hypot(sides[1]).hypot(sides[2])
        });
        let [p, q] = [0, 1].map(|k| self.size[k] + self.off[k]);
        (most[0] * q * q + 2.0 * most[1] * p * q + most[2] * p * p) / (area * area)
    }
}

enum Verdict {
    Proved,
    /// The cells to halve, each with the parameter: none where others that
    /// are halved anyway come first.
    Split(Vec<(usize, usize)>),
}

/// The distance of a range from zero.
fn off(range: [f64; 2]) -> f64 {
    if range[0] <= 0.0 && range[1] >= 0.0 {
        0.0
    } else {
        range[0].abs().min(range[1].abs())
    }
}

/// Marks on the cells, and the last one given out.
struct Marks {
    of: Vec<usize>,
    last: usize,
}

impl Marks {
    /// A mark that no cell has yet.
    fn fresh(&mut self) -> usize {
        self.last += 1;
        self.last
    }
}

/// What a cell was cut into: nothing yet, or two halves, of which one may be
/// off the face.
type Halves = Option<[Option<usize>; 2]>;

/// The skin's cells, and what is proved of them so far.
pub(super) struct Reach<'a> {
    skin: &'a Skin,
    carriers: &'a [Carrier],
    trims: &'a Trims,
    /// To which side of each surface the skin moves.
    sides: Vec<f64>,
    cells: Vec<Cell>,
    halves: Vec<Halves>,
    /// The boxes of the cells the skin was first cut into.
    tree: Tree,
    /// How far what is built may be off. A cell without a normal that is no
    /// larger is let be.
    fit: f64,
    /// How far a point may be inside a ball. It ends the search where faces and
    /// borders of the skin come together in a corner, and is small enough to
    /// hide no tight place.
    least: f64,
    misses: &'a Misses,
}

/// What a search came to: the distance that is proved, and what kept it from
/// the one asked for.
pub(super) struct Found {
    pub distance: Option<f64>,
    pub stop: Option<Stop>,
}

impl<'a> Reach<'a> {
    pub fn new(
        skin: &'a Skin,
        carriers: &'a [Carrier],
        trims: &'a Trims,
        outward: f64,
        fit: f64,
        misses: &'a Misses,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let sides: Vec<f64> = skin
            .faces
            .iter()
            .map(|face| if face.same { outward } else { -outward })
            .collect();
        let mut cells = Vec::new();
        for (f, carrier) in carriers.iter().enumerate() {
            let [m, n] = carrier.counts();
            for i in 0..m {
                for j in 0..n {
                    dec.charge_work(32 + trims.chords(f).count() as u64 / 16)?;
                    let part = carrier.span([i, j]);
                    let (chords, through) = trims.touching(part, trims.chords(f));
                    let inside = trims.holds(f, skin.faces[f].same, middle(part));
                    if through || inside {
                        let net = carrier.pieces[i * n + j].net.clone();
                        let border = chords.iter().any(|c| trims.free(*c));
                        cells.push(Cell::new(f, part, net, sides[f], inside, chords, border));
                    }
                }
            }
        }
        Ok(Self {
            skin,
            carriers,
            trims,
            sides,
            halves: vec![None; cells.len()],
            tree: Tree::new(&cells),
            cells,
            fit,
            least: 0.01 * fit,
            misses,
        })
    }

    /// Cuts a cell in two along a parameter.
    fn halve(&mut self, i: usize, axis: usize) -> [Option<usize>; 2] {
        let [a, b] = self.cells[i].part[axis];
        let m = 0.5 * (a + b);
        let halves = [([a, m], [0.0, 0.5]), ([m, b], [0.5, 1.0])].map(|(range, own)| {
            let cell = &self.cells[i];
            let mut part = cell.part;
            part[axis] = range;
            let same = self.skin.faces[cell.face].same;
            let (chords, through) = self.trims.touching(part, cell.chords.iter().copied());
            let inside = if cell.chords.is_empty() {
                cell.inside
            } else {
                self.trims.holds(cell.face, same, middle(part))
            };
            (through || inside).then(|| {
                let net = cell.net.part(axis, own);
                let side = self.sides[cell.face];
                let border = chords.iter().any(|c| self.trims.free(*c));
                let mut half = Cell::new(cell.face, part, net, side, inside, chords, border);
                half.proved = cell.proved;
                // What bounds a cell bounds its parts.
                if let (Some(own), Some(whole)) = (&mut half.shape, &cell.shape) {
                    own.curved = own.curved.min(whole.curved);
                }
                half
            })
        });
        let halves = halves.map(|half| {
            half.map(|half| {
                self.cells.push(half);
                self.halves.push(None);
                self.cells.len() - 1
            })
        });
        self.halves[i] = Some(halves);
        halves
    }

    /// The cells each uncut cell goes on to: those beside it on its face, and
    /// those along the other side of an edge.
    fn beside(&self, dec: &mut Decider) -> Result<Vec<Vec<usize>>, Refusal> {
        let mut out = vec![Vec::new(); self.cells.len()];
        let mut faces: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut across: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for (i, cell) in self.cells.iter().enumerate() {
            if self.halves[i].is_some() {
                continue;
            }
            faces.entry(cell.face).or_default().push(i);
            for (path, k) in &cell.chords {
                let row = across
                    .entry((self.trims.paths[*path].edge, *k))
                    .or_default();
                if row.last() != Some(&i) {
                    row.push(i);
                }
            }
        }
        let part = |i: usize| self.cells[i].part;
        let mut looks = 0;
        for (face, row) in &mut faces {
            // In bands along one parameter, each swept along the other.
            let domain = self.carriers[*face].domain();
            let [low, high] = domain[1];
            let bands = ((row.len() as f64 / 4.0).sqrt() as usize).clamp(1, 512);
            let band = |x: f64| {
                let k = (x - low) / (high - low) * bands as f64;
                (k.max(0.0) as usize).min(bands - 1)
            };
            row.sort_by(|a, b| part(*a)[0][0].total_cmp(&part(*b)[0][0]));
            let mut rows = vec![Vec::new(); bands];
            for &i in row.iter() {
                let [a, b] = part(i)[1];
                for own in &mut rows[band(a)..=band(b)] {
                    own.push(i);
                }
            }
            for row in &rows {
                for (k, &i) in row.iter().enumerate() {
                    let own = part(i);
                    for &j in &row[k + 1..] {
                        let other = part(j);
                        looks += 1;
                        if other[0][0] > own[0][1] {
                            break;
                        }
                        if own[1][0] <= other[1][1] && other[1][0] <= own[1][1] {
                            out[i].push(j);
                            out[j].push(i);
                        }
                    }
                }
            }
            // Where the surface closes and no edge says so.
            for axis in 0..2 {
                if !self.carriers[*face].closed[axis] {
                    continue;
                }
                let [low, high] = domain[axis];
                let bare = |i: usize, at: f64| {
                    self.cells[i].chords.iter().all(|(path, k)| {
                        let chord = &self.trims.paths[*path].chords[*k];
                        let give = 1e-7 * (high - low);
                        chord.iter().any(|uv| (uv[axis] - at).abs() > give)
                    })
                };
                let first = row
                    .iter()
                    .filter(|i| part(**i)[axis][0] <= low && bare(**i, low));
                let first: Vec<usize> = first.copied().collect();
                for &i in row.iter() {
                    if part(i)[axis][1] < high || !bare(i, high) {
                        continue;
                    }
                    let own = part(i)[1 - axis];
                    looks += first.len() as u64;
                    for &j in &first {
                        let other = part(j)[1 - axis];
                        if i != j && own[0] <= other[1] && other[0] <= own[1] {
                            out[i].push(j);
                            out[j].push(i);
                        }
                    }
                }
            }
        }
        dec.charge_work(looks / 16)?;
        for row in across.values() {
            for (k, &i) in row.iter().enumerate() {
                for &j in &row[k + 1..] {
                    out[i].push(j);
                    out[j].push(i);
                }
            }
        }
        for [a, b] in &self.trims.links {
            let (Some(own), Some(other)) = (across.get(a), across.get(b)) else {
                continue;
            };
            for &i in own {
                for &j in other {
                    out[i].push(j);
                    out[j].push(i);
                }
            }
        }
        dec.charge_work(out.iter().map(|row| row.len() as u64).sum::<u64>() / 16)?;
        for row in &mut out {
            row.sort_unstable();
            row.dedup();
        }
        Ok(out)
    }

    /// What the condition may miss for two cells: a point is let be as far
    /// inside a ball as what is built is off, and two faces that meet as far
    /// as they miss each other there.
    fn slack(&self, i: usize, j: usize, d: f64) -> f64 {
        let [gap, turn] = self.misses.of([self.cells[i].face, self.cells[j].face]);
        2.0 * d * (self.least + gap) + (d * turn).powi(2)
    }

    /// Whether the condition holds for any two points of a surface between and
    /// about two cells of one face, whether the face covers it or not.
    fn together(&self, i: usize, j: usize, d: f64) -> bool {
        let (own, other) = (&self.cells[i], &self.cells[j]);
        let Some(shape) = own.shape.as_ref().filter(|s| s.lean < 1.0) else {
            return false;
        };
        let all = std::array::from_fn(|k| {
            let [a, b] = [own.part[k], other.part[k]];
            [a[0].min(b[0]), a[1].max(b[1])]
        });
        Ways::over(&self.carriers[own.face], all, shape)
            .is_some_and(|ways| ways.clear(shape.lean, d))
    }

    /// The same for two cells of two faces with a common edge.
    ///
    /// The way goes from a point of the one, straight in its parameters, to a
    /// place on the edge and from there to a point of the other. Seen along the
    /// first cell's normal there is a place where it does not turn, if the edge
    /// runs well past both: at the one end it turns to the one side, and at the
    /// other to the other. With `a` and `b` the lengths of the two parts, the
    /// second point is off the first one's tangent plane by no more than
    /// `a^2 / 2 D + b^2 / 2 D` and what the normal turns on the way to the edge,
    /// `a b / D`: together `(a + b)^2 / 2 D`, as on one face. The two points are
    /// `a + b` apart but for the turn within the first part, which counts by its
    /// square.
    fn over_edge(&self, i: usize, j: usize, d: f64) -> bool {
        let (own, other) = (&self.cells[i], &self.cells[j]);
        let Some(shape) = own.shape.as_ref().filter(|s| s.lean < 0.5) else {
            return false;
        };
        let [_, turn] = self.misses.of([own.face, other.face]);
        if 20.0 * (d * turn).powi(2) > self.slack(i, j, d) {
            return false;
        }
        let paths = |face: usize| &self.trims.of_face[face];
        let common = paths(own.face).iter().flat_map(|a| {
            let same = |b: &&usize| self.trims.paths[**b].edge == self.trims.paths[*a].edge;
            paths(other.face).iter().filter(same).map(move |b| (*a, *b))
        });
        // Where the points are, seen along the normal.
        let flat = |p: V| {
            let v = sub(p, shape.c);
            [dot(v, shape.axes[0]), dot(v, shape.axes[1])]
        };
        let boxes = [own, other].map(|cell| {
            let over = cell.shadow(shape);
            let corner = |k: usize| [over[0][k & 1], over[1][k >> 1]];
            ([0, 1, 2, 3].map(corner), cell)
        });
        common.into_iter().any(|(a, b)| {
            let (a, b) = (&self.trims.paths[a], &self.trims.paths[b]);
            let (at, rail) = (&self.trims.at[a.edge], &self.trims.rails[a.edge]);
            // The part of the edge that runs past both, from where it is
            // nearest on.
            let places: Vec<(usize, f64, [f64; 2])> = (0..at.len() - 1)
                .flat_map(|k| (0..4).map(move |s| (k, f64::from(s) / 4.0)))
                .chain([(at.len() - 2, 1.0)])
                .map(|(k, s)| (k, s, flat(rail.at(at[k] + s * (at[k + 1] - at[k])))))
                .collect();
            let far = |p: &[f64; 2]| p[0].hypot(p[1]);
            let Some(near) =
                (0..places.len()).min_by(|m, n| far(&places[*m].2).total_cmp(&far(&places[*n].2)))
            else {
                return false;
            };
            let (low, high) = (near.saturating_sub(1), (near + 1).min(places.len() - 1));
            let way = [0, 1].map(|k| places[high].2[k] - places[low].2[k]);
            let long = way[0].hypot(way[1]);
            if long <= 0.0 {
                return false;
            }
            let along = |p: [f64; 2]| (p[0] * way[0] + p[1] * way[1]) / long;
            let beside = |p: [f64; 2]| (p[1] * way[0] - p[0] * way[1]) / long;
            let range = |f: &dyn Fn([f64; 2]) -> f64| {
                let ends = boxes.iter().flat_map(|(corners, _)| corners.iter());
                ends.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                    (a.min(f(*p)), b.max(f(*p)))
                })
            };
            let ((first, last), (low, high)) = (range(&along), range(&beside));
            let past = 0.32 * (high - low);
            let (first, last) = (first - past, last + past);
            let (mut from, mut to) = (near, near);
            while along(places[from].2) > first && from > 0 {
                if along(places[from - 1].2) >= along(places[from].2) {
                    return false;
                }
                from -= 1;
            }
            while along(places[to].2) < last && to + 1 < places.len() {
                if along(places[to + 1].2) <= along(places[to].2) {
                    return false;
                }
                to += 1;
            }
            if along(places[from].2) > first || along(places[to].2) < last || from == to {
                return false;
            }
            // The two cells are on two sides of it.
            let edge = (from..=to).map(|k| beside(places[k].2));
            let (low, high) = edge.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), y| {
                (a.min(y), b.max(y))
            });
            let sides = boxes.each_ref().map(|(corners, cell)| {
                let on = |path: &Path| {
                    let edge = |c: &(usize, usize)| self.trims.paths[c.0].edge == path.edge;
                    cell.chords.iter().any(edge)
                };
                let all = corners.map(beside);
                if on(a) {
                    0
                } else if all.iter().all(|y| *y <= high) && all.iter().any(|y| *y < low) {
                    -1
                } else if all.iter().all(|y| *y >= low) && all.iter().any(|y| *y > high) {
                    1
                } else {
                    2
                }
            });
            if sides.contains(&2) || sides[0] * sides[1] > 0 {
                return false;
            }
            let over = |cell: &Cell, path: &Path| {
                let mut all = cell.part;
                for (k, s, _) in &places[from..=to] {
                    let uv = path.at(*k, *s);
                    for c in 0..2 {
                        all[c] = [all[c][0].min(uv[c]), all[c][1].max(uv[c])];
                    }
                }
                Ways::over(&self.carriers[cell.face], all, shape)
            };
            let (Some(one), Some(two)) = (over(own, a), over(other, b)) else {
                return false;
            };
            let (Some(lean), Some(next)) = (one.lean(), two.lean()) else {
                return false;
            };
            let (strays, bent) = (one.strays(), one.most_bent());
            // What the way turns and the normals lean is made up by a reserve in
            // the bounds of both faces: a small one where that is small.
            let need = strays.powi(2) + d * bent * lean.powi(2);
            strays <= 0.15
                && [1.1, 1.04].into_iter().any(|more| {
                    need <= 0.9 * (1.0 - 1.0 / more)
                        && one.clear(shape.lean, more * d)
                        && two.clear(next, more * d)
                })
        })
    }

    /// Whether a cell is no more than a point to the wall.
    fn small(&self, cell: &Cell, d: f64) -> bool {
        match &cell.shape {
            Some(shape) => cell.width() + d * shape.lean <= self.fit,
            None => cell.width() <= 1e-3 * self.fit,
        }
    }

    /// Whether a cell can be part of the sheet of another.
    fn flat(&self, cell: &Cell, from: V, d: f64) -> bool {
        if self.small(cell, d) {
            return true;
        }
        let Some(shape) = &cell.shape else {
            return false;
        };
        let angle = dot(shape.axes[2], from).clamp(-1.0, 1.0).acos() + shape.lean.atan();
        angle < 1.4 && d * shape.curved <= angle.cos() * (1.0 - MARGIN)
    }

    /// Whether a cell is halved in any case: it is too bent for a sheet of its
    /// own, and nothing is proved of it.
    fn halves_itself(&self, i: usize, d: f64) -> bool {
        let cell = &self.cells[i];
        let from = cell.shape.as_ref().map_or([0.0; 3], |shape| shape.axes[2]);
        !cell.proved && !self.flat(cell, from, d)
    }

    /// The uncut cells for which the condition is not shown for a cell.
    fn close(&self, i: usize, d: f64, dec: &mut Decider) -> Result<Vec<(usize, usize)>, Refusal> {
        let cell = &self.cells[i];
        let mut stack = Vec::new();
        self.tree
            .near(&self.cells, &cell.bounds, 2.0 * d, &mut stack);
        let mut out = Vec::new();
        let mut seen = 0;
        while let Some(j) = stack.pop() {
            let other = &self.cells[j];
            seen += 1;
            if apart(&other.bounds, &cell.bounds) > 4.0 * d * d {
                continue;
            }
            let weighed = weigh(cell, other, d);
            if weighed.low > -self.slack(i, j, d) {
                continue;
            }
            match self.halves[j] {
                Some(halves) => stack.extend(halves.iter().flatten()),
                None => {
                    let most =
                        (0..4).max_by(|a, b| weighed.shares[*a].total_cmp(&weighed.shares[*b]));
                    out.push((j, most.expect("four shares")));
                }
            }
        }
        dec.charge_work(1 + seen / 4)?;
        Ok(out)
    }

    /// Whether every ball that touches a point of one cell is clear of the
    /// whole skin.
    fn judge(
        &self,
        i: usize,
        d: f64,
        beside: &[Vec<usize>],
        marks: &mut Marks,
        worst: &mut Option<Stop>,
        dec: &mut Decider,
    ) -> Result<Verdict, Refusal> {
        let cell = &self.cells[i];
        let own = Verdict::Split(vec![(i, cell.turns)]);
        let Some(shape) = &cell.shape else {
            return Ok(if self.small(cell, d) {
                Verdict::Proved
            } else {
                own
            });
        };
        let flat = self.flat(cell, shape.axes[2], d);
        if !flat {
            self.witness(i, i, d, worst);
            // A cell this small may be clear for its size alone.
            if cell.width() > 8.0 * self.slack(i, i, d).sqrt() {
                return Ok(own);
            }
        }
        let close = self.close(i, d, dec)?;
        if !flat {
            return Ok(if close.is_empty() {
                Verdict::Proved
            } else {
                own
            });
        }
        // The rectangle over which a sheet would settle them all.
        let mut size = [0.0f64; 2];
        for (j, _) in &close {
            let over = self.cells[*j].shadow(shape);
            for k in 0..2 {
                size[k] = size[k].max(1.001 * over[k][0].abs().max(over[k][1].abs()));
            }
        }
        // What the cell goes on to over it, and what ends the sheet there: cells
        // that are not flat enough, and borders of the skin. Only what has no
        // border over a rectangle is one graph over all of it. Past a border
        // the way round could come to another storey.
        let spread = |size: [f64; 2], marks: &mut Marks| {
            let seen = marks.fresh();
            let (mut stops, mut stack, mut visits) = (Vec::new(), vec![i], 0);
            marks.of[i] = seen;
            while let Some(j) = stack.pop() {
                for &k in &beside[j] {
                    if marks.of[k] == seen {
                        continue;
                    }
                    visits += 1;
                    let over = self.cells[k].shadow(shape);
                    let away = [off(over[0]), off(over[1])];
                    if away[0] >= size[0] || away[1] >= size[1] {
                        continue;
                    }
                    marks.of[k] = seen;
                    if !self.cells[k].border && self.flat(&self.cells[k], shape.axes[2], d) {
                        stack.push(k);
                    } else {
                        stops.push((away, k));
                    }
                }
            }
            (stops, visits)
        };
        let (mut stops, visits) = spread(size, marks);
        dec.charge_work(visits / 8)?;
        stops.sort_by(|(a, _), (b, _)| a[0].max(a[1]).total_cmp(&b[0].max(b[1])));
        // A cell that is not flat even by itself is halved on its own account.
        // One that is not much smaller is waited for: to halve this cell as
        // well would only follow it down, as about a pole.
        let waits =
            |k: usize| self.halves_itself(k, d) && 2.0 * self.cells[k].width() > cell.width();
        if stops.iter().any(|(_, k)| waits(*k)) {
            return Ok(Verdict::Split(Vec::new()));
        }
        // One that is only turned too far from this cell and stops the sheet
        // at its start is the one to halve, unless it is the smaller.
        let wide: Vec<(usize, usize)> = stops
            .iter()
            .filter(|(away, k)| {
                let other = &self.cells[*k];
                away[0].max(away[1]) <= 0.0 && !other.border && other.width() > cell.width()
            })
            .map(|(_, k)| (*k, self.cells[*k].turns))
            .collect();
        if !wide.is_empty() {
            return Ok(Verdict::Split(wide));
        }
        // The rectangle that leaves them out.
        for (away, _) in &stops {
            if away[0] < size[0] && away[1] < size[1] {
                let k = usize::from(away[1] > away[0]);
                size[k] = away[k];
            }
        }
        let covered = |cell: &Cell| {
            let over = cell.shadow(shape);
            (0..2).all(|k| -over[k][0] < size[k] && over[k][1] < size[k])
        };
        let sheet = !cell.border && covered(cell);
        let edged = cell.border || stops.iter().any(|(_, k)| self.cells[*k].border);
        if sheet && !stops.is_empty() {
            dec.charge_work(spread(size, marks).1 / 8)?;
        }
        let (mut split, mut open) = (Vec::new(), false);
        for (j, most) in close {
            if sheet && marks.of[j] == marks.last && covered(&self.cells[j]) {
                continue;
            }
            // By a border the surface itself may say it.
            if edged {
                let one = cell.face == self.cells[j].face;
                dec.charge_work(if one { 8 } else { 32 })?;
                if one && self.together(i, j, d) || !one && self.over_edge(i, j, d) {
                    continue;
                }
            }
            self.witness(i, j, d, worst);
            open = true;
            if most < 2 {
                split.push((i, most));
            } else if !self.halves_itself(j, d) {
                split.push((j, most - 2));
            }
        }
        Ok(if !open {
            Verdict::Proved
        } else {
            Verdict::Split(split)
        })
    }

    /// Notes a place where a ball of radius `d` holds the middle of another
    /// cell, or where the skin is curved too tightly.
    fn witness(&self, i: usize, j: usize, d: f64, worst: &mut Option<Stop>) {
        let (Some((p, m, curved)), Some((q, n, other))) =
            (self.cells[i].sample(), self.cells[j].sample())
        else {
            return;
        };
        let (radius, why) = if i == j {
            // Over less than this it takes no point far enough in to count.
            let radius = 1.0 / curved.max(1e-300);
            if self.cells[i].width() < 4.0 * (self.least * radius).sqrt() {
                return;
            }
            (radius, WallStop::Curve)
        } else {
            // Two faces miss each other a little at their edge, which says
            // nothing of the wall.
            let v = sub(q, p);
            let (rounding, one_way) = (1e-13 * (1.0 + norm(p)), dot(n, m) > 0.0);
            let faces = [self.cells[i].face, self.cells[j].face];
            let [gap, turn] = self.misses.of(faces);
            let loose = if one_way { gap + turn * norm(v) } else { 0.0 };
            let toward = dot(v, m) - rounding - loose - self.least;
            if toward <= 0.0 {
                return;
            }
            // Two places on one bend, or two parts of the skin.
            let radius = dot(v, v) / (2.0 * toward);
            let why = if one_way && curved.max(other) * radius > 0.5 {
                WallStop::Curve
            } else {
                WallStop::Meets
            };
            (radius, why)
        };
        if radius < d && worst.is_none_or(|w| radius < w.radius) {
            *worst = Some(Stop {
                radius,
                faces: [self.cells[i].face, self.cells[j].face],
                points: [p, q],
                why,
            });
        }
    }

    /// Proves that the skin does not fold on the way to a distance: that it is
    /// nowhere curved to that side as tightly as the distance. Two parts of it
    /// may still run into each other.
    pub fn unfolded(&mut self, d: f64, first: bool, dec: &mut Decider) -> Result<Found, Refusal> {
        let mut stop: Option<Stop> = None;
        let mut stack: Vec<usize> = (0..self.cells.len()).collect();
        while let Some(i) = stack.pop() {
            dec.charge_work(1)?;
            let cell = &self.cells[i];
            let curved = cell
                .shape
                .as_ref()
                .map_or(f64::INFINITY, |shape| shape.curved);
            if d * curved <= 1.0 - MARGIN || self.small(cell, d) {
                continue;
            }
            let before = stop.map(|stop| stop.radius);
            self.witness(i, i, d, &mut stop);
            if first && stop.is_some() {
                break;
            }
            // A tighter place is looked for only where the last one was looser.
            if before.is_some_and(|radius| radius * curved <= 1.0) {
                continue;
            }
            if self.cells.len() > CELLS {
                let [a, b] = self.cells[i].bounds;
                let stop = stop.unwrap_or(Stop {
                    radius: d,
                    faces: [self.cells[i].face; 2],
                    points: [mul(add(a, b), 0.5); 2],
                    why: WallStop::Unsure,
                });
                return Ok(Found {
                    distance: None,
                    stop: Some(stop),
                });
            }
            let axis = self.cells[i].turns;
            stack.extend(self.halve(i, axis).into_iter().flatten());
        }
        Ok(Found {
            distance: Some(stop.map_or(d, |stop| CLOSE * stop.radius)),
            stop,
        })
    }

    /// Proves the skin clear to a distance, or to the largest that a place
    /// found on the way allows. What is proved for one distance holds for
    /// every smaller one and is kept.
    pub fn search(&mut self, d: f64, first: bool, dec: &mut Decider) -> Result<Found, Refusal> {
        let (mut distance, mut stop) = (d, None);
        match self.prove(&mut distance, &mut stop, first, dec) {
            Ok(()) => Ok(Found {
                distance: Some(distance),
                stop,
            }),
            // A place that stops the skin does so however little work is left.
            Err(refusal)
                if matches!(
                    refusal.code,
                    "numbers.operation-budget"
                        | "numbers.budget-exhausted"
                        | "numbers.deadline"
                        | NO_WALL
                ) && stop.is_some_and(|stop| {
                    stop.why != WallStop::Unsure || refusal.code == NO_WALL
                }) =>
            {
                Ok(Found {
                    distance: None,
                    stop,
                })
            }
            Err(refusal) => Err(refusal),
        }
    }

    fn prove(
        &mut self,
        distance: &mut f64,
        stop: &mut Option<Stop>,
        first_stop: bool,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let asked = *distance;
        let mut worst = None;
        let lower = |worst: &mut Option<Stop>, distance: &mut f64, stop: &mut Option<Stop>| {
            if let Some(place) = worst.take() {
                *distance = CLOSE * place.radius;
                *stop = Some(place);
            }
        };
        for i in 0..self.cells.len() {
            self.witness(i, i, *distance, &mut worst);
            lower(&mut worst, distance, stop);
        }
        // Every cell has been looked at once, so the bound is close to the tightest.
        if first_stop && stop.is_some() {
            return Ok(());
        }
        let (mut most, mut rounds) = (CELLS, ROUNDS);
        loop {
            let left: Vec<usize> = (0..self.cells.len())
                .filter(|i| self.halves[*i].is_none() && !self.cells[*i].proved)
                .collect();
            let Some(first) = left.first() else {
                return Ok(());
            };
            if self.cells.len() > most || rounds == 0 {
                // Neither shown nor ruled out: a little less may be shown.
                let [a, b] = self.cells[*first].bounds;
                *distance *= 0.95;
                stop.get_or_insert(Stop {
                    radius: asked,
                    faces: [self.cells[*first].face; 2],
                    points: [mul(add(a, b), 0.5); 2],
                    why: WallStop::Unsure,
                });
                (most, rounds) = (self.cells.len() + CELLS / 4, ROUNDS / 4);
            }
            if stop.is_some() && *distance <= 100.0 * self.fit {
                // The place lets no wall through that is one.
                return Err(Refusal::new(NO_WALL, "no wall is thin enough"));
            }
            rounds -= 1;
            let beside = self.beside(dec)?;
            dec.charge_work(self.cells.len() as u64 / 4)?;
            let mut marks = Marks {
                of: vec![0; self.cells.len()],
                last: 0,
            };
            let mut cuts: BTreeMap<usize, [bool; 2]> = BTreeMap::new();
            for i in left {
                let verdict = self.judge(i, *distance, &beside, &mut marks, &mut worst, dec)?;
                match verdict {
                    Verdict::Proved => self.cells[i].proved = true,
                    Verdict::Split(rows) => {
                        for (j, axis) in rows {
                            cuts.entry(j).or_default()[axis] = true;
                        }
                    }
                }
                lower(&mut worst, distance, stop);
                if first_stop && stop.is_some() {
                    return Ok(());
                }
            }
            dec.charge_work(64 * cuts.len() as u64)?;
            for (i, axes) in cuts {
                match axes {
                    [true, true] => {
                        for half in self.halve(i, 0).into_iter().flatten() {
                            self.halve(half, 1);
                        }
                    }
                    [first, _] => {
                        self.halve(i, usize::from(!first));
                    }
                }
            }
        }
    }
}

pub(super) fn middle(part: [[f64; 2]; 2]) -> Uv {
    part.map(|[a, b]| 0.5 * (a + b))
}

#[cfg(test)]
mod tests {
    use super::super::net::Net;
    use super::*;

    /// An eighth of a ball stretched along its axes, with a pole on the last.
    fn eighth(axes: V) -> Bezier {
        let arc = [
            ([1.0, 0.0], 1.0),
            ([1.0, 1.0], 0.5f64.sqrt()),
            ([0.0, 1.0], 1.0),
        ];
        let net = |f: &dyn Fn([f64; 2], [f64; 2]) -> f64| Net {
            deg: [2; 2],
            c: arc
                .iter()
                .flat_map(|(p, v)| arc.iter().map(move |(q, w)| f(*p, *q) * v * w))
                .collect(),
        };
        Bezier {
            x: [
                net(&|p, q| axes[0] * p[0] * q[0]),
                net(&|p, q| axes[1] * p[1] * q[0]),
                net(&|_, q| axes[2] * q[1]),
            ],
            w: net(&|_, _| 1.0),
        }
    }

    /// The bound of a cell at a pole is no less than the curvatures around it
    /// and near them.
    #[test]
    fn a_pole_has_its_curvature() {
        for (axes, most) in [([8.0; 3], 0.125), ([9.0, 6.0, 4.0], 4.0 / 36.0)] {
            let near = eighth(axes).part(1, [0.95, 1.0]);
            for k in 0..8 {
                let low = f64::from(k) / 8.0;
                let cell = near.part(0, [low, low + 0.125]);
                assert_eq!(cell.poles().len(), 1);
                let bound = read(&cell, &cell.poles(), -1.0)
                    .expect("a cell with a normal")
                    .curved;
                let part = |i: u32, j: u32| {
                    let range = |k: u32| [f64::from(k) / 4.0, f64::from(k + 1) / 4.0];
                    let small = cell.part(0, range(i)).part(1, range(j));
                    read(&small, &[], -1.0)
                        .expect("a cell with a normal")
                        .middle
                };
                let around = (0..4).flat_map(|i| (0..3).map(move |j| (i, j)));
                let seen = around.map(|(i, j)| part(i, j)).fold(0.0, f64::max);
                assert!(seen <= bound && bound < 1.2 * most, "{seen} {bound} {most}");
            }
        }
    }
}
