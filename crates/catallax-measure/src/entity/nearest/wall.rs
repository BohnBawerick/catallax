//! Surfaces that part two solids near a place.
//!
//! A wall is a whole surface with a front and a back, and the height of a piece
//! over it is known as a range: a plane or a round surface by its distance in
//! closed form ([`Carrier::heights`]), and a span of a spline as a graph over its
//! own tangent plane ([`Sheet`]).

use super::carrier::{Carrier, Range};
use super::cell::{Cell, F3, Net, P3, cross, dot, fdot, fminus, length, point, size, unit, work};
use super::poly::Poly;
use catallax_numbers::Interval;
use std::cell::RefCell;

fn fcross(a: &F3, b: &F3) -> F3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
/// A vector over its length, a little short of one so that its length as an
/// exact vector is no more.
fn funit(a: &F3) -> Option<F3> {
    let long = fdot(a, a).sqrt();
    (long > 1e-150 && long.is_finite()).then(|| a.map(|x| x / long * (1.0 - 4.0 * f64::EPSILON)))
}

/// A span of a spline surface, which goes on beyond its sides by the same
/// polynomials.
///
/// Its heights are measured along one direction, square to it near the place
/// that is asked about. A piece is compared with it by two polynomials that name
/// a place of the span for every place of the piece. They may be any: what they
/// miss is measured. The difference is again a polynomial over positive weights,
/// so where the piece follows the span it cancels in the controls.
pub(super) struct Sheet {
    span: Net,
    rough: Rough,
    /// The direction of the front, and two square to it.
    up: F3,
    flat: [F3; 2],
    /// The piece compared last, since its height and its normals are asked in turn.
    last: RefCell<Option<(Vec<F3>, Option<Over>)>>,
}

/// A span in plain numbers, for the places that polynomials are to name.
struct Rough {
    count: [usize; 2],
    controls: Vec<[f64; 4]>,
}

/// More controls along one parameter than any span here has.
const MOST: usize = 32;

/// The Bernstein polynomials of some controls at a parameter, and their
/// derivatives.
fn basis(count: usize, t: f64) -> [[f64; MOST]; 2] {
    let (mut value, mut slope) = ([0.0; MOST], [0.0; MOST]);
    value[0] = 1.0;
    let s = 1.0 - t;
    for n in 1..count {
        if n + 1 == count {
            for (i, slope) in slope.iter_mut().enumerate().take(count) {
                let below = if i > 0 { value[i - 1] } else { 0.0 };
                let above = if i < n { value[i] } else { 0.0 };
                *slope = n as f64 * (below - above);
            }
        }
        for i in (0..=n).rev() {
            let below = if i > 0 { value[i - 1] } else { 0.0 };
            let own = if i < n { value[i] } else { 0.0 };
            value[i] = own * s + below * t;
        }
    }
    [value, slope]
}

impl Rough {
    fn new(net: &Net) -> Option<Self> {
        if net.count.iter().any(|n| *n > MOST) {
            return None;
        }
        let [x, y, z, w] = net.polys();
        let terms = x.terms().iter().zip(y.terms());
        let terms = terms.zip(z.terms().iter().zip(w.terms()));
        Some(Self {
            count: net.count,
            controls: terms
                .map(|((x, y), (z, w))| [x.mid(), y.mid(), z.mid(), w.mid()])
                .collect(),
        })
    }

    /// The place at some parameters, and its ways along both.
    fn at(&self, [s, t]: [f64; 2]) -> [F3; 3] {
        let [n, m] = self.count;
        let ([u, du], [v, dv]) = (basis(n, s), basis(m, t));
        let mut sums = [[0.0_f64; 4]; 3];
        for i in 0..n {
            for j in 0..m {
                let c = &self.controls[i * m + j];
                let shares = [u[i] * v[j], du[i] * v[j], u[i] * dv[j]];
                for (sum, share) in sums.iter_mut().zip(shares) {
                    for (x, c) in sum.iter_mut().zip(c) {
                        *x += share * c;
                    }
                }
            }
        }
        let [place, a, b] = sums;
        let w = place[3];
        let p: F3 = [place[0] / w, place[1] / w, place[2] / w];
        let way = |d: &[f64; 4]| [0, 1, 2].map(|k| (d[k] - p[k] * d[3]) / w);
        [p, way(&a), way(&b)]
    }
}

/// Part of a sheet's span.
struct Part {
    /// Its normals, each over its part along the sheet's direction.
    normal: P3,
    /// How far each of its parameters moves for a step of one.
    spread: [f64; 2],
}

/// What is known of a piece over a sheet.
#[derive(Clone, Copy)]
struct Over {
    range: Range,
    /// How much of the range is there only because the named places are beside
    /// the right ones.
    slip: f64,
    /// The sheet's normals below the piece, each over its part along the
    /// sheet's direction.
    normal: P3,
}

impl Sheet {
    /// The wall at the place of a span next to another place. The front is where
    /// the cross product of the span's two ways points, or behind it.
    fn new(span: &Net, near: &F3, sign: f64) -> Option<Self> {
        let rough = Rough::new(span)?;
        let grid = [0.0, 0.25, 0.5, 0.75, 1.0];
        let far = |t: &[f64; 2]| {
            let way = fminus(&rough.at(*t)[0], near);
            fdot(&way, &way)
        };
        let mut at = grid
            .iter()
            .flat_map(|&s| grid.map(|t| [s, t]))
            .min_by(|a, b| far(a).total_cmp(&far(b)))?;
        // Steps to the nearest place, for a direction that suits the piece.
        for _ in 0..8 {
            let [p, a, b] = rough.at(at);
            let way = fminus(near, &p);
            let step = least_squares(&a, &b, &way)?;
            at = [0, 1].map(|k| (at[k] + step[k]).clamp(0.0, 1.0));
        }
        let [_, a, b] = rough.at(at);
        let up = funit(&fcross(&a, &b).map(|x| x * sign))?;
        let first = funit(&a)?;
        Some(Self {
            span: span.clone(),
            rough,
            up,
            flat: [first, funit(&fcross(&up, &first))?],
            last: RefCell::new(None),
        })
    }

    /// The parameters of the span's place over or under another place.
    fn below(&self, p: &F3, from: [f64; 2]) -> Option<[f64; 2]> {
        let mut at = from;
        let mut last = f64::INFINITY;
        for _ in 0..24 {
            let [place, a, b] = self.rough.at(at);
            let off = fminus(p, &place);
            let [x, y] = self.flat.each_ref().map(|axis| fdot(axis, &off));
            let [ax, ay] = self.flat.each_ref().map(|axis| fdot(axis, &a));
            let [bx, by] = self.flat.each_ref().map(|axis| fdot(axis, &b));
            let det = ax * by - ay * bx;
            let step = [(x * by - y * bx) / det, (ax * y - ay * x) / det];
            let long = step[0].abs().max(step[1].abs());
            if !long.is_finite() {
                return None;
            }
            // Rounding is all that is left once the steps stop shrinking.
            if long < 1e-9 && long >= last / 2.0 {
                return Some(at);
            }
            last = long;
            let share = (0.5 / long).min(1.0);
            at = [0, 1].map(|k| at[k] + step[k] * share);
            if at.iter().any(|t| !(-2.0..=3.0).contains(t)) {
                return None;
            }
            // What a step this short leaves is measured with the rest.
            if long < 1e-12 {
                return Some(at);
            }
        }
        (last < 1e-9).then_some(at)
    }

    /// Polynomials of a degree in each parameter that name a place of the span
    /// under every place of a piece, exact at evenly spaced places of it.
    fn follow(&self, net: &Net, degree: usize) -> Option<[Poly; 2]> {
        let count = net.count.map(|n| if n > 1 { degree + 1 } else { 1 });
        let mut values = Vec::with_capacity(count[0] * count[1]);
        let mut from = [0.5; 2];
        for i in 0..count[0] {
            for j in 0..count[1] {
                let share = |i: usize, n: usize| i as f64 / (n.max(2) - 1) as f64;
                let p = net.near([share(i, count[0]), share(j, count[1])]);
                from = self.below(&p, from)?;
                values.push(from);
            }
        }
        let polys = [0, 1].map(|k| {
            let mut rows: Vec<Vec<f64>> = (0..count[0])
                .map(|i| (0..count[1]).map(|j| values[i * count[1] + j][k]).collect())
                .collect();
            // Values at the ends and the middle give the middle control.
            let settle = |row: &mut [f64]| {
                if let [a, m, b] = row {
                    *m = 2.0 * *m - (*a + *b) / 2.0;
                }
            };
            for row in &mut rows {
                settle(row);
            }
            for j in 0..count[1] {
                let mut column: Vec<f64> = rows.iter().map(|row| row[j]).collect();
                settle(&mut column);
                for (row, x) in rows.iter_mut().zip(column) {
                    row[j] = x;
                }
            }
            plainest(rows)
        });
        Some(polys)
    }

    /// The span's place that two polynomials name, as four polynomials.
    fn named(&self, [s, t]: &[Poly; 2]) -> [Poly; 4] {
        let one = Poly::constant(point(1.0));
        let (less_s, less_t) = (one.minus(s), one.minus(t));
        let [n, m] = self.span.count;
        self.span.polys().map(|controls| {
            let controls = controls.terms();
            let cut = |mut row: Vec<Poly>, less: &Poly, more: &Poly| {
                for count in (1..row.len()).rev() {
                    for i in 0..count {
                        row[i] = row[i].times(less).plus(&row[i + 1].times(more));
                    }
                }
                row.swap_remove(0)
            };
            let column = (0..n)
                .map(|i| {
                    let row = &controls[i * m..(i + 1) * m];
                    let row = row.iter().map(|x| Poly::constant(*x)).collect();
                    cut(row, &less_t, t)
                })
                .collect();
            cut(column, &less_s, s)
        })
    }

    fn over(&self, cell: &Cell) -> Option<Over> {
        if let Some((places, over)) = &*self.last.borrow()
            && places.as_slice() == cell.mid()
        {
            return *over;
        }
        let over = self.compared(cell.net()?);
        *self.last.borrow_mut() = Some((cell.mid().to_vec(), over));
        over
    }

    fn compared(&self, net: &Net) -> Option<Over> {
        const LITTLE: f64 = 1e-9;
        work(8 * self.rough.controls.len() * net.count[0].max(net.count[1]));
        let first = self.over_by(net, 1)?;
        let bent = net.count.iter().any(|n| *n > 2);
        if !bent || first.slip <= LITTLE {
            return Some(first);
        }
        // Places named by squares follow a bent piece more closely.
        let Some(second) = self.over_by(net, 2) else {
            return Some(first);
        };
        let [a, b] = [first.range, second.range];
        Some(Over {
            range: [a[0].max(b[0]), a[1].min(b[1])],
            slip: first.slip.min(second.slip),
            normal: second.normal,
        })
    }

    fn over_by(&self, net: &Net, degree: usize) -> Option<Over> {
        let names = self.follow(net, degree)?;
        let (own, under) = (net.polys(), self.named(&names));
        let below = own[3].times(&under[3]);
        let apart: [Poly; 3] =
            std::array::from_fn(|k| own[k].times(&under[3]).minus(&under[k].times(&own[3])));
        let along = |way: &F3| -> Option<Interval> {
            (0..3)
                .map(|k| apart[k].by(point(way[k])))
                .reduce(|a, b| a.plus(&b))?
                .over(&below)
        };
        let up = along(&self.up)?;
        let [x, y] = [along(&self.flat[0])?, along(&self.flat[1])?];
        // How far the named place is beside the right one.
        let beside = super::cell::root(x.square() + y.square()).hi();
        // The part of the span that holds the right places: the named ones and
        // some room round them.
        let places = names.each_ref().map(Poly::range);
        let step = self.rough.at(places.map(|p| p.mid()))[1..]
            .iter()
            .fold(f64::INFINITY, |m, way| m.min(fdot(way, way).sqrt()));
        let room = 1e-3 + 4.0 * beside / step;
        let ranges = places.map(|p| [p.lo() - room, p.hi() + room]);
        let part = self.span.over(ranges)?;
        let Part { normal, spread } = self.part(&part)?;
        for ([from, to], spread) in ranges.iter().zip(spread) {
            if (point(beside) * point(spread) * (point(*to) - point(*from))).hi() > room {
                return None;
            }
        }
        let lean = super::cell::root(
            dot(&self.flat[0].map(point), &normal).square()
                + dot(&self.flat[1].map(point), &normal).square(),
        )
        .hi();
        if !lean.is_finite() || lean > 1.0 {
            return None;
        }
        let slip = (point(beside) * point(lean)).hi();
        let range = [(up - point(slip)).lo(), (up + point(slip)).hi()];
        Some(Over {
            range,
            slip,
            normal,
        })
    }

    /// The normals of part of the span, and how far its parameters move with
    /// places seen along the sheet's direction. Nothing where the part may turn
    /// back over itself: a part whose ways keep apart in this sense covers every
    /// place once (D. Gale and H. Nikaido, "The Jacobian matrix and global
    /// univalence of mappings", Mathematische Annalen 159, 1965).
    fn part(&self, part: &Net) -> Option<Part> {
        let weights = part.weights();
        let weight = weights[1..].iter().fold(weights[0], |all, w| all.hull(w));
        let cell = Cell::Net(part.clone());
        let slopes = cell.slopes();
        let [a, b] = slopes.as_slice() else {
            return None;
        };
        // A slope is the derivative times the weight over the degree.
        let whole = |v: &P3, axis: usize| {
            let degree = (part.count[axis] - 1) as f64;
            v.map(|x| x * point(degree) / weight)
        };
        let (a, b) = (whole(a, 0), whole(b, 1));
        let flat = self.flat.map(|axis| axis.map(point));
        let seen = |v: &P3| [dot(&flat[0], v), dot(&flat[1], v)];
        let (p, q) = (seen(&a), seen(&b));
        let mid = [p[0].mid(), q[0].mid(), p[1].mid(), q[1].mid()];
        let det = mid[0] * mid[3] - mid[1] * mid[2];
        let inverse = [mid[3] / det, -mid[1] / det, -mid[2] / det, mid[0] / det];
        if inverse.iter().any(|x| !x.is_finite()) {
            return None;
        }
        let inverse = inverse.map(point);
        let turned = |v: [Interval; 2]| {
            [
                inverse[0] * v[0] + inverse[1] * v[1],
                inverse[2] * v[0] + inverse[3] * v[1],
            ]
        };
        let (p, q) = (turned(p), turned(q));
        let minor = p[0] * q[1] - q[0] * p[1];
        if !(p[0].lo() > 0.0 && q[1].lo() > 0.0 && minor.lo() > 0.0) {
            return None;
        }
        let back = |x: Interval, y: Interval| {
            let first = x * inverse[0] + y * inverse[2];
            let second = x * inverse[1] + y * inverse[3];
            ((size(first) + size(second)) / minor).hi()
        };
        let spread = [back(q[1], -q[0]), back(-p[1], p[0])];
        let normal = cross(&a, &b);
        let rise = dot(&normal, &self.up.map(point));
        if rise.contains_zero() || !rise.is_finite() {
            return None;
        }
        Some(Part {
            normal: normal.map(|x| x / rise),
            spread,
        })
    }

    fn near(&self, p: &F3) -> f64 {
        self.below(p, [0.5; 2]).map_or(f64::NAN, |at| {
            fdot(&fminus(p, &self.rough.at(at)[0]), &self.up)
        })
    }
}

/// Two controls in a row that agree but for rounding are one.
fn plainest(rows: Vec<Vec<f64>>) -> Poly {
    let same = |a: f64, b: f64| (a - b).abs() <= 1e-11;
    let mut rows = rows;
    if rows.iter().all(|row| row.iter().all(|x| same(*x, row[0]))) {
        for row in &mut rows {
            *row = vec![row.iter().sum::<f64>() / row.len() as f64];
        }
    }
    if rows
        .iter()
        .all(|row| row.iter().zip(&rows[0]).all(|(a, b)| same(*a, *b)))
    {
        let n = rows.len() as f64;
        let row = (0..rows[0].len())
            .map(|j| rows.iter().map(|row| row[j]).sum::<f64>() / n)
            .collect();
        rows = vec![row];
    }
    let count = [rows.len(), rows[0].len()];
    Poly::new(count, rows.into_iter().flatten().map(point).collect())
}

/// The multiples of two vectors whose sum is nearest a third.
fn least_squares(a: &F3, b: &F3, to: &F3) -> Option<[f64; 2]> {
    let (aa, ab, bb) = (fdot(a, a), fdot(a, b), fdot(b, b));
    let (x, y) = (fdot(a, to), fdot(b, to));
    let det = aa * bb - ab * ab;
    (det > 0.0).then(|| [(x * bb - y * ab) / det, (y * aa - x * ab) / det])
}

pub(super) enum Kind {
    Round(Box<Carrier>),
    Sheet(Box<Sheet>),
}

pub(super) struct Wall {
    pub(super) kind: Kind,
    /// One where the front is away from the axis, the centre or the back of the
    /// plane, and minus one where it is the other way.
    front: f64,
}

/// How a wall's height changes near a piece: a direction that raises it by one
/// for a step of one, and bounds of the change for a step in any direction.
pub(super) struct Rise {
    pub(super) way: P3,
    pub(super) change: P3,
}

impl Wall {
    pub(super) fn round(carrier: Carrier, front: f64) -> Self {
        Self {
            kind: Kind::Round(Box::new(carrier)),
            front,
        }
    }
    pub(super) fn sheet(span: &Net, near: &F3, front: f64) -> Option<Self> {
        Some(Self {
            kind: Kind::Sheet(Box::new(Sheet::new(span, near, front)?)),
            front,
        })
    }

    /// Bounds of a piece's heights in front of the wall.
    pub(super) fn heights(&self, cell: &Cell) -> Range {
        let held = match &self.kind {
            Kind::Round(carrier) => {
                let [lo, hi] = carrier.heights(cell);
                if self.front > 0.0 {
                    [lo, hi]
                } else {
                    [-hi, -lo]
                }
            }
            Kind::Sheet(sheet) => sheet
                .over(cell)
                .map_or([f64::NEG_INFINITY, f64::INFINITY], |over| over.range),
        };
        if held.iter().any(|x| x.is_nan()) {
            [f64::NEG_INFINITY, f64::INFINITY]
        } else {
            held
        }
    }

    /// The height of a place in plain numbers, or not a number.
    pub(super) fn near(&self, p: &F3) -> f64 {
        match &self.kind {
            Kind::Round(carrier) => self.front * carrier.near(p),
            Kind::Sheet(sheet) => sheet.near(p),
        }
    }

    /// Whether the wall is a span of a spline, which takes longest to measure.
    pub(super) fn is_spline(&self) -> bool {
        matches!(self.kind, Kind::Sheet(_))
    }

    /// Whether the front is flat or hollow, so that it holds every straight way
    /// between two of its places.
    pub(super) fn is_hollow(&self) -> bool {
        match &self.kind {
            Kind::Round(carrier) => carrier.is_plane() || self.front < 0.0 && !carrier.is_ring(),
            Kind::Sheet(_) => false,
        }
    }

    /// The wall's place under another place, and the way to its front there.
    pub(super) fn foot(&self, p: &F3) -> Option<(F3, F3)> {
        match &self.kind {
            Kind::Round(carrier) => {
                let spot = Cell::Net(Net::single(p.map(point)));
                let way = carrier.normals(&carrier.cover(&spot));
                let way = funit(&way.map(|x| x.mid() * self.front))?;
                let high = self.near(p);
                Some((std::array::from_fn(|k| p[k] - way[k] * high), way))
            }
            Kind::Sheet(sheet) => {
                let at = sheet.below(p, [0.5; 2])?;
                let within = at.iter().all(|t| (0.0..=1.0).contains(t));
                within.then(|| (sheet.span.near(at), sheet.up))
            }
        }
    }

    /// Nothing where the wall has no normal near the piece, or bends too much
    /// for the steps that are taken.
    pub(super) fn rise(&self, cell: &Cell, step: f64) -> Option<Rise> {
        match &self.kind {
            Kind::Round(carrier) => {
                if carrier.bend(cell) < 1000.0 * step {
                    return None;
                }
                let normal = carrier.normals(&carrier.cover(cell));
                let normal = normal.map(|x| x * point(self.front));
                if let Some(way) = unit(&normal) {
                    return Some(Rise { way, change: way });
                }
                // Beside so much of a round wall no way is its own. What a step
                // along another wall changes is known all the same.
                let way = unit(&normal.map(|x| point(x.mid())));
                Some(Rise {
                    way: way.unwrap_or([0.0, 0.0, 1.0].map(point)),
                    change: normal,
                })
            }
            Kind::Sheet(sheet) => {
                let over = sheet.over(cell)?;
                Some(Rise {
                    way: sheet.up.map(point),
                    change: over.normal,
                })
            }
        }
    }

    /// The ways to the front over and under a piece, each of a length near one.
    pub(super) fn normal(&self, cell: &Cell) -> Option<P3> {
        match &self.kind {
            Kind::Round(carrier) => {
                let normal = carrier.normals(&carrier.cover(cell));
                Some(normal.map(|x| x * point(self.front)))
            }
            Kind::Sheet(sheet) => Some(sheet.over(cell)?.normal),
        }
    }

    /// Whether the height has no greatest or least value inside a piece of a
    /// face, because it changes all along one of the piece's ways.
    pub(super) fn leans(&self, cell: &Cell) -> bool {
        if cell.is_sharp() {
            return false;
        }
        self.normal(cell).is_some_and(|normal| {
            cell.slopes()
                .iter()
                .any(|slope| !dot(&normal, slope).contains_zero())
        })
    }
}

/// The length of a step that takes a piece in front of several walls at once. Each
/// comes with how far the piece may be behind it, less than zero in front.
///
/// Walls that the piece is in front of count as well: where two walls nearly face
/// each other, a step to the front of one leads behind the other. The step mixes
/// the ways of the walls that hold it back, and is checked against all.
pub(super) fn climb(needs: &[(Rise, f64)]) -> Option<f64> {
    let most = (0..needs.len()).max_by(|&i, &j| needs[i].1.total_cmp(&needs[j].1))?;
    if needs[most].1 <= 0.0 {
        return Some(0.0);
    }
    if needs.len() == 1 {
        return Some(needs[most].1);
    }
    // Every wall is passed by a little room. A surface that bends within the piece
    // needs more of it.
    [1e-3, 0.03, 0.3, 3.0, 30.0, 300.0, 3000.0]
        .iter()
        .find_map(|room| mixed(needs, most, room * needs[most].1))
}

fn mixed(needs: &[(Rise, f64)], most: usize, room: f64) -> Option<f64> {
    let gain = |i: usize, j: usize| dot(&needs[i].0.change, &needs[j].0.way);
    let mut used = vec![most];
    for _ in 0..3 * needs.len() + 3 {
        let mut rows: Vec<Vec<f64>> = used
            .iter()
            .map(|&i| {
                let row = used.iter().map(|&j| gain(i, j).mid());
                row.chain([needs[i].1 + room]).collect()
            })
            .collect();
        let shares = super::cell::solve(&mut rows)?;
        let least = (0..used.len()).min_by(|&a, &b| shares[a].total_cmp(&shares[b]))?;
        if shares[least] < 0.0 {
            used.remove(least);
            if used.is_empty() {
                return None;
            }
            continue;
        }
        let got: Vec<Interval> = (0..needs.len())
            .map(|i| {
                used.iter()
                    .zip(&shares)
                    .fold(point(0.0), |sum, (j, share)| {
                        sum + gain(i, *j) * point(*share)
                    })
            })
            .collect();
        let short = |i: &usize| needs[*i].1 - got[*i].lo();
        let worst = (0..needs.len()).max_by(|a, b| short(a).total_cmp(&short(b)))?;
        if short(&worst) <= 0.0 {
            let step = used
                .iter()
                .zip(&shares)
                .fold([point(0.0); 3], |sum, (j, share)| {
                    std::array::from_fn(|k| sum[k] + needs[*j].0.way[k] * point(*share))
                });
            let long = length(&step).hi();
            return long.is_finite().then_some(long);
        }
        if used.contains(&worst) || !short(&worst).is_finite() {
            return None;
        }
        used.push(worst);
    }
    None
}

/// A plane through a place, with its front along a direction.
pub(super) fn plane(at: &F3, up: &F3) -> Option<Wall> {
    let up = unit(&up.map(point))?;
    let frame = super::carrier::Frame::about(at.map(point), up)?;
    Some(Wall::round(
        Carrier {
            frame,
            shape: super::carrier::Shape::Plane,
        },
        1.0,
    ))
}

#[cfg(test)]
mod tests {
    use super::super::carrier::{Frame, Shape};
    use super::super::cell::weighted;
    use super::*;

    /// Numbers that look random and are the same every time.
    fn numbers(mut state: u64) -> impl FnMut(f64, f64) -> f64 {
        move |lo, hi| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            lo + (hi - lo) * (state >> 33) as f64 / (1_u64 << 31) as f64
        }
    }

    /// A patch over about one square with some bumps and uneven weights.
    fn patch(next: &mut impl FnMut(f64, f64) -> f64, count: [usize; 2], bump: f64) -> Net {
        let mut controls = Vec::new();
        for i in 0..count[0] {
            for j in 0..count[1] {
                let share = |i: usize, n: usize| i as f64 / (n - 1).max(1) as f64;
                let p = [
                    share(i, count[0]) + next(-0.1, 0.1),
                    share(j, count[1]) + next(-0.1, 0.1),
                    next(-bump, bump),
                ];
                controls.push(weighted(&p.map(point), point(next(0.8, 1.2))));
            }
        }
        Net::new(controls, count).unwrap()
    }

    fn moved(net: &Net, by: F3) -> Net {
        let controls = net
            .hull()
            .iter()
            .zip(net.weights())
            .map(|(p, w)| weighted(&std::array::from_fn(|k| p[k] + point(by[k])), w))
            .collect();
        Net::new(controls, net.count).unwrap()
    }

    fn places(net: &Net) -> Vec<F3> {
        let steps = [0.0, 0.2, 0.45, 0.7, 1.0];
        steps
            .iter()
            .flat_map(|&s| steps.map(|t| net.near([s, t])))
            .collect()
    }

    /// Every place measured alone is within the bounds of its piece, and a piece
    /// of the wall itself, moved by next to nothing, is known as closely as that.
    #[test]
    fn heights_hold_every_place_of_a_piece() {
        let mut next = numbers(20_261_228);
        let (mut known, mut lost) = (0, 0);
        for case in 0..400 {
            let count = [2 + case % 3, 2 + case / 3 % 3];
            let span = patch(&mut next, count, 0.15);
            let wall = Wall::sheet(&span, &span.near([0.5; 2]), 1.0).unwrap();
            let part = {
                let mut range = || {
                    let from = next(-0.2, 0.8);
                    [from, from + next(0.05, 0.4)]
                };
                span.over([range(), range()]).unwrap()
            };
            let off = [next(-1e-6, 1e-6), next(-1e-6, 1e-6), next(-1e-6, 1e-6)];
            let near = moved(&part, off);
            let tilt = patch(&mut next, [2, 3], 0.3);
            let away = moved(&tilt, [next(-0.3, 0.3), next(-0.3, 0.3), next(-0.5, 0.5)]);
            for (net, close) in [(&near, true), (&away, false)] {
                let [lo, hi] = wall.heights(&Cell::Net(net.clone()));
                if hi.is_infinite() {
                    lost += usize::from(close);
                    continue;
                }
                known += 1;
                for p in places(net) {
                    let height = wall.near(&p);
                    assert!(
                        height.is_nan() || lo - 1e-13 <= height && height <= hi + 1e-13,
                        "{case}: {height} is not in [{lo}, {hi}]"
                    );
                }
                assert!(!close || hi - lo < 1e-5, "{case}: [{lo}, {hi}] is wide");
            }
        }
        assert!(known > 300 && lost < 100, "{known} measured, {lost} lost");
    }

    /// The same for the surfaces with a distance in closed form. A piece that
    /// nearly lies on one is known as closely as it lies there.
    #[test]
    fn round_heights_hold_every_place_of_a_piece() {
        let mut next = numbers(7);
        for case in 0..300 {
            let radius = next(0.5, 3.0);
            let slope = next(0.2, 1.5);
            let shape = match case % 5 {
                0 => Shape::Plane,
                1 => Shape::Cylinder(point(radius)),
                2 => Shape::Cone(
                    point(slope),
                    super::super::cell::root(point(1.0) + point(slope).square()),
                ),
                3 => Shape::Sphere(point(radius)),
                _ => Shape::Torus(point(radius + 2.0), point(radius)),
            };
            let up = unit(&[next(-1.0, 1.0), next(-1.0, 1.0), next(0.2, 1.0)].map(point)).unwrap();
            let at = [next(-1.0, 1.0), next(-1.0, 1.0), next(-1.0, 1.0)].map(point);
            let carrier = Carrier {
                frame: Frame::about(at, up).unwrap(),
                shape,
            };
            let front = if case % 2 == 0 { 1.0 } else { -1.0 };
            let wall = Wall::round(carrier, front);
            let net = moved(
                &patch(&mut next, [3, 3], 0.4),
                [next(-3.0, 3.0), next(-3.0, 3.0), next(-3.0, 3.0)],
            );
            let [lo, hi] = wall.heights(&Cell::Net(net.clone()));
            for p in places(&net) {
                let height = wall.near(&p);
                assert!(
                    lo - 1e-12 <= height && height <= hi + 1e-12,
                    "{case}: {height} is not in [{lo}, {hi}]"
                );
            }
        }
    }

    /// A step out of a groove is as long as the way to its edge, on whichever side
    /// of the middle it starts.
    #[test]
    fn a_step_passes_no_wall_on_the_way() {
        let half = 0.09_f64;
        let rise = |side: f64| {
            let way = [0.0, side * half.cos(), half.sin()].map(point);
            Rise { way, change: way }
        };
        for (y, z) in [
            (0.0, -1.0),
            (0.05, -1.0),
            (-0.08, -1.0),
            (0.5, -1.0),
            (0.0, 1.0),
        ] {
            // How far a place is behind each side of a groove whose edge is here.
            let behind = |side: f64| -(side * y * half.cos() + z * half.sin());
            let step = climb(&[(rise(1.0), behind(1.0)), (rise(-1.0), behind(-1.0))]).unwrap();
            let far = if z > 0.0 { 0.0 } else { y.hypot(z) };
            assert!(step >= far * (1.0 - 1e-9), "{y}, {z}: {step} for {far}");
            assert!(step <= far * 1.05 + 1e-9, "{y}, {z}: {step} for {far}");
        }
    }
}
