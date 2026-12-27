//! A spline surface in binary64 as a grid of Bezier pieces, with its normal
//! and the point of it nearest to a given one.

use std::borrow::Cow;

use super::net::{Bezier, Net, Pole, V, add, cross, dot, mul, norm, sub, unit, vector};
use super::{SkinCurve, SkinSurface, malformed};
use catallax_numbers::Refusal;

pub(super) type Uv = [f64; 2];

/// The place and the size of a knot inside the domain.
#[derive(Clone, Copy, Debug)]
pub(super) struct Break {
    pub at: f64,
    pub count: usize,
}

/// The value at `args` of the polar form of one span of a spline: with the
/// span's ends as arguments it gives the span's Bezier points. Equal
/// controls give exactly their own value.
fn polar(degree: usize, knots: &[f64], span: usize, controls: &mut [f64], args: &[f64]) -> f64 {
    for round in 1..=degree {
        for i in (round..=degree).rev() {
            let low = knots[span + i - degree];
            let high = knots[span + 1 + i - round];
            let share = (args[round - 1] - low) / (high - low);
            controls[i] = controls[i - 1] + share * (controls[i] - controls[i - 1]);
        }
    }
    controls[degree]
}

/// The breaks of a knot row over its domain, both ends included, and the
/// index of the span that starts at each break but the last.
pub(super) fn breaks(
    degree: usize,
    knots: &[f64],
    count: usize,
) -> Result<(Vec<Break>, Vec<usize>), Refusal> {
    if degree == 0
        || count <= degree
        || knots.len() != count + degree + 1
        || knots.iter().any(|k| !k.is_finite())
        || knots.windows(2).any(|k| k[0] > k[1])
        || knots[degree] >= knots[count]
    {
        return Err(malformed("a spline's knots do not fit its controls"));
    }
    let mut rows: Vec<Break> = Vec::new();
    let mut spans = Vec::new();
    for i in degree..=count {
        match rows.last_mut() {
            Some(last) if knots[i] <= last.at => last.count += 1,
            _ => rows.push(Break {
                at: knots[i],
                count: 1,
            }),
        }
        if i < count && knots[i] < knots[i + 1] {
            spans.push(i);
        }
    }
    Ok((rows, spans))
}

/// A curve as Bezier rows of homogeneous points.
#[derive(Clone, Debug)]
pub(super) struct Rail {
    pub degree: usize,
    pub breaks: Vec<Break>,
    pieces: Vec<Vec<[f64; 4]>>,
}

fn find(breaks: &[Break], t: f64) -> usize {
    breaks[1..breaks.len() - 1].partition_point(|b| b.at <= t)
}

impl Rail {
    pub fn new(curve: &SkinCurve) -> Result<Self, Refusal> {
        let count = curve.controls.len();
        let (rows, spans) = breaks(curve.degree, &curve.knots, count)?;
        let weight = |i: usize| curve.weights.as_ref().map_or(1.0, |w| w[i]);
        if curve.weights.as_ref().is_some_and(|w| w.len() != count) {
            return Err(malformed("a curve's weights do not fit its controls"));
        }
        if !curve.controls.iter().flatten().all(|x| x.is_finite())
            || !(0..count).all(|i| weight(i).is_finite() && weight(i) > 0.0)
        {
            return Err(malformed(
                "a curve has a control or a weight that is no good",
            ));
        }
        let degree = curve.degree;
        let mut pieces = Vec::new();
        for &span in &spans {
            let [a, b] = [curve.knots[span], curve.knots[span + 1]];
            let row = (0..=degree).map(|k| {
                let args: Vec<f64> = (0..degree).map(|i| if i < k { b } else { a }).collect();
                std::array::from_fn(|d| {
                    let mut local: Vec<f64> = (span - degree..=span)
                        .map(|i| match d {
                            3 => weight(i),
                            _ => curve.controls[i][d] * weight(i),
                        })
                        .collect();
                    polar(degree, &curve.knots, span, &mut local, &args)
                })
            });
            pieces.push(row.collect());
        }
        Ok(Self {
            degree,
            breaks: rows,
            pieces,
        })
    }
    pub fn at(&self, t: f64) -> V {
        let k = find(&self.breaks, t);
        let [a, b] = [self.breaks[k].at, self.breaks[k + 1].at];
        let s = (t - a) / (b - a);
        let mut row = self.pieces[k].clone();
        for round in 1..row.len() {
            for i in 0..row.len() - round {
                row[i] = std::array::from_fn(|d| row[i][d] + s * (row[i + 1][d] - row[i][d]));
            }
        }
        std::array::from_fn(|d| row[0][d] / row[0][3])
    }
}

#[derive(Clone, Debug)]
pub(super) struct Piece {
    pub net: Bezier,
    pub poles: Vec<Pole>,
}

#[derive(Clone, Debug)]
pub(super) struct Carrier {
    pub degree: [usize; 2],
    pub breaks: [Vec<Break>; 2],
    pub pieces: Vec<Piece>,
    seeds: Vec<(Uv, V)>,
    /// Whether the two sides across each parameter are one curve.
    pub closed: [bool; 2],
}

fn basis(degree: usize, t: f64) -> [Vec<f64>; 2] {
    let mut low = vec![1.0];
    let mut slopes = vec![0.0];
    for n in 1..=degree {
        let mut row = vec![0.0; n + 1];
        for (i, x) in low.iter().enumerate() {
            row[i] += (1.0 - t) * x;
            row[i + 1] += t * x;
        }
        if n == degree {
            slopes = (0..=n)
                .map(|i| {
                    let before = if i > 0 { low[i - 1] } else { 0.0 };
                    let after = if i < n { low[i] } else { 0.0 };
                    n as f64 * (before - after)
                })
                .collect();
        }
        low = row;
    }
    [low, slopes]
}

/// A point of a piece and its derivatives, in the piece's own square.
fn slopes(net: &Bezier, s: Uv) -> (V, [V; 2]) {
    let [p, q] = net.x[0].deg;
    let (bu, bv) = (basis(p, s[0]), basis(q, s[1]));
    let mut sums = [[0.0; 4]; 3];
    for i in 0..=p {
        for j in 0..=q {
            let k = i * (q + 1) + j;
            let factors = [
                bu[0][i] * bv[0][j],
                bu[1][i] * bv[0][j],
                bu[0][i] * bv[1][j],
            ];
            for (sum, factor) in sums.iter_mut().zip(factors) {
                for d in 0..3 {
                    sum[d] += factor * net.x[d].c[k];
                }
            }
        }
    }
    let w = &net.w;
    let (w, slope) = (w.at(s), [w.derivative(0).at(s), w.derivative(1).at(s)]);
    let at: V = std::array::from_fn(|d| sums[0][d] / w);
    let first =
        std::array::from_fn(|k| std::array::from_fn(|d| (sums[k + 1][d] - at[d] * slope[k]) / w));
    (at, first)
}

impl Piece {
    /// The unit normal at a point of the piece's own square.
    fn normal(&self, s: Uv) -> Option<V> {
        let way = |pole: &Pole| {
            let h = s[pole.axis];
            if pole.end == 0 { h } else { 1.0 - h }
        };
        let near = self.poles.iter().min_by(|a, b| way(a).total_cmp(&way(b)));
        let [a, b] = match near {
            // The derivative along the side goes to zero with the way from it,
            // and is divided by that.
            Some(pole) => {
                let (q, first) = slopes(&pole.rest, s);
                let sign = if pole.end == 0 { 1.0 } else { -1.0 };
                let mut out = first;
                out[pole.axis] = add(mul(q, sign), mul(first[pole.axis], way(pole)));
                out
            }
            None => slopes(&self.net, s).1,
        };
        let n = cross(a, b);
        if norm(n) > 1e-10 * norm(a) * norm(b) {
            unit(n)
        } else {
            None
        }
    }
}

/// How far apart the controls of a side may be that is meant as one point.
const POINT: f64 = 1e-7;

/// A surface whose sides that are one point but for the last digits of a file
/// are one point. Left as they are, those digits would be read as a border
/// that short, with a curvature to match.
fn pointed(surface: &SkinSurface) -> Cow<'_, SkinSurface> {
    let mut out = Cow::Borrowed(surface);
    let last = [surface.controls.len() - 1, surface.controls[0].len() - 1];
    for (axis, at) in [(0, 0), (0, last[0]), (1, 0), (1, last[1])] {
        let place = |k: usize| if axis == 0 { [at, k] } else { [k, at] };
        let count = last[1 - axis] + 1;
        let row: Vec<V> = (0..count)
            .map(|k| surface.controls[place(k)[0]][place(k)[1]])
            .collect();
        let point = middle(&row);
        let off = row.iter().map(|p| norm(sub(*p, point))).fold(0.0, f64::max);
        if off > 0.0 && off <= POINT {
            for k in 0..count {
                let [i, j] = place(k);
                out.to_mut().controls[i][j] = point;
            }
        }
    }
    out
}

impl Carrier {
    pub fn new(surface: &SkinSurface) -> Result<Self, Refusal> {
        let degree = surface.degrees;
        let count = [
            surface.controls.len(),
            surface.controls.first().map_or(0, Vec::len),
        ];
        let fits = |rows: usize, wide: &dyn Fn(usize) -> usize| {
            rows == count[0] && (0..rows).all(|i| wide(i) == count[1])
        };
        if !fits(surface.controls.len(), &|i| surface.controls[i].len())
            || surface
                .weights
                .as_ref()
                .is_some_and(|w| !fits(w.len(), &|i| w[i].len()))
        {
            return Err(malformed("a surface's controls are not a full grid"));
        }
        let numbers = surface.controls.iter().flatten().flatten();
        if !numbers.clone().all(|x| x.is_finite())
            || surface
                .weights
                .as_ref()
                .is_some_and(|w| w.iter().flatten().any(|w| !(w.is_finite() && *w > 0.0)))
        {
            return Err(malformed(
                "a surface has a control or a weight that is no good",
            ));
        }
        let (rows, spans) = breaks(degree[0], &surface.knots[0], count[0])?;
        let (columns, across) = breaks(degree[1], &surface.knots[1], count[1])?;
        let surface = &pointed(surface);
        let mut pieces = Vec::with_capacity(spans.len() * across.len());
        for &su in &spans {
            for &sv in &across {
                pieces.push(Self::piece(surface, [su, sv]));
            }
        }
        let mut out = Self {
            degree,
            breaks: [rows, columns],
            pieces,
            seeds: Vec::new(),
            closed: [false; 2],
        };
        for i in 0..spans.len() {
            for j in 0..across.len() {
                let part = out.span([i, j]);
                for a in 0..4 {
                    for b in 0..4 {
                        let uv = std::array::from_fn(|k| {
                            let s = [a, b][k] as f64 / 3.0;
                            part[k][0] + s * (part[k][1] - part[k][0])
                        });
                        out.seeds.push((uv, out.at(uv)));
                    }
                }
            }
        }
        let domain = out.domain();
        let size = out
            .seeds
            .iter()
            .fold(0.0f64, |m, (_, p)| m.max(norm(sub(*p, out.seeds[0].1))));
        out.closed = std::array::from_fn(|axis| {
            let side = |end: usize, k: usize| {
                let mut uv = [0.0; 2];
                uv[axis] = domain[axis][end];
                let [a, b] = domain[1 - axis];
                uv[1 - axis] = a + (b - a) * k as f64 / 12.0;
                out.at(uv)
            };
            (0..=12).all(|k| norm(sub(side(0, k), side(1, k))) <= 1e-7 * size)
                && (0..=12).any(|k| norm(sub(side(0, k), side(0, 0))) > 1e-6 * size)
        });
        Ok(out)
    }

    fn piece(surface: &SkinSurface, spans: [usize; 2]) -> Piece {
        let [p, q] = surface.degrees;
        let ends: [[f64; 2]; 2] =
            std::array::from_fn(|k| [surface.knots[k][spans[k]], surface.knots[k][spans[k] + 1]]);
        let args = |k: usize, degree: usize, axis: usize| -> Vec<f64> {
            (0..degree)
                .map(|i| ends[axis][usize::from(i < k)])
                .collect()
        };
        let rational = surface.weights.is_some();
        let net = |d: usize| -> Net {
            let value = |i: usize, j: usize| {
                let w = surface.weights.as_ref().map_or(1.0, |w| w[i][j]);
                if d == 3 {
                    w
                } else {
                    surface.controls[i][j][d] * w
                }
            };
            // Along the second parameter first, then along the first.
            let mut rows = Vec::with_capacity((p + 1) * (q + 1));
            for i in spans[0] - p..=spans[0] {
                for k in 0..=q {
                    let mut local: Vec<f64> =
                        (spans[1] - q..=spans[1]).map(|j| value(i, j)).collect();
                    rows.push(polar(
                        q,
                        &surface.knots[1],
                        spans[1],
                        &mut local,
                        &args(k, q, 1),
                    ));
                }
            }
            let mut c = Vec::with_capacity(rows.len());
            for k in 0..=p {
                for j in 0..=q {
                    let mut local: Vec<f64> = (0..=p).map(|i| rows[i * (q + 1) + j]).collect();
                    c.push(polar(
                        p,
                        &surface.knots[0],
                        spans[0],
                        &mut local,
                        &args(k, p, 0),
                    ));
                }
            }
            Net { deg: [p, q], c }
        };
        let net = Bezier {
            x: vector(net),
            w: if rational { net(3) } else { Net::constant(1.0) },
        };
        Piece {
            poles: net.poles(),
            net,
        }
    }

    pub fn domain(&self) -> [[f64; 2]; 2] {
        self.breaks
            .each_ref()
            .map(|row| [row[0].at, row[row.len() - 1].at])
    }
    pub fn counts(&self) -> [usize; 2] {
        self.breaks.each_ref().map(|row| row.len() - 1)
    }
    pub fn span(&self, [i, j]: [usize; 2]) -> [[f64; 2]; 2] {
        [
            [self.breaks[0][i].at, self.breaks[0][i + 1].at],
            [self.breaks[1][j].at, self.breaks[1][j + 1].at],
        ]
    }
    /// The piece that holds a point, and the point in the piece's own square.
    fn local(&self, uv: Uv) -> (&Piece, Uv, Uv) {
        let at: [usize; 2] = std::array::from_fn(|k| find(&self.breaks[k], uv[k]));
        let part = self.span(at);
        let wide = part.map(|[a, b]| b - a);
        let s = std::array::from_fn(|k| (uv[k] - part[k][0]) / wide[k]);
        (&self.pieces[at[0] * self.counts()[1] + at[1]], s, wide)
    }
    pub fn at(&self, uv: Uv) -> V {
        self.first(uv).0
    }
    /// The point and its two derivatives.
    pub fn first(&self, uv: Uv) -> (V, [V; 2]) {
        let (piece, s, wide) = self.local(uv);
        let (at, first) = slopes(&piece.net, s);
        (
            at,
            [mul(first[0], 1.0 / wide[0]), mul(first[1], 1.0 / wide[1])],
        )
    }
    /// The surface's own unit normal, at a pole its limit.
    pub fn normal(&self, uv: Uv) -> Option<V> {
        let (piece, s, _) = self.local(uv);
        piece.normal(s)
    }
    /// The lines inside the surface along which it may turn at once: of each the
    /// parameter that is constant, the break, and where that is.
    pub fn lines(&self) -> Vec<(usize, usize, f64)> {
        let lines = (0..2).flat_map(|axis| {
            let own = &self.breaks[axis];
            (1..own.len() - 1)
                .filter(move |k| own[*k].count >= self.degree[axis])
                .map(move |k| (axis, k, own[k].at))
        });
        lines.collect()
    }
    /// The normals on both sides of a break at a place of the other parameter.
    pub fn sides(&self, axis: usize, k: usize, other: f64) -> Option<[V; 2]> {
        Some([
            self.at_end(axis, k - 1, 1.0, other)?,
            self.at_end(axis, k, 0.0, other)?,
        ])
    }
    /// The normals on both sides of the line where a surface closes.
    pub fn closing(&self, axis: usize, other: f64) -> Option<[V; 2]> {
        let last = self.counts()[axis] - 1;
        Some([
            self.at_end(axis, last, 1.0, other)?,
            self.at_end(axis, 0, 0.0, other)?,
        ])
    }
    /// The normal at an end of a span.
    fn at_end(&self, axis: usize, k: usize, end: f64, other: f64) -> Option<V> {
        let mut at = [find(&self.breaks[1 - axis], other); 2];
        at[axis] = k;
        let [a, b] = self.span(at)[1 - axis];
        let mut s = [(other - a) / (b - a); 2];
        s[axis] = end;
        self.pieces[at[0] * self.counts()[1] + at[1]].normal(s)
    }
    /// Places in every span along a part of a line of one parameter.
    pub fn places(&self, axis: usize, [low, high]: [f64; 2]) -> Vec<f64> {
        let mut out = Vec::new();
        for pair in self.breaks[axis].windows(2) {
            let (a, b) = (pair[0].at.max(low), pair[1].at.min(high));
            if a < b {
                out.extend([0.02, 0.25, 0.5, 0.75, 0.98].map(|s| a + s * (b - a)));
            }
        }
        out
    }
    /// A place inside the surface's parameters, for one that ran on past an end.
    pub fn wrapped(&self, uv: Uv) -> Uv {
        let domain = self.domain();
        std::array::from_fn(|k| {
            let [a, b] = domain[k];
            if self.closed[k] && !(a..=b).contains(&uv[k]) {
                a + (uv[k] - a).rem_euclid(b - a)
            } else {
                uv[k]
            }
        })
    }
    /// The place with the parameters that follow on from the one before.
    pub fn onward(&self, mut uv: Uv, before: Uv) -> Uv {
        if let Some(axis) = self.free_at(uv) {
            uv[axis] = before[axis];
        }
        let domain = self.domain();
        for k in 0..2 {
            let wide = domain[k][1] - domain[k][0];
            if self.closed[k] {
                uv[k] += wide * ((before[k] - uv[k]) / wide).round();
            }
        }
        uv
    }
    /// The parameter that is free at a place where a side is one point.
    pub fn free_at(&self, uv: Uv) -> Option<usize> {
        let domain = self.domain();
        (0..2).find_map(|axis| {
            let [a, b] = domain[axis];
            let end = (0..2).find(|e| (uv[axis] - [a, b][*e]).abs() <= 1e-9 * (b - a))?;
            let mut at = [find(&self.breaks[0], uv[0]), find(&self.breaks[1], uv[1])];
            at[axis] = if end == 0 { 0 } else { self.counts()[axis] - 1 };
            let piece = &self.pieces[at[0] * self.counts()[1] + at[1]];
            let point = piece.poles.iter().any(|p| p.axis == axis && p.end == end);
            point.then_some(1 - axis)
        })
    }
    /// The line where the surface closes that a chord crosses: the parameter
    /// that is constant on it, and where, as the chord has run on.
    pub fn crossed(&self, from: Uv, to: Uv) -> Option<(usize, f64)> {
        let domain = self.domain();
        (0..2).filter(|k| self.closed[*k]).find_map(|k| {
            let [a, b] = domain[k];
            let (wide, give) = (b - a, 1e-7 * (b - a));
            let (low, high) = (from[k].min(to[k]) + give, from[k].max(to[k]) - give);
            let line = a + wide * ((low - a) / wide).ceil();
            (line < high).then_some((k, line))
        })
    }
    /// A chord put back inside the surface's parameters. One that runs along
    /// the line where the surface closes is put on the side that has the face
    /// on its left, or on its right.
    pub fn placed(&self, chord: [Uv; 2], left: bool) -> [Uv; 2] {
        let domain = self.domain();
        let turn: Uv = std::array::from_fn(|i| {
            let way = chord[1][i] - chord[0][i];
            if left { way } else { -way }
        });
        let mut out = chord;
        for k in 0..2 {
            let [a, b] = domain[k];
            let (wide, give) = (b - a, 1e-7 * (b - a));
            if self.closed[k] {
                let line = a + wide * ((0.5 * (chord[0][k] + chord[1][k]) - a) / wide).round();
                let along = chord.iter().all(|uv| (uv[k] - line).abs() <= give);
                let by = if along {
                    // Left of the way is (-dv, du).
                    let inward = if k == 0 { -turn[1] } else { turn[0] };
                    line - if inward > 0.0 { a } else { b }
                } else {
                    wide * ((0.5 * (chord[0][k] + chord[1][k]) - a) / wide).floor()
                };
                for uv in &mut out {
                    uv[k] -= by;
                }
            }
            for uv in &mut out {
                uv[k] = uv[k].clamp(a, b);
            }
        }
        out
    }
    /// Whether the surface has no border: it closes, or ends in a point.
    pub fn endless(&self) -> bool {
        let counts = self.counts();
        (0..2).all(|axis| {
            self.closed[axis]
                || [0, counts[axis] - 1].into_iter().all(|k| {
                    (0..counts[1 - axis]).all(|other| {
                        let at = if axis == 0 { [k, other] } else { [other, k] };
                        let piece = &self.pieces[at[0] * counts[1] + at[1]];
                        let end = usize::from(k > 0);
                        // One span has both its ends.
                        let ends = if counts[axis] == 1 {
                            vec![0, 1]
                        } else {
                            vec![end]
                        };
                        let point =
                            |end| piece.poles.iter().any(|p| p.axis == axis && p.end == end);
                        ends.into_iter().all(point)
                    })
                })
        })
    }
    /// The sides that are one point: a place on each, and the normals there
    /// from all around.
    pub fn tips(&self) -> Vec<(Uv, Vec<V>)> {
        let counts = self.counts();
        let mut out = Vec::new();
        for axis in 0..2 {
            for other in 0..counts[1 - axis] {
                for k in [0, counts[axis] - 1] {
                    let at = if axis == 0 { [k, other] } else { [other, k] };
                    let (own, span) = (&self.pieces[at[0] * counts[1] + at[1]], self.span(at));
                    for pole in own.poles.iter().filter(|p| p.axis == axis) {
                        let on = |s: f64| {
                            let mut uv = [s; 2];
                            uv[axis] = pole.end as f64;
                            uv
                        };
                        let steps = [0.05, 0.3, 0.5, 0.7, 0.95];
                        let normals: Vec<V> =
                            steps.iter().filter_map(|s| own.normal(on(*s))).collect();
                        if normals.len() > 1 {
                            let s = on(0.5);
                            let place = |k: usize| span[k][0] + s[k] * (span[k][1] - span[k][0]);
                            out.push(([place(0), place(1)], normals));
                        }
                    }
                }
            }
        }
        out
    }
    /// The nearest point of the surface to `p`, from a start or from the
    /// nearest of the points kept for it.
    pub fn foot(&self, p: V, start: Option<Uv>) -> (Uv, f64) {
        if let Some(start) = start {
            return self.descend(p, start);
        }
        let mut order: Vec<(f64, Uv)> = self
            .seeds
            .iter()
            .map(|(uv, q)| (norm(sub(*q, p)), *uv))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        order.truncate(4);
        order
            .into_iter()
            .map(|(_, uv)| self.descend(p, uv))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .expect("a surface has points")
    }
    fn descend(&self, p: V, start: Uv) -> (Uv, f64) {
        let domain = self.domain();
        let clamp = |uv: Uv| std::array::from_fn(|k| uv[k].clamp(domain[k][0], domain[k][1]));
        let mut uv: Uv = clamp(start);
        let (mut at, mut slopes) = self.first(uv);
        let mut gap = norm(sub(p, at));
        for _ in 0..40 {
            let off = sub(p, at);
            let g = [dot(slopes[0], off), dot(slopes[1], off)];
            let (e, f, h) = (
                dot(slopes[0], slopes[0]),
                dot(slopes[0], slopes[1]),
                dot(slopes[1], slopes[1]),
            );
            // A parameter that is held at its end, or that moves nothing, is
            // left out of the step.
            let held = |k: usize, own: f64| {
                own <= 1e-24 * (e + h)
                    || (uv[k] <= domain[k][0] && g[k] < 0.0)
                    || (uv[k] >= domain[k][1] && g[k] > 0.0)
            };
            let step = match (held(0, e), held(1, h)) {
                (true, true) => break,
                (true, false) => [0.0, g[1] / h],
                (false, true) => [g[0] / e, 0.0],
                (false, false) => {
                    let det = e * h - f * f;
                    if det <= 1e-14 * e * h {
                        [0.5 * g[0] / e, 0.5 * g[1] / h]
                    } else {
                        [(g[0] * h - g[1] * f) / det, (g[1] * e - g[0] * f) / det]
                    }
                }
            };
            let mut share = 1.0;
            let mut moved = false;
            for _ in 0..12 {
                let next = clamp([uv[0] + share * step[0], uv[1] + share * step[1]]);
                let (q, s) = self.first(next);
                let far = norm(sub(p, q));
                if far < gap {
                    moved = gap - far > 1e-15 * (1.0 + gap);
                    (uv, at, slopes, gap) = (next, q, s, far);
                    break;
                }
                share *= 0.5;
            }
            if !moved {
                break;
            }
        }
        (uv, gap)
    }
}

/// The frame at a point of a surface: its unit normal and two directions
/// square to it, the first along the first parameter where that moves.
pub(super) fn frame(normal: V, along: V) -> [V; 3] {
    let flat = sub(along, mul(normal, dot(along, normal)));
    let first = unit(flat).unwrap_or_else(|| {
        let least = (0..3)
            .min_by(|a, b| normal[*a].abs().total_cmp(&normal[*b].abs()))
            .expect("three axes");
        let mut axis = [0.0; 3];
        axis[least] = 1.0;
        unit(cross(normal, axis)).expect("an axis off the normal")
    });
    [first, cross(normal, first), normal]
}

pub(super) fn middle(points: &[V]) -> V {
    let sum = points.iter().fold([0.0; 3], |a, b| add(a, *b));
    mul(sum, 1.0 / points.len() as f64)
}
