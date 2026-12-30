//! A spline surface in binary64 as a grid of Bezier pieces, with its normal
//! and the point of it nearest to a given one.

use std::borrow::Cow;

use super::net::{Bezier, Net, Pole, V, add, cross, dot, mul, norm, sub, unit, vector};
use super::{SkinCurve, SkinSurface, malformed};
use catallax_numbers::Refusal;
use catallax_shapes::binary64::{self, Climb, Knot, Strand, climb};

pub(super) type Uv = [f64; 2];

/// The place and the size of a knot inside the domain.
#[derive(Clone, Copy, Debug)]
pub(super) struct Break {
    pub at: f64,
    pub count: usize,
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

/// A curve with its breaks.
#[derive(Clone, Debug)]
pub(super) struct Rail {
    pub degree: usize,
    pub breaks: Vec<Break>,
    strand: Strand,
}

fn find(breaks: &[Break], t: f64) -> usize {
    breaks[1..breaks.len() - 1].partition_point(|b| b.at <= t)
}

impl Rail {
    pub fn new(curve: &SkinCurve) -> Result<Self, Refusal> {
        let count = curve.controls.len();
        let (rows, _) = breaks(curve.degree, &curve.knots, count)?;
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
        let controls = (0..count).map(|i| raised(curve.controls[i], weight(i)));
        let strand = Strand::new(curve.degree, curve.knots.clone(), controls.collect())
            .ok_or_else(|| malformed("a curve is no spline"))?;
        Ok(Self {
            degree: curve.degree,
            breaks: rows,
            strand,
        })
    }
    pub fn at(&self, t: f64) -> V {
        self.strand.point(t)
    }
    /// The point nearest to a point between two parameters: how far it is and
    /// where. `near` is a parameter to look at first.
    pub fn foot(&self, range: [f64; 2], near: f64, p: V) -> (f64, f64) {
        let found = self.strand.nearest_in(range, p, Some(near), || true);
        let at = found.expect("a search that is paid for ends").at;
        (at.gap, at.uv[0])
    }
}

/// A control times its weight, with the weight.
fn raised(p: V, w: f64) -> [f64; 4] {
    [p[0] * w, p[1] * w, p[2] * w, w]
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
    whole: binary64::Net,
    /// Whether the two sides across each parameter are one curve.
    pub closed: [bool; 2],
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
                let (q, first) = (pole.rest.at(s), pole.rest.slopes(s));
                let sign = if pole.end == 0 { 1.0 } else { -1.0 };
                let mut out = first;
                out[pole.axis] = add(mul(q, sign), mul(first[pole.axis], way(pole)));
                out
            }
            None => self.net.slopes(s),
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
        let [along, beside] = &surface.knots;
        let (rows, spans) = breaks(degree[0], along, count[0])?;
        let (columns, across) = breaks(degree[1], beside, count[1])?;
        let surface = &pointed(surface);
        let weight = |i: usize, j: usize| surface.weights.as_ref().map_or(1.0, |w| w[i][j]);
        let controls = surface.controls.iter().enumerate().flat_map(|(i, row)| {
            let row = row.iter().enumerate();
            row.map(move |(j, p)| raised(*p, weight(i, j)))
        });
        let whole = binary64::Net::new(degree, surface.knots.clone(), controls.collect())
            .ok_or_else(|| malformed("a surface is no spline"))?;
        let mut pieces = Vec::with_capacity(spans.len() * across.len());
        for &su in &spans {
            for &sv in &across {
                pieces.push(Self::piece(&whole, [su, sv], surface.weights.is_some()));
            }
        }
        let mut out = Self {
            degree,
            breaks: [rows, columns],
            pieces,
            whole,
            closed: [false; 2],
        };
        let domain = out.domain();
        let first = surface.controls[0][0];
        let controls = surface.controls.iter().flatten();
        let size = controls.fold(0.0f64, |m, p| m.max(norm(sub(*p, first))));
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

    /// The piece of a surface over one span each way.
    fn piece(whole: &binary64::Net, spans: [usize; 2], rational: bool) -> Piece {
        let axes = [whole.axis(0), whole.axis(1)];
        let part = std::array::from_fn(|k| [0, 1].map(|end| axes[k].knots()[spans[k] + end]));
        let controls = whole.piece_on(spans, part);
        let net = |d: usize| Net {
            deg: axes.map(|axis| axis.degree()),
            c: controls.iter().map(|c| c[d]).collect(),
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
    fn local(&self, uv: Uv) -> (&Piece, Uv) {
        let at: [usize; 2] = std::array::from_fn(|k| find(&self.breaks[k], uv[k]));
        let part = self.span(at);
        let s = std::array::from_fn(|k| (uv[k] - part[k][0]) / (part[k][1] - part[k][0]));
        (&self.pieces[at[0] * self.counts()[1] + at[1]], s)
    }
    pub fn at(&self, uv: Uv) -> V {
        self.whole.point(uv)
    }
    /// The surface's own unit normal, at a pole its limit.
    pub fn normal(&self, uv: Uv) -> Option<V> {
        let (piece, s) = self.local(uv);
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
    /// The point of the surface nearest to `p` and how far it is: where steps
    /// lead from a start that is near it already, or the nearest of all.
    pub fn foot(&self, p: V, start: Option<Uv>) -> (Uv, f64) {
        let found: Option<Climb> = match start {
            Some(start) => climb(
                |uv| Some(self.whole.jet(uv, Knot::Starts)),
                p,
                start,
                self.domain().map(Some),
                self.closed,
                self.whole.grain(p),
            ),
            None => {
                let found = self.whole.nearest(p, None, self.closed, || true);
                found.map(|found| found.at)
            }
        };
        let found = found.expect("a search that is paid for ends");
        (found.uv, found.gap)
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
