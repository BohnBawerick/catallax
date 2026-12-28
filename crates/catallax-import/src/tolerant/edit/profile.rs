//! The curve a surface is turned from, and the nearest point of it.
//!
//! In the half plane through the axis a turned surface is its profile, and the
//! nearest point of the surface is the nearest point there. The profile is cut
//! once into cells that are nearly straight, each in a box that holds the
//! controls of its Bezier pieces, so that a search leaves out every cell whose
//! box is farther than a point already found (as [`super::geom::Patch`] does
//! with its own). Within a cell the distance has a turning point where the way
//! to the point is square to the profile. No part of the profile is skipped,
//! whatever its size.

use std::ops::Deref;
use std::sync::{Arc, RwLock};

use super::bound::pieces;
use super::geom::{Curve, Frame};

/// A nearly straight stretch of a profile.
#[derive(Clone, Copy, Debug)]
struct Cell {
    span: [f64; 2],
    /// The least and the greatest distance from the axis and height.
    low: [f64; 2],
    high: [f64; 2],
    /// The profile at the start, in the middle and at the end.
    at: [Reading; 3],
}

/// The distance from the axis and the height, and how they change.
#[derive(Clone, Copy, Debug)]
struct Reading {
    p: [f64; 2],
    d: [f64; 2],
}

impl Reading {
    fn of(curve: &Curve, f: &Frame, t: f64) -> Self {
        let (p, d) = curve.at(t);
        let (p, d) = (f.local(p), f.vector_local(d));
        let r = p[0].hypot(p[1]);
        let out = if r > 0.0 {
            (p[0] * d[0] + p[1] * d[1]) / r
        } else {
            d[0].hypot(d[1])
        };
        Self {
            p: [r, p[2]],
            d: [out, d[2]],
        }
    }

    fn gap(&self, q: [f64; 2]) -> f64 {
        (q[0] - self.p[0]).hypot(q[1] - self.p[1])
    }

    /// Above zero where the profile comes nearer to a point as it goes on.
    fn nears(&self, q: [f64; 2]) -> f64 {
        (q[0] - self.p[0]) * self.d[0] + (q[1] - self.p[1]) * self.d[1]
    }
}

/// The frame and the range that cells were made for.
type Key = [f64; 8];

/// A curve that is turned about an axis, with its cells once they were asked
/// for. They follow from the curve and never tell two profiles apart.
#[derive(Clone, Debug)]
pub(crate) struct Profile {
    curve: Curve,
    #[allow(clippy::type_complexity)]
    cells: Arc<RwLock<Vec<(Key, Option<Arc<Vec<Cell>>>)>>>,
}

impl PartialEq for Profile {
    fn eq(&self, other: &Self) -> bool {
        self.curve == other.curve
    }
}

impl Deref for Profile {
    type Target = Curve;
    fn deref(&self) -> &Curve {
        &self.curve
    }
}

impl From<Curve> for Profile {
    fn from(curve: Curve) -> Self {
        Self {
            curve,
            cells: Arc::default(),
        }
    }
}

impl Profile {
    /// The cells of a range, about an axis. `None` for a curve with no Bezier
    /// pieces to hold it.
    fn cells(&self, f: &Frame, range: [f64; 2]) -> Option<Arc<Vec<Cell>>> {
        let key = [
            f.o[0], f.o[1], f.o[2], f.z[0], f.z[1], f.z[2], range[0], range[1],
        ];
        let same = |own: &Key| own.iter().zip(&key).all(|(a, b)| a.total_cmp(b).is_eq());
        let known = |all: &[(Key, Option<Arc<Vec<Cell>>>)]| {
            all.iter().find(|own| same(&own.0)).map(|own| own.1.clone())
        };
        let read = self.cells.read().map(|all| known(&all));
        if let Ok(Some(found)) = read {
            return found;
        }
        let made = self.cut(f, range).map(Arc::new);
        if let Ok(mut all) = self.cells.write()
            && known(&all).is_none()
        {
            all.push((key, made.clone()));
        }
        made
    }

    fn cut(&self, f: &Frame, range: [f64; 2]) -> Option<Vec<Cell>> {
        /// How far a cell may bend from its chord, over its length.
        const BEND: f64 = 0.02;
        const DEEP: u32 = 14;
        let curve = &self.curve;
        let stops = match curve {
            Curve::Spline(s) => {
                let [low, high] = s.domain();
                s.breaks([range[0].max(low), range[1].min(high)])
            }
            _ => range.to_vec(),
        };
        let mut stack: Vec<([f64; 2], u32)> = stops
            .windows(2)
            .filter(|w| w[0] < w[1])
            .map(|w| ([w[0], w[1]], 0))
            .collect();
        stack.reverse();
        let mut out = Vec::new();
        while let Some((span, depth)) = stack.pop() {
            let net = pieces(curve, span)?;
            if net.is_empty() || net.iter().flatten().any(|c| c[3] <= 0.0) {
                return None;
            }
            let all = net.iter().flatten();
            let local: Vec<[f64; 3]> = all
                .map(|c| f.local([c[0] / c[3], c[1] / c[3], c[2] / c[3]]))
                .collect();
            let middle = 0.5 * (span[0] + span[1]);
            let (first, last) = (local[0], local[local.len() - 1]);
            let way: [f64; 3] = std::array::from_fn(|i| last[i] - first[i]);
            let long = way.iter().map(|x| x * x).sum::<f64>();
            let bend = local.iter().map(|p| {
                let off: [f64; 3] = std::array::from_fn(|i| p[i] - first[i]);
                let along = off.iter().zip(way).map(|(a, b)| a * b).sum::<f64>();
                let s = if long > 0.0 {
                    (along / long).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let off = (0..3).map(|i| (off[i] - s * way[i]).powi(2));
                off.sum::<f64>()
            });
            let bend = bend.fold(0.0, f64::max);
            if bend > BEND * BEND * long && depth < DEEP && middle > span[0] && middle < span[1] {
                stack.push(([middle, span[1]], depth + 1));
                stack.push(([span[0], middle], depth + 1));
                continue;
            }
            let over = |i: usize| {
                local
                    .iter()
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], p| {
                        [a.min(p[i]), b.max(p[i])]
                    })
            };
            let [x, y, z] = [over(0), over(1), over(2)];
            let least = |[a, b]: [f64; 2]| a.max(-b).max(0.0);
            // The farthest from the axis is a control.
            let far = local.iter().map(|p| p[0].hypot(p[1])).fold(0.0, f64::max);
            // A cell in one plane with the axis is as near to it as its
            // controls are along that plane; any other as its box is.
            let out_most = local.iter().max_by(|a, b| {
                let wide = |p: &[f64; 3]| p[0].hypot(p[1]);
                wide(a).total_cmp(&wide(b))
            })?;
            let near = if far > 0.0 {
                let u = [out_most[0] / far, out_most[1] / far];
                let flat = local
                    .iter()
                    .all(|p| (p[0] * u[1] - p[1] * u[0]).abs() <= 1e-10 * (1.0 + far));
                if flat {
                    let along = local.iter().map(|p| p[0] * u[0] + p[1] * u[1]);
                    along.fold(f64::INFINITY, f64::min).max(0.0)
                } else {
                    least(x).hypot(least(y))
                }
            } else {
                0.0
            };
            out.push(Cell {
                span,
                low: [near, z[0]],
                high: [far, z[1]],
                // At its ends as it runs inside: beyond them it may turn.
                at: [span[0], middle, span[1]].map(|t| {
                    let give = 1e-9 * (span[1] - span[0]);
                    let inside = t.clamp(span[0] + give, span[1] - give);
                    Reading {
                        p: Reading::of(curve, f, t).p,
                        d: Reading::of(curve, f, inside).d,
                    }
                }),
            });
        }
        (!out.is_empty()).then_some(out)
    }

    /// The parameter of the point nearest a point of the half plane, given by
    /// its distance from the axis and its height.
    pub fn nearest(&self, f: &Frame, range: [f64; 2], q: [f64; 2]) -> Option<f64> {
        let cells = self.cells(f, range)?;
        let least = |cell: &Cell| {
            let off = |i: usize| (cell.low[i] - q[i]).max(q[i] - cell.high[i]).max(0.0);
            off(0).hypot(off(1))
        };
        // The nearest box first, and of those that hold the point the one with
        // the nearest middle. Most of the others are dropped by it.
        let first = (0..cells.len()).min_by(|a, b| {
            let key = |i: usize| (least(&cells[i]), cells[i].at[1].gap(q));
            let (a, b) = (key(*a), key(*b));
            a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1))
        })?;
        let mut best = self.within(f, &cells[first], q);
        for (i, cell) in cells.iter().enumerate() {
            if i != first && least(cell) < best.0 {
                let own = self.within(f, cell, q);
                if own.0 < best.0 {
                    best = own;
                }
            }
        }
        Some(best.1)
    }

    /// The parameters of every point that is nearer to a point of the half plane
    /// than the profile is on either side of it.
    pub fn feet(&self, f: &Frame, range: [f64; 2], q: [f64; 2]) -> Vec<f64> {
        let cells = self.cells(f, range);
        let own = cells.iter().flat_map(|cells| cells.iter());
        own.map(|cell| self.within(f, cell, q).1).collect()
    }

    /// The nearest point of a cell: its distance and parameter.
    fn within(&self, f: &Frame, cell: &Cell, q: [f64; 2]) -> (f64, f64) {
        let middle = 0.5 * (cell.span[0] + cell.span[1]);
        let at = [cell.span[0], middle, cell.span[1]];
        let slope = cell.at.map(|own| own.nears(q));
        let mut best = (f64::INFINITY, middle);
        for (own, t) in cell.at.iter().zip(at) {
            let gap = own.gap(q);
            if gap < best.0 {
                best = (gap, t);
            }
        }
        for k in 0..2 {
            if !(slope[k] > 0.0 && slope[k + 1] < 0.0) {
                continue;
            }
            // Between a place it nears at and one it leaves at: by the chord of
            // the slope, with the end that stays halved in weight.
            let (mut a, mut b) = ((at[k], slope[k]), (at[k + 1], slope[k + 1]));
            let mut stays = 0;
            for step in 0..80 {
                let mut t = (a.0 * b.1 - b.0 * a.1) / (b.1 - a.1);
                if !(t > a.0 && t < b.0) || step % 8 == 7 {
                    t = 0.5 * (a.0 + b.0);
                }
                if !(t > a.0 && t < b.0) {
                    break;
                }
                let own = Reading::of(&self.curve, f, t);
                let gap = own.gap(q);
                if gap <= best.0 {
                    best = (gap, t);
                }
                let s = own.nears(q);
                if s > 0.0 {
                    a = (t, s);
                    if stays == 1 {
                        b.1 *= 0.5;
                    }
                    stays = 1;
                } else {
                    b = (t, s);
                    if stays == 2 {
                        a.1 *= 0.5;
                    }
                    stays = 2;
                }
                let size = own.d[0].hypot(own.d[1]);
                if s.abs() <= 1e-14 * size * (1e-3 + gap) || (b.0 - a.0) * size <= 1e-13 {
                    break;
                }
            }
        }
        best
    }

    /// The parts of a line in which it can be within `near` of the surface:
    /// where it goes through the ring round the axis that holds a cell.
    pub fn along_line(
        &self,
        f: &Frame,
        range: [f64; 2],
        (o, d): ([f64; 3], [f64; 3]),
        [low, high]: [f64; 2],
        near: f64,
    ) -> Option<Vec<[f64; 2]>> {
        let cells = self.cells(f, range)?;
        let (o, d) = (f.local(o), f.vector_local(d));
        let across = d[0] * d[0] + d[1] * d[1];
        let toward = o[0] * d[0] + o[1] * d[1];
        // Where the line is within a distance of the axis.
        let inside = |r: f64| -> Option<[f64; 2]> {
            let off = o[0] * o[0] + o[1] * o[1] - r * r;
            if across <= 1e-24 {
                return (off <= 0.0).then_some([low, high]);
            }
            let square = toward * toward - across * off;
            (square >= 0.0).then(|| {
                let half = square.sqrt();
                [(-toward - half) / across, (-toward + half) / across]
            })
        };
        let mut out = Vec::new();
        for cell in cells.iter() {
            let mut own = [low, high];
            let [from, to] = [cell.low[1] - near, cell.high[1] + near];
            if d[2].abs() <= 1e-12 {
                if o[2] < from || o[2] > to {
                    continue;
                }
            } else {
                let ends = [(from - o[2]) / d[2], (to - o[2]) / d[2]];
                own = [
                    own[0].max(ends[0].min(ends[1])),
                    own[1].min(ends[0].max(ends[1])),
                ];
            }
            let Some(wide) = inside(cell.high[0] + near) else {
                continue;
            };
            own = [own[0].max(wide[0]), own[1].min(wide[1])];
            let hole = (cell.low[0] > near)
                .then(|| inside(cell.low[0] - near))
                .flatten();
            let parts = match hole {
                Some([a, b]) => vec![[own[0], own[1].min(a)], [own[0].max(b), own[1]]],
                None => vec![own],
            };
            out.extend(parts.into_iter().filter(|[a, b]| a <= b));
        }
        Some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::super::geom::Spline;
    use super::*;

    /// A barrel with a groove round it has two bulges. From outside the groove both
    /// are feet, and the nearer one may be cut out of the face.
    #[test]
    fn a_profile_has_a_foot_on_every_bulge() {
        let f = Frame::new([1.0, 2.0, 3.0], [0.0, 1.0, 1.0], None).unwrap();
        let row = [[5.0, 0.0], [8.0, 2.0], [2.0, 5.0], [8.0, 8.0], [5.0, 10.0]];
        let profile = Profile::from(Curve::Spline(Spline {
            degree: 3,
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0],
            controls: row.map(|[r, h]| f.point([r, 0.0, h])).to_vec(),
            weights: None,
        }));
        let q = [9.0, 4.6];
        let gap = |t: f64| {
            let l = f.local(profile.point(t));
            (l[0].hypot(l[1]) - q[0]).hypot(l[2] - q[1])
        };
        let nearest = profile.nearest(&f, [0.0, 2.0], q).unwrap();
        assert!(nearest < 1.0, "{nearest}");
        // The other side is told by itself.
        let other = profile.nearest(&f, [1.0, 2.0], q).unwrap();
        let feet = profile.feet(&f, [0.0, 2.0], q);
        for foot in [nearest, other] {
            assert!(feet.iter().any(|t| (gap(*t) - gap(foot)).abs() < 1e-9));
        }
        assert!(gap(other) > gap(nearest));
    }
}
