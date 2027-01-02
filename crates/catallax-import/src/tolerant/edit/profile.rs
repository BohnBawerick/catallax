//! The curve a surface is turned from, with what a search along it needs.
//!
//! In the half plane through the axis a turned surface is its profile, and the
//! nearest point of the surface is the nearest point there. The profile keeps
//! itself as the spline that [`catallax_shapes::binary64`] searches. It also
//! keeps cells that are nearly straight, each in a box that holds the controls
//! of its Bezier pieces: a line that misses a box misses that part, and each
//! cell has at most one foot of its own. No part of the profile is skipped,
//! whatever its size.

use std::ops::Deref;
use std::sync::{Arc, RwLock};

use catallax_shapes::binary64::{Jet, Strand, climb};

use super::bound::pieces;
use super::geom::{Curve, Frame, grain};

/// A nearly straight stretch of a profile.
#[derive(Clone, Copy, Debug)]
struct Cell {
    span: [f64; 2],
    /// The least and the greatest distance from the axis and height.
    low: [f64; 2],
    high: [f64; 2],
}

/// The frame and the range that cells were made for.
type Key = [f64; 8];

fn key(f: &Frame, range: [f64; 2]) -> Key {
    [
        f.o[0], f.o[1], f.o[2], f.z[0], f.z[1], f.z[2], range[0], range[1],
    ]
}

fn same(a: &Key, b: &Key) -> bool {
    a.iter().zip(b).all(|(a, b)| a.total_cmp(b).is_eq())
}

/// A range of the curve as the spline that a search goes through, and the same in
/// a half plane of the axis where it lies in one.
type Part = (Key, Option<(Arc<Strand>, Option<Arc<Strand>>)>);

/// A curve that is turned about an axis, with its cells and its splines once
/// they were asked for. They follow from the curve and never tell two profiles
/// apart.
#[derive(Clone, Debug)]
pub(crate) struct Profile {
    curve: Curve,
    #[allow(clippy::type_complexity)]
    cells: Arc<RwLock<Vec<(Key, Option<Arc<Vec<Cell>>>)>>>,
    parts: Arc<RwLock<Vec<Part>>>,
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
            parts: Arc::default(),
        }
    }
}

impl Profile {
    /// The cells of a range, about an axis. `None` for a curve with no Bezier
    /// pieces to hold it.
    fn cells(&self, f: &Frame, range: [f64; 2]) -> Option<Arc<Vec<Cell>>> {
        let key = key(f, range);
        let same = |own: &Key| same(own, &key);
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
            catallax_numbers::tick();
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
            });
        }
        (!out.is_empty()).then_some(out)
    }

    /// The part of the curve between two parameters as one spline, and that in a
    /// half plane of the axis.
    fn part(&self, f: &Frame, range: [f64; 2]) -> Part {
        let key = key(f, range);
        let known = |all: &[Part]| all.iter().find(|own| same(&own.0, &key)).cloned();
        let read = self.parts.read().map(|all| known(&all));
        if let Ok(Some(found)) = read {
            return found;
        }
        let made = self.curve.strand(range).map(|part| {
            let flat = part.half_plane(&f.own()).map(Arc::new);
            (part, flat)
        });
        if let Ok(mut all) = self.parts.write()
            && known(&all).is_none()
        {
            all.push((key, made.clone()));
        }
        (key, made)
    }

    /// The parameter of the point nearest a point of the half plane, given by
    /// its distance from the axis and its height. `None` where the range has no
    /// length.
    pub fn nearest(&self, f: &Frame, range: [f64; 2], [out, up]: [f64; 2]) -> Option<f64> {
        let own = match &self.curve {
            Curve::Spline(s) => {
                let [low, high] = s.domain();
                [range[0].max(low), range[1].min(high)]
            }
            _ => range,
        };
        let (part, flat) = self.part(f, own).1?;
        // Of a plain curve the slopes and bends close the part round the foot at
        // once. For a circle that a point makes there is only one dear bound.
        let found = match flat {
            Some(flat) => flat.nearest_in(own, [out, up, 0.0], None, || true),
            None => {
                let target = f.point([out, 0.0, up]);
                part.nearest_turned(own, target, &f.own(), false, || true)
            }
        }
        .expect("a search that is paid for finds a place");
        Some(self.curve.of_strand(&part, found.at.uv[0]))
    }

    /// The nearest point of every cell to a point of the half plane. Those are all
    /// the places that are nearer than the profile is on either side of them, and
    /// ends of cells.
    pub fn feet(&self, f: &Frame, range: [f64; 2], [out, up]: [f64; 2]) -> Vec<f64> {
        let cells = self.cells(f, range);
        let own = cells.iter().flat_map(|cells| cells.iter());
        let (frame, target) = (f.own(), [out, up, 0.0]);
        let stop = grain(f.o).max(grain(target));
        own.map(|cell| {
            let middle = 0.5 * (cell.span[0] + cell.span[1]);
            let jet = |[t, _]: [f64; 2]| {
                let [p, d, bend] = self.curve.jet(t);
                Some(frame.half_plane(Jet {
                    p,
                    d: [d, [0.0; 3]],
                    dd: [bend, [0.0; 3], [0.0; 3]],
                }))
            };
            let limits = [Some(cell.span), None];
            climb(jet, target, [middle, 0.0], limits, [false; 2], stop)
                .map_or(middle, |found| found.uv[0])
        })
        .collect()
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
            kept: Default::default(),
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
