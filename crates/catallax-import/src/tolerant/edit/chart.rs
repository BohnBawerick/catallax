//! Where paths across a face cross its boundary.
//!
//! A point is in a face when a path from it first meets the boundary from the
//! side the face is on. Nothing else about the surface is asked, so the same
//! rule serves every surface, and a boundary across a tube or a thread cannot
//! be taken for the near one, as it can when the nearest boundary decides.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use super::geom::{Curve, Surface, Uv, V, dist, norm};
use super::solid::Face;

/// A piece of boundary travelled one way, with the face on its left.
pub(crate) type Side = (usize, bool);

/// A face's boundary in the parameters of its surface, as chords.
#[derive(Clone, Debug)]
pub(crate) struct Chart {
    surface: Arc<Surface>,
    /// Whether the surface's own normal is the face's.
    same: bool,
    periods: [Option<f64>; 2],
    /// Lengths of the two parameters, so that both count as millimetres.
    scale: [f64; 2],
    rows: BTreeMap<usize, Row>,
    sides: BTreeSet<Side>,
}

#[derive(Clone, Debug)]
struct Row {
    at: Vec<Uv>,
    /// How far the chords leave the piece, in millimetres.
    off: f64,
}

/// Where a path crosses a piece: how far along the path, and the sides it
/// comes from and goes to.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Crossing {
    at: f64,
    pub from: Side,
    pub to: Side,
}

/// The `k`th pair of `m` things and `n` others: every thing comes early, with
/// another partner each time round.
fn pick(k: usize, m: usize, n: usize) -> (usize, usize) {
    (k % m, (k + k / m + n / 2) % n)
}

fn turn(a: Uv, b: Uv) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn less(a: Uv, b: Uv) -> Uv {
    [a[0] - b[0], a[1] - b[1]]
}

impl Chart {
    pub fn new<'a>(
        face: &Face,
        pieces: impl Iterator<Item = (usize, &'a Curve, [f64; 2])>,
        sides: BTreeSet<Side>,
    ) -> Self {
        let pieces: Vec<(usize, &Curve, [f64; 2])> = pieces.collect();
        let points: Vec<V> = pieces
            .iter()
            .flat_map(|(_, curve, [a, b])| {
                (0..=48).map(move |k| curve.point(a + (b - a) * f64::from(k) / 48.0))
            })
            .collect();
        let surface = &Arc::new(face.surface.away_from(&points));
        let mut periods = surface.periods();
        if let Surface::Patch(p) = &**surface {
            let (closed, d) = (p.closed(), p.domain());
            periods = std::array::from_fn(|i| closed[i].then(|| d[i][1] - d[i][0]));
        }
        let mut out = Self {
            surface: Arc::clone(surface),
            same: face.same,
            periods,
            scale: [0.0; 2],
            rows: BTreeMap::new(),
            sides,
        };
        for (id, curve, range) in pieces {
            if out.rows.contains_key(&id) {
                continue;
            }
            let length: f64 = (0..8)
                .map(|k| {
                    let at =
                        |k: i32| curve.point(range[0] + (range[1] - range[0]) * f64::from(k) / 8.0);
                    dist(at(k), at(k + 1))
                })
                .sum();
            let mut at: Vec<Uv> = Vec::new();
            for pair in curve.stations(range, 1e-3 * length).windows(2) {
                for k in 0..8 {
                    let t = pair[0] + (pair[1] - pair[0]) * f64::from(k) / 8.0;
                    at.push(out.uv(curve.point(t), at.last().copied()));
                }
            }
            at.push(out.uv(curve.point(range[1]), at.last().copied()));
            let (_, du, dv) = surface.at(at[at.len() / 2]);
            out.scale[0] = out.scale[0].max(norm(du));
            out.scale[1] = out.scale[1].max(norm(dv));
            // Every other point against the chord past it, then the chords
            // through all of them are four times closer.
            let off = (2..at.len())
                .step_by(2)
                .map(|k| {
                    let middle = std::array::from_fn(|i| 0.5 * (at[k - 2][i] + at[k][i]));
                    dist(surface.point(middle), surface.point(at[k - 1])) / 4.0
                })
                .fold(0.0, f64::max);
            out.rows.insert(id, Row { at, off });
        }
        out.scale = out.scale.map(|s| if s > 0.0 { s } else { 1.0 });
        out
    }

    /// The parameters of a point, on the turn nearest another's.
    fn uv(&self, p: V, near: Option<Uv>) -> Uv {
        let uv = self.surface.foot(p, None).uv;
        near.map_or(uv, |near| self.onto(uv, near))
    }

    fn onto(&self, uv: Uv, near: Uv) -> Uv {
        std::array::from_fn(|i| match self.periods[i] {
            Some(turn) => uv[i] + ((near[i] - uv[i]) / turn).round() * turn,
            None => uv[i],
        })
    }

    /// How far the chords of a piece leave it.
    pub fn off(&self, piece: usize) -> f64 {
        self.rows.get(&piece).map_or(0.0, |row| row.off)
    }

    /// The point of a piece for the `k`th try.
    fn spot(&self, piece: usize, k: usize) -> Uv {
        let row = &self.rows[&piece].at;
        let x = (0.05 + 0.9 * (0.381_966 + 0.618_034 * k as f64).fract()) * (row.len() - 1) as f64;
        let i = (x as usize).min(row.len() - 2);
        let s = x - i as f64;
        std::array::from_fn(|c| row[i][c] + s * (row[i + 1][c] - row[i][c]))
    }

    /// The crossings of a straight path in the parameters, in order, and how
    /// clearly they are told apart: at 1 and above, by more than the chords
    /// may be off.
    fn crossings(&self, from: Uv, to: Uv) -> (Vec<Crossing>, f64) {
        let flat = |p: Uv| [p[0] * self.scale[0], p[1] * self.scale[1]];
        let (a, b) = (flat(from), flat(to));
        let way = less(b, a);
        let whole = way[0].hypot(way[1]);
        if whole <= 0.0 {
            return (Vec::new(), 0.0);
        }
        // The turns of a row that the path can meet.
        let shifts = |i: usize, row: &[Uv]| -> Vec<f64> {
            let Some(period) = self.periods[i] else {
                return vec![0.0];
            };
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in row {
                (low, high) = (low.min(p[i]), high.max(p[i]));
            }
            let first = ((from[i].min(to[i]) - high) / period).ceil() as i64;
            let last = ((from[i].max(to[i]) - low) / period).floor() as i64;
            (first..=last).map(|k| k as f64 * period).collect()
        };
        let mut clear = f64::INFINITY;
        let mut found: Vec<(Crossing, f64)> = Vec::new();
        for (&piece, Row { at: row, off }) in &self.rows {
            let reach = 4.0 * off + 1e-9;
            for (su, sv) in shifts(0, row)
                .into_iter()
                .flat_map(|su| shifts(1, row).into_iter().map(move |sv| (su, sv)))
            {
                let points: Vec<(Uv, f64)> = row
                    .iter()
                    .map(|p| {
                        let p = flat([p[0] + su, p[1] + sv]);
                        (p, turn(way, less(p, a)) / whole)
                    })
                    .collect();
                let along = |p: Uv| {
                    let off = less(p, a);
                    (off[0] * way[0] + off[1] * way[1]) / whole
                };
                for (k, (p, h)) in points.iter().enumerate() {
                    // A path near an end, or near where a piece turns back,
                    // is told by too little.
                    let ends = k == 0 || k + 1 == points.len();
                    let turns = !ends && (points[k - 1].1 - h) * (points[k + 1].1 - h) > 0.0;
                    if (ends || turns) && (-reach..=whole + reach).contains(&along(*p)) {
                        clear = clear.min(h.abs() / reach);
                    }
                }
                for pair in points.windows(2) {
                    let ((p, g), (q, h)) = (pair[0], pair[1]);
                    let chord = less(q, p);
                    if (g > 0.0) == (h > 0.0) {
                        continue;
                    }
                    let s = g / (g - h);
                    let at = along([p[0] + s * chord[0], p[1] + s * chord[1]]);
                    // Flat crossings are placed as badly as they are flat.
                    let steep = (h - g).abs() / chord[0].hypot(chord[1]);
                    let reach = reach / steep.max(1e-9);
                    clear = clear.min(at.abs() / reach).min((whole - at).abs() / reach);
                    if !(0.0..=whole).contains(&at) {
                        continue;
                    }
                    // The path goes to the left of a chord that goes down
                    // across it.
                    let forward = (h < g) == self.same;
                    let crossing = Crossing {
                        at,
                        from: (piece, !forward),
                        to: (piece, forward),
                    };
                    found.push((crossing, reach));
                }
            }
        }
        found.sort_by(|a, b| a.0.at.total_cmp(&b.0.at));
        for pair in found.windows(2) {
            clear = clear.min((pair[1].0.at - pair[0].0.at) / (pair[0].1 + pair[1].1));
        }
        (found.into_iter().map(|f| f.0).collect(), clear)
    }

    /// The clearest of several paths that cross what they have to.
    fn clearest(
        &self,
        paths: impl Iterator<Item = [Uv; 2]>,
        crosses: impl Fn(&[Crossing]) -> bool,
    ) -> Option<Vec<Crossing>> {
        let mut best: Option<(Vec<Crossing>, f64)> = None;
        for [a, b] in paths {
            let found = self.crossings(a, b);
            let clear = found.1;
            if !crosses(&found.0) {
                continue;
            }
            if best.as_ref().is_none_or(|b| clear > b.1) {
                best = Some(found);
            }
            if clear >= 4.0 {
                break;
            }
        }
        best.filter(|b| b.1 >= 1.0).map(|b| b.0)
    }

    /// The side of the boundary that a point off it sees: `Some(None)` where
    /// the face is not on that side, and `None` where no path tells.
    pub fn seen(&self, p: V) -> Option<Option<Side>> {
        let pieces: Vec<usize> = self.rows.keys().copied().collect();
        let own = self.uv(p, None);
        // Past the apex is the other half of a cone, which no face is on.
        let limits = self.limits();
        if (0..2).any(|i| own[i] < limits[i][0] - 1e-9 || own[i] > limits[i][1] + 1e-9) {
            return Some(None);
        }
        let path = self.clearest(
            (0..64).map(|k| {
                let b = self.onto(self.spot(pieces[k % pieces.len()], k), own);
                // Past the boundary, so that it is crossed.
                [own, std::array::from_fn(|i| b[i] + 0.05 * (b[i] - own[i]))]
            }),
            |path| !path.is_empty(),
        )?;
        let first = path.first()?.from;
        Some(self.sides.contains(&first).then_some(first))
    }

    /// Paths from one row of boundary to another, each way round a surface
    /// that has two ways.
    pub fn between(&self, a: &[Side], b: &[Side]) -> Option<Vec<Vec<Crossing>>> {
        let ways: &[Uv] = if self.periods.iter().all(Option::is_some) {
            &[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
        } else {
            &[[0.0, 0.0]]
        };
        let limits = self.limits();
        let poles = matches!(
            &*self.surface,
            Surface::Sphere { .. } | Surface::Cone { .. }
        );
        // Two spots on one line of the parameters, as on a circle of
        // latitude, have a path along it and none across, so some paths
        // start on one side of the line and end on the other.
        let aside = [0.0, 0.25, -0.25, 1.0, -1.0];
        let crosses = |path: &[Crossing]| {
            [a, b].iter().all(|row| {
                path.iter()
                    .any(|c| row.contains(&c.from) || row.contains(&c.to))
            })
        };
        ways.iter()
            .map(|way| {
                let paths = (0..64).map(|k| {
                    let from = self.spot(a[pick(k, a.len(), b.len()).0].0, k);
                    let mut to =
                        self.onto(self.spot(b[pick(k, a.len(), b.len()).1].0, 3 * k + 1), from);
                    for i in 0..2 {
                        if let Some(turn) = self.periods[i] {
                            to[i] += if to[i] > from[i] { -turn } else { turn } * way[i];
                        }
                    }
                    let way = less(to, from);
                    let off = aside[(k + k / 5) % 5];
                    let more: Uv = [
                        0.05 * way[0] + off * way[1] * self.scale[1] / self.scale[0],
                        0.05 * way[1] - off * way[0] * self.scale[0] / self.scale[1],
                    ];
                    // Past a pole there is nothing to cross. Past a border
                    // there is the edge that lies on it.
                    let held = |p: Uv| -> Uv {
                        [
                            p[0],
                            if poles {
                                p[1].clamp(limits[1][0], limits[1][1])
                            } else {
                                p[1]
                            },
                        ]
                    };
                    [
                        held(less(from, more)),
                        held([to[0] + more[0], to[1] + more[1]]),
                    ]
                });
                self.clearest(paths, crosses)
            })
            .collect()
    }

    /// How far a face may reach along each parameter past its boundary.
    fn limits(&self) -> [[f64; 2]; 2] {
        const FAR: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];
        let quarter = std::f64::consts::FRAC_PI_2;
        match &*self.surface {
            Surface::Plane(_) | Surface::Cylinder { .. } | Surface::Torus { .. } => [FAR; 2],
            Surface::Cone { r, slope, .. } => {
                let apex = -r / slope;
                let up = self
                    .rows
                    .values()
                    .next()
                    .is_some_and(|row| row.at[0][1] > apex);
                [
                    FAR,
                    if up {
                        [apex, f64::INFINITY]
                    } else {
                        [f64::NEG_INFINITY, apex]
                    },
                ]
            }
            Surface::Sphere { .. } => [FAR, [-quarter, quarter]],
            Surface::Patch(p) => p.domain(),
            Surface::Revolution { range, .. } => [FAR, *range],
        }
    }

    /// A point well inside the part of the face on the left of some sides.
    pub fn interior(&self, mine: &[Side]) -> Option<V> {
        self.interiors(mine).into_iter().next()
    }

    /// Points inside the part of the face on the left of some sides, those
    /// with the most room first.
    pub fn interiors(&self, mine: &[Side]) -> Vec<V> {
        let own: BTreeSet<Side> = mine.iter().copied().collect();
        let limits = self.limits();
        let n = mine.len();
        let mut found: Vec<(f64, Uv)> = Vec::new();
        let mut take = |a: Uv, b: Uv, open: bool| {
            let (path, clear) = self.crossings(a, b);
            if clear < 1.0 {
                return;
            }
            let way = less(b, a);
            let whole = (way[0] * self.scale[0]).hypot(way[1] * self.scale[1]);
            let mut consider = |from: f64, to: f64| {
                let s = 0.5 * (from + to) / whole;
                found.push((to - from, [a[0] + s * way[0], a[1] + s * way[1]]));
            };
            for pair in path.windows(2) {
                if own.contains(&pair[0].to) && own.contains(&pair[1].from) {
                    consider(pair[0].at, pair[1].at);
                }
            }
            // Past the last crossing, up to a pole or a border.
            if open
                && let Some(last) = path.last()
                && own.contains(&last.to)
            {
                consider(last.at, whole);
            }
        };
        for k in 0..24 {
            let a = self.spot(mine[pick(k, n, n).0].0, k);
            let b = self.onto(self.spot(mine[pick(k, n, n).1].0, 3 * k + 1), a);
            let more: Uv = std::array::from_fn(|i| 0.05 * (b[i] - a[i]));
            take(less(a, more), [b[0] + more[0], b[1] + more[1]], false);
        }
        // Straight along each parameter: to its limit, or all the way round.
        for k in 0..8 {
            let a = self.spot(mine[k % n].0, 2 * k);
            for i in 0..2 {
                for (end, sign) in [(0, -1.0), (1, 1.0)] {
                    let mut b = a;
                    b[i] = match self.periods[i] {
                        Some(turn) => a[i] + sign * 1.05 * turn,
                        None if limits[i][end].is_finite() => limits[i][end],
                        None => continue,
                    };
                    let mut start = a;
                    start[i] -= 0.02 * (b[i] - a[i]);
                    take(start, b, self.periods[i].is_none());
                }
            }
        }
        found.sort_by(|a, b| b.0.total_cmp(&a.0));
        // A path may go on round a closed patch, whose parameters do not.
        let held = |uv: Uv| -> Uv {
            std::array::from_fn(|i| match (&*self.surface, self.periods[i]) {
                (Surface::Patch(_), Some(turn)) => {
                    limits[i][0] + (uv[i] - limits[i][0]).rem_euclid(turn)
                }
                _ => uv[i],
            })
        };
        found
            .into_iter()
            .map(|(_, uv)| self.surface.point(held(uv)))
            .collect()
    }
}
