//! Where the edges of a skin run in the parameters of its faces, and what
//! part of a surface its face covers.

use std::collections::BTreeMap;

use super::carrier::{Carrier, Rail, Uv};
use super::net::{V, mul, norm, sub};
use super::{Skin, SkinRefusal, malformed, near};
use catallax_numbers::{Decider, Refusal};

/// One use of an edge: its path across the face, as chords.
#[derive(Clone, Debug)]
pub(super) struct Path {
    pub edge: usize,
    pub face: usize,
    /// Whether the chords run the way the loop does.
    forward: bool,
    pub uv: Vec<Uv>,
    /// How far the path leaves each chord, in parameters.
    slack: Vec<[f64; 2]>,
}

/// The edges of a skin at their stations, and their paths on the faces.
pub(super) struct Trims {
    pub rails: Vec<Rail>,
    /// The stations of each edge.
    pub at: Vec<Vec<f64>>,
    pub paths: Vec<Path>,
    /// The paths of each face, and of each edge.
    pub of_face: Vec<Vec<usize>>,
    pub of_edge: Vec<Vec<usize>>,
    /// The parts of two free borders, each an edge and a chord, that lie on
    /// each other. The skin goes on there as over a common edge.
    pub links: Vec<[(usize, usize); 2]>,
    /// The chords of each edge that lie on another free border.
    joined: Vec<Vec<bool>>,
}

/// How far, and by how much of a turn, two faces miss each other where they
/// meet.
#[derive(Default)]
pub(super) struct Misses(BTreeMap<[usize; 2], [f64; 2]>);

impl Misses {
    pub fn note(&mut self, mut faces: [usize; 2], gap: f64, turn: f64) {
        faces.sort_unstable();
        let own = self.0.entry(faces).or_default();
        *own = [own[0].max(gap), own[1].max(turn)];
    }
    pub fn of(&self, mut faces: [usize; 2]) -> [f64; 2] {
        faces.sort_unstable();
        self.0.get(&faces).copied().unwrap_or_default()
    }
}

const FEWEST: usize = 24;
const MOST: usize = 768;

impl Trims {
    pub fn new(skin: &Skin, carriers: &[Carrier], dec: &mut Decider) -> Result<Self, Refusal> {
        let mut out = Self {
            rails: Vec::new(),
            at: Vec::new(),
            paths: Vec::new(),
            of_face: vec![Vec::new(); skin.faces.len()],
            of_edge: vec![Vec::new(); skin.edges.len()],
            links: Vec::new(),
            joined: Vec::new(),
        };
        for edge in &skin.edges {
            let rail = Rail::new(&edge.curve)?;
            let [a, b] = edge.range;
            let (first, last) = (rail.breaks[0].at, rail.breaks[rail.breaks.len() - 1].at);
            let give = 1e-9 * (last - first);
            if !(a < b && a >= first - give && b <= last + give) {
                return Err(malformed("an edge's range is not on its curve"));
            }
            let mut stops = vec![a];
            stops.extend(
                rail.breaks
                    .iter()
                    .map(|k| k.at)
                    .filter(|t| *t > a && *t < b),
            );
            stops.push(b);
            let each = FEWEST.div_ceil(stops.len() - 1).max(4);
            let mut row = Vec::new();
            for pair in stops.windows(2) {
                for k in 0..each {
                    row.push(pair[0] + (pair[1] - pair[0]) * k as f64 / each as f64);
                }
            }
            row.push(b);
            out.rails.push(rail);
            out.at.push(row);
        }
        for (f, face) in skin.faces.iter().enumerate() {
            for u in face.loops.iter().flatten() {
                if u.edge >= skin.edges.len() {
                    return Err(malformed("a loop names an edge that is not there"));
                }
                dec.charge_work(16)?;
                out.of_face[f].push(out.paths.len());
                out.of_edge[u.edge].push(out.paths.len());
                out.paths.push(Path {
                    edge: u.edge,
                    face: f,
                    forward: u.forward,
                    uv: Vec::new(),
                    slack: Vec::new(),
                });
            }
        }
        for e in 0..skin.edges.len() {
            if out.of_edge[e].len() > 2 {
                return Err(malformed("an edge belongs to more than two faces"));
            }
            if out.of_edge[e].is_empty() {
                return Err(malformed("an edge belongs to no face"));
            }
            out.walk(e, skin, carriers, dec)?;
        }
        Ok(out)
    }

    /// Whether a chord is a border of the skin: its edge belongs to one face
    /// and lies on no other.
    pub fn free(&self, (path, k): (usize, usize)) -> bool {
        let edge = self.paths[path].edge;
        self.of_edge[edge].len() == 1 && !self.joined[edge][k]
    }

    /// Finds where free borders lie on each other along a length. The skin
    /// goes on there as over a common edge, if it is tangent there as over a
    /// common edge. Borders that only touch at a point stay borders.
    pub fn close(
        &mut self,
        skin: &Skin,
        carriers: &[Carrier],
        distance: f64,
        join: f64,
        misses: &mut Misses,
        dec: &mut Decider,
    ) -> Result<(), SkinRefusal> {
        self.joined = self.at.iter().map(|at| vec![false; at.len() - 1]).collect();
        let free: Vec<usize> = (0..self.at.len())
            .filter(|e| self.of_edge[*e].len() == 1)
            .collect();
        let rows = |trims: &Self| -> Vec<(Vec<V>, f64)> {
            let points = free.iter().map(|e| {
                let rail = &trims.rails[*e];
                let row: Vec<V> = trims.at[*e].iter().map(|t| rail.at(*t)).collect();
                let steps = row.windows(2).map(|p| norm(sub(p[1], p[0])));
                let step = steps.fold(0.0, f64::max);
                (row, step)
            });
            points.collect()
        };
        // A border's parts end where another border ends on it.
        let first = rows(self);
        for (own, &a) in first.iter().zip(&free) {
            let mut at = self.at[a].clone();
            let give = 1e-6 * (at[at.len() - 1] - at[0]);
            for ((other, _), &b) in first.iter().zip(&free) {
                dec.charge_work(1 + own.0.len() as u64 / 4)?;
                if a == b {
                    continue;
                }
                for p in [other[0], other[other.len() - 1]] {
                    if let Some((away, t)) = self.nearest(a, own, p, join)
                        && away <= join
                        && at.iter().all(|s| (s - t).abs() > give)
                    {
                        at.push(t);
                    }
                }
            }
            if at.len() > self.at[a].len() {
                at.sort_by(f64::total_cmp);
                self.at[a] = at;
                self.walk(a, skin, carriers, dec)?;
                self.joined[a] = vec![false; self.at[a].len() - 1];
            }
        }
        let rows = rows(self);
        for ((own, _), &a) in rows.iter().zip(&free) {
            let long: f64 = own.windows(2).map(|p| norm(sub(p[1], p[0]))).sum();
            if long <= 4.0 * join {
                continue;
            }
            for k in 0..own.len() - 1 {
                let [low, high] = [self.at[a][k], self.at[a][k + 1]];
                let mut found = Vec::new();
                for share in [0.02, 0.5, 0.98] {
                    let t = low + share * (high - low);
                    let p = self.rails[a].at(t);
                    let mut best: Option<(f64, usize, f64)> = None;
                    for (other, &b) in rows.iter().zip(&free) {
                        dec.charge_work(1 + other.0.len() as u64 / 4)?;
                        if a == b {
                            continue;
                        }
                        if let Some((away, s)) = self.nearest(b, other, p, join)
                            && away <= join
                            && best.is_none_or(|(least, ..)| away < least)
                        {
                            best = Some((away, b, s));
                        }
                    }
                    let Some((_, b, s)) = best else { break };
                    found.push((t, b, s));
                }
                if found.len() < 3 {
                    continue;
                }
                for &(t, b, s) in &found {
                    let [own, other] =
                        [(a, t), (b, s)].map(|(e, t)| self.side(skin, carriers, e, t));
                    let (Some((f, p, m)), Some((g, q, n))) = (own, other) else {
                        continue;
                    };
                    let turn = norm(sub(m, n));
                    if turn * distance.abs() > join {
                        return Err(SkinRefusal::Crease {
                            edge: Some(a),
                            face: f,
                            point: p,
                            parts_mm: turn * distance.abs(),
                        });
                    }
                    misses.note([f, g], norm(sub(p, q)), turn);
                }
                self.joined[a][k] = true;
                for (_, b, s) in found {
                    let last = self.at[b].len() - 2;
                    let j = self.at[b]
                        .partition_point(|t| *t <= s)
                        .saturating_sub(1)
                        .min(last);
                    self.links.push([(a, k), (b, j)]);
                }
            }
        }
        Ok(())
    }

    /// The face an edge of one face is on, the edge's point at a parameter on
    /// it, and the face's outward normal there.
    fn side(&self, skin: &Skin, carriers: &[Carrier], e: usize, t: f64) -> Option<(usize, V, V)> {
        let path = &self.paths[self.of_edge[e][0]];
        let at = &self.at[e];
        let k = at[1..at.len() - 1].partition_point(|s| *s <= t);
        let s = (t - at[k]) / (at[k + 1] - at[k]);
        let start =
            std::array::from_fn(|i| path.uv[k][i] + s * (path.uv[k + 1][i] - path.uv[k][i]));
        let carrier = &carriers[path.face];
        let (uv, _) = carrier.foot(self.rails[e].at(t), Some(start));
        let side = if skin.faces[path.face].same {
            1.0
        } else {
            -1.0
        };
        Some((path.face, carrier.at(uv), mul(carrier.normal(uv)?, side)))
    }

    /// The point of an edge nearest to a point and how far it is, if it can be
    /// within a distance: the stations tell.
    fn nearest(
        &self,
        edge: usize,
        (row, step): &(Vec<V>, f64),
        p: V,
        far: f64,
    ) -> Option<(f64, f64)> {
        let away = |i: &usize| norm(sub(row[*i], p));
        let near = (0..row.len()).min_by(|i, j| away(i).total_cmp(&away(j)))?;
        (away(&near) <= step + far).then(|| self.foot(edge, near, p))
    }

    /// The point of an edge nearest to a point, about a station: how far it
    /// is and where.
    fn foot(&self, edge: usize, near: usize, p: V) -> (f64, f64) {
        let (row, rail) = (&self.at[edge], &self.rails[edge]);
        let far = |t: f64| norm(sub(rail.at(t), p));
        let mut low = row[near.saturating_sub(1)];
        let mut high = row[(near + 1).min(row.len() - 1)];
        for _ in 0..40 {
            let third = (high - low) / 3.0;
            if far(low + third) < far(high - third) {
                high -= third;
            } else {
                low += third;
            }
        }
        let t = 0.5 * (low + high);
        (far(t), t)
    }

    /// Puts the edge's stations on its faces, with more stations where a
    /// path bends.
    fn walk(
        &mut self,
        e: usize,
        skin: &Skin,
        carriers: &[Carrier],
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let own = self.of_edge[e].clone();
        let allowed = skin.edges[e].tolerance_mm + 0.05;
        let seam = own.len() == 2 && self.paths[own[0]].face == self.paths[own[1]].face;
        let place = |t: f64, path: &Path, before: Option<Uv>| -> Result<Uv, Refusal> {
            let carrier = &carriers[path.face];
            let p = self.rails[e].at(t);
            let mut found = carrier.foot(p, before);
            if before.is_some() && found.1 > 1e-7 {
                let fresh = carrier.foot(p, None);
                if fresh.1 < found.1 {
                    found = fresh;
                }
            }
            if found.1 > allowed {
                return Err(malformed(format!(
                    "an edge is {:.3} mm off its face near {}",
                    found.1,
                    near(p)
                )));
            }
            Ok(found.0)
        };
        let mut rows = Vec::new();
        for &k in &own {
            let path = &self.paths[k];
            let mut before = None;
            let mut row = Vec::new();
            for t in &self.at[e] {
                dec.charge_work(4)?;
                let mut uv = place(*t, path, before)?;
                self.near_side(&mut uv, before, &carriers[path.face]);
                before = Some(uv);
                row.push(uv);
            }
            rows.push(row);
        }
        // Halve the stations where a path is off its chord.
        let mut at = self.at[e].clone();
        loop {
            let mut bent = Vec::new();
            for k in 0..at.len() - 1 {
                let t = 0.5 * (at[k] + at[k + 1]);
                let mut middles = Vec::new();
                let mut off = false;
                for (&path, row) in own.iter().zip(&rows) {
                    dec.charge_work(4)?;
                    let carrier = &carriers[self.paths[path].face];
                    let mut uv = place(t, &self.paths[path], Some(row[k]))?;
                    self.near_side(&mut uv, Some(row[k]), carrier);
                    let domain = carrier.domain();
                    off |= (0..2).any(|i| {
                        (uv[i] - 0.5 * (row[k][i] + row[k + 1][i])).abs()
                            > 1e-4 * (domain[i][1] - domain[i][0])
                    });
                    middles.push(uv);
                }
                bent.push((off, t, middles));
            }
            if at.len() * 2 > MOST || !bent.iter().any(|(off, ..)| *off) {
                for ((n, &path), row) in own.iter().enumerate().zip(&rows) {
                    let slack = bent
                        .iter()
                        .enumerate()
                        .map(|(k, (_, _, middles))| {
                            std::array::from_fn(|i| {
                                1.5 * (middles[n][i] - 0.5 * (row[k][i] + row[k + 1][i])).abs()
                            })
                        })
                        .collect();
                    self.paths[path].uv = row.clone();
                    self.paths[path].slack = slack;
                }
                break;
            }
            let mut next = Vec::new();
            let mut longer = vec![Vec::new(); own.len()];
            for k in 0..at.len() {
                next.push(at[k]);
                for (row, out) in rows.iter().zip(&mut longer) {
                    out.push(row[k]);
                }
                if let Some((true, t, middles)) = bent.get(k) {
                    next.push(*t);
                    for (uv, out) in middles.iter().zip(&mut longer) {
                        out.push(*uv);
                    }
                }
            }
            at = next;
            rows = longer;
        }
        self.at[e] = at;
        if seam {
            self.part_seam(&own, &skin.faces[self.paths[own[0]].face].same, carriers);
        }
        Ok(())
    }

    /// On a surface that closes on itself a point of the closing line has two
    /// places. A path keeps to the one it came along.
    fn near_side(&self, uv: &mut Uv, before: Option<Uv>, carrier: &Carrier) {
        let Some(before) = before else { return };
        let domain = carrier.domain();
        for k in 0..2 {
            let [a, b] = domain[k];
            if carrier.closed[k] && (uv[k] - before[k]).abs() > 0.5 * (b - a) {
                if uv[k] <= a + 1e-7 * (b - a) {
                    uv[k] = b;
                } else if uv[k] >= b - 1e-7 * (b - a) {
                    uv[k] = a;
                }
            }
        }
    }

    /// A face that uses an edge twice is cut there: each use runs along the
    /// side that has the face on its left.
    fn part_seam(&mut self, own: &[usize], same: &bool, carriers: &[Carrier]) {
        for &k in own {
            let carrier = &carriers[self.paths[k].face];
            let domain = carrier.domain();
            let row = &self.paths[k].uv;
            let way = if self.paths[k].forward == *same {
                1.0
            } else {
                -1.0
            };
            let turn: Uv = std::array::from_fn(|i| way * (row[row.len() - 1][i] - row[0][i]));
            for axis in 0..2 {
                let [a, b] = domain[axis];
                let on = |x: f64| x <= a + 1e-7 * (b - a) || x >= b - 1e-7 * (b - a);
                if carrier.closed[axis] && row.iter().all(|uv| on(uv[axis])) {
                    // Left of the way is (-dv, du).
                    let inward = if axis == 0 { -turn[1] } else { turn[0] };
                    let side = if inward > 0.0 { a } else { b };
                    for uv in &mut self.paths[k].uv {
                        uv[axis] = side;
                    }
                    break;
                }
            }
        }
    }

    /// The chords that touch a rectangle, and whether one runs through its
    /// inside.
    pub fn touching(
        &self,
        part: [[f64; 2]; 2],
        from: impl Iterator<Item = (usize, usize)>,
    ) -> (Vec<(usize, usize)>, bool) {
        let give: [f64; 2] = std::array::from_fn(|k| {
            1e-7 * (part[k][1] - part[k][0]) + 1e-13 * (part[k][0].abs() + part[k][1].abs())
        });
        let mut out = Vec::new();
        let mut through = false;
        for (path, k) in from {
            let row = &self.paths[path];
            let (a, b, slack) = (row.uv[k], row.uv[k + 1], row.slack[k]);
            if meets(a, b, part, std::array::from_fn(|i| slack[i] + give[i])) {
                out.push((path, k));
                through |= meets(
                    a,
                    b,
                    part,
                    std::array::from_fn(|i| {
                        // A path along a border is not inside.
                        if slack[i] <= 10.0 * give[i] {
                            -give[i]
                        } else {
                            slack[i]
                        }
                    }),
                );
            }
        }
        (out, through)
    }

    /// Every chord of a face.
    pub fn chords(&self, face: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.of_face[face]
            .iter()
            .flat_map(|path| (0..self.paths[*path].slack.len()).map(move |k| (*path, k)))
    }

    /// Whether a point of the surface is in the face. A straight way from it to
    /// the middle of a chord first meets the boundary from the side the face
    /// is on, or from the other.
    pub fn holds(&self, face: usize, same: bool, at: Uv) -> bool {
        let ends = |(path, k): (usize, usize)| {
            let row = &self.paths[path];
            (row.uv[k], row.uv[k + 1], row.forward == same)
        };
        for goal in self.chords(face) {
            let (a, b, _) = ends(goal);
            let way: Uv = std::array::from_fn(|i| 0.5 * (a[i] + b[i]) - at[i]);
            // Left of the way, or not: a point on it is on one side.
            let left = |p: Uv| way[0] * (p[1] - at[1]) - way[1] * (p[0] - at[0]);
            let mut best: Option<(f64, f64)> = None;
            for chord in self.chords(face) {
                let (a, b, forward) = ends(chord);
                let (s, t) = (left(a), left(b));
                if (s > 0.0) == (t > 0.0) {
                    continue;
                }
                let share = s / (s - t);
                let on: Uv = std::array::from_fn(|i| a[i] + share * (b[i] - a[i]) - at[i]);
                let far = on[0] * way[0] + on[1] * way[1];
                if far < 0.0 || best.is_some_and(|(least, _)| far >= least) {
                    continue;
                }
                let turn = if forward { 1.0 } else { -1.0 };
                let d = [b[0] - a[0], b[1] - a[1]];
                best = Some((far, turn * (d[1] * on[0] - d[0] * on[1])));
            }
            if let Some((_, side)) = best
                && side.abs() > 0.0
            {
                return side > 0.0;
            }
        }
        // A face without a border is all of its surface.
        true
    }

    /// The parts of a line of one parameter that are in a face, as ranges of
    /// the other.
    pub fn inside(
        &self,
        face: usize,
        same: bool,
        axis: usize,
        at: f64,
        all: [f64; 2],
    ) -> Vec<[f64; 2]> {
        let other = 1 - axis;
        let mut stops = all.to_vec();
        for (path, k) in self.chords(face) {
            let row = &self.paths[path];
            let (a, b) = (row.uv[k], row.uv[k + 1]);
            if (a[axis] > at) != (b[axis] > at) {
                let s = (at - a[axis]) / (b[axis] - a[axis]);
                stops.push((a[other] + s * (b[other] - a[other])).clamp(all[0], all[1]));
            }
        }
        stops.sort_by(f64::total_cmp);
        let parts = stops.windows(2).map(|p| [p[0], p[1]]);
        parts
            .filter(|[a, b]| {
                let mut uv = [0.5 * (a + b); 2];
                uv[axis] = at;
                b - a > 1e-9 * (all[1] - all[0]) && self.holds(face, same, uv)
            })
            .collect()
    }
}

/// Whether a chord meets a rectangle that is grown on every side.
fn meets(a: Uv, b: Uv, part: [[f64; 2]; 2], grown: [f64; 2]) -> bool {
    let mut range = [0.0f64, 1.0f64];
    for k in 0..2 {
        let [low, high] = [part[k][0] - grown[k], part[k][1] + grown[k]];
        let d = b[k] - a[k];
        if d.abs() <= 1e-300 {
            if a[k] < low || a[k] > high {
                return false;
            }
        } else {
            let (s, t) = ((low - a[k]) / d, (high - a[k]) / d);
            range = [range[0].max(s.min(t)), range[1].min(s.max(t))];
        }
    }
    range[0] <= range[1]
}
