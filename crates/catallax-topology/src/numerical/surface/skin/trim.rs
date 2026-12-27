//! Where the edges of a skin run in the parameters of its faces, and what
//! part of a surface its face covers.

use std::collections::BTreeMap;

use super::carrier::{Carrier, Rail, Uv};
use super::net::{V, cross, dot, mul, norm, sub};
use super::{Skin, SkinRefusal, WallLimit, WallStop, malformed, near};
use catallax_numbers::{Decider, Refusal};

/// One use of an edge: its path across the face, as chords.
#[derive(Clone, Debug)]
pub(super) struct Path {
    pub edge: usize,
    pub face: usize,
    /// Whether the chords run the way the loop does.
    forward: bool,
    /// Each from one station to the next, inside the surface's parameters.
    pub chords: Vec<[Uv; 2]>,
    /// How far the path leaves each chord, in parameters.
    slack: Vec<[f64; 2]>,
}

/// What is at a place of a border: the face there with its outward normal, and
/// the way into it.
struct Side {
    edge: usize,
    chord: usize,
    face: usize,
    point: V,
    normal: V,
    inward: V,
}

impl Path {
    /// The way from the path into its face: left of the way the loop runs, seen
    /// from outside.
    pub fn inward(&self, normal: V, way: V) -> V {
        let left = cross(normal, way);
        if self.forward { left } else { mul(left, -1.0) }
    }
    /// A place on a chord, by the share of it before.
    pub fn at(&self, k: usize, share: f64) -> Uv {
        let [a, b] = self.chords[k];
        std::array::from_fn(|i| a[i] + share * (b[i] - a[i]))
    }
    /// The path at every station.
    pub fn stations(&self) -> impl Iterator<Item = Uv> + '_ {
        let last = self.chords.last().map(|chord| chord[1]);
        self.chords.iter().map(|chord| chord[0]).chain(last)
    }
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
                    chords: Vec::new(),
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
            // The chords that lie on another border, and what is there.
            let mut lies: Vec<Option<Vec<[Side; 2]>>> = Vec::new();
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
                            && self.across(b, s, p)
                            && best.is_none_or(|(least, ..)| away < least)
                        {
                            best = Some((away, b, s));
                        }
                    }
                    let Some((_, b, s)) = best else { break };
                    let sides = [(a, t), (b, s)].map(|(e, t)| self.side(skin, carriers, e, t));
                    let [Some(own), Some(other)] = sides else {
                        break;
                    };
                    found.push([own, other]);
                }
                lies.push((found.len() == 3).then_some(found));
            }
            // A run of them no longer than the join says nothing.
            let step = |k: usize| norm(sub(own[k + 1], own[k]));
            let mut k = 0;
            while k < lies.len() {
                let end = (k..lies.len())
                    .find(|j| lies[*j].is_none())
                    .unwrap_or(lies.len());
                let long: f64 = (k..end).map(step).sum();
                if long > 4.0 * join {
                    for j in k..end {
                        self.join_part(
                            a,
                            j,
                            lies[j].take().unwrap_or_default(),
                            (distance, join),
                            misses,
                        )?;
                    }
                }
                k = end + 1;
            }
        }
        Ok(())
    }

    /// Joins a chord of a border to the borders it lies on, if the skin goes on
    /// there: the other face is on the other side, and tangent.
    fn join_part(
        &mut self,
        a: usize,
        k: usize,
        found: Vec<[Side; 2]>,
        (distance, join): (f64, f64),
        misses: &mut Misses,
    ) -> Result<(), SkinRefusal> {
        // Two faces that face one way on one side of a border lie over each
        // other there and touch: whatever the side, one is in the other's way.
        let over = |[own, other]: &&[Side; 2]| {
            dot(own.normal, other.normal) > 0.0 && dot(own.inward, other.inward) > 0.0
        };
        if let Some([own, other]) = found.iter().find(over) {
            return Err(SkinRefusal::TooFar(WallLimit {
                why: WallStop::Meets,
                faces: [own.face, other.face],
                points: [own.point, other.point],
                largest_mm: None,
            }));
        }
        for [own, other] in &found {
            let turn = norm(sub(own.normal, other.normal));
            if turn * distance.abs() > join {
                return Err(SkinRefusal::Crease {
                    edge: Some(a),
                    face: own.face,
                    point: own.point,
                    parts_mm: turn * distance.abs(),
                });
            }
            misses.note(
                [own.face, other.face],
                norm(sub(own.point, other.point)),
                turn,
            );
        }
        self.joined[a][k] = true;
        for [_, other] in found {
            self.links.push([(a, k), (other.edge, other.chord)]);
        }
        Ok(())
    }

    /// Whether the way from an edge's point to a point runs across the edge:
    /// it is beside it and not past its end.
    fn across(&self, edge: usize, t: f64, p: V) -> bool {
        let way = self.way(edge, t);
        let gap = sub(p, self.rails[edge].at(t));
        let along = dot(gap, way) / norm(way).max(1e-300);
        along.abs() <= 1e-6 + 0.05 * norm(gap)
    }

    /// What is at a place of an edge of one face.
    fn side(&self, skin: &Skin, carriers: &[Carrier], edge: usize, t: f64) -> Option<Side> {
        let path = &self.paths[self.of_edge[edge][0]];
        let at = &self.at[edge];
        let chord = at[1..at.len() - 1].partition_point(|s| *s <= t);
        let share = (t - at[chord]) / (at[chord + 1] - at[chord]);
        let carrier = &carriers[path.face];
        let p = self.rails[edge].at(t);
        let (uv, _) = carrier.foot(p, Some(path.at(chord, share)));
        let side = if skin.faces[path.face].same {
            1.0
        } else {
            -1.0
        };
        let normal = mul(carrier.normal(uv)?, side);
        Some(Side {
            edge,
            chord,
            face: path.face,
            point: carrier.at(uv),
            normal,
            inward: path.inward(normal, self.way(edge, t)),
        })
    }

    /// The way an edge runs at a parameter.
    pub fn way(&self, edge: usize, t: f64) -> V {
        let (at, rail) = (&self.at[edge], &self.rails[edge]);
        let (first, last) = (at[0], at[at.len() - 1]);
        let step = 1e-4 * (last - first);
        sub(
            rail.at((t + step).min(last)),
            rail.at((t - step).max(first)),
        )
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

    /// Puts the edge's stations on its faces, with more stations where a path
    /// bends, and one wherever a path crosses the line where a surface closes.
    ///
    /// A path is followed without a jump: on a surface that closes its
    /// parameter runs on past the end. Each chord is then put back as a whole,
    /// so that none runs across the surface from one end to the other.
    fn walk(
        &mut self,
        e: usize,
        skin: &Skin,
        carriers: &[Carrier],
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let own = self.of_edge[e].clone();
        let allowed = skin.edges[e].tolerance_mm + 0.05;
        let place = |t: f64, path: &Path, before: Option<Uv>| -> Result<Uv, Refusal> {
            let carrier = &carriers[path.face];
            let p = self.rails[e].at(t);
            let start = before.map(|uv| carrier.wrapped(uv));
            let mut found = carrier.foot(p, start);
            if start.is_some() && found.1 > 1e-7 {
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
            Ok(before.map_or(found.0, |before| carrier.onward(found.0, before)))
        };
        let mut rows = Vec::new();
        for &k in &own {
            let path = &self.paths[k];
            let mut before = None;
            let mut row: Vec<Uv> = Vec::new();
            for t in &self.at[e] {
                dec.charge_work(4)?;
                let uv = place(*t, path, before)?;
                before = Some(uv);
                row.push(uv);
            }
            // The first place at a point where a side is one has the
            // parameter of the next.
            let carrier = &carriers[path.face];
            if let Some(axis) = carrier.free_at(row[0]) {
                row[0][axis] = row[1][axis];
                for k in 1..row.len() {
                    row[k] = carrier.onward(row[k], row[k - 1]);
                }
            }
            rows.push(row);
        }
        // Halve the stations where a path is off its chord, and cut it where it
        // crosses a closing line.
        let mut at = self.at[e].clone();
        loop {
            let full = at.len() * 2 > MOST;
            let mut bent = Vec::new();
            for k in 0..at.len() - 1 {
                let crossing = own
                    .iter()
                    .zip(&rows)
                    .enumerate()
                    .find_map(|(n, (path, row))| {
                        let carrier = &carriers[self.paths[*path].face];
                        let (axis, line) = carrier.crossed(row[k], row[k + 1])?;
                        Some((n, axis, line))
                    });
                let mut t = 0.5 * (at[k] + at[k + 1]);
                if let Some((n, axis, line)) = crossing {
                    let (mut low, mut high) = (at[k], at[k + 1]);
                    let rises = rows[n][k + 1][axis] > rows[n][k][axis];
                    for _ in 0..40 {
                        dec.charge_work(4)?;
                        t = 0.5 * (low + high);
                        let uv = place(t, &self.paths[own[n]], Some(rows[n][k]))?;
                        if (uv[axis] < line) == rises {
                            low = t;
                        } else {
                            high = t;
                        }
                    }
                }
                let mut middles = Vec::new();
                let mut off = crossing.is_some();
                for (n, (&path, row)) in own.iter().zip(&rows).enumerate() {
                    dec.charge_work(4)?;
                    let carrier = &carriers[self.paths[path].face];
                    let mut uv = place(t, &self.paths[path], Some(row[k]))?;
                    if let Some((_, axis, line)) = crossing.filter(|(m, ..)| *m == n) {
                        uv[axis] = line;
                    }
                    let domain = carrier.domain();
                    let share = (t - at[k]) / (at[k + 1] - at[k]);
                    off |= !full
                        && (0..2).any(|i| {
                            let chord = row[k][i] + share * (row[k + 1][i] - row[k][i]);
                            (uv[i] - chord).abs() > 1e-4 * (domain[i][1] - domain[i][0])
                        });
                    middles.push((uv, share));
                }
                bent.push((off, t, middles));
            }
            if !bent.iter().any(|(off, ..)| *off) {
                for ((n, &path), row) in own.iter().enumerate().zip(&rows) {
                    let carrier = &carriers[self.paths[path].face];
                    let left = self.paths[path].forward == skin.faces[self.paths[path].face].same;
                    let slack = bent.iter().enumerate().map(|(k, (_, _, middles))| {
                        let (uv, share) = middles[n];
                        std::array::from_fn(|i| {
                            1.5 * (uv[i] - row[k][i] - share * (row[k + 1][i] - row[k][i])).abs()
                        })
                    });
                    self.paths[path].slack = slack.collect();
                    let chords = row.windows(2).map(|p| carrier.placed([p[0], p[1]], left));
                    self.paths[path].chords = chords.collect();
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
                    for ((uv, _), out) in middles.iter().zip(&mut longer) {
                        out.push(*uv);
                    }
                }
            }
            at = next;
            rows = longer;
        }
        self.at[e] = at;
        Ok(())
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
            let ([a, b], slack) = (row.chords[k], row.slack[k]);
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
            (row.chords[k][0], row.chords[k][1], row.forward == same)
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
            let [a, b] = row.chords[k];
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
