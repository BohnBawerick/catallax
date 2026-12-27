//! Where the edges of a skin run in the parameters of its faces, and what
//! part of a surface its face covers.

use super::carrier::{Carrier, Rail, Uv};
use super::net::{V, norm, sub};
use super::{Skin, malformed, near};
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
}

const FEWEST: usize = 24;
const MOST: usize = 768;

impl Trims {
    pub fn new(
        skin: &Skin,
        carriers: &[Carrier],
        join: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut out = Self {
            rails: Vec::new(),
            at: Vec::new(),
            paths: Vec::new(),
            of_face: vec![Vec::new(); skin.faces.len()],
            of_edge: vec![Vec::new(); skin.edges.len()],
            links: Vec::new(),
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
            out.walk(e, skin, carriers, dec)?;
        }
        out.close(join, dec)?;
        Ok(out)
    }

    /// Finds where free borders lie on each other. Every end of a part of one
    /// that lies on another links the parts there.
    fn close(&mut self, join: f64, dec: &mut Decider) -> Result<(), Refusal> {
        let free: Vec<usize> = (0..self.at.len())
            .filter(|e| self.of_edge[*e].len() == 1)
            .collect();
        let rows: Vec<Vec<V>> = free
            .iter()
            .map(|e| self.at[*e].iter().map(|t| self.rails[*e].at(*t)).collect())
            .collect();
        // A border is within a step of its stations.
        let steps: Vec<f64> = rows
            .iter()
            .map(|row| {
                row.windows(2)
                    .map(|p| norm(sub(p[1], p[0])))
                    .fold(0.0, f64::max)
            })
            .collect();
        for (own, &a) in rows.iter().zip(&free) {
            for ((other, &b), step) in rows.iter().zip(&free).zip(&steps) {
                if a == b {
                    continue;
                }
                dec.charge_work(1 + own.len() as u64 / 4)?;
                for (k, p) in own.iter().enumerate() {
                    let far = |q: &V| norm(sub(*q, *p));
                    let near = (0..other.len())
                        .min_by(|i, j| far(&other[*i]).total_cmp(&far(&other[*j])))
                        .expect("an edge has stations");
                    if far(&other[near]) > step + join {
                        continue;
                    }
                    let (away, t) = self.foot(b, near, *p);
                    if away > join {
                        continue;
                    }
                    let on = |at: &[f64], t: f64| -> Vec<usize> {
                        let give = 1e-6 * (at[at.len() - 1] - at[0]);
                        (0..at.len() - 1)
                            .filter(|i| t >= at[*i] - give && t <= at[*i + 1] + give)
                            .collect()
                    };
                    for i in [k.wrapping_sub(1), k] {
                        for j in on(&self.at[b], t) {
                            if i < own.len() - 1 {
                                self.links.push([(a, i), (b, j)]);
                            }
                        }
                    }
                }
            }
        }
        Ok(())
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

    /// Whether a point of the surface is in the face: a path from it first
    /// meets the boundary from the side the face is on.
    pub fn holds(&self, face: usize, same: bool, at: Uv) -> bool {
        for axis in 0..2 {
            for way in [1.0, -1.0] {
                let other = 1 - axis;
                let mut best: Option<(f64, bool)> = None;
                for (path, k) in self.chords(face) {
                    let row = &self.paths[path];
                    let (a, b) = (row.uv[k], row.uv[k + 1]);
                    if (a[other] > at[other]) == (b[other] > at[other]) {
                        continue;
                    }
                    let s = (at[other] - a[other]) / (b[other] - a[other]);
                    let far = way * (a[axis] + s * (b[axis] - a[axis]) - at[axis]);
                    if far < 0.0 || best.is_some_and(|(least, _)| far >= least) {
                        continue;
                    }
                    let turn = if row.forward == same { 1.0 } else { -1.0 };
                    let d = [turn * (b[0] - a[0]), turn * (b[1] - a[1])];
                    let left = [-d[1], d[0]];
                    // From the crossing back to the point.
                    best = Some((far, -way * left[axis] > 0.0));
                }
                if let Some((_, inside)) = best {
                    return inside;
                }
            }
        }
        true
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
