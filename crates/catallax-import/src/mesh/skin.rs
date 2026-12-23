//! A solid's display triangles, for the questions that take the whole solid:
//! which way it faces and whether it overlaps another. Everything here is
//! measured in binary64 on the triangles; nothing is a proof.

use catallax_numbers::{Decider, Refusal};

use super::bvh::{Bvh, overlap};
use super::{count_along_x, outward_box};

type P = [f64; 3];

/// Two solids overlap when they share a depth of twice this, or twice what
/// their triangles can be off by. The import cap for gaps, in millimetres.
const TOUCH_MM: f64 = 0.01;

/// The triangles of one solid.
pub struct Skin {
    /// Each triangle's positions by number, then as points.
    ids: Vec<[usize; 3]>,
    corners: Vec<[P; 3]>,
    normals: Vec<P>,
    areas: Vec<f64>,
    /// The triangles of each connected surface.
    shells: Vec<Vec<u32>>,
    trees: Vec<Bvh>,
    tree: Bvh,
    bounds: (P, P),
    /// How far the triangles may lie from the faces they stand for.
    slack: f64,
}

fn sub(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] - b[i])
}
fn moved(a: P, d: P, s: f64) -> P {
    std::array::from_fn(|i| a[i] + d[i] * s)
}
fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: P) -> f64 {
    dot(a, a).sqrt()
}

/// The middle of the segment in which two triangles cross.
fn crossing(a: [P; 3], b: [P; 3]) -> Option<P> {
    let mut hits = Vec::new();
    for (s, t) in [(a, b), (b, a)] {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        for i in 0..3 {
            let (p, q) = (s[i], s[(i + 1) % 3]);
            let (h, k) = (dot(sub(p, t[0]), n), dot(sub(q, t[0]), n));
            if h * k >= 0.0 {
                continue;
            }
            let x = moved(p, sub(q, p), h / (h - k));
            let inside = (0..3).all(|j| {
                let (u, v) = (t[j], t[(j + 1) % 3]);
                dot(cross(sub(v, u), sub(x, u)), n) >= 0.0
            });
            if inside {
                hits.push(x);
            }
        }
    }
    let n = hits.len() as f64;
    (!hits.is_empty()).then(|| {
        let sum = hits.iter().fold([0.0; 3], |s, &x| moved(s, x, 1.0));
        sum.map(|x| x / n)
    })
}

impl Skin {
    /// Reads a display mesh: positions, and triangles with the number of the
    /// face each belongs to. `None` when it has no triangle with an area.
    pub fn new(positions: &[P], triangles: &[([usize; 3], usize)]) -> Option<Self> {
        let (mut corners, mut normals, mut areas) = (Vec::new(), Vec::new(), Vec::new());
        let mut kept = Vec::new();
        for &(v, face) in triangles {
            let p = v.map(|v| positions[v]);
            let n = cross(sub(p[1], p[0]), sub(p[2], p[0]));
            let long = norm(n);
            if long.is_finite() && long > 0.0 {
                corners.push(p);
                normals.push(n.map(|x| x / long));
                areas.push(long / 2.0);
                kept.push((v, face));
            }
        }
        if corners.is_empty() {
            return None;
        }
        let boxes: Vec<(P, P)> = corners
            .iter()
            .map(|[a, b, c]| outward_box([a, b, c]))
            .collect();
        let bounds = boxes.iter().fold(
            ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
            |(lo, hi), b| {
                (
                    std::array::from_fn(|i| lo[i].min(b.0[i])),
                    std::array::from_fn(|i| hi[i].max(b.1[i])),
                )
            },
        );
        // Triangles that share a corner are one surface.
        let mut root: Vec<usize> = (0..positions.len()).collect();
        fn find(root: &mut [usize], mut x: usize) -> usize {
            while root[x] != x {
                root[x] = root[root[x]];
                x = root[x];
            }
            x
        }
        for ([a, b, c], _) in &kept {
            for v in [b, c] {
                let (x, y) = (find(&mut root, *a), find(&mut root, *v));
                root[x.max(y)] = x.min(y);
            }
        }
        let mut shells = std::collections::BTreeMap::<usize, Vec<u32>>::new();
        for (t, (v, _)) in kept.iter().enumerate() {
            let shell = find(&mut root, v[0]);
            shells.entry(shell).or_default().push(t as u32);
        }
        let shells: Vec<Vec<u32>> = shells.into_values().collect();
        // Across an edge inside a curved face the surface bulges by about an
        // eighth of the triangles' height times the turn.
        let mut beside = std::collections::BTreeMap::<(usize, usize, usize), usize>::new();
        let mut slack = 0.0f64;
        for (t, (v, face)) in kept.iter().enumerate() {
            for i in 0..3 {
                let (a, b) = (v[i], v[(i + 1) % 3]);
                if let Some(u) = beside.insert((*face, a.min(b), a.max(b)), t) {
                    let turn = libm::acos(dot(normals[t], normals[u]).clamp(-1.0, 1.0));
                    let long = norm(sub(positions[b], positions[a]));
                    slack = slack.max(turn * (areas[t] + areas[u]) / (2.0 * long));
                }
            }
        }
        let trees = shells
            .iter()
            .map(|shell| Bvh::new(shell.iter().map(|&t| boxes[t as usize]).collect()))
            .collect();
        Some(Self {
            ids: kept.iter().map(|k| k.0).collect(),
            corners,
            normals,
            areas,
            shells,
            trees,
            tree: Bvh::new(boxes),
            bounds,
            slack: slack + 1e-9 * norm(sub(bounds.1, bounds.0)),
        })
    }

    fn winding(&self, shell: usize, q: P) -> i64 {
        let members = &self.shells[shell];
        count_along_x(&self.trees[shell], q, |t| {
            self.corners[members[t as usize] as usize]
        })
    }

    /// Whether the material lies inside the solid's surfaces: outer ones face
    /// out and cavities face in. `None` when the triangles do not tell, as for
    /// a surface with holes or one thinner than its triangles are accurate.
    pub fn faces_out(&self) -> Option<bool> {
        let mut told = true;
        for (i, shell) in self.shells.iter().enumerate() {
            let first = self.corners[shell[0] as usize][0];
            let (mut volume, mut area, mut open) = (0.0, 0.0, [0.0; 3]);
            for &t in shell {
                let t = t as usize;
                let [a, b, c] = self.corners[t].map(|p| sub(p, first));
                volume += dot(a, cross(b, c)) / 6.0;
                area += self.areas[t];
                open = moved(open, self.normals[t], self.areas[t]);
            }
            if norm(open) > 1e-6 * area || volume.abs() <= self.slack * area {
                told = false;
                continue;
            }
            let around: i64 = (0..self.shells.len())
                .filter(|&j| j != i)
                .map(|j| self.winding(j, first))
                .sum();
            match around {
                0 if volume > 0.0 => {}
                1 if volume < 0.0 => {}
                _ => return Some(false),
            }
        }
        told.then_some(true)
    }

    /// The depth within which solids of this size only touch.
    fn touch(&self) -> f64 {
        TOUCH_MM.min(1e-3 * norm(sub(self.bounds.1, self.bounds.0)))
    }

    /// The winding number at `q`, by two rays beside each other.
    fn counts(&self, q: P, slack: f64) -> [i64; 2] {
        [[0.0; 3], [0.0, slack / 7.0, slack / 11.0]].map(|d| {
            let q = moved(q, d, 1.0);
            count_along_x(&self.tree, q, |t| self.corners[t as usize])
        })
    }

    /// Whether `q` lies in the material.
    fn holds(&self, q: P, slack: f64) -> bool {
        self.counts(q, slack).into_iter().all(|k| k > 0)
    }

    /// Whether its surfaces pass through each other, such as a cavity through
    /// the outside: beside the crossing, some place is outside the solid twice
    /// or inside it twice. The work is charged to `dec`.
    pub fn crosses_itself(&self, dec: &mut Decider) -> Result<bool, Refusal> {
        let slack = self.slack.max(self.touch());
        let mut visits = 0u64;
        let found = self.tree.pairs(|t, u| {
            visits += 1;
            if visits.is_multiple_of(1024)
                && let Err(refusal) = dec.charge_work(1024)
            {
                return Some(Err(refusal));
            }
            let (t, u) = (t as usize, u as usize);
            if self.ids[t].iter().any(|v| self.ids[u].contains(v)) {
                return None;
            }
            let at = crossing(self.corners[t], self.corners[u])?;
            let (n, m) = (self.normals[t], self.normals[u]);
            [moved(n, m, 1.0), sub(n, m)].into_iter().find_map(|d| {
                let square = dot(d, d);
                [1.0, -1.0].into_iter().find_map(|side| {
                    let q = moved(at, d, side * 4.0 * slack / square);
                    let twice = |k: i64| !(0..=1).contains(&k);
                    (square > 0.04 && self.counts(q, slack).into_iter().all(twice))
                        .then_some(Ok(true))
                })
            })
        });
        dec.charge_work(visits % 1024)?;
        found.unwrap_or(Ok(false))
    }

    /// Whether the two solids share material, beyond what touching solids do
    /// within the import cap and the accuracy of their triangles. The work is
    /// charged to `dec`.
    pub fn overlaps(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        if !overlap(&self.bounds, &other.bounds) {
            return Ok(false);
        }
        let touch = self.touch().min(other.touch());
        let slack = self.slack.max(other.slack).max(touch);
        let shared = |q: P| self.holds(q, slack) && other.holds(q, slack);
        // One inside the other, or both alike: a point just under a surface.
        for (a, b) in [(self, other), (other, self)] {
            for (corners, &normal) in a.corners.iter().zip(&a.normals) {
                dec.charge_work(1)?;
                let sum = corners.iter().fold([0.0; 3], |s, &p| moved(s, p, 1.0));
                let q = moved(sum.map(|x| x / 3.0), normal, -2.0 * slack);
                if overlap(&(q, q), &b.bounds) && shared(q) {
                    return Ok(true);
                }
            }
        }
        // Surfaces that cross: a point under both beside the crossing.
        for (t, corners) in self.corners.iter().enumerate() {
            let [a, b, c] = corners;
            let mut near = Vec::new();
            other.tree.query(&outward_box([a, b, c]), |u| {
                near.push(u as usize);
                true
            });
            dec.charge_work(8 * near.len() as u64 + 1)?;
            for u in near {
                let Some(at) = crossing(*corners, other.corners[u]) else {
                    continue;
                };
                let out = moved(self.normals[t], other.normals[u], 1.0);
                let square = dot(out, out);
                // Faces that touch look opposite ways.
                if square > 0.04 && shared(moved(at, out, -4.0 * slack / square)) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A block 10 wide with a box-shaped cavity from `lo` to `hi`.
    fn hollow(lo: P, hi: P) -> Skin {
        let (mut positions, mut triangles) = (Vec::new(), Vec::new());
        for (shell, (lo, hi)) in [([0.0; 3], [10.0; 3]), (lo, hi)].into_iter().enumerate() {
            let corner =
                |i: usize| std::array::from_fn(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] });
            positions.extend((0..8).map(corner));
            let quads = [
                [0, 2, 3, 1],
                [4, 5, 7, 6],
                [0, 1, 5, 4],
                [2, 6, 7, 3],
                [0, 4, 6, 2],
                [1, 3, 7, 5],
            ];
            for (face, [a, b, c, d]) in quads.into_iter().enumerate() {
                for [p, q, r] in [[a, b, c], [a, c, d]] {
                    let t = if shell == 0 { [p, q, r] } else { [p, r, q] };
                    triangles.push((t.map(|v| v + 8 * shell), face + 6 * shell));
                }
            }
        }
        Skin::new(&positions, &triangles).unwrap()
    }

    #[test]
    fn a_cavity_belongs_inside_and_does_not_cross_the_outside() {
        let dec = &mut Decider::default();
        let inside = hollow([2.0; 3], [5.0; 3]);
        assert_eq!(inside.faces_out(), Some(true));
        assert!(!inside.crosses_itself(dec).unwrap());
        assert_eq!(hollow([12.0; 3], [15.0; 3]).faces_out(), Some(false));
        let through = hollow([2.0; 3], [12.0, 5.0, 5.0]);
        assert!(through.crosses_itself(dec).unwrap());
    }
}
