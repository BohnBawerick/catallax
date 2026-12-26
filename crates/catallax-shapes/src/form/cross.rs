//! Whether a closed skin of spline faces runs through itself.
//!
//! Every two points of the skin lie in one part, in two parts that share an
//! edge or a corner, or in two parts that share nothing. Each case has a test
//! on control points that holds for the whole parts:
//!
//! - One part, or two that share an edge: the two make one map from a
//!   rectangle, with the edge inside it. If one projection of its derivatives
//!   has a positive definite symmetric part everywhere, the map is monotone,
//!   so no point is reached twice. The derivatives of a spline are averages of
//!   its control differences, and positive definite matrices stay so when
//!   averaged, so the control differences decide.
//! - Two parts that share a corner: a plane through the corner has one part
//!   on each side.
//! - Two parts that share nothing: a plane has one on each side.
//!
//! Parts that no test settles are halved both ways and looked at again. The
//! tests come true at some size wherever the skin is smooth and clear of
//! itself (compare the subdivision of E. Grinspun and P. Schroder, "Normal
//! bounds for subdivision-surface interference detection", 2001). Parts that
//! are still not settled at a millionth of a face meet or fold.
//!
//! The control points are binary64. Each test keeps a margin far above their
//! rounding.

use super::cage::CageEdge;
use super::faces::FormFace;

type V = [f64; 3];

/// Halvings of a face before two parts count as meeting.
const DEPTH: u32 = 20;
/// The part of a length that rounding may take.
const MARGIN: f64 = 1e-11;

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn scaled(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
fn unit(a: V) -> Option<V> {
    let length = dot(a, a).sqrt();
    (length > 0.0 && length.is_finite()).then(|| scaled(a, 1.0 / length))
}
fn total(points: &[V]) -> V {
    points.iter().fold([0.0; 3], |sum, p| add(sum, *p))
}

/// Where two faces of a skin come together that share no edge or corner
/// there, or where one face folds.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct SkinCrossing {
    /// The two faces, as positions in the skin. A face that folds is named
    /// twice.
    pub faces: [usize; 2],
    /// A point there, in millimetres.
    pub near: [f64; 3],
}

/// A corner of a part: a corner of the skin, a place on one of its edges, or
/// a place inside a face. Equal keys are one point of the skin.
type Key = (u8, u32, u32, u32);

/// A part of a face: a square of its parameters.
struct Part {
    face: usize,
    depth: u32,
    at: [u32; 2],
    /// The spline's control points, where it is one cubic piece here.
    piece: Option<[V; 16]>,
    low: V,
    high: V,
    hull: Vec<V>,
    /// Control vectors of the two derivatives, by steps of this part.
    slopes: [Vec<V>; 2],
    corners: [Key; 4],
}

struct Skin<'a> {
    faces: &'a [FormFace],
    corners: &'a [[usize; 4]],
    /// The edge on each side of each face and whether the face runs along it
    /// the way the edge is listed.
    sides: Vec<[(u32, bool); 4]>,
    size: f64,
}

/// The first two halves of a cubic.
fn halves(p: [V; 4]) -> [[V; 4]; 2] {
    let mid = |a, b| scaled(add(a, b), 0.5);
    let (a, b, c) = (mid(p[0], p[1]), mid(p[1], p[2]), mid(p[2], p[3]));
    let (d, e) = (mid(a, b), mid(b, c));
    let m = mid(d, e);
    [[p[0], a, d, m], [m, e, c, p[3]]]
}

fn quarters(net: &[V; 16]) -> [[V; 16]; 4] {
    let mut out = [[[0.0; 3]; 16]; 4];
    let mut rows = [[[0.0; 3]; 16]; 2];
    for j in 0..4 {
        let parts = halves(std::array::from_fn(|i| net[4 * i + j]));
        for (half, part) in rows.iter_mut().zip(parts) {
            for i in 0..4 {
                half[4 * i + j] = part[i];
            }
        }
    }
    for (h, half) in rows.iter().enumerate() {
        for i in 0..4 {
            let parts = halves(std::array::from_fn(|j| half[4 * i + j]));
            for (k, part) in parts.into_iter().enumerate() {
                out[2 * h + k][4 * i..4 * i + 4].copy_from_slice(&part);
            }
        }
    }
    out
}

impl Skin<'_> {
    fn check(&self) -> Result<(), SkinCrossing> {
        let parts: Vec<Part> = (0..self.faces.len()).map(|f| self.whole(f)).collect();
        for part in &parts {
            self.alone(part)?;
        }
        // Only pairs whose boxes meet, found by sweeping along x and looked
        // at in the order of the faces.
        let mut by_low: Vec<usize> = (0..parts.len()).collect();
        by_low.sort_by(|a, b| parts[*a].low[0].total_cmp(&parts[*b].low[0]));
        let mut near = Vec::new();
        for (i, a) in by_low.iter().enumerate() {
            let reach = parts[*a].high[0] + MARGIN * self.size;
            for b in by_low[i + 1..]
                .iter()
                .take_while(|b| parts[**b].low[0] <= reach)
            {
                if self.meets(&parts[*a], &parts[*b]) {
                    near.push([*a.min(b), *a.max(b)]);
                }
            }
        }
        near.sort_unstable();
        for [a, b] in near {
            self.pair(&parts[a], &parts[b])?;
        }
        Ok(())
    }

    fn key(&self, face: usize, depth: u32, at: [u32; 2]) -> Key {
        let full = 1u32 << DEPTH;
        let [i, j] = at.map(|x| x << (DEPTH - depth));
        let corner = |c: usize| (0, self.corners[face][c] as u32, 0, 0);
        let on = |side: usize, along: u32| {
            let (edge, forward) = self.sides[face][side];
            (1, edge, if forward { along } else { full - along }, 0)
        };
        match (i, j) {
            (0, 0) => corner(0),
            (i, 0) if i == full => corner(1),
            (i, j) if i == full && j == full => corner(2),
            (0, j) if j == full => corner(3),
            (i, 0) => on(0, i),
            (i, j) if i == full => on(1, j),
            (i, j) if j == full => on(2, full - i),
            (0, j) => on(3, full - j),
            (i, j) => (2, face as u32, i, j),
        }
    }

    fn part(
        &self,
        face: usize,
        depth: u32,
        at: [u32; 2],
        piece: Option<[V; 16]>,
        hull: Vec<V>,
        slopes: [Vec<V>; 2],
    ) -> Part {
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for p in &hull {
            for x in 0..3 {
                low[x] = low[x].min(p[x]);
                high[x] = high[x].max(p[x]);
            }
        }
        let corners = [(0, 0), (1, 0), (1, 1), (0, 1)]
            .map(|(di, dj)| self.key(face, depth, [at[0] + di, at[1] + dj]));
        Part {
            face,
            depth,
            at,
            piece,
            low,
            high,
            hull,
            slopes,
            corners,
        }
    }

    fn piece(&self, face: usize, depth: u32, at: [u32; 2], net: [V; 16]) -> Part {
        let along = (0..3)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| sub(net[4 * (i + 1) + j], net[4 * i + j]))
            .collect();
        let across = (0..4)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| sub(net[4 * i + j + 1], net[4 * i + j]))
            .collect();
        self.part(face, depth, at, Some(net), net.to_vec(), [along, across])
    }

    /// A whole face.
    fn whole(&self, face: usize) -> Part {
        let spline = &self.faces[face];
        let n = spline.count;
        if n == 4 {
            let net = std::array::from_fn(|i| spline.controls[i]);
            return self.piece(face, 0, [0, 0], net);
        }
        let p = |i: usize, j: usize| spline.controls[i * n + j];
        let step = |i: usize| 1.0 / (spline.knots[i + 4] - spline.knots[i + 1]);
        let along = (0..n - 1)
            .flat_map(|i| (0..n).map(move |j| (i, j)))
            .map(|(i, j)| scaled(sub(p(i + 1, j), p(i, j)), step(i)))
            .collect();
        let across = (0..n)
            .flat_map(|i| (0..n - 1).map(move |j| (i, j)))
            .map(|(i, j)| scaled(sub(p(i, j + 1), p(i, j)), step(j)))
            .collect();
        self.part(
            face,
            0,
            [0, 0],
            None,
            spline.controls.clone(),
            [along, across],
        )
    }

    fn children(&self, part: &Part) -> [Part; 4] {
        let depth = part.depth + 1;
        let at = |k: usize| {
            [
                2 * part.at[0] + (k / 2) as u32,
                2 * part.at[1] + (k % 2) as u32,
            ]
        };
        if let Some(net) = &part.piece {
            let nets = quarters(net);
            return std::array::from_fn(|k| self.piece(part.face, depth, at(k), nets[k]));
        }
        // A face of several pieces: its cells are parts of one size, so they
        // are single pieces some halvings down.
        let spline = &self.faces[part.face];
        std::array::from_fn(|k| {
            let own = at(k);
            let cells = spline.cells();
            let wide = cells >> depth;
            let first = own.map(|x| x as usize * wide);
            if wide == 1 {
                return self.piece(part.face, depth, own, spline.bezier(first));
            }
            let mut hull = Vec::new();
            let mut slopes = [Vec::new(), Vec::new()];
            for i in first[0]..first[0] + wide {
                for j in first[1]..first[1] + wide {
                    let cell = self.piece(part.face, depth, own, spline.bezier([i, j]));
                    hull.extend(cell.hull);
                    for (all, some) in slopes.iter_mut().zip(cell.slopes) {
                        all.extend(some.into_iter().map(|v| scaled(v, wide as f64)));
                    }
                }
            }
            self.part(part.face, depth, own, None, hull, slopes)
        })
    }

    /// What rounding may have moved a control vector by.
    fn noise(&self) -> f64 {
        1e-14 * self.size
    }

    /// Two parts on the two sides of an edge, as one map.
    fn beside(&self, a: &Part, own: usize, b: &Part, other: usize) -> bool {
        let [mut along, into] = a.from_side(own);
        let [back, away] = b.from_side(other);
        let turned = |v: &V| scaled(*v, -1.0);
        along.extend(back.iter().map(turned));
        let away: Vec<V> = away.iter().map(turned).collect();
        monotone(&along, &[&into, &away], self.noise())
    }

    fn meets(&self, a: &Part, b: &Part) -> bool {
        let room = MARGIN * self.size;
        (0..3).all(|x| a.low[x] <= b.high[x] + room && b.low[x] <= a.high[x] + room)
    }

    fn crossing(&self, a: &Part, b: &Part) -> SkinCrossing {
        let near = std::array::from_fn(|x| (a.low[x] + a.high[x] + b.low[x] + b.high[x]) / 4.0);
        let mut faces = [a.face, b.face];
        faces.sort_unstable();
        SkinCrossing { faces, near }
    }

    fn alone(&self, part: &Part) -> Result<(), SkinCrossing> {
        let [s, t] = &part.slopes;
        if monotone(s, &[t], self.noise()) {
            return Ok(());
        }
        if part.depth == DEPTH {
            return Err(self.crossing(part, part));
        }
        let children = self.children(part);
        for child in &children {
            self.alone(child)?;
        }
        for i in 0..4 {
            for j in i + 1..4 {
                self.pair(&children[i], &children[j])?;
            }
        }
        Ok(())
    }

    fn pair(&self, a: &Part, b: &Part) -> Result<(), SkinCrossing> {
        let mut shared = Vec::new();
        for (i, key) in a.corners.iter().enumerate() {
            if let Some(j) = b.corners.iter().position(|other| other == key) {
                shared.push([i, j]);
            }
        }
        let clear = match shared[..] {
            [] => !self.meets(a, b) || self.apart(a, b, None),
            [[i, _]] => self.apart(a, b, Some(a.corner_point(i))),
            [[i, j], [k, l]] => match (side(i, k), side(j, l)) {
                (Some(own), Some(other)) => self.beside(a, own, b, other),
                _ => false,
            },
            _ => false,
        };
        if clear {
            return Ok(());
        }
        if a.depth == DEPTH {
            return Err(self.crossing(a, b));
        }
        let (left, right) = (self.children(a), self.children(b));
        for a in &left {
            for b in &right {
                self.pair(a, b)?;
            }
        }
        Ok(())
    }

    /// Whether a plane has one part on each side: through `corner`, which
    /// both have, or anywhere.
    fn apart(&self, a: &Part, b: &Part, corner: Option<V>) -> bool {
        let room = MARGIN * self.size;
        let middle = |part: &Part| scaled(total(&part.hull), 1.0 / part.hull.len() as f64);
        let (ma, mb) = (middle(a), middle(b));
        let Some(at) = corner else {
            let normal = |part: &Part| unit(cross(total(&part.slopes[0]), total(&part.slopes[1])));
            return [unit(sub(mb, ma)), normal(a), normal(b)]
                .into_iter()
                .flatten()
                .any(|w| {
                    let range = |part: &Part| {
                        part.hull
                            .iter()
                            .map(|p| dot(w, *p))
                            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                                [lo.min(x), hi.max(x)]
                            })
                    };
                    let (p, q) = (range(a), range(b));
                    p[1] + room < q[0] || q[1] + room < p[0]
                });
        };
        // Every arm from the corner to another control point has to lie on
        // its part's side. Turn the plane towards the arms it fails.
        let mut arms = Vec::with_capacity(a.hull.len() + b.hull.len());
        for (part, sign) in [(a, 1.0), (b, -1.0)] {
            let mut own = 0;
            for p in &part.hull {
                let arm = sub(*p, at);
                if dot(arm, arm).sqrt() <= room {
                    own += 1;
                } else if let Some(arm) = unit(arm) {
                    arms.push(scaled(arm, sign));
                }
            }
            if own != 1 {
                return false;
            }
        }
        let (Some(da), Some(db)) = (unit(sub(ma, at)), unit(sub(mb, at))) else {
            return false;
        };
        let mut w = sub(da, db);
        for _ in 0..32 {
            let Some(n) = unit(w) else { return false };
            let worst = arms
                .iter()
                .min_by(|p, q| dot(n, **p).total_cmp(&dot(n, **q)))
                .expect("two parts have arms");
            let least = dot(n, *worst);
            if least > 1e-7 {
                return true;
            }
            w = add(n, scaled(*worst, 1e-3 - 1.5 * least));
        }
        false
    }
}

impl Part {
    fn corner_point(&self, corner: usize) -> V {
        let n = self.hull.len();
        match &self.piece {
            Some(net) => net[[0, 12, 15, 3][corner]],
            None => {
                // The control points of a whole face or a block of cells.
                let count = n.isqrt();
                if count * count == n && self.depth == 0 {
                    self.hull[[0, n - count, n - 1, count - 1][corner]]
                } else {
                    let cells = (n / 16).isqrt();
                    let cell = [0, (cells - 1) * cells, cells * cells - 1, cells - 1][corner];
                    self.hull[16 * cell + [0, 12, 15, 3][corner]]
                }
            }
        }
    }

    /// The derivatives along a side and away from it into the part. Side
    /// `i` runs from corner `i` to the next.
    fn from_side(&self, side: usize) -> [Vec<V>; 2] {
        let turned = |v: &[V], back: bool| -> Vec<V> {
            if back {
                v.iter().map(|x| scaled(*x, -1.0)).collect()
            } else {
                v.to_vec()
            }
        };
        let [s, t] = &self.slopes;
        match side {
            0 => [turned(s, false), turned(t, false)],
            1 => [turned(t, false), turned(s, true)],
            2 => [turned(s, true), turned(t, true)],
            _ => [turned(t, true), turned(s, false)],
        }
    }
}

/// The side between two corners.
fn side(a: usize, b: usize) -> Option<usize> {
    if (a + 1) % 4 == b {
        Some(a)
    } else if (b + 1) % 4 == a {
        Some(b)
    } else {
        None
    }
}

/// Whether some projection of the derivatives has a positive definite
/// symmetric part, for every mean of `along` with every mean of each set in
/// `across`. The sets in `across` belong to strips of the rectangle beside
/// each other, whose widths are free. `noise` is how far rounding may have
/// moved a vector.
fn monotone(along: &[V], across: &[&[V]], noise: f64) -> bool {
    let Some(first) = unit(total(along)) else {
        return false;
    };
    let normal = across
        .iter()
        .filter_map(|set| unit(cross(first, total(set))))
        .fold([0.0; 3], add);
    let Some(second) = unit(cross(normal, first)) else {
        return false;
    };
    // In parts of the set's longest vector: the least along one direction
    // and the most, either way, along the other.
    let extent = |set: &[V], to: V, side: V| {
        let long = set.iter().map(|v| dot(*v, *v)).fold(0.0, f64::max).sqrt();
        let least = set
            .iter()
            .map(|v| dot(to, *v))
            .fold(f64::INFINITY, f64::min);
        let most = set.iter().map(|v| dot(side, *v).abs()).fold(0.0, f64::max);
        [(least - noise) / long, (most + noise) / long]
    };
    let [a, c] = extent(along, first, second);
    a > MARGIN
        && across.iter().all(|set| {
            let [d, b] = extent(set, second, first);
            if d.is_nan() || d <= MARGIN {
                return false;
            }
            // For some width w of this strip, a w d > ((w b + c) / 2)^2. This
            // is the best one.
            let best = (2.0 * a * d - b * c) / (b * b).max(1e-12);
            let width = best.min(1e6);
            let half = (width * b + c) / 2.0;
            width > 0.0 && a * width * d > half * half * (1.0 + 1e-6)
        })
}

/// Looks for a place where a closed skin runs through itself. The faces are
/// four-sided splines over the unit square, joined along `edges`, and
/// `corners` numbers the corner points of each. Neighbours have to have the
/// same points along an edge.
pub fn skin_crossing(
    faces: &[FormFace],
    corners: &[[usize; 4]],
    edges: &[CageEdge],
) -> Option<SkinCrossing> {
    let mut sides = vec![[(u32::MAX, true); 4]; faces.len()];
    for (e, edge) in edges.iter().enumerate() {
        for (k, forward) in [(0, true), (1, false)] {
            sides[edge.faces[k]][edge.sides[k]] = (e as u32, forward);
        }
    }
    let size = faces
        .iter()
        .flat_map(|face| face.controls.iter().flatten())
        .fold(0.0f64, |size, x| size.max(x.abs()));
    Skin {
        faces,
        corners,
        sides,
        size,
    }
    .check()
    .err()
}
