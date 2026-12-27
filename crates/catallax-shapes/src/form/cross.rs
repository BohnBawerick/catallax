//! Whether a closed skin of spline faces runs through itself.
//!
//! Every two points of the skin lie in one part, in two parts that share an
//! edge or a corner, or in two parts that share nothing. Each case has a test
//! on control points that holds for the whole parts:
//!
//! - One part, or two that share an edge: the two make one map from a
//!   rectangle, with the edge inside it, whose derivatives are never parallel
//!   (`independent.rs`). Their lengths do not matter: a thin wall takes no
//!   more parts than a thick one of the same shape.
//! - Two parts that share a corner: a plane through the corner has one part
//!   on each side.
//! - Two parts that share nothing: a plane has one on each side, or a bent
//!   sheet does that follows one of them. Two sides of a thin curved wall, or
//!   two ribbons beside each other on its rim, need few parts with the sheet.
//!   With planes they need many, since a plane leaves the wall as soon as it
//!   bends by its thickness.
//!
//! Of parts that no test settles one is halved and looked at again: the
//! larger, or where parts join, the one that turns the most, and across that
//! turn. So a thin rim is cut into strips along it and not into squares as
//! small as it is thin. Parts of unlike size that share a piece of a side are
//! halved until they share a whole one. The tests come true at some size
//! wherever the skin is smooth and clear of itself (compare the subdivision of
//! E. Grinspun and P. Schroder, "Normal bounds for subdivision-surface
//! interference detection", 2001). Parts that cannot be halved further meet or
//! fold.
//!
//! The control points are binary64. Each test keeps a margin far above their
//! rounding. Every part and every pair looked at is charged.

use super::cage::CageEdge;
use super::faces::FormFace;
use crate::float_vector::{V, add, cross, dot, length, scaled, sub, unit};
use crate::independent::common_side;
use catallax_numbers::{Decider, Refusal};

/// Halvings of a face, each way, before two parts count as meeting.
const DEPTH: u32 = 28;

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

/// Why the search ended early.
enum Stop {
    Crossing(SkinCrossing),
    Refused(Refusal),
}

impl From<Refusal> for Stop {
    fn from(refusal: Refusal) -> Self {
        Self::Refused(refusal)
    }
}

/// A corner of a part: a corner of the skin, a place on one of its edges, or
/// a place inside a face. Equal keys are one point of the skin.
type Key = (u8, u32, u32, u32);

/// A side of a part: the line of the skin it lies on, and from where to where.
/// Two sides on one line have it by the same measure.
#[derive(Clone, Copy, PartialEq)]
struct Side {
    line: (u8, u32, u32),
    from: u32,
    to: u32,
}

/// How two parts touch by the way the skin is joined.
enum Contact {
    None,
    /// Only at this corner of both.
    Corner(V),
    /// Along the whole of a side of each.
    Side([usize; 2]),
    /// One part's side is longer, or a corner of one lies on a side of the
    /// other. That part has to be halved along the side.
    Uneven {
        second: bool,
        axis: usize,
    },
    /// In more than one place.
    Much,
}

/// A part of a face: a rectangle of its parameters, halved so many times each
/// way.
struct Part {
    face: usize,
    depth: [u32; 2],
    at: [u32; 2],
    /// The spline's control points, where it is one cubic piece here.
    piece: Option<[V; 16]>,
    low: V,
    high: V,
    hull: Vec<V>,
    /// Control vectors of the two derivatives, by steps of this part. In a
    /// piece, three rows of four and four rows of three.
    slopes: [Vec<V>; 2],
    /// How far rounding may have moved one of those.
    noise: [f64; 2],
    /// How long the part is each way.
    long: [f64; 2],
    corners: [Key; 4],
    ends: [V; 4],
}

struct Skin<'a> {
    faces: &'a [FormFace],
    corners: &'a [[usize; 4]],
    /// The edge on each side of each face and whether the face runs along it
    /// the way the edge is listed.
    sides: Vec<[(u32, bool); 4]>,
    size: f64,
}

/// The two halves of a net of `rows` by `columns` Bezier control points, cut
/// across `axis`.
fn halved(net: &[V], [rows, columns]: [usize; 2], axis: usize) -> [Vec<V>; 2] {
    let (lines, count) = if axis == 0 {
        (columns, rows)
    } else {
        (rows, columns)
    };
    let at = |line: usize, i: usize| {
        if axis == 0 {
            i * columns + line
        } else {
            line * columns + i
        }
    };
    let mut halves = [net.to_vec(), net.to_vec()];
    for line in 0..lines {
        let mut row = [[0.0; 3]; 4];
        for (i, p) in row[..count].iter_mut().enumerate() {
            *p = net[at(line, i)];
        }
        for step in 1..count {
            for i in 0..count - step {
                row[i] = scaled(add(row[i], row[i + 1]), 0.5);
            }
            halves[0][at(line, step)] = row[0];
            halves[1][at(line, count - 1 - step)] = row[count - 1 - step];
        }
    }
    halves
}

impl Skin<'_> {
    fn check(&self, dec: &mut Decider) -> Result<(), Stop> {
        let parts: Vec<Part> = (0..self.faces.len())
            .map(|f| self.block(f, [0, 0], [0, 0]))
            .collect();
        for part in &parts {
            self.alone(part, dec)?;
        }
        // Only pairs whose boxes meet, found by sweeping along x and looked
        // at in the order of the faces.
        let mut by_low: Vec<usize> = (0..parts.len()).collect();
        by_low.sort_by(|a, b| parts[*a].low[0].total_cmp(&parts[*b].low[0]));
        let mut near = Vec::new();
        for (i, a) in by_low.iter().enumerate() {
            let reach = parts[*a].high[0] + self.room();
            for b in by_low[i + 1..]
                .iter()
                .take_while(|b| parts[**b].low[0] <= reach)
            {
                dec.charge_work(1)?;
                if self.meets(&parts[*a], &parts[*b]) {
                    near.push([*a.min(b), *a.max(b)]);
                }
            }
        }
        near.sort_unstable();
        for [a, b] in near {
            self.pair(&parts[a], &parts[b], dec)?;
        }
        Ok(())
    }

    fn key(&self, face: usize, [i, j]: [u32; 2]) -> Key {
        let full = 1u32 << DEPTH;
        let corner = |c: usize| (0, self.corners[face][c] as u32, 0, 0);
        let on = |side: usize, along: u32| {
            let (edge, along) = self.on_edge(face, side, along);
            (1, edge, along, 0)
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

    /// The edge on a side of a face, and a place along the side as the edge
    /// measures it.
    fn on_edge(&self, face: usize, side: usize, along: u32) -> (u32, u32) {
        let (edge, forward) = self.sides[face][side];
        let full = 1u32 << DEPTH;
        (edge, if forward { along } else { full - along })
    }

    /// Side `side` of a part, from corner `side` to the next.
    fn side(&self, part: &Part, side: usize) -> Side {
        let full = 1u32 << DEPTH;
        let [u, v] = part.range();
        let (run, across) = if side.is_multiple_of(2) {
            (u, v)
        } else {
            (v, u)
        };
        let place = across[usize::from(side == 1 || side == 2)];
        let outer = [0, full, full, 0][side];
        if place != outer {
            let kind = 2 + (side % 2) as u8;
            return Side {
                line: (kind, part.face as u32, place),
                from: run[0],
                to: run[1],
            };
        }
        let along = |x: u32| if side < 2 { x } else { full - x };
        let (edge, a) = self.on_edge(part.face, side, along(run[0]));
        let (_, b) = self.on_edge(part.face, side, along(run[1]));
        Side {
            line: (1, edge, 0),
            from: a.min(b),
            to: a.max(b),
        }
    }

    fn contact(&self, a: &Part, b: &Part) -> Contact {
        let own: [Side; 4] = std::array::from_fn(|k| self.side(a, k));
        let other: [Side; 4] = std::array::from_fn(|k| self.side(b, k));
        let mut joined = None;
        for (i, p) in own.iter().enumerate() {
            for (j, q) in other.iter().enumerate() {
                if p.line == q.line && p.from.max(q.from) < p.to.min(q.to) {
                    if joined.is_some() {
                        return Contact::Much;
                    }
                    joined = Some([i, j]);
                }
            }
        }
        let shared: Vec<usize> = (0..4)
            .filter(|i| b.corners.contains(&a.corners[*i]))
            .collect();
        if let Some([i, j]) = joined {
            let [p, q] = [own[i], other[j]];
            if p != q {
                let second = q.to - q.from > p.to - p.from;
                let axis = if second { j } else { i } % 2;
                return Contact::Uneven { second, axis };
            }
            return if shared.len() == 2 {
                Contact::Side([i, j])
            } else {
                Contact::Much
            };
        }
        // A corner of one on a side of the other, away from its ends.
        let lies = |key: &Key, side: &Side| {
            let along = match (key.0, side.line.0) {
                (1, 1) if side.line.1 == key.1 => key.2,
                (2, 2) if side.line == (2, key.1, key.3) => key.2,
                (2, 3) if side.line == (3, key.1, key.2) => key.3,
                _ => return false,
            };
            side.from < along && along < side.to
        };
        for (second, corners, sides) in [(true, &a.corners, &other), (false, &b.corners, &own)] {
            for (k, side) in sides.iter().enumerate() {
                if corners.iter().any(|key| lies(key, side)) {
                    return Contact::Uneven {
                        second,
                        axis: k % 2,
                    };
                }
            }
        }
        match shared[..] {
            [] => Contact::None,
            [i] => Contact::Corner(a.ends[i]),
            _ => Contact::Much,
        }
    }

    /// The part at `at` after `depth` halvings each way, from what its shape
    /// is read off.
    fn part(&self, face: usize, depth: [u32; 2], at: [u32; 2], shape: Shape) -> Part {
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for p in &shape.hull {
            for x in 0..3 {
                low[x] = low[x].min(p[x]);
                high[x] = high[x].max(p[x]);
            }
        }
        let mut part = Part {
            face,
            depth,
            at,
            piece: shape.piece,
            low,
            high,
            hull: shape.hull,
            slopes: shape.slopes,
            noise: shape.noise,
            long: shape.long,
            corners: [(0, 0, 0, 0); 4],
            ends: shape.ends,
        };
        let [u, v] = part.range();
        part.corners = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]]
            .map(|corner| self.key(face, corner));
        part
    }

    /// A block of whole cubic pieces of a face.
    fn block(&self, face: usize, depth: [u32; 2], at: [u32; 2]) -> Part {
        let spline = &self.faces[face];
        let cells = spline.cells();
        let wide = depth.map(|depth| cells >> depth);
        let first: [usize; 2] = std::array::from_fn(|k| at[k] as usize * wide[k]);
        let noise = [self.noise(); 2];
        if wide == [1, 1] {
            let net = if cells == 1 {
                std::array::from_fn(|i| spline.controls[i])
            } else {
                spline.bezier(first)
            };
            return self.part(face, depth, at, Shape::of(net, noise));
        }
        // The spline's own control points that these pieces have, which are far
        // fewer than those of each piece.
        let firsts: Vec<usize> = spline.spans().map(|(first, _)| first).collect();
        let range: [std::ops::Range<usize>; 2] =
            std::array::from_fn(|k| firsts[first[k]]..firsts[first[k] + wide[k] - 1] + 4);
        let n = spline.count;
        let p = |i: usize, j: usize| spline.controls[i * n + j];
        let step = |i: usize| 1.0 / (spline.knots[i + 4] - spline.knots[i + 1]);
        let [rows, columns] = range;
        let grid = |rows: std::ops::Range<usize>, columns: std::ops::Range<usize>| {
            rows.flat_map(move |i| columns.clone().map(move |j| (i, j)))
        };
        let slopes: [Vec<V>; 2] = [
            grid(rows.start..rows.end - 1, columns.clone())
                .map(|(i, j)| scaled(sub(p(i + 1, j), p(i, j)), step(i)))
                .collect(),
            grid(rows.clone(), columns.start..columns.end - 1)
                .map(|(i, j)| scaled(sub(p(i, j + 1), p(i, j)), step(j)))
                .collect(),
        ];
        let long = [
            grid(rows.start..rows.end - 1, columns.clone())
                .map(|(i, j)| length(sub(p(i + 1, j), p(i, j))))
                .sum::<f64>()
                / columns.len() as f64,
            grid(rows.clone(), columns.start..columns.end - 1)
                .map(|(i, j)| length(sub(p(i, j + 1), p(i, j))))
                .sum::<f64>()
                / rows.len() as f64,
        ];
        let corner = |i: usize, j: usize| {
            let net = spline.bezier([first[0] + i * (wide[0] - 1), first[1] + j * (wide[1] - 1)]);
            net[12 * i + 3 * j]
        };
        let whole = Shape {
            piece: None,
            hull: grid(rows, columns).map(|(i, j)| p(i, j)).collect(),
            slopes,
            noise: noise.map(|noise| noise * cells as f64),
            long,
            ends: [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)],
        };
        self.part(face, depth, at, whole)
    }

    /// The two halves across `axis`, or across the other where this one
    /// cannot be halved further. A face is cut into its cubic pieces first.
    fn cut(&self, part: &Part, axis: usize) -> Option<[Part; 2]> {
        let cells = self.faces[part.face].cells();
        let axis = [axis, 1 - axis].into_iter().find(|k| {
            if part.piece.is_some() {
                part.depth[*k] < DEPTH
            } else {
                cells >> part.depth[*k] > 1
            }
        })?;
        let mut depth = part.depth;
        depth[axis] += 1;
        let at = |half: u32| {
            let mut at = part.at;
            at[axis] = 2 * at[axis] + half;
            at
        };
        let Some(net) = &part.piece else {
            return Some([0, 1].map(|half| self.block(part.face, depth, at(half))));
        };
        let nets = halved(net, [4, 4], axis);
        let along = halved(&part.slopes[0], [3, 4], axis);
        let across = halved(&part.slopes[1], [4, 3], axis);
        let mut noise = part.noise;
        noise[axis] /= 2.0;
        let mut half = 0;
        Some([(along, 0), (across, 1)].into_iter().fold(
            nets.map(|net| {
                half += 1;
                let net: [V; 16] = std::array::from_fn(|i| net[i]);
                self.part(part.face, depth, at(half - 1), Shape::of(net, noise))
            }),
            |mut parts, (slopes, k)| {
                // Halved with the part, the derivatives keep the digits that
                // the points no longer have.
                for (part, slopes) in parts.iter_mut().zip(slopes) {
                    let by = if k == axis { 0.5 } else { 1.0 };
                    part.slopes[k] = slopes.into_iter().map(|v| scaled(v, by)).collect();
                }
                parts
            },
        ))
    }

    /// What rounding may have moved a control vector of a cubic piece by.
    fn noise(&self) -> f64 {
        1e-14 * self.size
    }

    /// What rounding may take from the distance of two parts.
    fn room(&self) -> f64 {
        2e-14 * self.size
    }

    /// Two parts on the two sides of an edge, as one map.
    fn beside(&self, a: &Part, own: usize, b: &Part, other: usize) -> bool {
        let [mut along, into] = a.seen_from(own);
        let [back, away] = b.seen_from(other);
        let turned = |(v, noise): (V, f64)| (scaled(v, -1.0), noise);
        along.extend(back.into_iter().map(turned));
        let mut across = into;
        across.extend(away.into_iter().map(turned));
        common_side(&along, &across).is_some()
    }

    fn meets(&self, a: &Part, b: &Part) -> bool {
        let room = self.room();
        (0..3).all(|x| a.low[x] <= b.high[x] + room && b.low[x] <= a.high[x] + room)
    }

    fn crossing(&self, a: &Part, b: &Part) -> Stop {
        let near = std::array::from_fn(|x| (a.low[x] + a.high[x] + b.low[x] + b.high[x]) / 4.0);
        let mut faces = [a.face, b.face];
        faces.sort_unstable();
        Stop::Crossing(SkinCrossing { faces, near })
    }

    fn alone(&self, part: &Part, dec: &mut Decider) -> Result<(), Stop> {
        dec.charge_work(part.hull.len() as u64)?;
        let [s, t] = [0, 1].map(|k| {
            part.slopes[k]
                .iter()
                .map(|v| (*v, part.noise[k]))
                .collect::<Vec<_>>()
        });
        if common_side(&s, &t).is_some() {
            return Ok(());
        }
        let turns = part.turns();
        let axis = usize::from(turns[1] > turns[0]);
        let Some([a, b]) = self.cut(part, axis) else {
            return Err(self.crossing(part, part));
        };
        self.alone(&a, dec)?;
        self.alone(&b, dec)?;
        self.pair(&a, &b, dec)
    }

    fn pair(&self, a: &Part, b: &Part, dec: &mut Decider) -> Result<(), Stop> {
        /// Parts that turn less than this are halved by their size.
        const CALM: f64 = 0.3;
        dec.charge_work(1)?;
        let contact = self.contact(a, b);
        if matches!(contact, Contact::None) && !self.meets(a, b) {
            return Ok(());
        }
        dec.charge_work((a.hull.len() + b.hull.len()) as u64 / 4)?;
        let clear = match contact {
            Contact::None => {
                match hulls_apart(&a.hull, &b.hull, sub(a.middle(), b.middle()), self.room()) {
                    Ok(()) => true,
                    Err(way) => {
                        dec.charge_work(16)?;
                        self.bent_apart(a, b, way) || self.bent_apart(b, a, way)
                    }
                }
            }
            Contact::Corner(at) => self.apart_at(a, b, at),
            Contact::Side([own, other]) => self.beside(a, own, b, other),
            Contact::Uneven { .. } | Contact::Much => false,
        };
        if clear {
            return Ok(());
        }
        // Blocks of pieces that join are brought down to pieces at once, both
        // ways: only the few beside the join go on.
        if !matches!(contact, Contact::None) && (a.piece.is_none() || b.piece.is_none()) {
            let quarters = |part: &Part| -> Vec<Part> {
                let halves = self.cut(part, 0).into_iter().flatten();
                halves
                    .flat_map(|half| match self.cut(&half, 1) {
                        Some(quarters) if half.piece.is_none() => Vec::from(quarters),
                        _ => vec![half],
                    })
                    .collect()
            };
            let split = |part: &Part| part.piece.is_none().then(|| quarters(part));
            let (left, right) = (split(a), split(b));
            for a in left.as_deref().unwrap_or(std::slice::from_ref(a)) {
                for b in right.as_deref().unwrap_or(std::slice::from_ref(b)) {
                    self.pair(a, b, dec)?;
                }
            }
            return Ok(());
        }
        // Which part to halve, and across which way.
        let most = |values: [[f64; 2]; 2]| {
            let mut best = (0, 0);
            for i in 0..2 {
                for k in 0..2 {
                    if values[i][k] > values[best.0][best.1] {
                        best = (i, k);
                    }
                }
            }
            best
        };
        let (which, axis) = match contact {
            Contact::Uneven { second, axis } => (usize::from(second), axis),
            Contact::Corner(_) | Contact::Side(_) => {
                let turns = [a.turns(), b.turns()];
                if turns.iter().flatten().any(|turn| *turn > CALM) {
                    most(turns)
                } else {
                    most([a.long, b.long])
                }
            }
            Contact::None | Contact::Much => most([a.bends(), b.bends()]),
        };
        // Parts that share a side keep sharing whole ones.
        if let Contact::Side(sides) = contact
            && sides[which] % 2 == axis
            && let (Some(left), Some(right)) =
                (self.cut(a, sides[0] % 2), self.cut(b, sides[1] % 2))
        {
            for a in &left {
                for b in &right {
                    self.pair(a, b, dec)?;
                }
            }
            return Ok(());
        }
        let parts = [a, b];
        for which in [which, 1 - which] {
            if let Some(halves) = self.cut(parts[which], axis) {
                for half in &halves {
                    if which == 0 {
                        self.pair(half, b, dec)?;
                    } else {
                        self.pair(a, half, dec)?;
                    }
                }
                return Ok(());
            }
        }
        Err(self.crossing(a, b))
    }

    /// Whether a sheet bent like `a` has one part on each side. It stands
    /// over the part, or square to `way`. Any sheet that does settles it, so
    /// how the sheet is found needs no care.
    fn bent_apart(&self, a: &Part, b: &Part, way: V) -> bool {
        let (Some(p), Some(q)) = (&a.piece, &b.piece) else {
            return false;
        };
        let sides = [0, 1].map(|k| total(&a.slopes[k]));
        let origin = scaled(total(p), 1.0 / 16.0);
        [unit(cross(sides[0], sides[1])), Some(way)]
            .into_iter()
            .flatten()
            .any(|up| {
                let level = sides.map(|v| sub(v, scaled(up, dot(v, up))));
                let longer = usize::from(length(level[1]) > length(level[0]));
                let Some(ahead) = unit(level[longer]) else {
                    return false;
                };
                let left = cross(up, ahead);
                let seen = |net: &[V; 16]| {
                    net.map(|point| {
                        let arm = sub(point, origin);
                        [dot(ahead, arm), dot(left, arm), dot(up, arm)]
                    })
                };
                let (p, q) = (seen(p), seen(q));
                let Some(sheet) = sheet_through(&thirds(&p)) else {
                    return false;
                };
                let range = |net: &[V; 16]| {
                    heights(net, sheet).fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], z| {
                        [lo.min(z), hi.max(z)]
                    })
                };
                // A steep sheet takes the rounding of x and y into z.
                let reach = p.iter().chain(&q).map(|v| v[0].abs().max(v[1].abs()));
                let reach = reach.fold(0.0, f64::max);
                let steep = sheet[1].abs()
                    + sheet[2].abs()
                    + 2.0 * reach * (sheet[3].abs() + sheet[4].abs() + sheet[5].abs());
                let room = self.room() * (1.0 + steep);
                let (p, q) = (range(&p), range(&q));
                p[1] + room < q[0] || q[1] + room < p[0]
            })
    }

    /// Whether a plane through `at`, a corner of both, has one part on each
    /// side.
    fn apart_at(&self, a: &Part, b: &Part, at: V) -> bool {
        let room = self.room();
        let (ma, mb) = (a.middle(), b.middle());
        // Every arm from the corner to another control point has to lie on
        // its part's side. Turn the plane towards the arms it fails.
        let mut arms = Vec::with_capacity(a.hull.len() + b.hull.len());
        for (part, sign) in [(a, 1.0), (b, -1.0)] {
            let mut own = 0;
            for p in &part.hull {
                let arm = sub(*p, at);
                if length(arm) <= room {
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

/// The point of a segment or a triangle nearest the origin, and which of its
/// corners it lies between.
fn nearest(points: &[V]) -> (V, Vec<usize>) {
    if let [p, q] = points {
        let along = sub(*q, *p);
        let t = -dot(*p, along) / dot(along, along).max(f64::MIN_POSITIVE);
        return if t <= 0.0 {
            (*p, vec![0])
        } else if t >= 1.0 {
            (*q, vec![1])
        } else {
            (add(*p, scaled(along, t)), vec![0, 1])
        };
    }
    let [p, q, r] = points else {
        return (points[0], vec![0]);
    };
    let normal = cross(sub(*q, *p), sub(*r, *p));
    let square = dot(normal, normal);
    let inside = square > 0.0
        && [(p, q), (q, r), (r, p)]
            .iter()
            .all(|(a, b)| dot(normal, cross(**a, **b)) > 0.0);
    if inside {
        return (scaled(normal, dot(normal, *p) / square), vec![0, 1, 2]);
    }
    [[0, 1], [1, 2], [2, 0]]
        .into_iter()
        .map(|side| {
            let (at, own) = nearest(&side.map(|i| points[i]));
            (at, own.into_iter().map(|i| side[i]).collect::<Vec<_>>())
        })
        .min_by(|(a, _), (b, _)| dot(*a, *a).total_cmp(&dot(*b, *b)))
        .expect("three sides")
}

/// Whether a plane has the points of `a` on one side and those of `b` on the
/// other, more than `room` apart, or else the last way that was tried. This walks to the difference of the two
/// hulls that is nearest the origin (E. Gilbert, D. Johnson and S. Keerthi,
/// "A fast procedure for computing the distance between complex objects in
/// three-dimensional space", 1988), from the direction `guess`.
fn hulls_apart(a: &[V], b: &[V], guess: V, room: f64) -> Result<(), V> {
    const STEPS: usize = 24;
    let furthest = |points: &[V], way: V| {
        *points
            .iter()
            .max_by(|p, q| dot(**p, way).total_cmp(&dot(**q, way)))
            .expect("a part has points")
    };
    let mut at = guess;
    let mut way = [0.0, 0.0, 1.0];
    let mut corners: Vec<V> = Vec::with_capacity(4);
    for _ in 0..STEPS {
        let Some(next_way) = unit(at) else {
            return Err(way);
        };
        way = next_way;
        let next = sub(furthest(a, scaled(way, -1.0)), furthest(b, way));
        // Every difference is at least this far along the way.
        if dot(next, way) > room {
            return Ok(());
        }
        if corners.contains(&next) {
            return Err(way);
        }
        corners.push(next);
        let (found, kept) = if let [p, q, r, s] = corners[..] {
            // The corner that came last is on every side that can be nearer.
            let sides = [[p, q, s], [q, r, s], [r, p, s]];
            let of = [[0, 1, 3], [1, 2, 3], [2, 0, 3]];
            let turned = dot(cross(sub(q, p), sub(r, p)), sub(s, p));
            let within = turned != 0.0
                && [(p, q, r, s), (q, r, s, p), (r, s, p, q), (s, p, q, r)]
                    .iter()
                    .all(|(a, b, c, d)| {
                        let normal = cross(sub(*b, *a), sub(*c, *a));
                        dot(normal, sub(*d, *a)) * -dot(normal, *a) > 0.0
                    });
            if within {
                return Err(way);
            }
            sides
                .iter()
                .zip(of)
                .map(|(side, of)| {
                    let (at, own) = nearest(side);
                    (at, own.into_iter().map(|i| of[i]).collect::<Vec<_>>())
                })
                .min_by(|(a, _), (b, _)| dot(*a, *a).total_cmp(&dot(*b, *b)))
                .expect("three sides")
        } else {
            nearest(&corners)
        };
        corners = kept.into_iter().map(|i| corners[i]).collect();
        at = found;
    }
    Err(way)
}

/// The points of a cubic piece at thirds of each way, rows along v.
fn thirds(net: &[V; 16]) -> [V; 16] {
    const AT: [[f64; 4]; 4] = [
        [1.0, 0.0, 0.0, 0.0],
        [8.0 / 27.0, 12.0 / 27.0, 6.0 / 27.0, 1.0 / 27.0],
        [1.0 / 27.0, 6.0 / 27.0, 12.0 / 27.0, 8.0 / 27.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    std::array::from_fn(|k| {
        let mut sum = [0.0; 3];
        for (i, u) in AT[k / 4].iter().enumerate() {
            for (j, v) in AT[k % 4].iter().enumerate() {
                sum = add(sum, scaled(net[4 * i + j], u * v));
            }
        }
        sum
    })
}

/// The heights over a sheet `z = q(x, y)` of a cubic piece, as Bernstein
/// coefficients of degree six. The points are (x, y, z), and `q` has the
/// coefficients of 1, x, y, xx, xy and yy.
fn heights(points: &[V; 16], q: [f64; 6]) -> impl Iterator<Item = f64> {
    const THREE: [f64; 4] = [1.0, 3.0, 3.0, 1.0];
    const SIX: [f64; 7] = [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0];
    // Half of the linear part stays with each factor of the product.
    let factors = points.map(|[x, y, z]| {
        let flat = (z - q[0] - q[1] * x - q[2] * y) / 2.0;
        let along = [q[3] * x + q[4] * y / 2.0, q[4] * x / 2.0 + q[5] * y];
        ([x, y], along, flat)
    });
    let mut sums = [0.0; 49];
    for (a, (at, _, flat)) in factors.iter().enumerate() {
        for (b, (_, along, other)) in factors.iter().enumerate() {
            let weight = THREE[a / 4] * THREE[a % 4] * THREE[b / 4] * THREE[b % 4];
            sums[7 * (a / 4 + b / 4) + a % 4 + b % 4] +=
                weight * (flat + other - at[0] * along[0] - at[1] * along[1]);
        }
    }
    sums.into_iter()
        .enumerate()
        .map(|(k, sum)| sum / (SIX[k / 7] * SIX[k % 7]))
}

/// The sheet `z = q(x, y)` nearest to some points. Where they leave a term
/// open it is small.
fn sheet_through(points: &[V]) -> Option<[f64; 6]> {
    // Lengths in parts of the points' reach, so that the sums are alike.
    let reach = |k: usize| points.iter().map(|p| p[k].abs()).fold(0.0, f64::max);
    let [along, aside] = [reach(0), reach(1)];
    if along <= 0.0 {
        return None;
    }
    let aside = aside.max(along * 1e-9);
    let mut rows = [[0.0; 7]; 6];
    for [x, y, z] in points {
        let (x, y) = (x / along, y / aside);
        let terms = [1.0, x, y, x * x, x * y, y * y];
        for (row, by) in rows.iter_mut().zip(terms) {
            for (sum, term) in row.iter_mut().zip(terms.iter().chain([z])) {
                *sum += by * term;
            }
        }
    }
    for (k, row) in rows.iter_mut().enumerate() {
        row[k] += 1e-9;
    }
    for k in 0..6 {
        let own = rows[k];
        for (i, row) in rows.iter_mut().enumerate() {
            if i != k {
                let by = row[k] / own[k];
                for (x, y) in row.iter_mut().zip(own) {
                    *x -= by * y;
                }
            }
        }
    }
    let q: [f64; 6] = std::array::from_fn(|k| rows[k][6] / rows[k][k]);
    Some([
        q[0],
        q[1] / along,
        q[2] / aside,
        q[3] / (along * along),
        q[4] / (along * aside),
        q[5] / (aside * aside),
    ])
}

/// What a part's tests read of its shape.
struct Shape {
    piece: Option<[V; 16]>,
    hull: Vec<V>,
    slopes: [Vec<V>; 2],
    noise: [f64; 2],
    long: [f64; 2],
    ends: [V; 4],
}

impl Shape {
    /// One cubic piece.
    fn of(net: [V; 16], noise: [f64; 2]) -> Self {
        let slopes: [Vec<V>; 2] = [
            (0..12).map(|i| sub(net[i + 4], net[i])).collect(),
            (0..16)
                .filter(|i| i % 4 != 3)
                .map(|i| sub(net[i + 1], net[i]))
                .collect(),
        ];
        let long = [0, 1].map(|k| slopes[k].iter().map(|v| length(*v)).sum::<f64>() / 4.0);
        Self {
            piece: Some(net),
            hull: net.to_vec(),
            slopes,
            noise,
            long,
            ends: [net[0], net[12], net[15], net[3]],
        }
    }
}

impl Part {
    /// The least and greatest parameter each way, in the finest halvings.
    fn range(&self) -> [[u32; 2]; 2] {
        std::array::from_fn(|k| {
            let unit = 1u32 << (DEPTH - self.depth[k]);
            [self.at[k] * unit, (self.at[k] + 1) * unit]
        })
    }

    /// How far the part is from flat and even, each way.
    fn bends(&self) -> [f64; 2] {
        let Some(net) = &self.piece else {
            return self.turns();
        };
        let bend = |[a, b, c]: [usize; 3]| length(add(sub(net[a], scaled(net[b], 2.0)), net[c]));
        let mut most = [0.0f64; 2];
        for i in 0..4 {
            for j in 0..2 {
                let along = 4 * j + i;
                let across = 4 * i + j;
                most[0] = most[0].max(bend([along, along + 4, along + 8]));
                most[1] = most[1].max(bend([across, across + 1, across + 2]));
            }
        }
        most
    }

    fn middle(&self) -> V {
        scaled(total(&self.hull), 1.0 / self.hull.len() as f64)
    }

    /// How much the derivatives turn from one end to the other, each way.
    fn turns(&self) -> [f64; 2] {
        if self.piece.is_none() {
            // Whole pieces come first, in squares.
            return if self.depth[0] <= self.depth[1] {
                [f64::MAX, 0.0]
            } else {
                [0.0, f64::MAX]
            };
        }
        let mut turns = [0.0f64; 2];
        for (set, [rows, columns]) in self.slopes.iter().zip([[3, 4], [4, 3]]) {
            for (axis, turns) in turns.iter_mut().enumerate() {
                let (lines, count) = if axis == 0 {
                    (columns, rows)
                } else {
                    (rows, columns)
                };
                let at = |line: usize, i: usize| {
                    let i = if axis == 0 {
                        i * columns + line
                    } else {
                        line * columns + i
                    };
                    unit(set[i]).unwrap_or([0.0; 3])
                };
                let most = (0..lines)
                    .map(|line| {
                        (1..count)
                            .map(|i| {
                                let turn = sub(at(line, i), at(line, i - 1));
                                length(turn)
                            })
                            .sum::<f64>()
                    })
                    .fold(0.0, f64::max);
                *turns += most;
            }
        }
        turns
    }

    /// The derivatives along a side and away from it into the part, each with
    /// its rounding. Side `i` runs from corner `i` to the next.
    fn seen_from(&self, side: usize) -> [Vec<(V, f64)>; 2] {
        let turned = |k: usize, back: bool| -> Vec<(V, f64)> {
            let by = if back { -1.0 } else { 1.0 };
            self.slopes[k]
                .iter()
                .map(|v| (scaled(*v, by), self.noise[k]))
                .collect()
        };
        match side {
            0 => [turned(0, false), turned(1, false)],
            1 => [turned(1, false), turned(0, true)],
            2 => [turned(0, true), turned(1, true)],
            _ => [turned(1, true), turned(0, false)],
        }
    }
}

/// Looks for a place where a closed skin runs through itself. The faces are
/// four-sided splines over the unit square, joined along `edges`, and
/// `corners` numbers the corner points of each. Neighbours have to have the
/// same points along an edge.
pub fn skin_crossing(
    faces: &[FormFace],
    corners: &[[usize; 4]],
    edges: &[CageEdge],
    dec: &mut Decider,
) -> Result<Option<SkinCrossing>, Refusal> {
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
    let skin = Skin {
        faces,
        corners,
        sides,
        size,
    };
    match skin.check(dec) {
        Ok(()) => Ok(None),
        Err(Stop::Crossing(found)) => Ok(Some(found)),
        Err(Stop::Refused(refusal)) => Err(refusal),
    }
}
