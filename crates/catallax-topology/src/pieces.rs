//! Curves and faces in pieces that are nearly straight or flat, in a tree of
//! boxes, so that a search looks only where something is.

use catallax_shapes::binary64::CurveForm;
use catallax_shapes::binary64::vector::{V, along, cross, dot, length, sub, unit};

use crate::numerical::tolerance::PAIR_ERROR_DIVISOR;

pub(crate) fn middle(uv: [[f64; 2]; 2]) -> [f64; 2] {
    uv.map(|[low, high]| 0.5 * (low + high))
}

/// The shares of a straight way between which it is in a box grown by `by`, with
/// a tenth more at each end. `None` where it passes the box by.
pub(crate) fn clipped([a, b]: [V; 2], bounds: &[[f64; 2]; 3], by: f64) -> Option<[f64; 2]> {
    let (mut from, mut to) = (0.0f64, 1.0f64);
    for axis in 0..3 {
        let way = b[axis] - a[axis];
        let [low, high] = [
            bounds[axis][0] - by - a[axis],
            bounds[axis][1] + by - a[axis],
        ];
        if way.abs() > 0.0 {
            let ends = [low / way, high / way];
            from = from.max(ends[0].min(ends[1]));
            to = to.min(ends[0].max(ends[1]));
        } else if low > 0.0 || high < 0.0 {
            return None;
        }
    }
    let more = 0.1 * (to - from);
    (from <= to).then(|| [(from - more).max(0.0), (to + more).min(1.0)])
}

/// A part of an entity small enough to be nearly straight or flat.
#[derive(Clone, Debug)]
pub(crate) enum Shape {
    Point(V),
    /// The part of a curve between two parameters, its ends, and how far it
    /// leaves the straight way between them.
    Chord {
        t: [f64; 2],
        ends: [V; 2],
        bow: f64,
    },
    /// The part of a surface over a rectangle: its corners, how far it leaves the
    /// plane between them, and the box that holds it along its own directions.
    Tile {
        uv: [[f64; 2]; 2],
        corners: [V; 4],
        bow: f64,
        frame: [V; 3],
        extent: [[f64; 2]; 3],
    },
}

pub(crate) struct Piece {
    /// The entity it is a part of.
    pub of: usize,
    pub shape: Shape,
    /// The box that holds it and its zone.
    pub bounds: [[f64; 2]; 3],
}

impl Piece {
    pub(crate) fn new(of: usize, shape: Shape, tolerance: f64) -> Self {
        let (points, bow): (&[V], f64) = match &shape {
            Shape::Point(p) => (std::slice::from_ref(p), 0.0),
            Shape::Chord { ends, bow, .. } => (ends, *bow),
            Shape::Tile { corners, bow, .. } => (corners, *bow),
        };
        // Two zones that meet at the reach of a pair each hold their half.
        let by = bow + PAIR_ERROR_DIVISOR * tolerance;
        let bounds = std::array::from_fn(|axis| {
            let (low, high) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), p| {
                    (low.min(p[axis]), high.max(p[axis]))
                });
            let slack = by + 1e-12 * (low.abs() + high.abs());
            [low - slack, high + slack]
        });
        Self { of, shape, bounds }
    }

    /// Whether two pieces are surely farther apart than `reach`.
    pub(crate) fn clear(&self, other: &Self, reach: f64) -> bool {
        match (&self.shape, &other.shape) {
            (
                Shape::Chord { ends, bow, .. },
                Shape::Chord {
                    ends: b, bow: c, ..
                },
            ) => between(*ends, *b) - bow - c > reach,
            (Shape::Point(p), Shape::Chord { ends, bow, .. })
            | (Shape::Chord { ends, bow, .. }, Shape::Point(p)) => {
                between([*p; 2], *ends) - bow > reach
            }
            (Shape::Point(p), Shape::Tile { frame, extent, .. })
            | (Shape::Tile { frame, extent, .. }, Shape::Point(p)) => {
                clipped([seen(*p, frame); 2], extent, reach).is_none()
            }
            (Shape::Chord { ends, bow, .. }, Shape::Tile { frame, extent, .. })
            | (Shape::Tile { frame, extent, .. }, Shape::Chord { ends, bow, .. }) => {
                clipped(ends.map(|end| seen(end, frame)), extent, bow + reach).is_none()
            }
            (one @ Shape::Tile { .. }, two @ Shape::Tile { .. }) => apart(one, two, reach),
            _ => false,
        }
    }
}

/// Whether two tiles are surely farther apart than `reach`: along a direction of
/// one of them, one ends before the other begins.
pub(crate) fn apart(one: &Shape, two: &Shape, reach: f64) -> bool {
    let beside = |own: &Shape, other: &Shape| {
        let (Shape::Tile { frame, extent, .. }, Shape::Tile { corners, bow, .. }) = (own, other)
        else {
            return false;
        };
        let seen = corners.map(|p| seen(p, frame));
        (0..3).any(|axis| {
            let low = seen.iter().map(|p| p[axis]).fold(f64::INFINITY, f64::min);
            let high = seen
                .iter()
                .map(|p| p[axis])
                .fold(f64::NEG_INFINITY, f64::max);
            low - bow > extent[axis][1] + reach || high + bow < extent[axis][0] - reach
        })
    };
    beside(one, two) || beside(two, one)
}

/// A point along three directions.
pub(crate) fn seen(p: V, frame: &[V; 3]) -> V {
    frame.map(|way| dot(p, way))
}

/// The distance of two straight lines between their ends.
pub(crate) fn between([a, b]: [V; 2], [c, d]: [V; 2]) -> f64 {
    let (u, v, w) = (sub(b, a), sub(d, c), sub(a, c));
    let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
    let (uw, vw) = (dot(u, w), dot(v, w));
    let size = uu * vv - uv * uv;
    let share = |x: f64| {
        if x.is_finite() {
            x.clamp(0.0, 1.0)
        } else {
            0.0
        }
    };
    let s = if size > 1e-12 * uu * vv {
        share((uv * vw - vv * uw) / size)
    } else {
        0.0
    };
    // Each held to its line, and then the other to that.
    let t = share((uv * s + vw) / vv);
    let s = share((uv * t - uw) / uu);
    let t = share((uv * s + vw) / vv);
    length(sub(along(a, u, s), along(c, v, t)))
}

/// Halvings of a smooth part at most, so that a sharp bend does not run on.
const HALVINGS: u32 = 5;

pub(crate) fn chords(
    curve: &CurveForm,
    [from, to]: [f64; 2],
    depth: u32,
    add: &mut impl FnMut(Shape),
) {
    let ends = [curve.point(from), curve.point(to)];
    let half = 0.5 * (from + to);
    let bow = [0.25, 0.5, 0.75]
        .map(|s| between([curve.point(from + s * (to - from)); 2], ends))
        .into_iter()
        .fold(0.0, f64::max);
    if depth < HALVINGS && bow > 0.05 * length(sub(ends[1], ends[0])) {
        chords(curve, [from, half], depth + 1, add);
        chords(curve, [half, to], depth + 1, add);
        return;
    }
    add(Shape::Chord {
        t: [from, to],
        ends,
        bow: 2.0 * bow,
    });
}

/// A tile over a rectangle of the parameters, how far it bends each way, and its
/// size.
pub(crate) fn tile(point: &impl Fn([f64; 2]) -> V, uv: [[f64; 2]; 2]) -> (Shape, [f64; 2], f64) {
    let [[u0, u1], [v0, v1]] = uv;
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]].map(point);
    let (u, v) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    let middle = point([u, v]);
    let sides = [
        ([u, v0], [0, 1]),
        ([u1, v], [1, 2]),
        ([u, v1], [2, 3]),
        ([u0, v], [3, 0]),
    ];
    let mean = |ends: &[usize]| -> V {
        std::array::from_fn(|k| {
            ends.iter().map(|i| corners[*i][k]).sum::<f64>() / ends.len() as f64
        })
    };
    // How far it bends each way, and how far it is twisted.
    let bends = sides.map(|(at, ends)| length(sub(point(at), mean(&ends))));
    let twist = length(sub(middle, mean(&[0, 1, 2, 3])));
    let sizes = [
        length(sub(corners[1], corners[0])).max(length(sub(corners[2], corners[3]))),
        length(sub(corners[3], corners[0])).max(length(sub(corners[2], corners[1]))),
    ];
    let bow = bends.into_iter().fold(twist, f64::max);
    let across = |a: V, b: V| unit(cross(a, b)).unwrap_or([0.0; 3]);
    let normal = across(sub(corners[2], corners[0]), sub(corners[3], corners[1]));
    // Along its longer side, square to that, and out of it. Where it has no
    // width any box will do.
    let long = if sizes[0] >= sizes[1] {
        sub(corners[1], corners[0])
    } else {
        sub(corners[3], corners[0])
    };
    let side = across(normal, long);
    let frame = if length(side) > 0.0 {
        [cross(side, normal), side, normal]
    } else {
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    };
    let points = corners
        .into_iter()
        .chain(sides.map(|(at, _)| point(at)))
        .chain([middle]);
    let mut extent = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for p in points {
        for (own, x) in extent.iter_mut().zip(seen(p, &frame)) {
            *own = [own[0].min(x), own[1].max(x)];
        }
    }
    // Between nine places it may go a little farther.
    for own in &mut extent {
        let slack = 0.5 * bow + 1e-12 * (own[0].abs() + own[1].abs());
        *own = [own[0] - slack, own[1] + slack];
    }
    let shape = Shape::Tile {
        uv,
        corners,
        bow: 2.0 * bow,
        frame,
        extent,
    };
    let ways = [bends[0].max(bends[2]), bends[1].max(bends[3])];
    (shape, ways, sizes[0].max(sizes[1]))
}

/// The part over a rectangle in tiles that are nearly flat.
pub(crate) fn tiles(
    point: &impl Fn([f64; 2]) -> V,
    uv: [[f64; 2]; 2],
    depth: u32,
    add: &mut impl FnMut(Shape),
) {
    let (shape, bends, size) = tile(point, uv);
    let Shape::Tile { bow, .. } = &shape else {
        return;
    };
    if depth < HALVINGS && 0.5 * bow > 0.05 * size {
        // Across the way it bends most.
        for half in halves(uv, usize::from(bends[0] < bends[1])) {
            tiles(point, half, depth + 1, add);
        }
        return;
    }
    add(shape);
}

/// The parameter that a rectangle is longer along, in millimetres.
pub(crate) fn longer(point: &impl Fn([f64; 2]) -> V, uv: [[f64; 2]; 2]) -> usize {
    let [first, second] = [0, 1].map(|axis| {
        let mut ends = [middle(uv); 2];
        ends[0][axis] = uv[axis][0];
        ends[1][axis] = uv[axis][1];
        length(sub(point(ends[1]), point(ends[0])))
    });
    usize::from(first < second)
}

/// The two halves of a rectangle along one of its sides.
pub(crate) fn halves(uv: [[f64; 2]; 2], axis: usize) -> [[[f64; 2]; 2]; 2] {
    let [low, high] = uv[axis];
    let half = 0.5 * (low + high);
    let mut out = [uv; 2];
    out[0][axis] = [low, half];
    out[1][axis] = [half, high];
    out
}

/// The pieces in a tree of boxes, halved along the longest side each time.
pub(crate) struct Tree {
    order: Vec<usize>,
    /// The box of each part of the order, with where it begins and ends. A part
    /// of more than a few is followed by its first half, and the place of its
    /// second is kept.
    nodes: Vec<([[f64; 2]; 3], usize, usize, usize)>,
}

const LEAF: usize = 8;

impl Tree {
    pub(crate) fn new(pieces: &[Piece]) -> Self {
        let mut out = Self {
            order: (0..pieces.len()).collect(),
            nodes: Vec::new(),
        };
        if !pieces.is_empty() {
            out.grow(pieces, 0, pieces.len());
        }
        out
    }

    fn grow(&mut self, pieces: &[Piece], from: usize, to: usize) {
        let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
        for i in &self.order[from..to] {
            for (own, other) in bounds.iter_mut().zip(&pieces[*i].bounds) {
                *own = [own[0].min(other[0]), own[1].max(other[1])];
            }
        }
        let node = self.nodes.len();
        self.nodes.push((bounds, from, to, 0));
        if to - from <= LEAF {
            return;
        }
        let axis = (0..3)
            .max_by(|&a, &b| {
                let wide = |i: usize| bounds[i][1] - bounds[i][0];
                wide(a).total_cmp(&wide(b))
            })
            .expect("three axes");
        let half = (from + to) / 2;
        let at = |i: &usize| pieces[*i].bounds[axis][0] + pieces[*i].bounds[axis][1];
        self.order[from..to]
            .select_nth_unstable_by(half - from, |a, b| at(a).total_cmp(&at(b)).then(a.cmp(b)));
        self.grow(pieces, from, half);
        self.nodes[node].3 = self.nodes.len();
        self.grow(pieces, half, to);
    }

    /// The box that holds every piece.
    pub(crate) fn bounds(&self) -> [[f64; 2]; 3] {
        self.nodes.first().map_or([[0.0; 2]; 3], |node| node.0)
    }

    /// Every piece whose box a straight way passes through.
    pub(crate) fn passed(
        &self,
        pieces: &[Piece],
        ends: [V; 2],
        looked: &mut u64,
        found: &mut impl FnMut(usize),
    ) {
        let mut open: Vec<usize> = (0..self.nodes.len().min(1)).collect();
        while let Some(at) = open.pop() {
            *looked += 1;
            let (bounds, from, to, second) = &self.nodes[at];
            if clipped(ends, bounds, 0.0).is_none() {
                continue;
            }
            if *second > 0 {
                open.extend([at + 1, *second]);
                continue;
            }
            for &i in &self.order[*from..*to] {
                *looked += 1;
                if clipped(ends, &pieces[i].bounds, 0.0).is_some() {
                    found(i);
                }
            }
        }
    }

    /// Every pair of pieces whose boxes meet, once.
    pub(crate) fn pairs(
        &self,
        pieces: &[Piece],
        looked: &mut u64,
        found: &mut impl FnMut(usize, usize),
    ) {
        if self.nodes.is_empty() {
            return;
        }
        let meet = |a: &[[f64; 2]; 3], b: &[[f64; 2]; 3]| {
            (0..3).all(|i| a[i][0] <= b[i][1] && b[i][0] <= a[i][1])
        };
        let mut open = vec![(0, 0)];
        while let Some((a, b)) = open.pop() {
            *looked += 1;
            let (one, two) = (&self.nodes[a], &self.nodes[b]);
            if !meet(&one.0, &two.0) {
                continue;
            }
            match (one.3, two.3) {
                (0, 0) => {
                    for i in one.1..one.2 {
                        let from = if a == b { i + 1 } else { two.1 };
                        for j in from..two.2 {
                            let (i, j) = (self.order[i], self.order[j]);
                            *looked += 1;
                            if meet(&pieces[i].bounds, &pieces[j].bounds) {
                                found(i, j);
                            }
                        }
                    }
                }
                (second, _) if a == b => {
                    open.extend([(a + 1, a + 1), (a + 1, second), (second, second)]);
                }
                (0, second) => open.extend([(a, b + 1), (a, second)]),
                (second, 0) => open.extend([(a + 1, b), (second, b)]),
                (first, second) => {
                    open.extend([
                        (a + 1, b + 1),
                        (a + 1, second),
                        (first, b + 1),
                        (first, second),
                    ]);
                }
            }
        }
    }
}
