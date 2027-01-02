//! A proof that two faces keep apart.
//!
//! Each face's surface is cut into parts, and each part held in a ball and in
//! the hull of its controls. Two parts are apart where their balls are, or where
//! a plane has the one hull on its one side and the other on its other. A plane
//! follows a curved face far closer than balls do: halving a part brings its
//! hull four times nearer to it (Lasser, "Intersection of parametric surfaces
//! in the Bernstein-Bezier representation", 1986). Pairs that are not proved
//! apart are halved. Nothing rests on a reading between two points.
//!
//! A surface goes on past the edges of its face, so a part that an edge crosses
//! holds more than the face. How far the face's own piece of the part reaches
//! along a direction shows at the piece's rim: a linear function has no
//! greatest value inside a flat piece, and a bent one adds no more than it is
//! bent by.

use super::bound::pieces;
use super::geom::{
    Bounds, Curve, Frame, Part, Patch, Surface, V, add, along, cross, dist, dot, mul, norm, sub,
    unit,
};
use super::solid::{Chords, Place, Read, patch_range, refuse};
use catallax_numbers::{Decider, Refusal};
use std::cell::OnceCell;
use std::rc::Rc;
use std::sync::Arc;

/// Pairs of parts to look at before giving up.
const MOST: usize = 400_000;

/// Parts to try against an equation before the rest are left to pairs.
const PARTS: usize = 20_000;

/// Where the second face may touch the first: along its own boundary, from one
/// side.
#[derive(Clone, Copy, Debug)]
pub(super) struct Border {
    /// How far from its boundary the second may run along the first, in mm.
    pub wide: f64,
    /// How far through the first it may seem to go there, in mm.
    pub give: f64,
}

/// What a face has in a part of its surface.
enum Piece {
    /// Nothing.
    None,
    /// All of it.
    All,
    /// Nobody can tell.
    Open,
    /// A piece with a rim: points that hold it, how thick the part is along
    /// its normal and how far its sides bend.
    Rim(Vec<V>, f64, f64),
}

struct Cell {
    part: Part,
    middle: V,
    reach: f64,
    hull: Option<Vec<V>>,
    normal: Option<V>,
    /// A cone round the normals, where one is known.
    cone: Option<(V, f64)>,
    /// The directions of the parameters at the middle.
    along: [Option<V>; 2],
    /// What the face has in the part, read when the whole part does not tell.
    piece: OnceCell<Piece>,
    /// Whether all of it is beside the boundary it may touch along.
    beside: bool,
}

/// The least and greatest value of a direction over some points.
fn range(points: &[V], from: V, n: V) -> [f64; 2] {
    let all = points.iter().map(|p| dot(sub(*p, from), n));
    all.fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], x| {
        [low.min(x), high.max(x)]
    })
}

impl Cell {
    /// Bounds of a direction over the part, or over the face's piece of it.
    fn along(&self, from: V, n: V, cut: Option<&Cut<'_>>) -> Option<[f64; 2]> {
        let [low, high] = range(self.hull.as_ref()?, from, n);
        let (Some(cut), Some(normal)) = (cut, self.normal) else {
            return Some([low, high]);
        };
        let Piece::Rim(rim, thick, bend) = self.piece.get_or_init(|| cut.piece(self.part)) else {
            return Some([low, high]);
        };
        let more = dot(n, normal).abs() * thick + bend;
        let [from, to] = range(rim, from, n);
        Some([low.max(from - more), high.min(to + more)])
    }
}

impl Cell {
    /// A part of a surface with its ball and hull.
    fn of(surface: &Surface, part: Part) -> Self {
        let (middle, reach, cone) = surface.hold(part);
        let half = part.map(|[a, b]| 0.5 * (a + b));
        let (_, du, dv) = surface.at(half);
        Self {
            part,
            middle,
            reach,
            hull: surface.hull(part).map(|(points, _)| points),
            normal: surface.normal_at(half),
            cone,
            along: [unit(du), unit(dv)],
            piece: OnceCell::new(),
            beside: false,
        }
    }

    /// Whether a plane parts it from another: seen by the whole parts, or where
    /// the faces are told by what each has in its part. That is read once and
    /// costs far more, so it is asked last.
    fn aside(&self, other: &Self, of: Option<[&Cut<'_>; 2]>) -> bool {
        if dist(self.middle, other.middle) > self.reach + other.reach {
            return true;
        }
        if let Some([a, b]) = of {
            let none = |cell: &Self, cut: &Cut<'_>| {
                matches!(cell.piece.get_or_init(|| cut.piece(cell.part)), Piece::None)
            };
            if none(self, a) || none(other, b) {
                return true;
            }
        }
        let ways = [
            self.normal,
            other.normal,
            unit(sub(other.middle, self.middle)),
            self.along[0],
            self.along[1],
            other.along[0],
            other.along[1],
        ];
        let [a, b] = of.map_or([None; 2], |of| of.map(Some));
        ways.into_iter().flatten().any(|n| {
            let own = self.along(self.middle, n, a);
            let next = other.along(self.middle, n, b);
            own.zip(next).is_some_and(|([low, high], [from, to])| {
                low > high + 1e-12 || from > to + 1e-12 || from > high || to < low
            })
        })
    }

    /// Whether the normals of two parts, each to its own side, all lie close
    /// together. Two parts that go on into each other then are one sheet over
    /// one plane, and do not meet a second time.
    fn level(&self, other: &Self, sides: [f64; 2]) -> bool {
        /// The most the two may turn from each other, in radians.
        const LEVEL: f64 = 0.7;
        self.cone
            .zip(other.cone)
            .is_some_and(|((n, wide), (m, more))| {
                let cos = (dot(n, m) * sides[0] * sides[1]).clamp(-1.0, 1.0);
                libm::acos(cos) + wide + more <= LEVEL
            })
    }
}

/// The parts of two sheets in which they may come together, but for where they
/// go on into each other: along edges they share and at some corners. Beside
/// those they are one smooth sheet, and parts that are, by how little their
/// normals turn, are told apart by that. All other pairs are proved apart as in
/// [`kept`], or are given back. Where nothing is given back the two sheets
/// do not cross.
pub(super) fn open(
    read: &Read<'_>,
    faces: [usize; 2],
    edges: &[usize],
    corners: &[V],
    dec: &mut Decider,
) -> Result<[Vec<Part>; 2], Refusal> {
    /// Pairs to look at before the rest are given back.
    const PAIRS: usize = 60_000;
    let near = read.boxes[faces[0]]
        .grown(1e-6)
        .overlap(&read.boxes[faces[1]]);
    let size = near.size();
    let of = faces.map(|face| Cut {
        read,
        face,
        surface: aligned(read, face),
    });
    let sides = faces.map(|face| {
        if read.solid.faces()[face].same {
            1.0
        } else {
            -1.0
        }
    });
    // How far a part is from what the two share.
    let away = |cell: &Cell| {
        // The chords of an edge leave it by more than a small part is wide.
        // What they leave open is read from the edge.
        let along = edges.iter().map(|edge| {
            let chords = &read.chords[*edge];
            let gap = chords.nearest(cell.middle).0;
            if gap > 2.0 * chords.sag + 4.0 * cell.reach {
                gap
            } else {
                read.nearest_on(*edge, cell.middle).gap
            }
        });
        let at = corners.iter().map(|p| dist(*p, cell.middle));
        along.chain(at).fold(f64::INFINITY, f64::min)
    };
    let mut cells: Vec<(Cell, f64)> = Vec::new();
    let mut whole = [Vec::new(), Vec::new()];
    for i in 0..2 {
        for part in of[i].parts(&near) {
            let cell = of[i].cell(part, None);
            if near.grown(cell.reach).holds(cell.middle) {
                whole[i].push(cells.len());
                let gap = away(&cell);
                cells.push((cell, gap));
            }
        }
    }
    let mut halves: Vec<Option<Vec<usize>>> = (0..cells.len()).map(|_| None).collect();
    let mut stack: Vec<[usize; 2]> = Vec::new();
    for a in &whole[0] {
        let near = |b: &&usize| {
            let (a, b) = (&cells[*a].0, &cells[**b].0);
            dist(a.middle, b.middle) <= a.reach + b.reach
        };
        stack.extend(whole[1].iter().filter(near).map(|b| [*a, *b]));
    }
    // Whether all of a part is at an edge that the two share, nearer than two
    // corners are told apart. A fit that turns sharply at an edge leaves spans
    // no wider than that beside it. They have no normals to speak of, and what
    // the two have there is the edge.
    let at_edge = |cell: &Cell, gap: f64| {
        const PLACE: f64 = 10.0 * super::boolean::JOIN;
        gap <= cell.reach + PLACE
            && cell.hull.as_ref().is_some_and(|hull| {
                let near = |p: &V, edge: &usize| read.nearest_on(*edge, *p).gap <= PLACE;
                edges.iter().any(|edge| hull.iter().all(|p| near(p, edge)))
            })
    };
    let mut left: [std::collections::BTreeSet<usize>; 2] = Default::default();
    let mut count = 0;
    while let Some(pair) = stack.pop() {
        count += 1;
        if count % 16 == 0 {
            dec.charge_work(1)?;
        }
        let [(a, from), (b, to)] = pair.map(|i| &cells[i]);
        let beside = *from <= 1.5 * a.reach + 1e-6 && *to <= 1.5 * b.reach + 1e-6;
        if beside && a.level(b, sides)
            || a.aside(b, None)
            || a.aside(b, Some([&of[0], &of[1]]))
            || at_edge(a, *from)
            || at_edge(b, *to)
        {
            continue;
        }
        let wide = a.reach.max(b.reach);
        // Away from what they share a part need not be small to be searched.
        let clear = from.min(*to) > 4.0 * wide;
        if wide <= if clear { 0.03 } else { 1e-4 } * size || count > PAIRS {
            for i in 0..2 {
                left[i].insert(pair[i]);
            }
            continue;
        }
        let i = usize::from(b.reach > a.reach);
        if halves[pair[i]].is_none() {
            let part = cells[pair[i]].0.part;
            let cut = [0, 1].map(|axis: usize| halved(part, axis));
            let small = cut.map(|half| of[i].surface.hold(half[0]).1);
            let mut made = Vec::with_capacity(2);
            for half in cut[usize::from(small[1] < small[0])] {
                let cell = of[i].cell(half, None);
                if near.grown(cell.reach).holds(cell.middle) {
                    if let Some(Piece::All) = cells[pair[i]].0.piece.get() {
                        let _ = cell.piece.set(Piece::All);
                    }
                    made.push(cells.len());
                    let gap = away(&cell);
                    cells.push((cell, gap));
                    halves.push(None);
                }
            }
            halves[pair[i]] = Some(made);
        }
        for half in halves[pair[i]].iter().flatten() {
            let mut next = pair;
            next[i] = *half;
            stack.push(next);
        }
    }
    Ok(left.map(|left| left.into_iter().map(|i| cells[i].0.part).collect()))
}

/// Pairs of parts of one surface that may come together, but for parts beside
/// each other that are one sheet over one plane. Where there is none the
/// surface does not run into itself. Parts side by side that are together no larger
/// than `least` are one place.
pub(super) fn itself(
    patch: &Patch,
    closed: [bool; 2],
    least: f64,
    dec: &mut Decider,
) -> Result<Vec<[Part; 2]>, Refusal> {
    const PAIRS: usize = 200_000;
    let untold = || {
        refuse(
            "tolerant.section",
            "whether a moved face runs into itself could not be told in the steps allowed",
        )
    };
    let surface = &Surface::Patch(patch.clone());
    let mut bounds = Bounds::EMPTY;
    for p in patch.controls.iter().flatten() {
        bounds.take(*p);
    }
    let domain = patch.domain();
    let touching = |p: &Part, q: &Part| {
        (0..2).all(|k| {
            let give = 1e-9 * (domain[k][1] - domain[k][0]);
            let ([a, b], [c, d]) = (p[k], q[k]);
            let round = closed[k]
                && (a <= domain[k][0] + give && d >= domain[k][1] - give
                    || c <= domain[k][0] + give && b >= domain[k][1] - give);
            a <= d + give && c <= b + give || round
        })
    };
    // How far it is from the middle of one part to that of another, straight in
    // the parameters, the shorter way round where the surface closes.
    let way = |p: &Part, q: &Part| {
        let [from, mut to] = [p, q].map(|part| part.map(|[a, b]| 0.5 * (a + b)));
        for k in 0..2 {
            let turn = domain[k][1] - domain[k][0];
            if closed[k] && (to[k] - from[k]).abs() > 0.5 * turn {
                to[k] -= turn.copysign(to[k] - from[k]);
            }
        }
        let at = |s: f64| {
            let uv = std::array::from_fn(|k| {
                let t = from[k] + s * (to[k] - from[k]);
                let turn = domain[k][1] - domain[k][0];
                if t < domain[k][0] && closed[k] {
                    t + turn
                } else if t > domain[k][1] && closed[k] {
                    t - turn
                } else {
                    t
                }
            });
            patch.at(uv).0
        };
        let steps = (0..8).map(|i| {
            let s = f64::from(i) / 8.0;
            dist(at(s), at(s + 0.125))
        });
        steps.sum::<f64>()
    };
    let poles = patch.poles();
    let mut cells: Vec<Cell> = Vec::new();
    let parts = surface.parts_in(&bounds.grown(1e-6)).into_iter();
    cells.extend(parts.map(|part| Cell::of(surface, part)));
    let mut halves: Vec<Option<[usize; 2]>> = vec![None; cells.len()];
    let mut stack: Vec<[usize; 2]> = Vec::new();
    // In the order of where each starts along x, none past the end of another
    // is near it.
    let start = |cell: &Cell| cell.middle[0] - cell.reach;
    cells.sort_by(|a, b| start(a).total_cmp(&start(b)));
    for (i, a) in cells.iter().enumerate() {
        let end = a.middle[0] + a.reach;
        let rest = cells.iter().enumerate().skip(i);
        let near = rest.take_while(|(_, b)| start(b) <= end);
        let near = near.filter(|(_, b)| dist(a.middle, b.middle) <= a.reach + b.reach);
        stack.extend(near.map(|(j, _)| [i, j]));
    }
    // A large face starts with many pairs, and each may be halved a few times.
    let most = PAIRS.max(32 * stack.len());
    let (size, mut out, mut count) = (bounds.size(), Vec::new(), 0);
    while let Some([i, j]) = stack.pop() {
        count += 1;
        if count % 16 == 0 {
            dec.charge_work(1)?;
        }
        let (a, b) = (&cells[i], &cells[j]);
        if i != j && a.aside(b, None) {
            continue;
        }
        let round = |p: &V| dist(*p, a.middle) <= a.reach && dist(*p, b.middle) <= b.reach;
        let beside = touching(&a.part, &b.part) || poles.iter().any(round);
        if beside && a.level(b, [1.0; 2]) {
            continue;
        }
        // Two places far apart along the surface and near in space are two
        // sheets of it, at any size. Two that are near both ways are one, and
        // are told apart as they shrink.
        let wide = a.reach.max(b.reach);
        let sheets = !beside && way(&a.part, &b.part) > 6.0 * (a.reach + b.reach);
        // A pair that is left over is not proved to keep apart.
        if count > most {
            return Err(untold());
        }
        if sheets && wide <= 0.03 * size || wide <= 1e-5 * size || beside && wide <= 0.5 * least {
            if sheets {
                out.push([a.part, b.part]);
            }
            continue;
        }
        let own = if b.reach > a.reach { j } else { i };
        if halves[own].is_none() {
            let cut = [0, 1].map(|axis: usize| halved(cells[own].part, axis));
            let small = cut.map(|half| surface.hold(half[0]).1);
            let made = cut[usize::from(small[1] < small[0])].map(|half| {
                cells.push(Cell::of(surface, half));
                halves.push(None);
                cells.len() - 1
            });
            halves[own] = Some(made);
        }
        let [x, y] = halves[own].expect("halves");
        if i == j {
            stack.extend([[x, x], [x, y], [y, y]]);
        } else {
            let other = if own == i { j } else { i };
            stack.extend([[x, other], [y, other]]);
        }
    }
    Ok(out)
}

/// The equation of a plane, cylinder, cone or sphere as a form in homogeneous
/// coordinates of its frame, moved out by a length: no greater than zero inside.
struct Equation<'a> {
    surface: &'a Surface,
    frame: &'a Frame,
}

impl<'a> Equation<'a> {
    fn of(surface: &'a Surface) -> Option<Self> {
        let frame = match surface {
            Surface::Plane(f)
            | Surface::Cylinder { f, .. }
            | Surface::Cone { f, .. }
            | Surface::Sphere { f, .. } => f,
            _ => return None,
        };
        Some(Self { surface, frame })
    }

    /// Whether a rational Bezier patch lies on one side of the surface moved
    /// out by a length: 1 for outside, -1 for inside. The equation along the
    /// patch is a Bezier polynomial, and one whose coefficients have one sign
    /// has that sign all over.
    fn keeps(&self, net: &[[f64; 4]], long: usize, side: f64, by: f64) -> bool {
        let f = self.frame;
        let own: Vec<[f64; 4]> = net
            .iter()
            .map(|c| {
                let d: V = std::array::from_fn(|i| c[i] - c[3] * f.o[i]);
                [dot(d, f.x), dot(d, f.y), dot(d, f.z), c[3]]
            })
            .collect();
        // A sum of squares less the square of one linear form.
        let (axis, level, height) = match self.surface {
            Surface::Plane(_) => {
                return own.iter().all(|l| (l[2] - by * l[3]) * side > 0.0);
            }
            Surface::Cylinder { r, .. } => (0.0, r + by, 0.0),
            Surface::Cone { r, slope, .. } => (0.0, r + by * slope.hypot(1.0), *slope),
            Surface::Sphere { r, .. } => (1.0, r + by, 0.0),
            _ => return false,
        };
        let forms: Vec<f64> = own.iter().map(|l| level * l[3] + height * l[2]).collect();
        if forms.iter().any(|x| *x <= 0.0) {
            return false;
        }
        let (m, n) = (own.len() / long - 1, long - 1);
        let choose =
            |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
        (0..=2 * m).all(|i| {
            (0..=2 * n).all(|j| {
                let mut sum = 0.0;
                for k in i.saturating_sub(m)..=i.min(m) {
                    for l in j.saturating_sub(n)..=j.min(n) {
                        let (a, b) = (k * long + l, (i - k) * long + j - l);
                        let (p, q) = (&own[a], &own[b]);
                        let value =
                            p[0] * q[0] + p[1] * q[1] + axis * p[2] * q[2] - forms[a] * forms[b];
                        sum += choose(m, k)
                            * choose(m, i - k)
                            * choose(n, l)
                            * choose(n, j - l)
                            * value;
                    }
                }
                sum * side > 0.0
            })
        })
    }
}

/// The parts of the second face that an equation of the first does not prove
/// clear of it.
fn left_over(
    first: (&Read<'_>, usize),
    cut: &Cut<'_>,
    (border, side): (Border, f64),
    near: &Bounds,
    dec: &mut Decider,
) -> Result<Option<Vec<Part>>, Refusal> {
    let own = &first.0.solid.faces()[first.1];
    let Some(equation) = Equation::of(&own.surface) else {
        return Ok(None);
    };
    let surface = &cut.surface;
    let sag = 0.25 * border.wide;
    let mut lines: Vec<[V; 2]> = Vec::new();
    for u in cut.read.solid.faces()[cut.face].loops.iter().flatten() {
        let all = Chords::of(&cut.read.solid.edges()[u.edge], sag).p;
        lines.extend(all.windows(2).map(|w| [w[0], w[1]]));
    }
    // How far a point is from one of the lines.
    let gap = |[p, q]: &[V; 2], x: V| {
        let d = sub(*q, *p);
        let long = dot(d, d);
        let s = if long > 0.0 {
            dot(sub(x, *p), d) / long
        } else {
            0.0
        };
        dist(x, along(*p, d, s.clamp(0.0, 1.0)))
    };
    // How far a part is from the boundary at most. The distance from a line has
    // its greatest value over a hull at one of the points.
    let off = |net: &[[f64; 4]], lines: &[[V; 2]]| {
        let far = |line: &[V; 2]| {
            let points = net.iter().map(|c| [c[0], c[1], c[2]].map(|x| x / c[3]));
            points.map(|p| gap(line, p)).fold(0.0, f64::max)
        };
        lines.iter().map(far).fold(f64::INFINITY, f64::min) + 2.0 * sag
    };
    let mut left = Vec::new();
    let lines = Rc::new(lines);
    let parts = cut.parts(near).into_iter();
    let mut stack: Vec<(Part, Rc<Vec<[V; 2]>>)> = parts.map(|p| (p, Rc::clone(&lines))).collect();
    let mut count = 0;
    while let Some((part, lines)) = stack.pop() {
        count += 1;
        if count % 8 == 0 {
            dec.charge_work(1)?;
        }
        let (middle, reach, _) = surface.hold(part);
        if !near.grown(reach + 1e-6).holds(middle) {
            continue;
        }
        let Some((net, long, true)) = surface.net(part) else {
            left.push(part);
            continue;
        };
        if equation.keeps(&net, long, side, 0.0)
            || off(&net, &lines) <= border.wide
                && equation.keeps(&net, long, side, -side * border.give)
            || matches!(cut.piece(part), Piece::None)
        {
            continue;
        }
        // One on the other side is for the pairs: the face ends before it.
        if count > PARTS
            || reach < 0.05 * border.wide
            || equation.keeps(&net, long, -side, -side * border.give)
        {
            left.push(part);
            continue;
        }
        let close = |line: &&[V; 2]| gap(line, middle) <= reach + border.wide;
        let lines: Rc<Vec<[V; 2]>> = Rc::new(lines.iter().filter(close).copied().collect());
        // The way that brings it to its boundary, or makes it smaller.
        let halves = [0, 1].map(|axis: usize| halved(part, axis));
        let near = halves.map(|half| {
            let nets = half.map(|half| surface.net(half));
            let off = nets.iter().flatten().map(|(net, ..)| off(net, &lines));
            off.fold(f64::INFINITY, f64::min)
        });
        let small = halves.map(|half| surface.hold(half[0]).1);
        let axis = if lines.is_empty() || (near[0] - near[1]).abs() <= 0.05 * near[0].max(near[1]) {
            usize::from(small[1] < small[0])
        } else {
            usize::from(near[1] < near[0])
        };
        stack.extend(halves[axis].map(|half| (half, Rc::clone(&lines))));
    }
    Ok(Some(left))
}

/// A part halved along one parameter.
fn halved(part: Part, axis: usize) -> [Part; 2] {
    let [a, b] = part[axis];
    let m = 0.5 * (a + b);
    [[a, m], [m, b]].map(|half| {
        let mut next = part;
        next[axis] = half;
        next
    })
}

/// One face, cut into parts.
struct Cut<'a> {
    read: &'a Read<'a>,
    face: usize,
    surface: Arc<Surface>,
}

impl Cut<'_> {
    /// The parts of the surface in a box that the face can reach.
    fn parts(&self, near: &Bounds) -> Vec<Part> {
        let within = extent(self.read, self.face, &self.surface);
        let parts = self.surface.parts_in(&near.grown(1e-6)).into_iter();
        parts
            .map(|part| {
                std::array::from_fn(|k| {
                    let ([a, b], [low, high]): ([f64; 2], [f64; 2]) = (part[k], within[k]);
                    [a.max(low), b.min(high)]
                })
            })
            .filter(|part: &Part| part.iter().all(|[a, b]| a <= b))
            .collect()
    }

    /// Whether the face's boundary comes within a reach of a point.
    fn beside(&self, p: V, reach: f64) -> bool {
        let mut edges = self.read.solid.faces()[self.face].loops.iter().flatten();
        edges.any(|u| {
            let chords = &self.read.chords[u.edge];
            if !chords.bounds.grown(reach).holds(p) {
                return false;
            }
            // Only what the chords leave open is read from the edge.
            let gap = chords.nearest(p).0;
            gap + 2.0 * chords.sag <= reach
                || gap - 2.0 * chords.sag <= reach && self.read.nearest_on(u.edge, p).gap <= reach
        })
    }

    /// Points whose hull holds the face's edges inside a ball.
    fn edges(&self, middle: V, reach: f64) -> Option<Vec<V>> {
        let mut out = Vec::new();
        for u in self.read.solid.faces()[self.face].loops.iter().flatten() {
            let e = &self.read.solid.edges()[u.edge];
            if !self.read.chords[u.edge].bounds.grown(reach).holds(middle) {
                continue;
            }
            if let Curve::Line { .. } = &*e.curve {
                // The stretch of the line inside the ball.
                let [p, q] = e.range.map(|t| e.curve.point(t));
                let long = dist(p, q);
                let Some(d) = unit(sub(q, p)) else { continue };
                let near = dot(sub(middle, p), d);
                let off = dist(along(p, d, near), middle);
                if off <= reach {
                    let half = (reach * reach - off * off).sqrt() + 1e-9;
                    let [a, b] = [(near - half).max(0.0), (near + half).min(long)];
                    if a <= b {
                        out.extend([along(p, d, a), along(p, d, b)]);
                    }
                }
                continue;
            }
            let chords = &self.read.chords[u.edge];
            let spans = chords.t.windows(2).zip(chords.p.windows(2));
            let close = |p: &[V]| {
                let (d, off) = (sub(p[1], p[0]), sub(middle, p[0]));
                let long = dot(d, d);
                let s = if long > 0.0 { dot(off, d) / long } else { 0.0 };
                dist(middle, along(p[0], d, s.clamp(0.0, 1.0))) <= reach + 2.0 * chords.sag
            };
            let mut stack: Vec<[f64; 2]> = spans
                .filter(|(_, p)| close(p))
                .map(|(t, _)| [t[0], t[1]])
                .collect();
            while let Some([a, b]) = stack.pop() {
                let all = pieces(&e.curve, [a, b])?.into_iter().flatten();
                let held: Vec<V> = all.map(|c| [c[0], c[1], c[2]].map(|x| x / c[3])).collect();
                let own = mul(add(e.curve.point(a), e.curve.point(b)), 0.5);
                let far = held.iter().map(|p| dist(*p, own)).fold(0.0, f64::max);
                if dist(own, middle) > far + reach {
                    continue;
                }
                if far <= 0.5 * reach || far < 1e-7 {
                    out.extend(held);
                } else {
                    let m = 0.5 * (a + b);
                    stack.extend([[a, m], [m, b]]);
                }
            }
        }
        Some(out)
    }

    /// What the face has in a part.
    fn piece(&self, part: Part) -> Piece {
        let (middle, reach, cone) = self.surface.hold(part);
        if !self.beside(middle, reach) {
            return match self.read.place(self.face, middle, 1e-9) {
                Place::Out => Piece::None,
                _ => Piece::All,
            };
        }
        // A part that turns little is seen whole from along its normal.
        let normal = self.surface.normal_at(part.map(|[a, b]| 0.5 * (a + b)));
        let (Some((points, long)), Some(normal), Some((_, lean))) =
            (self.surface.hull(part), normal, cone)
        else {
            return Piece::Open;
        };
        let Some(mut rim) = self.edges(middle, reach).filter(|_| lean < 0.7) else {
            return Piece::Open;
        };
        let last = points.len() - long;
        let corners = [0, long - 1, last, last + long - 1].map(|i| points[i]);
        // One on the outline counts: a corner of the surface is often one of the
        // face, and more points make the piece no smaller than it is.
        let inside = |p: &V| self.read.beside(self.face, *p, 1e-6) != Place::Out;
        rim.extend(corners.into_iter().filter(inside));
        if rim.is_empty() {
            return Piece::None;
        }
        let [low, high] = range(&points, middle, normal);
        let sides: [Vec<V>; 4] = [
            points[..long].to_vec(),
            points[last..].to_vec(),
            points.iter().step_by(long).copied().collect(),
            points[long - 1..].iter().step_by(long).copied().collect(),
        ];
        let bend = sides.iter().map(|side| {
            let (p, q) = (side[0], side[side.len() - 1]);
            let off = |x: &V| match unit(sub(q, p)) {
                Some(d) => norm(cross(sub(*x, p), d)),
                None => dist(*x, p),
            };
            side.iter().map(off).fold(0.0, f64::max)
        });
        Piece::Rim(rim, high - low, bend.fold(0.0, f64::max))
    }

    /// A part with its ball and hull.
    fn cell(&self, part: Part, wide: Option<f64>) -> Cell {
        let mut cell = Cell::of(&self.surface, part);
        cell.beside = wide
            .is_some_and(|wide| wide > cell.reach && self.beside(cell.middle, wide - cell.reach));
        cell
    }
}

/// A face's surface, a plane with an axis along the face's longest straight
/// edge.
fn aligned(read: &Read<'_>, face: usize) -> Arc<Surface> {
    let own = &read.solid.faces()[face];
    if let Surface::Plane(f) = &*own.surface {
        let lines = own.loops.iter().flatten().filter_map(|u| {
            let e = &read.solid.edges()[u.edge];
            let ends = e.range.map(|t| e.curve.point(t));
            matches!(&*e.curve, Curve::Line { .. }).then(|| sub(ends[1], ends[0]))
        });
        let longest = lines.max_by(|a, b| dot(*a, *a).total_cmp(&dot(*b, *b)));
        if let Some(f) = Frame::new(f.o, f.z, longest) {
            return Arc::new(Surface::Plane(f));
        }
    }
    Arc::clone(&own.surface)
}

/// The parameters a face reaches on a surface that goes on past it: along a
/// plane, and along the axis of a cylinder or cone. Lines, and circles about
/// the axis, end there exactly.
fn extent(read: &Read<'_>, face: usize, surface: &Surface) -> Part {
    let along = |o: V, axis: V| -> [f64; 2] {
        let mut out = [f64::INFINITY, f64::NEG_INFINITY];
        for u in read.solid.faces()[face].loops.iter().flatten() {
            let chords = &read.chords[u.edge];
            let [low, high] = range(&chords.p, o, axis);
            let [low, high] = match &*read.solid.edges()[u.edge].curve {
                Curve::Line { .. } => [low, high],
                Curve::Ellipse { f, a, b } => {
                    let middle = dot(sub(f.o, o), axis);
                    let wide = (a * dot(f.x, axis)).hypot(b * dot(f.y, axis));
                    [
                        (low - 2.0 * chords.sag).max(middle - wide),
                        (high + 2.0 * chords.sag).min(middle + wide),
                    ]
                }
                curve => {
                    // The controls of a spline hold it, and those of a round
                    // one lie level with it.
                    let e = &read.solid.edges()[u.edge];
                    let all = pieces(curve, e.range).into_iter().flatten().flatten();
                    let held: Vec<V> = all.map(|c| [c[0], c[1], c[2]].map(|x| x / c[3])).collect();
                    let [from, to] = if held.is_empty() {
                        [f64::NEG_INFINITY, f64::INFINITY]
                    } else {
                        range(&held, o, axis)
                    };
                    [
                        (low - 2.0 * chords.sag).max(from),
                        (high + 2.0 * chords.sag).min(to),
                    ]
                }
            };
            out = [out[0].min(low), out[1].max(high)];
        }
        out
    };
    let whole = [f64::NEG_INFINITY, f64::INFINITY];
    let own = match surface {
        Surface::Plane(f) => [along(f.o, f.x), along(f.o, f.y)],
        Surface::Cylinder { f, .. } | Surface::Cone { f, .. } => [whole, along(f.o, f.z)],
        Surface::Patch(p) => patch_range(read.solid, &read.chords, &read.solid.faces()[face], p),
        _ => [whole; 2],
    };
    own.map(|[low, high]| if low > high { whole } else { [low, high] })
}

/// A place where two faces come together other than along a border they may
/// touch at, or where no proof was found that they do not.
///
/// A face that touches another along its border stays on one side of it. One
/// that goes through it has parts on both, and no side is proved.
pub(super) fn meeting(
    reads: [&Read<'_>; 2],
    faces: [usize; 2],
    border: Option<Border>,
    dec: &mut Decider,
) -> Result<Option<V>, Refusal> {
    let Some(border) = border else {
        return kept(reads, faces, None, MOST, dec);
    };
    // A point of the second tells which side to try first.
    let first = &reads[0].solid.faces()[faces[0]].surface;
    let points = reads[1].points_in(faces[1]).into_iter();
    let offs = points.map(|p| first.foot(p, None).signed);
    let off = offs.fold(0.0, |a: f64, b| if b.abs() > a.abs() { b } else { a });
    let side = if off > 0.0 { 1.0 } else { -1.0 };
    let met = kept(reads, faces, Some((border, side)), MOST, dec)?;
    if met.is_none() {
        return Ok(None);
    }
    Ok(kept(reads, faces, Some((border, -side)), MOST, dec)?.and(met))
}

/// Whether two faces of one body are proved to keep apart. The two sides of a
/// thin wall are, however large: the number of pairs goes with the area over the
/// wall and the size of the bends.
pub(super) fn clear(
    read: &Read<'_>,
    faces: [usize; 2],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    const FEW: usize = 60_000;
    Ok(kept([read, read], faces, None, FEW, dec)?.is_none())
}

/// [`meeting`] with the side of the first surface that the second is to keep to
/// at its border: 1 for that of the surface's own normal.
fn kept(
    reads: [&Read<'_>; 2],
    faces: [usize; 2],
    border: Option<(Border, f64)>,
    most: usize,
    dec: &mut Decider,
) -> Result<Option<V>, Refusal> {
    let (border, side) = (border.map(|b| b.0), border.map_or(0.0, |b| b.1));
    let near = reads[0].boxes[faces[0]].overlap(&reads[1].boxes[faces[1]]);
    let of = [0, 1].map(|i: usize| Cut {
        read: reads[i],
        face: faces[i],
        surface: aligned(reads[i], faces[i]),
    });
    let left = match border {
        Some(border) => left_over((reads[0], faces[0]), &of[1], (border, side), &near, dec)?,
        None => None,
    };
    if left.as_ref().is_some_and(Vec::is_empty) {
        return Ok(None);
    }
    let held = |i: usize, part: Part| {
        let wide = border.filter(|_| i == 1).map(|border| border.wide);
        let cell = of[i].cell(part, wide);
        near.grown(cell.reach).holds(cell.middle).then_some(cell)
    };
    let mut cells: Vec<Cell> = Vec::new();
    let mut whole = [Vec::new(), Vec::new()];
    for i in 0..2 {
        let parts = match &left {
            Some(left) if i == 1 => left.clone(),
            _ => of[i].parts(&near),
        };
        for part in parts {
            if let Some(cell) = held(i, part) {
                whole[i].push(cells.len());
                cells.push(cell);
            }
        }
    }
    let mut halves: Vec<Option<Vec<usize>>> = (0..cells.len()).map(|_| None).collect();
    let mut stack: Vec<[usize; 2]> = Vec::new();
    for a in &whole[0] {
        let near = |b: &&usize| {
            let (a, b) = (&cells[*a], &cells[**b]);
            dist(a.middle, b.middle) <= a.reach + b.reach
        };
        stack.extend(whole[1].iter().filter(near).map(|b| [*a, *b]));
    }
    let mut count = 0;
    while let Some(pair) = stack.pop() {
        count += 1;
        if count % 16 == 0 {
            dec.charge_work(1)?;
        }
        let [a, b] = pair.map(|i| &cells[i]);
        if dist(a.middle, b.middle) > a.reach + b.reach {
            continue;
        }
        // First by the whole parts, then by what the faces have in them.
        let [[c, d], [e, f]] = [a.along, b.along];
        let ways = [
            a.normal,
            b.normal,
            unit(sub(b.middle, a.middle)),
            c,
            d,
            e,
            f,
        ];
        // Two that go through each other overlap along every direction of the
        // two by as much as they are large. Where they only seem to by less,
        // they touch at their ends.
        let ends = a.reach.min(b.reach) > 10.0 * border.map_or(0.0, |b| b.give);
        let mut first = a.reach > b.reach;
        let mut clear = false;
        for tight in [false, true] {
            let [own, other] = [&of[0], &of[1]].map(|cut| tight.then_some(cut));
            if tight {
                let none = |cell: &Cell, cut: &Cut<'_>| {
                    matches!(cell.piece.get_or_init(|| cut.piece(cell.part)), Piece::None)
                };
                if none(a, &of[0]) || none(b, &of[1]) {
                    clear = true;
                    break;
                }
            }
            let bounds = |n: V| Some([a.along(a.middle, n, own)?, b.along(a.middle, n, other)?]);
            // Bounds that leave no value between them say that a face has no
            // point in its part.
            let empty = |[low, high]: [f64; 2]| low > high + 1e-12;
            clear = ways.into_iter().flatten().any(|n| {
                let along = |normal: Option<V>| normal.is_some_and(|own| dot(own, n).abs() < 0.5);
                let flat = ends && along(a.normal) && along(b.normal);
                let slack = border.filter(|_| flat).map_or(0.0, |border| border.give);
                bounds(n).is_some_and(|[[low, high], [from, to]]| {
                    if empty([low, high]) || empty([from, to]) {
                        return true;
                    }
                    let sides = [from > high - slack, to < low + slack];
                    // The second has to keep to its side wherever it is over
                    // the first. One that goes through at a small angle is
                    // apart on the one side before the place and on the other
                    // after it.
                    let kept = match a.normal {
                        Some(own) if border.is_some() && !along(a.normal) => {
                            let up = dot(own, n) * side > 0.0;
                            [up, !up]
                        }
                        _ => [true; 2],
                    };
                    sides[0] && kept[0] || sides[1] && kept[1]
                })
            });
            // Beside its own boundary the second may lie along the first. Where
            // it is on its side already, the size of the parts is all that keeps
            // them from being apart: whether the first is the thicker.
            if let (false, Some(border), Some(n)) = (clear, border, a.normal) {
                let n = mul(n, -side);
                if let Some([[low, high], [from, to]]) = bounds(n)
                    && to - low <= border.give
                {
                    clear = b.beside;
                    first = high - low > to - from || a.reach > 8.0 * b.reach;
                }
            }
            if clear {
                break;
            }
        }
        if clear {
            continue;
        }
        let i = usize::from(!first);
        let (part, middle, reach) = (cells[pair[i]].part, a.middle, cells[pair[i]].reach);
        if reach < 1e-6 || count > most {
            return Ok(Some(middle));
        }
        if halves[pair[i]].is_none() {
            // Halve it the way that makes it smaller.
            let cut = [0, 1].map(|axis: usize| halved(part, axis));
            let surface = &of[i].surface;
            let small = cut.map(|half| surface.hold(half[0]).1);
            let normal = cells[pair[i]].normal;
            let thick = cut.map(|half| {
                let (hull, _) = surface.hull(half[0])?;
                let [low, high] = range(&hull, middle, normal?);
                Some(high - low)
            });
            let second = match thick {
                [Some(u), Some(v)] if (u - v).abs() > 0.2 * u.max(v) && u.max(v) > 1e-6 => v < u,
                _ => small[1] < small[0],
            };
            let mut made = Vec::with_capacity(2);
            for half in cut[usize::from(second)] {
                if let Some(cell) = held(i, half) {
                    // A part of what lies inside the face does so too.
                    if let Some(Piece::All) = cells[pair[i]].piece.get() {
                        let _ = cell.piece.set(Piece::All);
                    }
                    made.push(cells.len());
                    cells.push(cell);
                    halves.push(None);
                }
            }
            halves[pair[i]] = Some(made);
        }
        for half in halves[pair[i]].iter().flatten() {
            let mut next = pair;
            next[i] = *half;
            stack.push(next);
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::super::geom::Samples;
    use super::super::solid::{Edge, Face, Solid, Use, Vertex};
    use super::*;

    const WIDE: f64 = 10.0;

    /// A face over its corners in order, with an edge from each to the next.
    fn face(surface: Surface, corners: [V; 4], curves: [(Curve, [f64; 2]); 4]) -> Solid {
        let mut solid = Solid::of(
            corners.map(|p| Vertex { p, tol: 0.0 }).to_vec(),
            Vec::new(),
            Vec::new(),
        );
        let mut row = Vec::new();
        for (i, (curve, range)) in curves.into_iter().enumerate() {
            let forward = dist(curve.point(range[0]), corners[i]) < 1e-9;
            let ends = if forward {
                [i, (i + 1) % 4]
            } else {
                [(i + 1) % 4, i]
            };
            solid.edges_mut().push(Edge {
                curve: Arc::new(curve),
                range,
                ends,
                tol: 0.0,
            });
            row.push(Use { edge: i, forward });
        }
        solid.faces_mut().push(Face {
            surface: Arc::new(surface),
            same: true,
            loops: vec![row],
            points: Vec::new(),
            origins: Vec::new(),
            tol: 0.0,
            moved: 0.0,
            body: 0,
        });
        solid
    }

    /// A band of many small spans in a loop that runs through itself. That it does
    /// is said however many pairs its spans make.
    #[test]
    fn a_face_of_many_spans_is_found_to_run_into_itself() {
        let count = 130;
        let knots = |count: usize| -> Vec<f64> {
            let inner = (0..count - 1).map(|k| k as f64);
            let last = (count - 2) as f64;
            [0.0; 2].into_iter().chain(inner).chain([last; 2]).collect()
        };
        let row = |i: usize| -> Vec<V> {
            // Most of an eight, twice through its middle.
            let (s, c) = libm::sincos(-1.9 + 4.9 * i as f64 / (count - 1) as f64);
            let own = |j: usize| [10.0 * c, 10.0 * s * c, 10.0 * j as f64 / (count - 1) as f64];
            (0..count).map(own).collect()
        };
        let patch = Patch {
            degree: [2, 2],
            knots: [knots(count), knots(count)],
            controls: (0..count).map(row).collect(),
            weights: None,
            samples: Samples::default(),
        };
        let found = itself(&patch, [false; 2], 1e-3, &mut Decider::default());
        assert!(!found.unwrap().is_empty());
    }

    fn line(p: V, q: V) -> (Curve, [f64; 2]) {
        let long = dist(p, q);
        let d = unit(sub(q, p)).unwrap();
        (Curve::Line { o: p, d }, [0.0, long])
    }

    /// A flat square face with a dent beside its middle line, a millimetre and
    /// a half wide.
    fn floor(dent: f64) -> Solid {
        let count = 20;
        let step = WIDE / f64::from(count - 2);
        let mut knots = vec![0.0; 3];
        knots.extend((1..count - 2).map(|k| f64::from(k) * step));
        knots.extend([WIDE; 3]);
        // The middle of the stretch each control counts for.
        let at: Vec<f64> = (0..count as usize)
            .map(|i| 0.5 * (knots[i + 1] + knots[i + 2]))
            .collect();
        let deep = |x: f64, y: f64| {
            let near = |a: f64, b: f64| (a - b).abs() < 0.5 * step;
            if near(x, at[9]) && near(y, at[6]) {
                -dent
            } else {
                0.0
            }
        };
        let row = |x: &f64| at.iter().map(|y| [*x, *y, deep(*x, *y)]).collect();
        let patch = Patch {
            degree: [2, 2],
            knots: [knots.clone(), knots.clone()],
            controls: at.iter().map(row).collect(),
            weights: None,
            samples: Samples::default(),
        };
        let corners = [
            [0.0; 3],
            [WIDE, 0.0, 0.0],
            [WIDE, WIDE, 0.0],
            [0.0, WIDE, 0.0],
        ];
        let sides = std::array::from_fn(|i| line(corners[i], corners[(i + 1) % 4]));
        face(Surface::Patch(patch), corners, sides)
    }

    /// A quarter round of 4 mm under the floor that touches it along the line
    /// at y = 5, moved up by a little.
    fn strip(up: f64) -> Solid {
        let frame = |x: f64| Frame::new([x, 5.0, up - 4.0], [1.0, 0.0, 0.0], Some([0.0, 0.0, 1.0]));
        let quarter = std::f64::consts::FRAC_PI_2;
        let arc = |x: f64| (Curve::circle(frame(x).unwrap(), 4.0), [0.0, quarter]);
        let corners = [
            [0.0, 5.0, up],
            [0.0, 1.0, up - 4.0],
            [WIDE, 1.0, up - 4.0],
            [WIDE, 5.0, up],
        ];
        let sides = [
            arc(0.0),
            line(corners[1], corners[2]),
            arc(WIDE),
            line(corners[3], corners[0]),
        ];
        let surface = Surface::Cylinder {
            f: frame(0.0).unwrap(),
            r: 4.0,
        };
        face(surface, corners, sides)
    }

    fn meets(floor: &Solid, strip: &Solid) -> bool {
        let dec = &mut Decider::default();
        let [a, b] = [floor, strip].map(|s| Read::new(s, dec).unwrap());
        let border = Border {
            wide: 1.0,
            give: 1e-4,
        };
        meeting([&a, &b], [0, 0], Some(border), dec)
            .unwrap()
            .is_some()
    }

    /// A strip that touches a face along its border is proved clear of it. A
    /// dent in the face that reaches through the strip is found, however small
    /// a part of the face it is, and so is a strip that goes through the face
    /// at its border by a hundredth.
    #[test]
    fn a_dent_that_reaches_a_strip_is_found() {
        assert!(!meets(&floor(0.0), &strip(0.0)));
        // At the dent the strip is 0.2 mm below the floor.
        assert!(!meets(&floor(0.05), &strip(0.0)));
        assert!(meets(&floor(1.0), &strip(0.0)));
        assert!(meets(&floor(0.0), &strip(0.01)));
    }
}
