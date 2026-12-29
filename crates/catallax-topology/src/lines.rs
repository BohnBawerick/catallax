//! A solid along straight lines.
//!
//! Along any line a bounded solid is entered and left in turn, first in and at
//! last out. So the crossings of a line with the faces say by their order alone
//! which side of each face is material ([`Lines::sides`]), whatever a file says
//! of it. And where each face has a side already, one that is turned over, one
//! read as the rest of its surface, a hollow outside its solid or counted as
//! another one, and two pieces of material in one place each break the turn
//! somewhere.
//!
//! A line that comes nearer to an edge than the tolerances there, that only
//! grazes a face, or that meets more than two faces in one place says nothing.
//! Another is drawn then, and what no line could look at is not known.
//!
//! It asks of a face only what [`Skin`] has, so whoever has faces of another kind
//! can ask the same of them.

use std::cell::Cell;

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::vector::{V, along, cross, dot, length, sub, unit};

use crate::pieces::{Piece, Shape, Tree, clipped, halves, longer, middle, seen, tile, tiles};
use crate::region::STEPS_PER_UNIT;

type Uv = [f64; 2];

/// A face as a line meets it: a part of a surface with two parameters.
pub trait Skin {
    /// The rectangle of the parameters that the face lies in.
    fn rect(&self) -> [[f64; 2]; 2];
    /// Values of one parameter from one end of the rectangle to the other,
    /// between which the surface is smooth and turns by no more than an eighth.
    fn breaks(&self, axis: usize) -> Vec<f64>;
    /// A whole turn of each parameter that repeats.
    fn periods(&self) -> [Option<f64>; 2];
    /// The point at a place and what each parameter moves it by.
    fn jet(&self, uv: Uv) -> [V; 3];
    /// Whether a place is in the face, or `None` where it is no farther than
    /// `room` millimetres from the edges.
    fn place(&self, uv: Uv, room: f64) -> Option<bool>;
    /// Places inside the face, those farthest from its edges first.
    fn spots(&self) -> Vec<Uv>;
    /// How near to its edges, in millimetres, nothing is told: at least what
    /// their tolerances take up.
    fn room(&self) -> f64;
    /// What binary64 loses in a point of it near `p`.
    fn lost(&self, p: V) -> f64;
    /// Whether surely none of the face is over a rectangle of the parameters.
    fn misses(&self, _rect: [[f64; 2]; 2]) -> bool {
        false
    }
}

/// A crossing of a line and a face.
#[derive(Clone, Copy, Debug)]
pub struct Hit {
    /// How far along the line, in millimetres.
    pub at: f64,
    /// The place of the face in the list.
    pub face: usize,
    /// Whether the first slope crossed with the second goes on along the line.
    pub along: bool,
    /// Whether it is one of two in one place, where two faces lie on each other:
    /// one solid is left there and the one it touches is entered. Which comes
    /// first is not known.
    pub twin: bool,
}

/// A line through a place of a face, and every crossing along it in order.
pub struct Crossings {
    /// A point of the face.
    pub from: V,
    /// A unit vector.
    pub way: V,
    /// The crossings, the face's own at zero among them.
    pub hits: Vec<Hit>,
}

/// Faces that lines are drawn through.
pub struct Lines<S> {
    faces: Vec<S>,
    pieces: Vec<Piece>,
    tree: Tree,
    size: f64,
    looked: Cell<u64>,
}

/// Halvings of a tile until a line goes through it plainly.
const DEEPEST: u32 = 24;
/// A line this near to lying in a face, by the sine of the angle, grazes it.
const GRAZES: f64 = 0.05;
/// Lines drawn through a face at most, for those that say nothing.
const TRIES: usize = 16;

impl<S: Skin> Lines<S> {
    /// Takes the faces of a body.
    pub fn new(faces: Vec<S>, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut pieces = Vec::new();
        for (place, face) in faces.iter().enumerate() {
            let before = pieces.len();
            let [us, vs] = [0, 1].map(|axis| face.breaks(axis));
            for u in us.windows(2) {
                for v in vs.windows(2) {
                    let part = [[u[0], u[1]], [v[0], v[1]]];
                    tiles(&|uv| face.jet(uv)[0], part, 0, &mut |shape| {
                        pieces.push(Piece::new(place, shape, 0.0));
                    });
                }
            }
            dec.charge_work(1 + (pieces.len() - before) as u64 / 4)?;
        }
        let tree = Tree::new(&pieces);
        let size = tree
            .bounds()
            .map(|[low, high]| high - low)
            .into_iter()
            .fold(0.0, |size: f64, wide| size.hypot(wide));
        Ok(Self {
            faces,
            pieces,
            tree,
            size,
            looked: Cell::new(0),
        })
    }

    /// The faces, in the order they were given.
    pub fn faces(&self) -> &[S] {
        &self.faces
    }

    /// For each face, whether its first slope crossed with its second looks out
    /// of the material, by the order of the crossings alone. `None` where no line
    /// says so or two do not agree: the faces do not bound a solid there.
    pub fn sides(&self, dec: &mut Decider) -> Result<Vec<Option<bool>>, Refusal> {
        const LINES: usize = 2;
        let mut said: Vec<[usize; 2]> = vec![[0; 2]; self.faces.len()];
        for face in 0..self.faces.len() {
            dec.check_deadline()?;
            let more = LINES.saturating_sub(said[face].iter().sum());
            for line in self.through(face).take(more) {
                if line.hits.len() % 2 == 1 {
                    said[face][0] += 1;
                    said[face][1] += 1;
                    break;
                }
                for (place, hit) in line.hits.iter().enumerate() {
                    if hit.twin {
                        continue;
                    }
                    // The solid is left at every second one.
                    let out = hit.along == (place % 2 == 1);
                    said[hit.face][usize::from(out)] += 1;
                }
            }
            self.charge(dec)?;
        }
        Ok(said
            .into_iter()
            .map(|said| match said {
                [0, 0] => None,
                [0, _] => Some(true),
                [_, 0] => Some(false),
                _ => None,
            })
            .collect())
    }

    /// Charges what was looked at since the last time.
    pub fn charge(&self, dec: &mut Decider) -> Result<(), Refusal> {
        dec.charge_work(1 + self.looked.replace(0) / STEPS_PER_UNIT)
    }

    /// Every crossing of the line through a place of the body, in order. `None`
    /// where the line says nothing.
    pub fn hits(&self, from: V, way: V) -> Option<Vec<Hit>> {
        let ends = [-1.0, 1.0].map(|side| along(from, way, 2.0 * side * self.size));
        let mut found: Vec<(Hit, [f64; 2])> = Vec::new();
        let mut clear = true;
        let mut looked = 0;
        self.tree.passed(&self.pieces, ends, &mut looked, &mut |i| {
            let piece = &self.pieces[i];
            if clear {
                clear = self.cross(piece.of, &piece.shape, (from, way, ends), 0, &mut found);
            }
        });
        self.looked.set(self.looked.get() + looked);
        if !clear {
            return None;
        }
        found.sort_by(|a, b| a.0.at.total_cmp(&b.0.at));
        let mut hits: Vec<(Hit, [f64; 2])> = Vec::with_capacity(found.len());
        for next in found {
            if let Some(last) = hits.last_mut() {
                let near = next.0.at - last.0.at;
                let face = &self.faces[next.0.face];
                if near <= face.room().max(self.faces[last.0.face].room()) {
                    // Two tiles may both have a place that lies between them.
                    let periods = face.periods();
                    let one = last.0.face == next.0.face
                        && (0..2).all(|i| {
                            let step = next.1[i] - last.1[i];
                            let turns = periods[i].map_or(0.0, |p| (step / p).round() * p);
                            (step - turns).abs() <= 1e-6 * (1.0 + next.1[i].abs())
                        });
                    if one {
                        continue;
                    }
                    // Of two faces there, each is met once.
                    if last.0.twin || last.0.face == next.0.face {
                        return None;
                    }
                    last.0.twin = true;
                    let mut next = next;
                    next.0.twin = true;
                    hits.push(next);
                    continue;
                }
            }
            hits.push(next);
        }
        Some(hits.into_iter().map(|(hit, _)| hit).collect())
    }

    /// Adds where a line crosses a tile. `false` where that cannot be told.
    fn cross(
        &self,
        face: usize,
        shape: &Shape,
        line: (V, V, [V; 2]),
        depth: u32,
        found: &mut Vec<(Hit, [f64; 2])>,
    ) -> bool {
        let Shape::Tile {
            uv, frame, extent, ..
        } = shape
        else {
            return true;
        };
        let (from, way, ends) = line;
        self.looked.set(self.looked.get() + 9);
        if clipped(ends.map(|end| seen(end, frame)), extent, 0.0).is_none() {
            return true;
        }
        let own = &self.faces[face];
        let point = |uv: Uv| own.jet(uv)[0];
        // Whether the line goes through all of it the same way, and about as
        // steeply: then it meets it once at most, and steps lead there.
        let (mut least, mut most, mut lean) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY);
        let stops = uv.map(|[low, high]| [low, 0.5 * (low + high), high]);
        let mut through = [[0.0f64; 3]; 3];
        for (i, u) in stops[0].into_iter().enumerate() {
            for (k, v) in stops[1].into_iter().enumerate() {
                let [_, du, dv] = own.jet([u, v]);
                let normal = cross(du, dv);
                let here = dot(normal, way);
                through[i][k] = here;
                (least, most) = (least.min(here), most.max(here));
                lean = lean.min(here.abs() / length(normal));
            }
        }
        let plain = least * most > 0.0
            && least.abs().min(most.abs()) >= 0.25 * least.abs().max(most.abs())
            && lean >= GRAZES;
        if !plain {
            if own.misses(*uv) {
                return true;
            }
            if depth == DEEPEST {
                return false;
            }
            // Along the parameter that changes it most, or the longer one.
            let mut change = [0.0f64; 2];
            for i in 0..3 {
                change[0] = change[0].max((through[2][i] - through[0][i]).abs());
                change[1] = change[1].max((through[i][2] - through[i][0]).abs());
            }
            let axis = if (change[0] - change[1]).abs() > 0.1 * (change[0] + change[1]) {
                usize::from(change[0] < change[1])
            } else {
                longer(&point, *uv)
            };
            return halves(*uv, axis)
                .into_iter()
                .all(|half| self.cross(face, &tile(&point, half).0, line, depth + 1, found));
        }
        // Newton's steps from the middle, kept beside the tile.
        let mut at = middle(*uv);
        let lost = own.lost(from) + 1e-15 * self.size;
        let mut done = false;
        for _ in 0..40 {
            let [p, du, dv] = own.jet(at);
            let normal = cross(du, dv);
            let away = sub(p, from);
            let far = dot(away, normal) / dot(way, normal);
            let off = sub(along(from, way, far), p);
            if length(off) <= lost {
                done = true;
                break;
            }
            let size = dot(normal, normal);
            let step = [
                dot(cross(off, dv), normal) / size,
                dot(cross(du, off), normal) / size,
            ];
            let next = [0, 1].map(|i| {
                let [low, high] = uv[i];
                let room = 0.25 * (high - low);
                (at[i] + step[i]).clamp(low - room, high + room)
            });
            if (0..2).all(|i| (next[i] - at[i]).abs() <= 1e-15 * (1.0 + at[i].abs())) {
                // It stands still: on the way out of the tile, or as near as the
                // numbers go.
                done = length(off) <= 64.0 * lost;
                break;
            }
            at = next;
        }
        let beside = (0..2).all(|i| {
            let [low, high] = uv[i];
            let room = 1e-9 * (high - low);
            (low - room..=high + room).contains(&at[i])
        });
        if !done {
            // Steps that end inside have lost their way, and outside there is
            // nothing to find.
            return !beside;
        }
        if !beside {
            return true;
        }
        let Some(inside) = own.place(at, own.room()) else {
            return false;
        };
        if inside {
            let [p, du, dv] = own.jet(at);
            let hit = Hit {
                at: dot(sub(p, from), way),
                face,
                along: dot(cross(du, dv), way) > 0.0,
                twin: false,
            };
            found.push((hit, at));
        }
        true
    }

    /// Lines through places of a face that say something, one after another.
    pub fn through(&self, face: usize) -> impl Iterator<Item = Crossings> + '_ {
        let own = &self.faces[face];
        let spots = own.spots();
        let count = spots.len();
        (0..if count > 0 { TRIES } else { 0 }).filter_map(move |k| {
            let uv = spots[k % count];
            let [from, du, dv] = own.jet(uv);
            let normal = unit(cross(du, dv))?;
            let side = unit(du)?;
            // Leaning by no angle that a part is likely to have, and another way
            // each time.
            let part = |start: f64, step: f64| (start + step * k as f64) % 1.0;
            let [first, second] = [part(0.83, 0.618_034), part(0.71, 0.754_878)];
            let aside = unit(along(
                side.map(|x| x * (2.0 * first - 1.0)),
                cross(normal, side),
                2.0 * second - 1.0,
            ))?;
            let slope = 0.217 + part(0.0, 0.569_84);
            let way = unit(along(normal, aside, slope))?;
            let hits = self.hits(from, way)?;
            // A line that did not find the face it was drawn through says nothing.
            let room = own.room().max(1e-9 * self.size);
            hits.iter()
                .any(|hit| hit.face == face && hit.at.abs() <= room)
                .then_some(Crossings { from, way, hits })
        })
    }

    /// Lines beside another through the same place, at most two that say something.
    pub fn beside(&self, line: &Crossings) -> impl Iterator<Item = Vec<Hit>> + '_ {
        let (from, way) = (line.from, line.way);
        let aside = unit(cross(way, [0.36, 0.48, 0.8])).unwrap_or([1.0, 0.0, 0.0]);
        [0.003, -0.007, 0.011, -0.017]
            .into_iter()
            .filter_map(move |by| self.hits(from, unit(along(way, aside, by))?))
            .take(2)
    }
}
