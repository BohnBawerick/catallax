//! Whether a draft has changed what its walls swept, and nothing else.
//!
//! In any plane beside the neutral one a chosen wall is a line or a curve that moves
//! from its old place to its new one. The points that it goes over change: into
//! material on one side of the neutral plane, and out of it on the other. This module
//! asks a result for that, by the body before and the places of the walls alone. How
//! the result was made has no part in it.
//!
//! - **A point that changed was swept.** It lies between the two places of a chosen
//!   wall. The wall moves through one part of the plane, hollow or material, and does
//!   not come out of it: walls of a hole that have met inside the body do not go on
//!   outside it. So the point is in the part of the plane that the wall bounds, or that
//!   a face bounds which the wall passes on its way, as a bevel at its end.
//! - **A point that was swept changed.** Straight from the wall to its new place, with
//!   nothing between, no other wall could have stopped it. A face beside the wall trims
//!   it as it goes, and past that face's own surface, carried on, nothing is said.
//!
//! The points are beside the faces that the result has new, and beside those that it
//! has lost, on both sides. A wrong piece is bounded by such faces.

use std::collections::BTreeSet;

use catallax_numbers::{Decider, Refusal};

use super::boolean::{Kind, boolean};
use super::geom::{Surface, V, along, cross, dist, dot, mul, norm, sub, unit};
use super::solid::{Place, Read, Solid};
use super::split::half_space;
use super::wedge::mark;
use super::write::outer_loop;

/// How far beside a face its two sides are asked, in mm.
const BESIDE: f64 = 1e-3;

/// How far a point is from a place of a wall at the least to be clear of it.
const CLEAR: f64 = 2e-4;

/// A chosen wall: the face, and where it is after the draft. Each place has the way the
/// wall looks there, along the surface's normal or against it.
pub(super) struct Wall<'a> {
    pub face: usize,
    pub places: [(&'a Surface, bool); 2],
}

/// What is beside a wall.
struct Near {
    /// The faces that share a corner with it, and those that do so with a face that it
    /// passes whole.
    faces: BTreeSet<usize>,
    /// The faces that it ends at, and whether the material's corner there is an outside
    /// one. A wall that moves out goes no farther along itself than such a face is, and
    /// one that moves in no farther than a face at an inside corner.
    ends: Vec<(usize, bool)>,
}

/// Which way the points that a wall goes over change.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Way {
    Filled,
    Cleared,
}

impl Wall<'_> {
    /// How far outside each place of the wall a point is.
    fn out(&self, x: V) -> [f64; 2] {
        self.places.map(|(surface, same)| {
            let sign = if same { 1.0 } else { -1.0 };
            if let Surface::Cone { f, r, slope } = surface
                && r + slope * dot(sub(x, f.o), f.z) <= 0.0
            {
                // Past the tip there is none of what the wall went round.
                let looks = surface.foot(along(f.o, f.x, *r), None).normal;
                return sign * dot(looks, f.x) * f64::MAX;
            }
            let foot = surface.foot(x, None);
            sign * dot(sub(x, surface.point(foot.uv)), foot.normal)
        })
    }

    /// Whether a point is between the two places, or no farther than "by" past them.
    fn between(&self, x: V, way: Way, by: f64) -> bool {
        let [old, new] = self.out(x);
        match way {
            Way::Filled => old > -by && new < by,
            Way::Cleared => old < by && new > -by,
        }
    }

    fn near(&self, read: &Read<'_>) -> Near {
        let solid = read.solid;
        let corners = |face: usize| -> BTreeSet<usize> {
            let uses = solid.faces[face].loops.iter().flatten();
            uses.flat_map(|u| solid.edges[u.edge].ends).collect()
        };
        // A face that only shares a corner with the wall may come to share an edge.
        let next = |face: usize| -> BTreeSet<usize> {
            let own = corners(face);
            (0..solid.faces.len())
                .filter(|other| *other != face && !own.is_disjoint(&corners(*other)))
                .collect()
        };
        let passed = |face: usize| {
            let uses = solid.faces[face].loops.iter().flatten();
            let mut points: Vec<V> = uses
                .flat_map(|u| read.chords[u.edge].p.iter().copied())
                .collect();
            points.extend(read.points_in(face));
            [Way::Filled, Way::Cleared]
                .iter()
                .any(|way| points.iter().all(|p| self.between(*p, *way, CLEAR)))
        };
        let mut all = next(self.face);
        let mut open: Vec<usize> = all.iter().copied().collect();
        while let Some(face) = open.pop() {
            catallax_numbers::tick();
            if passed(face) {
                for other in next(face) {
                    if all.insert(other) {
                        open.push(other);
                    }
                }
            }
        }
        let mut ends: Vec<(usize, bool)> = Vec::new();
        for u in solid.faces[self.face].loops.iter().flatten() {
            for &(face, forward) in &read.users[u.edge] {
                let e = &solid.edges[u.edge];
                let p = e.curve.point(e.middle());
                let Some(way) = e.curve.tangent(e.middle()).and_then(unit) else {
                    continue;
                };
                if face == self.face {
                    continue;
                }
                // The way into the other face, which is on the left of its boundary.
                let way = mul(way, if forward { 1.0 } else { -1.0 });
                let into = cross(read.normal(face, p), way);
                let lean = dot(read.normal(self.face, p), into);
                if lean.abs() > 1e-3 {
                    ends.push((face, lean < 0.0));
                }
            }
        }
        // A face that it ends at both ways says nothing.
        let both: Vec<usize> = ends
            .iter()
            .filter(|(face, out)| ends.contains(&(*face, !out)))
            .map(|(face, _)| *face)
            .collect();
        // Nor does one that the wall goes on past, as the side of a rib on it.
        let uses = solid.faces[self.face].loops.iter().flatten();
        let own: Vec<V> = uses
            .flat_map(|u| read.chords[u.edge].p.iter().copied())
            .collect();
        ends.retain(|(face, outside)| {
            let other = &solid.faces[*face];
            let there = Wall {
                face: *face,
                places: [(&*other.surface, other.same); 2],
            };
            let sign = if *outside { 1.0 } else { -1.0 };
            !both.contains(face) && own.iter().all(|p| sign * there.out(*p)[0] <= 1e-2)
        });
        Near { faces: all, ends }
    }

    /// The point of the wall's old place straight across from a point, in the plane
    /// through it that a normal is square to.
    fn from(&self, x: V, normal: V) -> Option<V> {
        let mut q = x;
        for _ in 0..16 {
            let foot = self.places[0].0.foot(q, None);
            let off = dot(sub(q, self.places[0].0.point(foot.uv)), foot.normal);
            if off.abs() <= 1e-9 {
                return Some(q);
            }
            let across = along(foot.normal, normal, -dot(foot.normal, normal));
            let steep = dot(across, across);
            if steep < 1e-4 {
                return None;
            }
            q = along(q, across, -off / steep);
        }
        None
    }
}

/// A point that the walls should have changed and did not, or one that they could not.
pub(super) fn missed(
    before: &Solid,
    after: &Solid,
    walls: &[Wall<'_>],
    normal: V,
    dec: &mut Decider,
) -> Result<Option<V>, Refusal> {
    let reads = [Read::new(before, dec)?, Read::new(after, dec)?];
    let beside: Vec<Near> = walls.iter().map(|wall| wall.near(&reads[0])).collect();
    let marks = [before, after]
        .map(|solid| -> BTreeSet<_> { (0..solid.faces.len()).map(|f| mark(solid, f)).collect() });
    for k in 0..2 {
        for face in 0..reads[k].solid.faces.len() {
            if marks[1 - k].contains(&mark(reads[k].solid, face)) {
                continue;
            }
            let points = reads[k].points_in(face);
            for p in points.into_iter().take(4) {
                let looks = reads[k].normal(face, p);
                for side in [BESIDE, -BESIDE] {
                    let x = along(p, looks, side);
                    dec.charge_work(8)?;
                    if wrong(&reads, (walls, &beside), normal, x, dec)? {
                        return Ok(Some(x));
                    }
                }
            }
        }
    }
    Ok(None)
}

/// Whether the result is wrong at a point.
fn wrong(
    reads: &[Read<'_>; 2],
    (walls, beside): (&[Wall<'_>], &[Near]),
    normal: V,
    x: V,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut inside = [false; 2];
    for (read, inside) in reads.iter().zip(&mut inside) {
        *inside = match read.contains(x, dec) {
            Ok(inside) => inside,
            Err(why) if why.undecided().is_some() => return Err(why),
            // Too near another face for either side.
            Err(_) => return Ok(false),
        };
    }
    let [was, is] = inside;
    // Whether nothing of the body before is between the point and the wall.
    let straight = |wall: &Wall<'_>, dec: &mut Decider| -> Result<Option<V>, Refusal> {
        let Some(from) = wall.from(x, normal) else {
            return Ok(None);
        };
        let far = dist(x, from);
        let Some(way) = unit(sub(from, x)).filter(|_| far > CLEAR) else {
            return Ok(Some(from));
        };
        let passes = reads[0].passes(x, way, 0.0, dec)?;
        let clear = passes.is_some_and(|passes| passes.iter().all(|p| p.t > far - CLEAR));
        Ok(clear.then_some(from))
    };
    // Whether the way from the wall to the point goes over a face beside the wall,
    // carried on, where it is before or after the draft.
    let out = |face: usize, p: V| {
        let own = &reads[0].solid.faces[face];
        let stays = Wall {
            face,
            places: [(&*own.surface, own.same); 2],
        };
        let wall = walls.iter().find(|wall| wall.face == face);
        wall.map_or_else(|| stays.out(p), |wall| wall.out(p))
    };
    let trimmed = |beside: &Near, from: V| {
        beside.faces.iter().any(|face| {
            let [a, b] = [from, x].map(|p| out(*face, p));
            (0..2).any(|k| a[k].min(b[k]) < CLEAR && a[k].max(b[k]) > -CLEAR)
        })
    };
    if was == is {
        let way = if was { Way::Cleared } else { Way::Filled };
        for (wall, beside) in walls.iter().zip(beside) {
            if wall.between(x, way, -CLEAR)
                && let Some(from) = straight(wall, dec)?
                && reads[0].beside(wall.face, from, 1e-6) == Place::In
                && !trimmed(beside, from)
            {
                return Ok(true);
            }
        }
        return Ok(false);
    }
    let way = if is { Way::Filled } else { Way::Cleared };
    let mut over = Vec::new();
    for (wall, beside) in walls.iter().zip(beside) {
        // Past the face that it ends at the wall sweeps nothing.
        let past = beside.ends.iter().any(|(face, outside)| {
            let far = out(*face, x)[1];
            match way {
                Way::Filled => *outside && far > CLEAR,
                Way::Cleared => !outside && far < -CLEAR,
            }
        });
        if wall.between(x, way, CLEAR) && !past {
            // Straight across from the wall itself nothing more is asked. Beside its end
            // it has gone on along a neighbour, or it has met another wall.
            if let Some(from) = straight(wall, dec)?
                && reads[0].beside(wall.face, from, 1e-6) == Place::In
            {
                return Ok(false);
            }
            over.push((wall, &beside.faces));
        }
    }
    if over.is_empty() {
        return Ok(true);
    }
    Ok(!bounded(&reads[0], &over, normal, x, way, dec)?)
}

/// Whether one of some walls, or a face beside it, bounds the part of a plane that a
/// point is in: the material or the hollow round it, in the plane through it that a
/// normal is square to. A plane that runs along a face says nothing, and then one a
/// little higher or lower is taken, as far as the way there is clear.
fn bounded(
    read: &Read<'_>,
    walls: &[(&Wall<'_>, &BTreeSet<usize>)],
    normal: V,
    at: V,
    way: Way,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if seen(read, walls, normal, at, dec)? {
        return Ok(true);
    }
    for (rise, up) in [0.0, 0.011, -0.011, 0.07, -0.07]
        .into_iter()
        .flat_map(|rise| [(rise, 1.0), (rise, -1.0)])
    {
        let x = along(at, normal, rise);
        if rise.abs() > 0.0 {
            let there = mul(normal, rise.signum());
            let passes = read.passes(at, there, 0.0, dec)?;
            if passes.is_none_or(|passes| passes.iter().any(|p| p.t < rise.abs() + CLEAR)) {
                continue;
            }
        }
        let normal = mul(normal, up);
        let block = half_space(x, normal, &read.bounds, &[])?;
        let part = match boolean(read.solid, &block, Kind::Intersect, dec) {
            Ok(part) => part,
            Err(why) if why.undecided().is_some() => return Err(why),
            Err(_) => continue,
        };
        let own = Read::new(&part, dec)?;
        let caps: Vec<usize> = (0..part.faces.len())
            .filter(|f| {
                part.faces[*f].surface.plane_frame().is_some_and(|frame| {
                    norm(cross(frame.z, normal)) <= 1e-9
                        && dot(sub(frame.o, x), normal).abs() <= 1e-7
                })
            })
            .collect();
        // The boundaries in the plane, and whether each is the outer one of its part.
        let rows: Vec<(usize, usize, bool)> = caps
            .iter()
            .flat_map(|cap| {
                let outer = outer_loop(&part, *cap);
                (0..part.faces[*cap].loops.len()).map(move |r| (*cap, r, outer == Some(r)))
            })
            .collect();
        let Some([a, b]) = unit(cross(normal, [0.36, 0.48, 0.8])).map(|a| [a, cross(normal, a)])
        else {
            continue;
        };
        let flat = |p: V| [dot(p, a), dot(p, b)];
        let outline = |(cap, r, _): &(usize, usize, bool)| -> Vec<[f64; 2]> {
            let mut out = Vec::new();
            for u in &part.faces[*cap].loops[*r] {
                let mut points: Vec<_> = own.chords[u.edge].p.iter().map(|p| flat(*p)).collect();
                if !u.forward {
                    points.reverse();
                }
                out.extend(points);
            }
            out
        };
        let outlines: Vec<Vec<[f64; 2]>> = rows.iter().map(outline).collect();
        // The hollow that a place is in: the least boundary of a hole round it. "None"
        // is all that lies outside.
        let hollow = |p: [f64; 2], except: Option<usize>| -> Option<usize> {
            (0..rows.len())
                .filter(|i| !rows[*i].2 && except.is_none_or(|cap| rows[*i].0 != cap))
                .filter(|i| holds(&outlines[*i], p))
                .min_by(|i, j| area(&outlines[*i]).total_cmp(&area(&outlines[*j])))
        };
        let round: Vec<usize> = if way == Way::Cleared {
            let cap = caps.iter().find(|f| own.beside(**f, x, 1e-7) == Place::In);
            let Some(cap) = cap else {
                continue;
            };
            (0..rows.len()).filter(|i| rows[*i].0 == *cap).collect()
        } else {
            let here = hollow(flat(x), None);
            (0..rows.len())
                .filter(|i| {
                    here == Some(*i)
                        || rows[*i].2
                            && outlines[*i]
                                .first()
                                .is_some_and(|p| hollow(*p, Some(rows[*i].0)) == here)
                })
                .collect()
        };
        let edges = round.iter().flat_map(|i| {
            let (cap, r, _) = rows[*i];
            part.faces[cap].loops[r].iter().map(|u| u.edge)
        });
        let mut places = edges.flat_map(|edge| {
            let e = &part.edges[edge];
            [0.1, 0.3, 0.5, 0.7, 0.9]
                .map(|s| e.curve.point(e.range[0] + s * (e.range[1] - e.range[0])))
        });
        let on = |face: usize, p: V| {
            read.boxes[face].grown(1e-5).holds(p)
                && read.solid.faces[face].surface.foot(p, None).signed.abs() <= 1e-5
                && read.beside(face, p, 1e-5) != Place::Out
        };
        return Ok(places.any(|p| {
            walls
                .iter()
                .any(|(wall, beside)| on(wall.face, p) || beside.iter().any(|face| on(*face, p)))
        }));
    }
    Ok(false)
}

/// Whether a straight way from a point to one of some walls, or to a face beside it, is
/// clear in the plane through the point that a normal is square to.
fn seen(
    read: &Read<'_>,
    walls: &[(&Wall<'_>, &BTreeSet<usize>)],
    normal: V,
    x: V,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut faces: Vec<usize> = Vec::new();
    for (wall, beside) in walls {
        for face in std::iter::once(&wall.face).chain(*beside) {
            if faces.len() < 24 && !faces.contains(face) {
                faces.push(*face);
            }
        }
    }
    for face in faces {
        let own = &read.solid.faces[face];
        // Where the plane goes over the face's boundary.
        let mut ends: Vec<V> = Vec::new();
        for u in own.loops.iter().flatten() {
            for pair in read.chords[u.edge].p.windows(2) {
                catallax_numbers::tick();
                let [a, b] = [pair[0], pair[1]].map(|p| dot(sub(p, x), normal));
                if (a > 0.0) != (b > 0.0) {
                    ends.push(along(pair[0], sub(pair[1], pair[0]), a / (a - b)));
                }
            }
        }
        let middles = (0..ends.len())
            .flat_map(|i| (0..i).map(move |j| (i, j)))
            .take(6);
        let places: Vec<V> = middles
            .map(|(i, j)| {
                let p = along(ends[i], sub(ends[j], ends[i]), 0.5);
                own.surface.point(own.surface.foot(p, None).uv)
            })
            .collect();
        for p in places {
            if read.beside(face, p, 1e-6) != Place::In {
                continue;
            }
            let far = dist(x, p);
            let Some(way) = unit(sub(p, x)) else {
                return Ok(true);
            };
            dec.charge_work(4)?;
            let passes = read.passes(x, way, 0.0, dec)?;
            if passes.is_some_and(|passes| passes.iter().all(|p| p.t > far - 1e-3)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether a closed outline goes round a place.
fn holds(outline: &[[f64; 2]], p: [f64; 2]) -> bool {
    let mut inside = false;
    for (i, a) in outline.iter().enumerate() {
        let b = outline[(i + 1) % outline.len()];
        if (a[1] > p[1]) != (b[1] > p[1])
            && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
        {
            inside = !inside;
        }
    }
    inside
}

fn area(outline: &[[f64; 2]]) -> f64 {
    let pairs = outline.iter().enumerate();
    let sum: f64 = pairs
        .map(|(i, a)| {
            let b = outline[(i + 1) % outline.len()];
            a[0] * b[1] - a[1] * b[0]
        })
        .sum();
    0.5 * sum.abs()
}
