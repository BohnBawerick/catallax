//! Which side of each face of a solid is material, from where the faces lie.
//!
//! A STEP file says it three times over: by the sense of a face, by the order of its
//! loops and by the flag of each bound. Writers get each of them wrong, and what they
//! contradict each other about cannot be settled by asking which is wrong more often.
//! So none of them is asked.
//!
//! - **The part of its surface.** The loops of a face, whatever way they are written,
//!   part its surface in two, and the face is the part with no outside in it or the one
//!   its seam lies in ([`crate::chart::Chart::parted`]). Of a surface that closes, with
//!   no seam, both parts stay possible.
//! - **Neighbours.** Two faces go along the edge they share opposite ways. So of a
//!   whole shell one thing is left to know.
//! - **Lines.** Along any line the boundary of a solid goes in and out in turn. A line
//!   through each face says which way the face looks and which part of its surface it
//!   is, as far as anything can.
//!
//! A ball cut by a plane has the same edge as the cap that was cut off, and both are
//! solids. Where a choice like this is left, the marks of the file make it if with them
//! every face looks out of the material and every loop goes round its face.
//!
//! In a file with a wrong mark somewhere, a face with a choice is taken as its own marks
//! have it if it then runs on smoothly from the face beside it. Folded back along their
//! edge, the two would leave the solid or the gap no thickness there. That is rare, but a
//! rod with a pocket as round as itself in its end is so.
//!
//! Where neither tells, or where two lines disagree, nothing is sure, and the face is
//! named.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Refusal};

use crate::chart::Side;
use crate::geom::{Surface, V, cross, dist, dot, norm};
use crate::solid::{Edge, Pass, Place, Read, Solid, Use, rays};

/// What has to be turned so that a face looks out of the material with its loops
/// round it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Turn {
    /// Whether the normal is the other way.
    pub normal: bool,
    /// Of each loop, whether it is travelled the other way.
    pub loops: Vec<bool>,
}

impl Turn {
    /// Whether the face is right as it stands.
    pub fn is_none(&self) -> bool {
        !self.normal && !self.loops.contains(&true)
    }
}

/// What the lines say of a solid.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Sides {
    /// For each face. Empty where the marks stay as they are.
    pub turns: Vec<Turn>,
    /// A face of which it is not sure.
    pub unsure: Option<Unsure>,
    /// Whether that is so only with every line drawn between its own corners.
    pub straight: bool,
}

/// A face of which nothing sure can be said.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Unsure {
    /// The face, by its place in the body.
    pub face: usize,
    /// Why nothing sure can be said of it.
    pub why: String,
    /// Whether the faces bound a solid, or more than one, and only the marks do not say
    /// which. Else no choice of sides makes one of them.
    pub only_marks: bool,
    /// Whether the faces lie on each other, so that there is nothing between them.
    pub thin: bool,
}

/// What the loops alone say of a face.
struct Region {
    /// Of each loop, whether it goes the wrong way round the face for its normal.
    wrong: Vec<bool>,
    /// Whether the rest of the surface could be the face as well.
    either: bool,
    /// Whether it has no width, so that no line can be drawn through it.
    flat: bool,
}

/// What one line allows: for each of some unknowns its value, where it has one.
struct Table {
    face: usize,
    rows: Vec<BTreeMap<usize, bool>>,
}

/// More unknown faces than this on one line, and another line is drawn.
const MOST: usize = 8;
/// So many lines that leave the body once too often or too seldom, and no other, are no
/// accident of a joint that one slips through.
const ODD: usize = 4;
/// Points of a face that lines are drawn through at most.
const POINTS: usize = 4;

/// A face narrower than this, in millimetres, has no width: a micrometre. Were it marked
/// wrongly, the boundary would stay open by its area, which goes into what a weight states.
const NO_WIDTH: f64 = 1e-3;

/// How narrow a face with no width may be, as a share of its body's size: at most a
/// ten-thousandth of it, and never wider than `NO_WIDTH`. Two copies of an edge written to
/// a few digits can weave farther apart than the tolerances stored on them say, but on a
/// large body that weave can be far wider than a thin face, so the share only narrows the
/// old limit and never widens it.
const WIDTH_SHARE: f64 = 1e-4;

/// Whether every edge of some loops of a face lies on another one of them, as near as the
/// two edges may be off by and as narrow as a body of its size can tell apart. Of most faces
/// the first place says that it does not.
fn without_width(read: &Read<'_>, loops: &[Vec<Use>]) -> bool {
    let edges: Vec<usize> = loops.iter().flatten().map(|used| used.edge).collect();
    let body = (WIDTH_SHARE * read.bounds.size()).min(NO_WIDTH);
    let on_another = |edge: &usize| {
        let own = &read.solid.edges()[*edge];
        let [from, to] = own.range;
        [0.1, 0.3, 0.5, 0.7, 0.9].iter().all(|share| {
            let p = own.curve.point(from + share * (to - from));
            edges.iter().any(|other| {
                let near = (own.tol + read.solid.edges()[*other].tol).max(body);
                other != edge && read.nearest_on(*other, p).gap <= near
            })
        })
    };
    !edges.is_empty() && edges.iter().all(on_another)
}

/// Reads the loops of a face without their direction. `None` where no path across the
/// surface tells which part of it they bound.
///
/// A hole between two edges that lie on each other takes nothing from the face, and where
/// it lies on the face's outer boundary no path tells its side. Then the others tell alone,
/// and it goes round as the file has it.
fn region(read: &Read<'_>, face: usize, flat_torn: bool) -> Option<Region> {
    region_but(read, face, flat_torn, &BTreeSet::new()).or_else(|| {
        let loops = &read.solid.faces()[face].loops;
        let empty: BTreeSet<usize> = (0..loops.len())
            .filter(|&row| without_width(read, &loops[row..=row]))
            .collect();
        (!empty.is_empty() && empty.len() < loops.len())
            .then(|| region_but(read, face, flat_torn, &empty))?
    })
}

/// [`region`] by all loops but some.
fn region_but(
    read: &Read<'_>,
    face: usize,
    flat_torn: bool,
    but: &BTreeSet<usize>,
) -> Option<Region> {
    let own = &read.solid.faces()[face];
    let mut count = BTreeMap::<usize, u32>::new();
    for used in own.loops.iter().flatten() {
        *count.entry(used.edge).or_default() += 1;
    }
    let seams: BTreeSet<usize> = count
        .iter()
        .filter(|(_, n)| **n > 1)
        .map(|(e, _)| *e)
        .collect();
    // A loop is cut where it comes to a seam.
    let mut strands: Vec<Vec<Side>> = Vec::new();
    let mut of = Vec::with_capacity(own.loops.len());
    for (place, row) in own.loops.iter().enumerate() {
        let first = strands.len();
        let mut on = false;
        for used in row.iter().filter(|_| !but.contains(&place)) {
            if seams.contains(&used.edge) {
                on = false;
                continue;
            }
            if !on {
                strands.push(Vec::new());
                on = true;
            }
            strands.last_mut()?.push((used.edge, used.forward));
        }
        of.push(first..strands.len());
    }
    let chart = read.chart(face);
    let loose = |edge: usize| read.solid.edges()[edge].tol;
    // Two edges as near each other as they are loose cross here and there, and what a
    // path tells of the two sides is chance. A face with no width whose path answers
    // contradict one another is taken as written; a wider one is read by the clearest
    // path. One whose paths tell keeps their answer.
    let thin = seams.is_empty() && !chart.open().is_empty() && without_width(read, &own.loops);
    let flat = || Region {
        wrong: vec![false; own.loops.len()],
        either: false,
        flat: true,
    };
    let Some((left, either, torn)) = chart.parted(&strands, &seams, &loose) else {
        return thin.then(flat);
    };
    if torn && (thin || flat_torn) {
        return Some(flat());
    }
    let mut wrong = Vec::with_capacity(own.loops.len());
    for (place, (row, strands)) in own.loops.iter().zip(of).enumerate() {
        let own_way = if but.contains(&place) {
            None
        } else if strands.is_empty() {
            let row: Vec<Side> = row.iter().map(|u| (u.edge, u.forward)).collect();
            chart.round_seams(&row).map(|round| round == own.same)
        } else {
            let first = left[strands.start];
            // A loop that goes the right way in one place and not in another has edges
            // that do not follow each other.
            if left[strands].iter().any(|other| *other != first) {
                return thin.then(flat);
            }
            Some(first)
        };
        wrong.push(own_way == Some(false));
    }
    // A vertex on its own is a bound as well, and a place in the face. It has no way
    // round that a writer could get wrong. One that is as near the boundary as the solid is
    // loose says nothing. Nor does one in the part that the loops leave out: a writer that
    // cuts a ball in parts may leave the vertex of its pole with any of them.
    let near = read.solid.tolerance().max(1e-5);
    let part: BTreeSet<Side> = strands
        .iter()
        .zip(&left)
        .flat_map(|(row, left)| {
            row.iter()
                .map(|(piece, forward)| (*piece, *forward == *left))
        })
        .collect();
    let in_it = |p: V| chart.within(p, &part, near) == Some(true);
    let mut alone = own.points.iter();
    let told = either && alone.any(|point| in_it(read.solid.vertices()[*point].p));
    Some(Region {
        wrong,
        either: either && !told,
        flat: false,
    })
}

/// Turns some loops of a solid.
fn turned(solid: &mut Solid, face: usize, loops: impl Iterator<Item = bool>) {
    for (row, turn) in solid.faces_mut()[face].loops.iter_mut().zip(loops) {
        if turn {
            row.reverse();
            for used in row {
                used.forward = !used.forward;
            }
        }
    }
}

/// Faces joined by what their edges say of them: whether two are to be turned alike.
struct Joined {
    parent: Vec<usize>,
    /// Whether a face is to be turned when its parent is not.
    other: Vec<bool>,
}

impl Joined {
    fn new(count: usize) -> Self {
        Self {
            parent: (0..count).collect(),
            other: vec![false; count],
        }
    }
    /// The faces of a solid by the edges they share, which two faces travel opposite ways.
    /// Gives a face that cannot be turned so.
    fn of(solid: &Solid) -> Result<Self, usize> {
        let mut users: Vec<Vec<(usize, bool)>> = vec![Vec::new(); solid.edges().len()];
        for (face, own) in solid.faces().iter().enumerate() {
            for used in own.loops.iter().flatten() {
                users[used.edge].push((face, used.forward));
            }
        }
        let mut joined = Self::new(solid.faces().len());
        for pair in &users {
            if let [(a, way_a), (b, way_b)] = pair[..]
                && a != b
                && !joined.join(a, b, way_a == way_b)
            {
                return Err(a);
            }
        }
        Ok(joined)
    }
    /// The first of its shell, and whether the face is turned against it.
    fn root(&self, mut face: usize) -> (usize, bool) {
        let mut other = false;
        while self.parent[face] != face {
            other ^= self.other[face];
            face = self.parent[face];
        }
        (face, other)
    }
    /// Says that one of two faces has to be turned, or both or none. False where the
    /// opposite is known.
    fn join(&mut self, a: usize, b: usize, one: bool) -> bool {
        let ((a, on_a), (b, on_b)) = (self.root(a), self.root(b));
        if a == b {
            return on_a ^ on_b == one;
        }
        let (low, high) = (a.min(b), a.max(b));
        self.parent[high] = low;
        self.other[high] = on_a ^ on_b ^ one;
        true
    }
}

/// Settles which side of every face is material.
///
/// Where the edges do not close the boundary, only what the lines do say is turned, and
/// nothing is called unsure: the body may be sewn yet.
pub fn settle(solid: &Solid, dec: &mut Decider) -> Result<Sides, Refusal> {
    let found = settle_with(solid, dec, false)?;
    if found.unsure.is_none() {
        return Ok(found);
    }
    let again = settle_with(solid, dec, true)?;
    Ok(if again.unsure.is_none() { again } else { found })
}

fn settle_with(solid: &Solid, dec: &mut Decider, flat_torn: bool) -> Result<Sides, Refusal> {
    let count = solid.faces().len();
    let read = Read::new(solid, dec)?;
    let closes = read
        .users
        .iter()
        .all(|users| users.is_empty() || users.len() == 2);
    let unsure = |face: usize, why: &str| Sides {
        turns: Vec::new(),
        unsure: closes.then(|| Unsure {
            face,
            why: why.to_owned(),
            only_marks: false,
            thin: false,
        }),
        straight: false,
    };
    let unmarked = |face: usize, why: &str| {
        let mut sides = unsure(face, why);
        if let Some(own) = &mut sides.unsure {
            own.only_marks = true;
        }
        sides
    };
    let mut regions = Vec::with_capacity(count);
    for face in 0..count {
        dec.charge_work(4)?;
        let Some(own) = region(&read, face, flat_torn) else {
            read.charge(dec)?;
            return Ok(unsure(
                face,
                "its edges do not tell which part of its surface it is",
            ));
        };
        regions.push(own);
    }
    read.charge(dec)?;
    if let Some(sides) = as_marked(&read, &regions, dec)? {
        return Ok(match all_but_a_round(&read, &regions) {
            Some(face) => unmarked(
                face,
                "as the file marks it, it is all of its ball or ring but the round between \
                 the faces beside it",
            ),
            None => sides,
        });
    }
    // The same solid with every loop round its face, and both parts of a face that
    // could be either.
    let mut probe = solid.clone();
    for (face, own) in regions.iter().enumerate() {
        turned(&mut probe, face, own.wrong.iter().copied());
    }
    alone(&mut probe, &mut regions, dec)?;
    let joined = match Joined::of(&probe) {
        Ok(joined) => joined,
        Err(face) => {
            return Ok(unsure(
                face,
                "it and its neighbours cannot all look out of the material",
            ));
        }
    };
    let mut owner: Vec<(usize, bool)> = (0..count).map(|face| (face, false)).collect();
    for face in (0..count).filter(|face| regions[*face].either) {
        let place = probe.faces().len();
        let again = probe.faces()[face].clone();
        probe.faces_mut().push(again);
        turned(&mut probe, place, std::iter::repeat(true));
        owner.push((face, true));
    }
    let lines = Lines {
        read: &Read::new(&probe, dec)?,
        owner: &owner,
        regions: &regions,
        joined: &joined,
    };
    // What is known: of the first face of each shell whether it is to be turned, and
    // after those of each face whether it is the other part of its surface.
    let mut known: BTreeMap<usize, bool> = BTreeMap::new();
    let mut tables = match lines.all(dec)? {
        Ok(tables) => tables,
        Err(face) => {
            return Ok(unsure(
                face,
                "lines through it do not go in and out of the body in turn",
            ));
        }
    };
    if let Some(face) = narrowed(&mut tables, &mut known) {
        return Ok(unsure(face, "two lines through it do not agree"));
    }
    let chosen = |face: usize| {
        const WHY: &str =
            "it could be either part of its surface, and the marks of the file do not agree";
        unmarked(face, WHY)
    };
    // Lines leave some faces a choice. A mark of this file is wrong, and nothing says that
    // it is not the one on which the choice hangs. So two things have to say the same:
    // that the face runs on smoothly from the one beside it, and its own marks.
    let left = |known: &BTreeMap<usize, bool>| -> Vec<usize> {
        let open = |face: &usize| regions[*face].either && !known.contains_key(&(count + face));
        (0..count).filter(open).collect()
    };
    let open = left(&known);
    tables.extend(smooth(lines.read, &regions));
    if let Some(face) = narrowed(&mut tables, &mut known) {
        return Ok(chosen(face));
    }
    let untold = left(&known);
    for face in &untold {
        known.entry(count + face).or_insert(false);
        if narrowed(&mut tables, &mut known).is_some() {
            return Ok(chosen(*face));
        }
    }
    let mut turns = Vec::with_capacity(count);
    for face in 0..count {
        let (root, against) = joined.root(face);
        let Some(shell) = known.get(&root) else {
            if closes {
                let shell = (0..count).filter(|other| joined.root(*other).0 == root);
                let Some(apart) = thickness(&read, face, &shell.collect::<Vec<_>>()) else {
                    return Ok(unsure(face, "no line goes through its shell cleanly"));
                };
                let why = format!("it lies on the faces beside it, {apart:.1e} mm off at most");
                let mut sides = unsure(face, &why);
                if let Some(own) = &mut sides.unsure {
                    own.thin = true;
                }
                return Ok(sides);
            }
            turns.push(Turn {
                normal: false,
                loops: vec![false; solid.faces()[face].loops.len()],
            });
            continue;
        };
        let turn = shell ^ against;
        let other = known.get(&(count + face)).copied().unwrap_or(false);
        turns.push(Turn {
            normal: turn ^ other,
            loops: regions[face]
                .wrong
                .iter()
                .map(|wrong| wrong ^ turn)
                .collect(),
        });
    }
    let wrong = |face: &&usize| !turns[**face].is_none();
    if turns.iter().any(|turn| !turn.is_none())
        && let Some(face) = untold.first().or(open.iter().find(wrong))
    {
        return Ok(chosen(*face));
    }
    Ok(Sides {
        turns,
        ..Sides::default()
    })
}

/// How far the faces of a shell are off each other, where each of them lies on another one
/// and the shell has no thickness that anybody could make. `None` for any other shell.
fn thickness(read: &Read<'_>, first: usize, shell: &[usize]) -> Option<f64> {
    /// A hundredth of a millimetre.
    const NOTHING: f64 = 1e-2;
    let mut most = 0.0f64;
    for face in std::iter::once(&first).chain(shell) {
        let points = read.first_in(*face, POINTS);
        if points.is_empty() {
            return None;
        }
        for p in points {
            let others = shell.iter().filter(|other| *other != face);
            let near = others.filter_map(|other| {
                let off = read.solid.faces()[*other]
                    .surface
                    .foot(p, None)
                    .signed
                    .abs();
                let on_it = off <= NOTHING && read.beside(*other, p, 2.0 * NOTHING) == Place::In;
                on_it.then_some(off)
            });
            most = most.max(near.reduce(f64::min)?);
        }
    }
    Some(most)
}

/// Turns the faces of a solid and their loops as it was found that they have to be.
pub fn put_right(solid: &mut Solid, turns: &[Turn]) {
    for (face, turn) in turns.iter().enumerate() {
        solid.faces_mut()[face].same ^= turn.normal;
        turned(solid, face, turn.loops.iter().copied());
    }
}

/// The answer for a solid whose marks are all right, which most are: every loop goes round
/// its face, every edge is travelled once each way, and a line enters and leaves each shell
/// as its faces look. `None` for any other.
fn as_marked(
    read: &Read<'_>,
    regions: &[Region],
    dec: &mut Decider,
) -> Result<Option<Sides>, Refusal> {
    let count = regions.len();
    if regions.iter().any(|own| own.wrong.contains(&true)) {
        return Ok(None);
    }
    let Ok(joined) = Joined::of(read.solid) else {
        return Ok(None);
    };
    if (0..count).any(|face| joined.root(face).1) {
        return Ok(None);
    }
    let owner: Vec<(usize, bool)> = (0..count).map(|face| (face, false)).collect();
    let one: Vec<Region> = regions
        .iter()
        .map(|own| Region {
            wrong: own.wrong.clone(),
            either: false,
            flat: own.flat,
        })
        .collect();
    let lines = Lines {
        read,
        owner: &owner,
        regions: &one,
        joined: &joined,
    };
    let choice: Vec<bool> = regions.iter().map(|own| own.either).collect();
    if !lines.look_out(&choice, dec)? {
        return Ok(None);
    }
    Ok(Some(Sides {
        turns: regions
            .iter()
            .map(|own| Turn {
                normal: false,
                loops: own.wrong.clone(),
            })
            .collect(),
        ..Sides::default()
    }))
}

/// Tells which part of its ball or ring a face is where another face is on the same one:
/// two faces are nowhere in one place, so it is the part that the other is not in.
fn alone(probe: &mut Solid, regions: &mut [Region], dec: &mut Decider) -> Result<(), Refusal> {
    let mut beside: Vec<(usize, bool)> = Vec::new();
    {
        let read = Read::new(probe, dec)?;
        for face in (0..regions.len()).filter(|face| regions[*face].either) {
            let own = &probe.faces()[face];
            let others = (0..regions.len()).filter(|other| {
                *other != face && one_surface(&own.surface, &probe.faces()[*other].surface)
            });
            // The middles of the other's edges that are not this one's.
            let places = others.flat_map(|other| probe.faces()[other].loops.iter().flatten());
            let told = places
                .filter(|used| !own.loops.iter().flatten().any(|w| w.edge == used.edge))
                .find_map(|used| {
                    let edge = &probe.edges()[used.edge];
                    match read.beside(face, edge.curve.point(edge.middle()), 1e-6) {
                        Place::In => Some(true),
                        Place::Out => Some(false),
                        Place::On(_) => None,
                    }
                });
            beside.extend(told.map(|in_it| (face, in_it)));
            read.charge(dec)?;
        }
    }
    for (face, in_it) in beside {
        regions[face].either = false;
        if in_it {
            turned(probe, face, std::iter::repeat(true));
            for wrong in &mut regions[face].wrong {
                *wrong = !*wrong;
            }
        }
    }
    Ok(())
}

/// Whether two faces that have one tangent plane all along an edge are on the same side of
/// it. `None` where they meet at an angle.
fn folded(read: &Read<'_>, edge: &Edge, pair: &[(usize, bool)]) -> Option<bool> {
    /// The sine of the angle under which two tangent planes are one.
    const ONE: f64 = 1e-3;
    let [(a, way_a), (b, way_b)] = pair[..] else {
        return None;
    };
    let at = |share: f64| {
        let t = edge.range[0] + share * (edge.range[1] - edge.range[0]);
        let (p, along) = (edge.curve.point(t), edge.curve.tangent(t)?);
        let [m, n] = [a, b].map(|face| read.normal(face, p));
        if norm(cross(m, n)) > ONE {
            return None;
        }
        // Seen from outside a face is on the left of its loop.
        let into = |normal: V, forward: bool| {
            let left = cross(normal, along);
            if forward { left } else { left.map(|x| -x) }
        };
        Some(dot(into(m, way_a), into(n, way_b)) > 0.0)
    };
    let first = at(0.5)?;
    [0.23, 0.71]
        .map(at)
        .iter()
        .all(|other| *other == Some(first))
        .then_some(first)
}

/// A face that is marked as what a round leaves of its ball or ring.
///
/// A round is the part of a ball or ring that touches two faces or more, each along an
/// edge, and runs on from each. The rest of it would fold back on all of them. A pocket in
/// the end of a rod that is as round as the rod folds back on one. A sliver left beside a
/// round folds back on two as well, but it is clearly the smaller part of its surface: a
/// file that marks a round wrong gives the larger.
fn all_but_a_round(read: &Read<'_>, regions: &[Region]) -> Option<usize> {
    let solid = read.solid;
    (0..regions.len())
        .filter(|face| regions[*face].either)
        .find(|face| {
            let beside: Vec<(usize, V)> = solid.faces()[*face]
                .loops
                .iter()
                .flatten()
                .filter_map(|used| {
                    let (edge, pair) = (&solid.edges()[used.edge], &read.users[used.edge]);
                    let other = pair
                        .iter()
                        .map(|(other, _)| *other)
                        .find(|other| other != face)?;
                    folded(read, edge, pair)?.then(|| (other, edge.curve.point(edge.middle())))
                })
                .collect();
            // Two faces of one surface, such as the halves of a wall, are one here.
            let off =
                |other: usize, p: V| solid.faces()[other].surface.foot(p, None).signed.abs() > 1e-5;
            beside
                .iter()
                .any(|(a, p)| beside.iter().any(|(b, q)| off(*a, *q) || off(*b, *p)))
                && !smaller_part(read, *face)
        })
}

/// Places along each parameter that a face is looked for at.
const LOOKS: usize = 12;

/// Whether a face as it is marked covers less than two fifths of its surface, by places
/// spread over it. Along a parameter that does not close, the places are spread between
/// those of its edges.
fn smaller_part(read: &Read<'_>, face: usize) -> bool {
    let (solid, own) = (read.solid, &read.solid.faces()[face]);
    let uses: Vec<_> = own.loops.iter().flatten().collect();
    let part: BTreeSet<Side> = uses
        .iter()
        .filter(|used| uses.iter().filter(|other| other.edge == used.edge).count() == 1)
        .map(|used| (used.edge, used.forward))
        .collect();
    let along_edges: Vec<[f64; 2]> = uses
        .iter()
        .flat_map(|used| {
            let edge = &solid.edges()[used.edge];
            let [from, to] = edge.range;
            [0.0, 0.25, 0.5, 0.75, 1.0].map(|share| {
                let p = edge.curve.point(from + share * (to - from));
                own.surface.foot(p, None).uv
            })
        })
        .collect();
    let periods = own.surface.turns();
    let range: [[f64; 2]; 2] = std::array::from_fn(|i| match periods[i] {
        Some(period) => [0.0, period],
        None if i == 1 && matches!(*own.surface, Surface::Sphere { .. }) => {
            [-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2]
        }
        None => along_edges
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], uv| {
                [low.min(uv[i]), high.max(uv[i])]
            }),
    });
    let chart = read.chart(face);
    let near = solid.tolerance().max(1e-5);
    let place = |i: usize, k: usize| {
        let [low, high] = range[i];
        low + (high - low) * (k as f64 + 0.5) / LOOKS as f64
    };
    let (mut inside, mut outside) = (0, 0);
    for k in 0..LOOKS {
        for j in 0..LOOKS {
            let p = own.surface.point([place(0, k), place(1, j)]);
            match chart.within(p, &part, near) {
                Some(true) => inside += 1,
                Some(false) => outside += 1,
                None => {}
            }
        }
    }
    5 * inside < 2 * (inside + outside)
}

/// What the edges along which two faces touch smoothly say of a face that could be either
/// part of its surface: the two run on across the edge.
fn smooth(read: &Read<'_>, regions: &[Region]) -> Vec<Table> {
    let (solid, count) = (read.solid, regions.len());
    let mut users: Vec<Vec<(usize, bool)>> = vec![Vec::new(); solid.edges().len()];
    for (face, own) in solid.faces().iter().enumerate().take(count) {
        for used in own.loops.iter().flatten() {
            users[used.edge].push((face, used.forward));
        }
    }
    let mut out = Vec::new();
    for (edge, pair) in solid.edges().iter().zip(&users) {
        let [(a, _), (b, _)] = pair[..] else {
            continue;
        };
        if a == b || !regions[a].either && !regions[b].either {
            continue;
        }
        let Some(folded) = folded(read, edge, pair) else {
            continue;
        };
        let rows = match (regions[a].either, regions[b].either) {
            (true, true) => [false, true]
                .map(|part| BTreeMap::from([(count + a, part), (count + b, part ^ folded)]))
                .into(),
            (first, _) => vec![BTreeMap::from([(
                count + if first { a } else { b },
                folded,
            )])],
        };
        out.push(Table {
            face: if regions[a].either { a } else { b },
            rows,
        });
    }
    out
}

/// Whether two surfaces are one ball or one ring.
fn one_surface(a: &Surface, b: &Surface) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-9 * (1.0 + x.abs());
    match (a, b) {
        (Surface::Sphere { f, r }, Surface::Sphere { f: g, r: s }) => {
            near(*r, *s) && dist(f.o, g.o) <= 1e-9 * (1.0 + r)
        }
        (
            Surface::Torus { f, major, minor },
            Surface::Torus {
                f: g,
                major: other,
                minor: less,
            },
        ) => {
            near(*major, *other)
                && near(*minor, *less)
                && dist(f.o, g.o) <= 1e-9 * (1.0 + major)
                && norm(cross(f.z, g.z)) <= 1e-9
        }
        _ => false,
    }
}

/// Lines through a solid that has both parts of some faces.
struct Lines<'a> {
    read: &'a Read<'a>,
    /// Of each face its place in the body, and whether it is the second part.
    owner: &'a [(usize, bool)],
    regions: &'a [Region],
    joined: &'a Joined,
}

/// What the lines through one face say.
enum Told {
    /// The faces that it tells of, and what.
    Line(Vec<usize>, Table),
    /// Every clean line leaves the body as often as it enters it only with a face too
    /// many or too few.
    Odd,
    /// None is clean.
    Nothing,
}

impl Lines<'_> {
    /// Lines through every face. Gives the face that they do not go through in turn, if
    /// there is one.
    ///
    /// Every face is asked once. One that no line tells of there is told of by its
    /// neighbours, if a line tells of any face of its shell. Only where none does, or where
    /// it could be either part of its surface, is it asked again at other places.
    fn all(&self, dec: &mut Decider) -> Result<Result<Vec<Table>, usize>, Refusal> {
        let count = self.owner.len();
        let mut tables = Vec::new();
        let mut met = vec![false; count];
        let mut shells = BTreeSet::new();
        for (face, points) in [1, POINTS]
            .into_iter()
            .flat_map(|n| (0..count).map(move |f| (f, n)))
        {
            let own = self.owner[face].0;
            let root = self.joined.root(own).0;
            if self.regions[own].flat {
                continue;
            }
            if met[face] || points > 1 && !self.regions[own].either && shells.contains(&root) {
                continue;
            }
            match self.through(face, points, dec)? {
                Told::Line(faces, table) => {
                    for face in faces {
                        met[face] = true;
                        shells.insert(self.joined.root(self.owner[face].0).0);
                    }
                    tables.push(table);
                }
                Told::Odd => return Ok(Err(own)),
                Told::Nothing => {}
            }
        }
        Ok(Ok(tables))
    }

    /// Whether every shell looks out of the material as it stands, where its faces agree:
    /// each goes round its loops, and two that share an edge travel it opposite ways. The
    /// faces of a shell then all look out or all look in, so one line through any of them
    /// tells of all. A face with a `choice` could be the rest of its surface as well, and
    /// its neighbours do not tell which: a line goes through it too.
    fn look_out(&self, choice: &[bool], dec: &mut Decider) -> Result<bool, Refusal> {
        let count = self.regions.len();
        let root = |face: usize| self.joined.root(face).0;
        let (mut shells, mut met) = (BTreeSet::new(), vec![false; count]);
        for points in [1, POINTS] {
            let first = (0..count).filter(|face| choice[*face]);
            for face in first.chain(0..count) {
                let told = met[face] || !choice[face] && shells.contains(&root(face));
                if told || self.regions[face].flat {
                    continue;
                }
                match self.through(face, points, dec)? {
                    Told::Line(faces, table) => {
                        let mut known = BTreeMap::new();
                        if narrowed(&mut [table], &mut known).is_some()
                            || known.values().any(|turned| *turned)
                        {
                            return Ok(false);
                        }
                        for face in faces {
                            met[face] = true;
                        }
                        shells.extend(known.into_keys());
                    }
                    Told::Odd => return Ok(false),
                    Told::Nothing => {}
                }
            }
        }
        Ok((0..count).all(|face| shells.contains(&root(face))))
    }

    /// Draws lines through a face until one tells of it, through so many of its points at
    /// most.
    fn through(&self, face: usize, points: usize, dec: &mut Decider) -> Result<Told, Refusal> {
        let mut odd = 0;
        for p in self.read.first_in(face, points) {
            for dir in rays() {
                let Some(passes) = self.read.passes(p, dir, f64::NEG_INFINITY, dec)? else {
                    continue;
                };
                // Two faces in one place have no order. Past them the line goes on as it
                // does past any two.
                let rooms: Vec<f64> = passes.iter().map(|pass| self.room(pass.face)).collect();
                let close = |k: usize| {
                    self.owner[passes[k].face].0 != self.owner[passes[k + 1].face].0
                        && passes[k + 1].t - passes[k].t <= 1e-6 + rooms[k] + rooms[k + 1]
                };
                let told: Vec<bool> = (0..passes.len())
                    .map(|k| (k == 0 || !close(k - 1)) && (k + 1 == passes.len() || !close(k)))
                    .collect();
                let mut own = passes
                    .iter()
                    .zip(&told)
                    .filter(|(pass, _)| pass.face == face);
                if !own.clone().any(|(_, told)| *told) {
                    // Where another face lies on this one, no line through the place tells.
                    if own.next().is_some() {
                        break;
                    }
                    continue;
                }
                match self.table(face, &passes, &told) {
                    Some(table) if table.rows.is_empty() => {
                        odd += 1;
                        if odd == ODD {
                            return Ok(Told::Odd);
                        }
                    }
                    Some(table) => {
                        let met = passes.iter().zip(told).filter(|(_, told)| *told);
                        return Ok(Told::Line(met.map(|(pass, _)| pass.face).collect(), table));
                    }
                    None => {}
                }
            }
        }
        // Fewer than that say nothing, as one line does not.
        Ok(Told::Nothing)
    }

    /// How far a face may be from where it is drawn.
    fn room(&self, face: usize) -> f64 {
        let own = &self.read.solid.faces()[face];
        let edges = own.loops.iter().flatten();
        edges.fold(own.tol, |most, used| {
            most.max(self.read.solid.edges()[used.edge].tol)
        })
    }

    /// What a line allows. `None` where it meets too many faces that could be either part.
    fn table(&self, face: usize, passes: &[Pass], told: &[bool]) -> Option<Table> {
        let count = self.regions.len();
        let mut open: Vec<usize> = passes
            .iter()
            .map(|pass| self.owner[pass.face].0)
            .filter(|face| self.regions[*face].either)
            .collect();
        open.sort_unstable();
        open.dedup();
        if open.len() > MOST {
            return None;
        }
        let mut rows = Vec::new();
        'choices: for choice in 0..1u32 << open.len() {
            let mut row: BTreeMap<usize, bool> = open
                .iter()
                .enumerate()
                .map(|(k, face)| (count + face, choice >> k & 1 == 1))
                .collect();
            let mut inside = false;
            for (pass, told) in passes.iter().zip(told) {
                let (own, second) = self.owner[pass.face];
                let part = row.get(&(count + own)).copied().unwrap_or(false);
                if part != second {
                    continue;
                }
                // The line enters where the outward side is against it. Turned over, a
                // face has its loops turned too, and the second part has them turned
                // already.
                let turn = (pass.lean > 0.0) != inside;
                inside = !inside;
                if !told {
                    continue;
                }
                let (root, against) = self.joined.root(own);
                let shell = turn ^ part ^ against;
                if *row.entry(root).or_insert(shell) != shell {
                    continue 'choices;
                }
            }
            if !inside {
                rows.push(row);
            }
        }
        Some(Table {
            face: self.owner[face].0,
            rows,
        })
    }
}

/// Takes from every table what is known, and puts into what is known that which a table
/// leaves no choice about, until nothing changes. Gives the face of a line that nothing
/// is left of.
fn narrowed(tables: &mut [Table], known: &mut BTreeMap<usize, bool>) -> Option<usize> {
    loop {
        let before = known.len();
        for table in tables.iter_mut() {
            table.rows.retain(|row| {
                row.iter()
                    .all(|(key, value)| known.get(key).is_none_or(|known| known == value))
            });
            let Some((first, rest)) = table.rows.split_first() else {
                return Some(table.face);
            };
            for (key, value) in first {
                if rest.iter().all(|row| row.get(key) == Some(value)) {
                    known.insert(*key, *value);
                }
            }
        }
        if known.len() == before {
            return None;
        }
    }
}
