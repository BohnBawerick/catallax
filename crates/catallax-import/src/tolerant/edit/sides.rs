//! Which side of each face of a solid is material, from where the faces lie.
//!
//! A STEP file says it three times over: by the sense of a face, by the order of its
//! loops and by the flag of each bound. Writers get each of them wrong, and what they
//! contradict each other about cannot be settled by asking which is wrong more often.
//! So none of them is asked.
//!
//! - **The part of its surface.** The loops of a face, whatever way they are written,
//!   part its surface in two, and the face is the part with no outside in it or the one
//!   its seam lies in ([`super::chart::Chart::parted`]). Of a surface that closes, with
//!   no seam, both parts stay possible.
//! - **Neighbours.** Two faces go along the edge they share opposite ways. So of a
//!   whole shell one thing is left to know.
//! - **Lines.** Along any line the boundary of a solid goes in and out in turn. A line
//!   through each face says which way the face looks and which part of its surface it
//!   is, as far as anything can.
//!
//! A ball cut by a plane has the same edge as the cap that was cut off, and both are
//! solids. Where a choice like this is left, the marks of the file make it if they all
//! say the same. If they do not, or if two lines disagree, nothing is sure, and the face
//! is named.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Refusal};

use super::chart::Side;
use super::solid::{Pass, Read, Solid, rays};

/// What has to be turned so that a face looks out of the material with its loops
/// round it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Turn {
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
pub(crate) struct Sides {
    /// For each face. Empty where the marks stay as they are.
    pub turns: Vec<Turn>,
    /// A face of which it is not sure, and why.
    pub unsure: Option<(usize, String)>,
}

/// What the loops alone say of a face.
struct Region {
    /// Of each loop, whether it goes the wrong way round the face for its normal.
    wrong: Vec<bool>,
    /// Whether the rest of the surface could be the face as well.
    either: bool,
    /// Whether the loops go the right way as the file has them: none where they go
    /// different ways.
    right: Option<bool>,
    /// Whether that says anything.
    says: bool,
}

/// What one line allows: for each of some unknowns its value, where it has one.
struct Table {
    face: usize,
    rows: Vec<BTreeMap<usize, bool>>,
}

/// More unknown faces than this on one line, and another line is drawn.
const MOST: usize = 8;
/// Points of a face that lines are drawn through at most.
const POINTS: usize = 4;

/// Reads the loops of a face without their direction. `None` where no path across the
/// surface tells which part of it they bound.
fn region(read: &Read<'_>, face: usize) -> Option<Region> {
    let own = &read.solid.faces[face];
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
    for row in &own.loops {
        let first = strands.len();
        let mut on = false;
        for used in row {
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
    let (left, either) = chart.parted(&strands, &seams)?;
    let mut wrong = Vec::with_capacity(own.loops.len());
    let mut said = Vec::new();
    for (row, strands) in own.loops.iter().zip(of) {
        let own_way = if strands.is_empty() {
            let row: Vec<Side> = row.iter().map(|u| (u.edge, u.forward)).collect();
            chart.round_seams(&row).map(|round| round == own.same)
        } else {
            let first = left[strands.start];
            // A loop that goes the right way in one place and not in another has edges
            // that do not follow each other.
            if left[strands].iter().any(|other| *other != first) {
                return None;
            }
            Some(first)
        };
        said.extend(own_way);
        wrong.push(own_way == Some(false));
    }
    let right = said
        .first()
        .copied()
        .filter(|first| said.iter().all(|other| other == first));
    Some(Region {
        wrong,
        either,
        right,
        says: !said.is_empty(),
    })
}

/// Turns some loops of a solid.
fn turned(solid: &mut Solid, face: usize, loops: impl Iterator<Item = bool>) {
    for (row, turn) in solid.faces[face].loops.iter_mut().zip(loops) {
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

/// Whether the marks of a file agree with each other, and what they then say of the
/// faces that nothing else tells: whether each is the part that its loops go round as
/// they stand.
///
/// Writers differ on what a loop goes round: the normal of its face or that of the
/// surface, and either from outside or from inside. One program wrote the file, so one of
/// these four has to be right for every face, and with it every edge has to be travelled
/// once each way.
fn marks(solid: &Solid, regions: &[Region]) -> Option<BTreeMap<usize, bool>> {
    let mut found: Option<BTreeMap<usize, bool>> = None;
    for (by_surface, back) in [(false, false), (true, false), (false, true), (true, true)] {
        let right = |face: usize| (solid.faces[face].same || !by_surface) != back;
        let told = regions.iter().enumerate().all(|(face, own)| {
            !own.says
                || own
                    .right
                    .is_some_and(|own_way| regions[face].either || own_way == right(face))
        });
        let mut ways = vec![[0u32; 2]; solid.edges.len()];
        for (face, own) in solid.faces.iter().enumerate() {
            for used in own.loops.iter().flatten() {
                ways[used.edge][usize::from(used.forward == right(face))] += 1;
            }
        }
        if !told || ways.iter().any(|[a, b]| a != b) {
            continue;
        }
        let parts: BTreeMap<usize, bool> = (0..regions.len())
            .filter(|face| regions[*face].either)
            .map(|face| (face, right(face)))
            .collect();
        match &found {
            Some(other) if *other != parts => return None,
            _ => found = Some(parts),
        }
    }
    found
}

/// Settles which side of every face is material.
///
/// Where the edges do not close the boundary, only what the lines do say is turned, and
/// nothing is called unsure: the body may be sewn yet.
pub(crate) fn settle(solid: &Solid, dec: &mut Decider) -> Result<Sides, Refusal> {
    let count = solid.faces.len();
    let read = Read::new(solid, dec)?;
    let closes = read
        .users
        .iter()
        .all(|users| users.is_empty() || users.len() == 2);
    let unsure = |face: usize, why: &str| Sides {
        turns: Vec::new(),
        unsure: closes.then(|| (face, why.to_owned())),
    };
    let mut regions = Vec::with_capacity(count);
    for face in 0..count {
        dec.charge_work(4)?;
        let Some(own) = region(&read, face) else {
            read.charge(dec)?;
            return Ok(unsure(
                face,
                "its edges do not tell which part of its surface it is",
            ));
        };
        regions.push(own);
    }
    read.charge(dec)?;
    // The same solid with every loop round its face, and both parts of a face that
    // could be either.
    let mut probe = solid.clone();
    for (face, own) in regions.iter().enumerate() {
        turned(&mut probe, face, own.wrong.iter().copied());
    }
    let mut joined = Joined::new(count);
    let mut users: Vec<Vec<(usize, bool)>> = vec![Vec::new(); probe.edges.len()];
    for (face, own) in probe.faces.iter().enumerate() {
        for used in own.loops.iter().flatten() {
            users[used.edge].push((face, used.forward));
        }
    }
    for pair in &users {
        if let [(a, way_a), (b, way_b)] = pair[..]
            && a != b
            && !joined.join(a, b, way_a == way_b)
        {
            return Ok(unsure(
                a,
                "it and its neighbours cannot all look out of the material",
            ));
        }
    }
    let mut owner: Vec<(usize, bool)> = (0..count).map(|face| (face, false)).collect();
    for face in (0..count).filter(|face| regions[*face].either) {
        let place = probe.faces.len();
        probe.faces.push(probe.faces[face].clone());
        turned(&mut probe, place, std::iter::repeat(true));
        owner.push((face, true));
    }
    let lines = Lines {
        read: Read::new(&probe, dec)?,
        owner: &owner,
        regions: &regions,
        joined: &joined,
    };
    // What is known: of the first face of each shell whether it is to be turned, and
    // after those of each face whether it is the other part of its surface.
    let mut known: BTreeMap<usize, bool> = BTreeMap::new();
    let mut tables: Vec<Table> = Vec::new();
    let mut met = vec![false; probe.faces.len()];
    for face in 0..probe.faces.len() {
        if met[face] {
            continue;
        }
        match lines.through(face, dec)? {
            Told::Line(passes, table) => {
                for pass in passes {
                    met[pass.face] = true;
                }
                tables.push(table);
            }
            Told::Odd => {
                return Ok(unsure(
                    owner[face].0,
                    "lines through it do not go in and out of the body in turn",
                ));
            }
            Told::Nothing => {}
        }
    }
    if let Some(face) = narrowed(&mut tables, &mut known) {
        return Ok(unsure(face, "two lines through it do not agree"));
    }
    let left =
        (0..count).find(|face| regions[*face].either && !known.contains_key(&(count + face)));
    if let Some(face) = left {
        const WHY: &str =
            "it could be either part of its surface, and the marks of the file do not agree";
        let Some(marks) = marks(solid, &regions) else {
            return Ok(unsure(face, WHY));
        };
        for (face, own) in marks {
            // The loops of the first part go as the file has them, but for those that
            // had to be turned to go with the others.
            known.entry(count + face).or_insert(!own);
        }
        if narrowed(&mut tables, &mut known).is_some() {
            return Ok(unsure(face, WHY));
        }
    }
    let mut turns = Vec::with_capacity(count);
    for face in 0..count {
        let (root, against) = joined.root(face);
        let Some(shell) = known.get(&root) else {
            if closes {
                return Ok(unsure(face, "no line goes through its shell cleanly"));
            }
            turns.push(Turn {
                normal: false,
                loops: vec![false; solid.faces[face].loops.len()],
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
    Ok(Sides {
        turns,
        unsure: None,
    })
}

/// Lines through a solid that has both parts of some faces.
struct Lines<'a> {
    read: Read<'a>,
    /// Of each face its place in the body, and whether it is the second part.
    owner: &'a [(usize, bool)],
    regions: &'a [Region],
    joined: &'a Joined,
}

/// What the lines through one face say.
enum Told {
    Line(Vec<Pass>, Table),
    /// Every clean line leaves the body as often as it enters it only with a face too
    /// many or too few.
    Odd,
    /// None is clean.
    Nothing,
}

impl Lines<'_> {
    fn through(&self, face: usize, dec: &mut Decider) -> Result<Told, Refusal> {
        let mut odd = false;
        for p in self.read.points_in(face).into_iter().take(POINTS) {
            for dir in rays() {
                let Some(passes) = self.read.passes(p, dir, f64::NEG_INFINITY, dec)? else {
                    continue;
                };
                // Two faces in one place have no order.
                let room = |pass: &Pass| self.room(pass.face);
                let close = |pair: &[Pass]| {
                    self.owner[pair[0].face].0 != self.owner[pair[1].face].0
                        && pair[1].t - pair[0].t <= 1e-6 + room(&pair[0]) + room(&pair[1])
                };
                if !passes.iter().any(|pass| pass.face == face) || passes.windows(2).any(close) {
                    continue;
                }
                match self.table(face, &passes) {
                    Some(table) if table.rows.is_empty() => odd = true,
                    Some(table) => return Ok(Told::Line(passes, table)),
                    None => {}
                }
            }
        }
        Ok(if odd { Told::Odd } else { Told::Nothing })
    }

    /// How far a face may be from where it is drawn.
    fn room(&self, face: usize) -> f64 {
        let own = &self.read.solid.faces[face];
        let edges = own.loops.iter().flatten();
        edges.fold(own.tol, |most, used| {
            most.max(self.read.solid.edges[used.edge].tol)
        })
    }

    /// What a line allows. `None` where it meets too many faces that could be either part.
    fn table(&self, face: usize, passes: &[Pass]) -> Option<Table> {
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
            for pass in passes {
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
