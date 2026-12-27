//! Feature recognition: the holes, bosses and slots of a body, read off its
//! faces. Exact, numerical and tolerant bodies are read alike.
//!
//! The method is the rule-based one of the literature: features are patterns
//! in the faces of the B-rep, the side of each surface that holds material and
//! the faces that meet along each edge (the attributed adjacency graph of
//! Joshi and Chang, 1988). What a round wall is follows from what a round hole
//! is for. A pin of its size stays in it, so the wall stands round more than
//! half of the pin, and it has a way in.
//!
//! - A **wall** is the faces of one circular cylinder or cone that meet along
//!   edges, whatever form the body keeps them in. Its material lies outside it
//!   (a hole) or inside it (a boss).
//! - An **end** of a wall is its border at the far side along the axis, looked
//!   at all the way round. What lies past it is said by the next face **at that
//!   border**: the face leads away from the axis, and the hole opens there, or
//!   it leads towards the axis, and closes it. No other edge of that face is
//!   asked, so it can be of any kind and have any outline. Only a face that
//!   carries straight on, such as a rounded rim, is followed to its other
//!   border.
//! - A **hole** is a hollow wall that leaves no gap of half a turn, has an open
//!   end and has nothing standing in it for half of its length or more. It goes through
//!   when no end is closed. A groove, a cavity, a fillet, a slot's end and the
//!   ring round a boss each fail one of these.
//!
//! This is a reading in binary64, not a proof. Two walls are one, and two axes
//! the same, within a thousandth of the radius; parts of a wall that nothing
//! joins, within a hundredth.

use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    f64::consts::TAU,
};

use catallax_import::tolerant::admission::TolerantImport;
use catallax_mesh::skin::{Skin, Wall, skin_body, skin_numerical_body, skin_tolerant_body};
use catallax_numbers::{Decider, Refusal};
use catallax_topology::{BodyId, FaceId, Model, numerical::NumericalBody};

type Xyz = [f64; 3];

/// The features of one body.
#[derive(Clone, Debug, PartialEq)]
pub struct Recognised<F = FaceId> {
    /// Round holes, each once.
    pub holes: Vec<Hole<F>>,
    /// Groups of equal holes, as indices into `holes`. A hole is in at most one.
    pub hole_patterns: Vec<Vec<usize>>,
    /// Round bosses.
    pub bosses: Vec<Boss<F>>,
    /// Slots with round ends.
    pub slots: Vec<Slot<F>>,
    /// Faces that could not be read. A feature that needs one is missing.
    pub unread: Vec<F>,
}

impl<F> Default for Recognised<F> {
    fn default() -> Self {
        Self {
            holes: Vec::new(),
            hole_patterns: Vec::new(),
            bosses: Vec::new(),
            slots: Vec::new(),
            unread: Vec::new(),
        }
    }
}

/// A round hole. Each width of a stepped hole is one.
#[derive(Clone, Debug, PartialEq)]
pub struct Hole<F = FaceId> {
    /// Its wall: the faces of one cylinder or cone.
    pub faces: Vec<F>,
    /// Its diameter in millimetres. Of a tapered hole, that of its narrow end,
    /// or of its mouth when it ends in a point.
    pub diameter: f64,
    /// True when the wall is a cone.
    pub tapered: bool,
    /// The point of the axis at an end that is open, in millimetres.
    pub origin: [f64; 3],
    /// Unit direction of the axis from there into the hole.
    pub direction: [f64; 3],
    /// True when no end is closed.
    pub through: bool,
    /// The distance between its two ends, when each lies square to the axis.
    pub depth: Option<f64>,
    /// The faces it opens onto.
    pub opens_onto: Vec<F>,
    /// The faces that close it.
    pub bottoms: Vec<F>,
}

/// A round boss.
#[derive(Clone, Debug, PartialEq)]
pub struct Boss<F = FaceId> {
    /// Its wall: the faces of one cylinder.
    pub faces: Vec<F>,
    /// Its diameter in millimetres.
    pub diameter: f64,
    /// Its height, when each end lies square to the axis.
    pub height: Option<f64>,
    /// The face it stands on.
    pub base: F,
    /// The face that closes it.
    pub top: F,
}

/// A slot with round ends.
#[derive(Clone, Debug, PartialEq)]
pub struct Slot<F = FaceId> {
    /// Its two flat sides.
    pub flats: [F; 2],
    /// Its two round ends, each the faces of one cylinder.
    pub ends: [Vec<F>; 2],
    /// Its width, the distance between the flats.
    pub width: f64,
    /// Its length over the ends.
    pub length: f64,
    /// True when no face floors it.
    pub through: bool,
}

/// Recognises the holes, hole patterns, bosses and slots of a body in a model,
/// exact or with recorded tolerances.
///
/// The body is read as it stands; nothing is built or changed. The cost grows
/// with the number of faces and edges.
pub fn recognise(model: &Model, body: BodyId) -> Result<Recognised, Refusal> {
    Ok(read(&skin_body(model, body)?))
}

/// [`recognise`] for a numerical body, by its own face keys.
pub fn recognise_numerical(body: &NumericalBody) -> Result<Recognised<String>, Refusal> {
    Ok(read(&skin_numerical_body(body)?))
}

/// [`recognise`] for a tolerant body of an opened STEP file, by the names its
/// faces have there. `index` counts the bodies of the import.
pub fn recognise_tolerant(
    import: &TolerantImport,
    index: usize,
    dec: &mut Decider,
) -> Result<Recognised<String>, Refusal> {
    Ok(read(&skin_tolerant_body(import, index, dec)?))
}

/// How near two lengths are the same, as a share of the radius.
const SAME: f64 = 1e-3;
/// How near two directions are the same, as the sine between them.
const PARALLEL: f64 = 1e-3;
/// Places looked at round a wall.
const TURN: usize = 360;
/// The widest gap a hole's wall can have, in those places. A slot's end leaves
/// half a turn, and its pin walks out. Five places less, the way out is
/// narrower than the pin by a thousandth, as [`SAME`] counts lengths.
const GAP: usize = TURN / 2 - 5;
/// How near the parts of one wall lie that something cuts from each other, as
/// a share of the radius. Two halves of a ring can be drawn a little apart.
const PARTS: f64 = 1e-2;
/// The sine under which a face carries straight on from a wall.
const STRAIGHT_ON: f64 = 0.05;

fn sub(a: Xyz, b: Xyz) -> Xyz {
    std::array::from_fn(|i| a[i] - b[i])
}

fn add(a: Xyz, b: Xyz) -> Xyz {
    std::array::from_fn(|i| a[i] + b[i])
}

fn scale(a: Xyz, by: f64) -> Xyz {
    a.map(|x| x * by)
}

fn dot(a: Xyz, b: Xyz) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Xyz, b: Xyz) -> Xyz {
    std::array::from_fn(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
}

fn norm(a: Xyz) -> f64 {
    libm::sqrt(dot(a, a))
}

/// The unit vector, or zero for one of no length.
fn unit(a: Xyz) -> Xyz {
    let length = norm(a);
    if length > 0.0 {
        scale(a, 1.0 / length)
    } else {
        [0.0; 3]
    }
}

/// The border of a wall at one place round it.
#[derive(Clone, Copy)]
struct Hit {
    along: f64,
    /// The edge and which of its chords; none at the point of a cone.
    at: Option<(usize, usize)>,
}

/// What is past one end of a wall.
#[derive(Clone, Default)]
struct End {
    /// How far along the axis it is.
    along: f64,
    /// Whether it lies square to the axis.
    square: bool,
    closed: bool,
    /// Faces that lead away from the axis there.
    out: BTreeSet<usize>,
    /// Faces that lead towards it.
    inward: BTreeSet<usize>,
}

/// The faces of one cylinder or cone.
struct Round {
    wall: Wall,
    /// Material lies outside it.
    hollow: bool,
    faces: BTreeSet<usize>,
    /// Places round it that no face covers, in one run.
    gap: usize,
    /// Places round it that a face covers.
    covered: usize,
    /// The low end along the axis and the high one.
    ends: [End; 2],
}

impl Round {
    fn is_cylinder(&self) -> bool {
        self.wall.slope == 0.0
    }

    /// The radius halfway along.
    fn radius(&self) -> f64 {
        let middle = self.ends[0].along.midpoint(self.ends[1].along);
        self.wall.radius_at(middle).abs()
    }

    fn length(&self) -> f64 {
        self.ends[1].along - self.ends[0].along
    }

    fn span(&self) -> Option<f64> {
        (self.ends[0].square && self.ends[1].square).then(|| self.length())
    }
}

/// Whether two walls lie on one cylinder or cone, looked at beside a point.
fn same_wall(a: &Wall, b: &Wall, near: Xyz, within: f64) -> bool {
    if !same_axis(a, b, near, within) {
        return false;
    }
    let turn = dot(a.axis, b.axis).signum();
    let (at, bt) = (a.split(near).0, b.split(near).0);
    let radius = a.radius_at(at).abs();
    (radius - b.radius_at(bt).abs()).abs() <= within * radius
        && (a.slope - turn * b.slope).abs() <= PARALLEL
}

/// Whether two walls have one axis, looked at beside a point.
fn same_axis(a: &Wall, b: &Wall, near: Xyz, within: f64) -> bool {
    let along = b.split(near).0;
    let place = add(b.point, scale(b.axis, along));
    let radius = a.radius_at(a.split(near).0).abs();
    norm(cross(a.axis, b.axis)) <= PARALLEL && norm(a.split(place).1) <= within * radius
}

struct Reader<'a, F> {
    skin: &'a Skin<F>,
    /// The uses of each edge: a face and which of its uses.
    uses: Vec<Vec<(usize, usize)>>,
    /// The normal of each flat face.
    flat: Vec<Option<Xyz>>,
}

impl<'a, F> Reader<'a, F> {
    fn new(skin: &'a Skin<F>) -> Self {
        let mut uses = vec![Vec::new(); skin.edges.len()];
        for (face, of) in skin.faces.iter().enumerate() {
            for (index, usage) in of.uses.iter().enumerate() {
                uses[usage.edge].push((face, index));
            }
        }
        let mut reader = Self {
            skin,
            uses,
            flat: Vec::new(),
        };
        reader.flat = (0..skin.faces.len())
            .map(|face| {
                let (_, normal) = reader.border(face).next()?;
                reader
                    .border(face)
                    .all(|(_, other)| dot(normal, other) > 1.0 - 1e-9)
                    .then_some(normal)
            })
            .collect();
        reader
    }

    fn edges(&self, face: usize) -> impl Iterator<Item = usize> + '_ {
        self.skin.faces[face].uses.iter().map(|usage| usage.edge)
    }

    /// Faces across an edge from those given.
    fn across<'b>(
        &'b self,
        edge: usize,
        faces: &'b BTreeSet<usize>,
    ) -> impl Iterator<Item = usize> + 'b {
        self.uses[edge]
            .iter()
            .map(|(face, _)| *face)
            .filter(|face| !faces.contains(face))
    }

    /// Each boundary point of a face with the normal there.
    fn border(&self, face: usize) -> impl Iterator<Item = (Xyz, Xyz)> + '_ {
        self.skin.faces[face].uses.iter().flat_map(|usage| {
            self.skin.edges[usage.edge]
                .iter()
                .copied()
                .zip(usage.normals.iter().copied())
        })
    }

    /// The normal of a face halfway along one chord of an edge.
    fn normal(&self, (edge, chord): (usize, usize), face: usize) -> Option<Xyz> {
        let (_, usage) = self.uses[edge].iter().find(|(of, _)| *of == face)?;
        let normals = &self.skin.faces[face].uses[*usage].normals;
        let normal = unit(add(normals[chord], normals[chord + 1]));
        (dot(normal, normal) > 0.5).then_some(normal)
    }

    /// The walls of the body: faces of one cylinder or cone that meet.
    fn rounds(&self) -> Vec<Round> {
        let faces = &self.skin.faces;
        let hollow: Vec<Option<bool>> = (0..faces.len())
            .map(|face| {
                let wall = faces[face].wall.as_ref()?;
                let facing: f64 = self
                    .border(face)
                    .map(|(point, normal)| dot(unit(wall.split(point).1), normal))
                    .sum();
                Some(facing < 0.0)
            })
            .collect();
        let mut taken = vec![false; faces.len()];
        let mut rounds = Vec::new();
        for first in 0..faces.len() {
            let (Some(side), false) = (hollow[first], taken[first]) else {
                continue;
            };
            taken[first] = true;
            let mut members = BTreeSet::from([first]);
            let mut stack = vec![first];
            while let Some(face) = stack.pop() {
                let wall = faces[face].wall.as_ref().unwrap();
                for edge in self.edges(face) {
                    let Some(&near) = self.skin.edges[edge].first() else {
                        continue;
                    };
                    for &(next, _) in &self.uses[edge] {
                        if !taken[next]
                            && hollow[next] == Some(side)
                            && same_wall(wall, faces[next].wall.as_ref().unwrap(), near, SAME)
                        {
                            taken[next] = true;
                            members.insert(next);
                            stack.push(next);
                        }
                    }
                }
            }
            rounds.extend(self.round(faces[first].wall.unwrap(), side, members));
        }
        rounds
    }

    /// Looks all the way round a wall for its two ends.
    fn round(&self, wall: Wall, hollow: bool, faces: BTreeSet<usize>) -> Option<Round> {
        let x = unit(cross(
            wall.axis,
            if wall.axis[0].abs() < 0.6 {
                [1.0, 0.0, 0.0]
            } else {
                [0.0, 1.0, 0.0]
            },
        ));
        let y = cross(wall.axis, x);
        // The places are set off from the axes, where edges like to run.
        let step = TAU / TURN as f64;
        let mut border: Vec<Option<[Hit; 2]>> = vec![None; TURN];
        let mut crossings = vec![0_usize; TURN];
        // An edge used twice is crossed twice, which keeps the count of borders
        // met along one line of the wall even.
        for edge in faces.iter().flat_map(|face| self.edges(*face)) {
            let places: Vec<(f64, f64, bool)> = self.skin.edges[edge]
                .iter()
                .map(|&point| {
                    let (along, off) = wall.split(point);
                    let angle = libm::atan2(dot(off, y), dot(off, x)) / step - 0.381_966;
                    let round = norm(off) > 1e-9 * (1.0 + along.abs());
                    (along, angle, round)
                })
                .collect();
            for (chord, pair) in places.windows(2).enumerate() {
                let [(from, start, round), (to, end, also)] = [pair[0], pair[1]];
                if !(round && also) {
                    continue;
                }
                let turn = TURN as f64;
                let sweep = end - start - libm::round((end - start) / turn) * turn;
                let [low, high] = [start.min(start + sweep), start.max(start + sweep)];
                let mut place = libm::ceil(low);
                while place < high {
                    let along = from + (to - from) * (place - start) / sweep;
                    let hit = Hit {
                        along,
                        at: Some((edge, chord)),
                    };
                    let slot = place.rem_euclid(turn) as usize % TURN;
                    crossings[slot] += 1;
                    let [least, most] = border[slot].get_or_insert([hit; 2]);
                    if along < least.along {
                        *least = hit;
                    }
                    if along > most.along {
                        *most = hit;
                    }
                    place += 1.0;
                }
            }
        }
        // A line along a cone that meets one border runs on to its point.
        if wall.slope != 0.0 {
            let point = Hit {
                along: -wall.radius / wall.slope,
                at: None,
            };
            for (border, crossings) in border.iter_mut().zip(&crossings) {
                if let (Some([least, most]), 1) = (border, crossings % 2) {
                    if point.along < least.along {
                        *least = point;
                    } else {
                        *most = point;
                    }
                }
            }
        }
        let gap = longest_gap(&border);
        if gap == TURN {
            return None;
        }
        let ends = [0, 1].map(|side| self.end(&wall, &faces, &border, side));
        Some(Round {
            wall,
            hollow,
            faces,
            gap,
            covered: border.iter().flatten().count(),
            ends,
        })
    }

    /// What is past one end of a wall, asked at every place round it.
    fn end(
        &self,
        wall: &Wall,
        faces: &BTreeSet<usize>,
        border: &[Option<[Hit; 2]>],
        side: usize,
    ) -> End {
        let mut end = End::default();
        let mut votes = [0_usize; 2];
        let [mut low, mut high, mut sum, mut count] = [f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.0];
        let mut lead_of: HashMap<((usize, usize), usize), Option<bool>> = HashMap::new();
        for hit in border.iter().flatten().map(|hits| hits[side]) {
            low = low.min(hit.along);
            high = high.max(hit.along);
            sum += hit.along;
            count += 1.0;
            let Some(at) = hit.at else {
                votes[1] += 1;
                continue;
            };
            for next in self.across(at.0, faces) {
                let leads_out = *lead_of
                    .entry((at, next))
                    .or_insert_with(|| self.leads_out(wall, faces, at, next, side));
                match leads_out {
                    Some(true) => {
                        votes[0] += 1;
                        end.out.insert(next);
                    }
                    Some(false) => {
                        votes[1] += 1;
                        end.inward.insert(next);
                    }
                    None => {}
                }
            }
        }
        end.square = high - low <= 1e-6 * (1.0 + wall.radius_at(low).abs());
        end.along = if end.square { low } else { sum / count };
        end.closed = votes[1] > votes[0];
        end
    }

    /// Whether the face across a wall's end leads away from the axis there.
    fn leads_out(
        &self,
        wall: &Wall,
        faces: &BTreeSet<usize>,
        at: (usize, usize),
        next: usize,
        side: usize,
    ) -> Option<bool> {
        let points = &self.skin.edges[at.0];
        let [from, to] = [points[at.1], points[at.1 + 1]];
        let middle = scale(add(from, to), 0.5);
        let mut along = unit(sub(to, from));
        let own = self.uses[at.0].iter().find(|(of, _)| faces.contains(of))?.0;
        // A face lies to the left of its border, seen from outside the
        // material. The wall lies back from its end, which gives the way its
        // border runs. The next face's border runs the other way.
        let back = dot(cross(self.normal(at, own)?, along), wall.axis);
        if (back > 0.0) == (side == 0) {
            along = scale(along, -1.0);
        }
        let ahead = unit(cross(self.normal(at, next)?, along));
        let outward = dot(ahead, unit(wall.split(middle).1));
        if outward.abs() > STRAIGHT_ON {
            return Some(outward > 0.0);
        }
        // It carries straight on. Its other border says where it goes; with no
        // other it closes over the hole, as a round bottom does.
        let radius = norm(wall.split(middle).1);
        let own: HashSet<usize> = faces.iter().flat_map(|face| self.edges(*face)).collect();
        let (mut off, mut count) = (0.0, 0.0);
        for edge in self.edges(next).filter(|edge| !own.contains(edge)) {
            for point in &self.skin.edges[edge] {
                off += norm(wall.split(*point).1) - radius;
                count += 1.0;
            }
        }
        Some(count > 0.0 && off > SAME * radius * count)
    }

    /// How far away from a wall's axis a face leads at the middle of an edge:
    /// one straight out, minus one straight in.
    fn lead(&self, wall: &Wall, edge: usize, face: usize) -> f64 {
        let points = &self.skin.edges[edge];
        let chord = (points.len() - 1) / 2;
        let forward = self.uses[edge]
            .iter()
            .find(|(of, _)| *of == face)
            .is_some_and(|(_, usage)| self.skin.faces[face].uses[*usage].forward);
        let run = unit(sub(points[chord + 1], points[chord]));
        let Some(normal) = self.normal((edge, chord), face) else {
            return 0.0;
        };
        let ahead = scale(cross(normal, run), if forward { 1.0 } else { -1.0 });
        dot(ahead, unit(wall.split(points[chord]).1))
    }

    /// Whether every gap in a wall widens it, as a keyway does. Where one leads
    /// inwards something stands in the way of a pin.
    fn gaps_widen(&self, round: &Round) -> bool {
        round.faces.iter().all(|face| {
            self.edges(*face).all(|edge| {
                let points = &self.skin.edges[edge];
                let run = unit(sub(points[points.len() - 1], points[0]));
                dot(run, round.wall.axis).abs() < 0.9
                    || self
                        .across(edge, &round.faces)
                        .all(|next| self.lead(&round.wall, edge, next) > -STRAIGHT_ON)
            })
        })
    }

    /// Whether something stands in a hole for half of its length or more:
    /// faces inside its radius that turn their backs to its axis. A face that
    /// leads out where it is met has its rims there and the rest outside.
    fn is_filled(&self, round: &Round) -> bool {
        let wall = &round.wall;
        let widest = round.ends.iter().map(|end| wall.radius_at(end.along).abs());
        let limit = widest.fold(0.0, f64::max) * (1.0 + SAME);
        let mut seen = round.faces.clone();
        let mut stack: Vec<usize> = round.faces.iter().copied().collect();
        let mut stands: Vec<[f64; 2]> = Vec::new();
        while let Some(face) = stack.pop() {
            for edge in self.edges(face) {
                for (next, _) in &self.uses[edge] {
                    if seen.contains(next)
                        || self
                            .border(*next)
                            .any(|(point, _)| norm(wall.split(point).1) > limit)
                        || self.lead(wall, edge, *next) > STRAIGHT_ON
                    {
                        continue;
                    }
                    seen.insert(*next);
                    stack.push(*next);
                    let mut reach = [f64::INFINITY, f64::NEG_INFINITY];
                    for (point, normal) in self.border(*next) {
                        let (along, off) = wall.split(point);
                        if dot(unit(off), normal) > 0.3 {
                            reach = [reach[0].min(along), reach[1].max(along)];
                        }
                    }
                    let reach = [
                        reach[0].max(round.ends[0].along),
                        reach[1].min(round.ends[1].along),
                    ];
                    if reach[0] < reach[1] {
                        stands.push(reach);
                    }
                }
            }
        }
        stands.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let (mut filled, mut upto) = (0.0, f64::NEG_INFINITY);
        for [low, high] in stands {
            filled += (high - low.max(upto)).max(0.0);
            upto = upto.max(high);
        }
        filled >= (0.5 - SAME) * round.length()
    }

    /// Whether a hollow wall is a hole's.
    fn is_hole(&self, round: &Round, all: &[Round], of: &[Option<usize>]) -> bool {
        if round.gap >= GAP
            || round.length() <= SAME * round.radius()
            || round.ends.iter().all(|end| end.closed)
            || (2 * round.covered < TURN && !self.gaps_widen(round))
            || self.is_filled(round)
        {
            return false;
        }
        if round.is_cylinder() {
            return true;
        }
        // A cone beside a steeper wall is that hole's countersink, step or
        // point. One alone is a hole when it goes through or is deeper than it
        // is wide on each side.
        let steep = round.wall.slope.abs();
        let flank = round
            .faces
            .iter()
            .flat_map(|face| self.edges(*face))
            .any(|edge| {
                self.across(edge, &round.faces).any(|next| {
                    of[next].is_some_and(|next| {
                        let next = &all[next];
                        next.hollow
                            && next.wall.slope.abs() < steep
                            && same_axis(&next.wall, &round.wall, self.skin.edges[edge][0], SAME)
                    })
                })
            });
        !flank && (round.ends.iter().all(|end| !end.closed) || steep < 1.0 - PARALLEL)
    }

    /// The faces a hole comes out on past its countersinks, rounded rims and
    /// counterbores, at both ends.
    fn mouths(&self, round: &Round, all: &[Round], of: &[Option<usize>]) -> BTreeSet<usize> {
        let mut mouths = BTreeSet::new();
        let mut seen = round.faces.clone();
        // Each face with the radius up to which the hole has already led.
        let mut stack: Vec<(usize, f64)> = Vec::new();
        let out = |round: &Round, stack: &mut Vec<(usize, f64)>| {
            for end in round.ends.iter().filter(|end| !end.closed) {
                let reached = round.wall.radius_at(end.along).abs() * (1.0 + SAME);
                stack.extend(end.out.iter().map(|face| (*face, reached)));
            }
        };
        out(round, &mut stack);
        while let Some((face, reached)) = stack.pop() {
            if !seen.insert(face) {
                continue;
            }
            // The wider hollow wall about the same axis a face belongs to.
            let wider = |face: usize| {
                let near = self.border(face).next()?.0;
                let next = &all[of[face]?];
                (next.hollow && same_axis(&next.wall, &round.wall, near, SAME)).then_some(next)
            };
            if let Some(next) = wider(face).filter(|next| next.is_cylinder()) {
                seen.extend(&next.faces);
                out(next, &mut stack);
                continue;
            }
            let flat = self.flat[face]
                .is_some_and(|normal| norm(cross(normal, round.wall.axis)) <= PARALLEL);
            // A face turned about the axis has normals in planes through it.
            let turned = flat
                || self.border(face).all(|(point, normal)| {
                    let off = unit(round.wall.split(point).1);
                    let known = dot(normal, normal) > 0.5;
                    known && dot(normal, cross(round.wall.axis, off)).abs() < 1e-2
                });
            let mut next = Vec::new();
            let mut leads_on = turned;
            for edge in self.edges(face) {
                if !leads_on {
                    break;
                }
                let widest = self.skin.edges[edge]
                    .iter()
                    .map(|point| norm(round.wall.split(*point).1))
                    .fold(0.0, f64::max);
                if widest <= reached {
                    continue;
                }
                for &(across, _) in self.uses[edge].iter().filter(|(of, _)| *of != face) {
                    // A flat face is a step only where a wider hollow wall
                    // rises from all of its rim; else the hole comes out on it.
                    leads_on &= !flat || wider(across).is_some();
                    next.push((across, widest * (1.0 + SAME)));
                }
            }
            if leads_on && !next.is_empty() {
                stack.extend(next);
            } else {
                mouths.insert(face);
            }
        }
        mouths
    }

    /// Joins the parts of one wall that keyways or slots cut from each other.
    fn joined(&self, parts: &[&Round]) -> Vec<Round> {
        // One number for each axis and radius brings equal walls together.
        let key = |round: &Round| {
            let wall = &round.wall;
            let foot = sub(wall.point, scale(wall.axis, dot(wall.point, wall.axis)));
            dot(foot, [0.64, 0.32, 0.7]) + 0.267_949 * wall.radius
        };
        let mut order: Vec<(f64, usize)> = parts
            .iter()
            .enumerate()
            .filter(|(_, round)| round.is_cylinder())
            .map(|(index, round)| (key(round), index))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut taken = vec![false; parts.len()];
        let mut found = Vec::new();
        for (from, &(first, index)) in order.iter().enumerate() {
            if taken[index] {
                continue;
            }
            let lead = parts[index];
            let mut faces = lead.faces.clone();
            let window = 4.0 * PARTS * lead.wall.radius;
            for &(_, other) in order[from + 1..]
                .iter()
                .take_while(|(next, _)| next - first <= window)
            {
                let part = parts[other];
                let reach = part.ends.each_ref().map(|end| {
                    let place = add(part.wall.point, scale(part.wall.axis, end.along));
                    lead.wall.split(place).0
                });
                let beside = reach[0].min(reach[1]) < lead.ends[1].along
                    && reach[0].max(reach[1]) > lead.ends[0].along;
                if !taken[other]
                    && beside
                    && same_wall(&lead.wall, &part.wall, part.wall.point, PARTS)
                {
                    taken[other] = true;
                    faces.extend(&part.faces);
                }
            }
            if faces.len() > lead.faces.len() {
                found.extend(self.round(lead.wall, true, faces));
            }
        }
        found
    }

    /// The plane of a flat face: a point and its normal.
    fn plane(&self, face: usize) -> Option<(Xyz, Xyz)> {
        Some((self.border(face).next()?.0, self.flat[face]?))
    }

    /// Slots: two hollow ends of one radius with parallel axes, joined by two
    /// parallel flats a diameter apart.
    fn slots(&self, open: &[&Round]) -> Vec<Slot<usize>> {
        let mut beside: BTreeMap<[usize; 2], Vec<usize>> = BTreeMap::new();
        for (index, round) in open.iter().enumerate() {
            let sides: BTreeSet<usize> = round
                .faces
                .iter()
                .flat_map(|face| self.edges(*face))
                .filter(|edge| {
                    let points = &self.skin.edges[*edge];
                    let run = unit(sub(points[points.len() - 1], points[0]));
                    dot(run, round.wall.axis).abs() > 1.0 - 1e-6
                })
                .flat_map(|edge| self.across(edge, &round.faces))
                .collect();
            if let [low, high] = sides.into_iter().collect::<Vec<_>>()[..] {
                beside.entry([low, high]).or_default().push(index);
            }
        }
        let mut slots = Vec::new();
        for (flats, ends) in beside {
            let [first, second] = ends[..] else {
                continue;
            };
            let (near, far) = (open[first], open[second]);
            let radius = near.wall.radius;
            let across = near.wall.split(far.wall.point).1;
            let (Some((low, normal)), Some((high, other))) =
                (self.plane(flats[0]), self.plane(flats[1]))
            else {
                continue;
            };
            let width = dot(sub(high, low), normal).abs();
            if (far.wall.radius - radius).abs() > SAME * radius
                || norm(cross(near.wall.axis, far.wall.axis)) > PARALLEL
                || norm(across) <= SAME * radius
                || dot(normal, other) > PARALLEL - 1.0
                || dot(normal, near.wall.axis).abs() > PARALLEL
                || (width - 2.0 * radius).abs() > SAME * radius
            {
                continue;
            }
            // A floor meets both ends and both flats and has no edge of its
            // own; a face the slot opens onto has.
            let own: BTreeSet<usize> = near
                .faces
                .iter()
                .chain(&far.faces)
                .chain(&flats)
                .copied()
                .collect();
            let walls: BTreeSet<usize> = own.iter().flat_map(|face| self.edges(*face)).collect();
            let floored = walls
                .iter()
                .flat_map(|edge| self.across(*edge, &own))
                .any(|face| self.edges(face).all(|edge| walls.contains(&edge)));
            slots.push(Slot {
                flats,
                ends: [near, far].map(|end| end.faces.iter().copied().collect()),
                width: 2.0 * radius,
                length: norm(across) + 2.0 * radius,
                through: !floored,
            });
        }
        slots
    }
}

/// The longest run of places round a wall that no face covers.
fn longest_gap(border: &[Option<[Hit; 2]>]) -> usize {
    let Some(first) = border.iter().position(Option::is_some) else {
        return border.len();
    };
    let (mut longest, mut run) = (0, 0);
    for place in 1..=border.len() {
        if border[(first + place) % border.len()].is_some() {
            run = 0;
        } else {
            run += 1;
            longest = longest.max(run);
        }
    }
    longest
}

fn hole(round: &Round, origin: Xyz) -> Hole<usize> {
    let closed: Vec<bool> = round.ends.iter().map(|end| end.closed).collect();
    let start = usize::from(closed[0]);
    let wall = &round.wall;
    let [narrow, wide] = {
        let ends = round
            .ends
            .each_ref()
            .map(|end| wall.radius_at(end.along).abs());
        [ends[0].min(ends[1]), ends[0].max(ends[1])]
    };
    let gather = |pick: fn(&End) -> Option<&BTreeSet<usize>>| {
        let faces: BTreeSet<usize> = round
            .ends
            .iter()
            .filter_map(pick)
            .flatten()
            .copied()
            .collect();
        faces.into_iter().collect()
    };
    Hole {
        faces: round.faces.iter().copied().collect(),
        diameter: 2.0 * if narrow > SAME * wide { narrow } else { wide },
        tapered: !round.is_cylinder(),
        origin: add(
            origin,
            add(wall.point, scale(wall.axis, round.ends[start].along)),
        ),
        direction: scale(wall.axis, if start == 0 { 1.0 } else { -1.0 }),
        through: !closed[0] && !closed[1],
        depth: round.span(),
        opens_onto: gather(|end| (!end.closed).then_some(&end.out)),
        bottoms: gather(|end| end.closed.then_some(&end.inward)),
    }
}

/// Equal holes with parallel axes that come out on the same faces and end the
/// same way.
fn patterns(holes: &[Hole<usize>], mouths: Vec<BTreeSet<usize>>) -> Vec<Vec<usize>> {
    let mut beside: BTreeMap<(BTreeSet<usize>, bool, bool), Vec<Vec<usize>>> = BTreeMap::new();
    for (index, (hole, mouths)) in holes.iter().zip(mouths).enumerate() {
        let groups = beside
            .entry((mouths, hole.through, hole.tapered))
            .or_default();
        let alike = |other: &Hole<usize>| {
            let same_depth = match (hole.depth, other.depth) {
                (Some(a), Some(b)) => (a - b).abs() <= SAME * hole.diameter,
                (None, None) => true,
                _ => false,
            };
            same_depth
                && (hole.diameter - other.diameter).abs() <= SAME * hole.diameter
                && norm(cross(hole.direction, other.direction)) <= PARALLEL
        };
        match groups.iter_mut().find(|group| alike(&holes[group[0]])) {
            Some(group) => group.push(index),
            None => groups.push(vec![index]),
        }
    }
    let mut found: Vec<Vec<usize>> = beside
        .into_values()
        .flatten()
        .filter(|group| group.len() > 1)
        .collect();
    found.sort();
    found
}

fn read<F: Clone>(skin: &Skin<F>) -> Recognised<F> {
    let reader = Reader::new(skin);
    let rounds = reader.rounds();
    let mut of = vec![None; skin.faces.len()];
    for (index, round) in rounds.iter().enumerate() {
        for face in &round.faces {
            of[*face] = Some(index);
        }
    }
    let mut holes: Vec<&Round> = Vec::new();
    let mut open: Vec<&Round> = Vec::new();
    let mut bosses = Vec::new();
    for round in &rounds {
        if round.hollow {
            if reader.is_hole(round, &rounds, &of) {
                holes.push(round);
            } else if round.gap >= GAP && round.is_cylinder() {
                open.push(round);
            }
        } else if round.is_cylinder()
            && round.gap == 0
            && let (Some(base), Some(top)) = (
                round.ends.iter().find(|end| !end.closed),
                round.ends.iter().find(|end| end.closed),
            )
            && let (Some(&base), 1, Some(&top), 1) = (
                base.out.first(),
                base.out.len(),
                top.inward.first(),
                top.inward.len(),
            )
        {
            bosses.push(Boss {
                faces: round.faces.iter().copied().collect::<Vec<_>>(),
                diameter: 2.0 * round.radius(),
                height: round.span(),
                base,
                top,
            });
        }
    }
    let joined = reader.joined(&open);
    holes.extend(
        joined
            .iter()
            .filter(|round| reader.is_hole(round, &rounds, &of)),
    );
    holes.sort_by_key(|round| round.faces.first().copied());
    let within: BTreeSet<usize> = holes
        .iter()
        .flat_map(|round| &round.faces)
        .copied()
        .collect();
    open.retain(|round| round.faces.is_disjoint(&within));
    let mouths = holes
        .iter()
        .map(|round| reader.mouths(round, &rounds, &of))
        .collect();
    let slots = reader.slots(&open);
    let holes: Vec<Hole<usize>> = holes.iter().map(|round| hole(round, skin.origin)).collect();
    let hole_patterns = patterns(&holes, mouths);

    let name = |face: usize| skin.faces[face].face.clone();
    let names = |faces: Vec<usize>| faces.into_iter().map(name).collect::<Vec<F>>();
    Recognised {
        holes: holes
            .into_iter()
            .map(|hole| Hole {
                faces: names(hole.faces),
                opens_onto: names(hole.opens_onto),
                bottoms: names(hole.bottoms),
                diameter: hole.diameter,
                tapered: hole.tapered,
                origin: hole.origin,
                direction: hole.direction,
                through: hole.through,
                depth: hole.depth,
            })
            .collect(),
        hole_patterns,
        bosses: bosses
            .into_iter()
            .map(|boss| Boss {
                faces: names(boss.faces),
                diameter: boss.diameter,
                height: boss.height,
                base: name(boss.base),
                top: name(boss.top),
            })
            .collect(),
        slots: slots
            .into_iter()
            .map(|slot| Slot {
                flats: slot.flats.map(name),
                ends: slot.ends.map(names),
                width: slot.width,
                length: slot.length,
                through: slot.through,
            })
            .collect(),
        unread: skin.unread.clone(),
    }
}
