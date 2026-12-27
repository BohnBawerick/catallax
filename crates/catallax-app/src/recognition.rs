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
//!   border. An end whose next face could not be read is not known to be
//!   either.
//! - A **hole** is a hollow wall that leaves no gap of half a turn, has an end
//!   known to be open and has nothing standing in it for half of its length or
//!   more. It goes through when both ends are open. A groove, a fillet, a
//!   slot's end and the ring round a boss each fail one of these. A hollow
//!   sealed inside the material has no way in, and nothing in it is a hole.
//! - Walls of one size on one axis are **one hole** where a groove or another
//!   hole cuts it: their facing ends are open, nothing closes the way between,
//!   and the cut is less than half as long as the wall on its two sides. The
//!   two walls of a tube stay two holes.
//!
//! This is a reading in binary64, not a proof. Two walls are one, and two axes
//! the same, within a thousandth of the radius; parts of a wall that nothing
//! joins, within a hundredth.

use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet, HashMap, HashSet, hash_map::Entry},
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
    /// Faces that could not be read. A feature that needs one is missing, and
    /// what only such a face could tell is `None`.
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
    /// Whether both ends are open. `None` where the face past the other end
    /// could not be read.
    pub through: Option<bool>,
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
    /// Whether no face floors it. `None` where a face beside it could not be
    /// read.
    pub through: Option<bool>,
}

/// Recognises the holes, hole patterns, bosses and slots of a body in a model,
/// exact or with recorded tolerances.
///
/// The body is read as it stands; nothing is built or changed. The cost grows
/// with the number of faces and edges. It charges no work and stops at the
/// decider's deadline.
pub fn recognise(model: &Model, body: BodyId, dec: &Decider) -> Result<Recognised, Refusal> {
    Ok(read(&skin_body(model, body)?, dec)?.0)
}

/// [`recognise`] for a numerical body, by its own face keys.
pub fn recognise_numerical(
    body: &NumericalBody,
    dec: &Decider,
) -> Result<Recognised<String>, Refusal> {
    Ok(read(&skin_numerical_body(body)?, dec)?.0)
}

/// [`recognise`] for a tolerant body of an opened STEP file, by the names its
/// faces have there. `index` counts the bodies of the import. Points on
/// surfaces with no simple form cost work.
pub fn recognise_tolerant(
    import: &TolerantImport,
    index: usize,
    dec: &mut Decider,
) -> Result<Recognised<String>, Refusal> {
    let mut body = skin_tolerant_body(import, index, dec)?;
    loop {
        // A face far from any wall is read only once a wall turns out to need
        // it. Each round reads at least one more.
        let (found, needed) = read(&body.skin, dec)?;
        if needed.is_empty() {
            return Ok(found);
        }
        body.seek(needed, dec)?;
    }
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
/// The steepest taper beside another wall, as radius over length. Tapers for
/// pins, pipes and tools close by 1 to 17 degrees, countersinks and centre
/// drills by 60 and more. This is 45, between the two.
const TAPER: f64 = 0.414;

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

/// Two unit directions across an axis, at right angles.
fn across_of(axis: Xyz) -> (Xyz, Xyz) {
    let away = if axis[0].abs() < 0.6 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let x = unit(cross(axis, away));
    (x, cross(axis, x))
}

/// The border of a wall at one place round it.
#[derive(Clone, Copy)]
struct Hit {
    along: f64,
    /// The edge and which of its chords; none at the point of a cone.
    at: Option<(usize, usize)>,
}

#[derive(Clone, Copy, Default, PartialEq)]
enum Past {
    Open,
    Closed,
    /// The face there could not be read.
    #[default]
    Unknown,
}

/// What is past one end of a wall.
#[derive(Clone, Default)]
struct End {
    /// How far along the axis it is.
    along: f64,
    /// Whether it lies square to the axis.
    square: bool,
    past: Past,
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
    /// The ends that lie past what.
    fn ends(&self, past: Past) -> impl Iterator<Item = &End> {
        self.ends.iter().filter(move |end| end.past == past)
    }

    /// How far the wall goes along another one's axis, low end first, and which
    /// of its own ends each is.
    fn along(&self, lead: &Wall) -> [(f64, &End); 2] {
        let mut ends = self.ends.each_ref().map(|end| {
            let place = add(self.wall.point, scale(self.wall.axis, end.along));
            (lead.split(place).0, end)
        });
        if ends[0].0 > ends[1].0 {
            ends.reverse();
        }
        ends
    }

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
    /// For each face, the lining it belongs to: faces joined at edges that are
    /// no outside corner. All sides of one cut are in one.
    linings: Vec<usize>,
    /// The box round each face's border.
    boxes: Vec<[Xyz; 2]>,
    /// How faces lie about axes already asked for, each with one wall on it.
    axes: RefCell<HashMap<AxisKey, About>>,
    /// Faces whose normals were not looked for and are needed.
    needed: RefCell<BTreeSet<usize>>,
}

/// An axis to a millionth, so that walls on one axis find it again.
type AxisKey = [i64; 6];

/// One wall on an axis, and how the faces asked for so far lie about it.
type About = (Wall, HashMap<usize, Lie>);

/// How a face lies about an axis.
#[derive(Clone, Copy)]
struct Lie {
    /// The farthest its border goes from the axis.
    widest: f64,
    /// How far along the axis it turns its back to it.
    stands: [f64; 2],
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
            linings: Vec::new(),
            boxes: Vec::new(),
            axes: RefCell::default(),
            needed: RefCell::default(),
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
        reader.linings = reader.lined();
        reader.boxes = (0..skin.faces.len())
            .map(|face| {
                let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
                for (point, _) in reader.border(face) {
                    for i in 0..3 {
                        bounds[0][i] = bounds[0][i].min(point[i]);
                        bounds[1][i] = bounds[1][i].max(point[i]);
                    }
                }
                bounds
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

    /// Numbers the linings of the body.
    fn lined(&self) -> Vec<usize> {
        let mut linings = vec![usize::MAX; self.skin.faces.len()];
        for first in 0..linings.len() {
            if linings[first] != usize::MAX {
                continue;
            }
            linings[first] = first;
            let mut stack = vec![first];
            while let Some(face) = stack.pop() {
                for edge in self.edges(face) {
                    for &(next, _) in &self.uses[edge] {
                        if linings[next] == usize::MAX && !self.is_corner(edge, face, next) {
                            linings[next] = first;
                            stack.push(next);
                        }
                    }
                }
            }
        }
        linings
    }

    /// Whether two faces meet in an outside corner at the middle of an edge.
    fn is_corner(&self, edge: usize, face: usize, next: usize) -> bool {
        let chord = (self.skin.edges[edge].len() - 1) / 2;
        let normal = self.normal((edge, chord), face);
        let ahead = self.ahead(edge, next);
        normal
            .zip(ahead)
            .is_some_and(|(normal, ahead)| dot(normal, ahead) < -STRAIGHT_ON)
    }

    /// The way a face goes from the middle of one of its edges.
    fn ahead(&self, edge: usize, face: usize) -> Option<Xyz> {
        let points = &self.skin.edges[edge];
        let chord = (points.len() - 1) / 2;
        let (_, usage) = self.uses[edge].iter().find(|(of, _)| *of == face)?;
        let forward = self.skin.faces[face].uses[*usage].forward;
        let run = unit(sub(points[chord + 1], points[chord]));
        let normal = self.normal((edge, chord), face)?;
        Some(scale(cross(normal, run), if forward { 1.0 } else { -1.0 }))
    }

    /// How a face lies about a wall's axis, as the wall counts along it. `None`
    /// where it goes farther from it than `limit`, which its first such point
    /// tells.
    fn lie(&self, wall: &Wall, face: usize, limit: f64) -> Option<Lie> {
        let turn = wall.axis.iter().find(|x| x.abs() > 1e-6);
        let axis = scale(wall.axis, turn.map_or(1.0, |x| x.signum()));
        let foot = sub(wall.point, scale(axis, dot(wall.point, axis)));
        let whole = |x: f64| libm::round(x * 1e6) as i64;
        let [a, b, c] = axis.map(whole);
        let [d, e, f] = foot.map(whole);
        let mut axes = self.axes.borrow_mut();
        let (about, lies) = axes
            .entry([a, b, c, d, e, f])
            .or_insert_with(|| (*wall, HashMap::new()));
        let lie = match lies.entry(face) {
            Entry::Occupied(known) => *known.get(),
            Entry::Vacant(place) => {
                let mut border = self.border(face);
                if border.any(|(point, _)| norm(about.split(point).1) > limit) {
                    return None;
                }
                let mut lie = Lie {
                    widest: 0.0,
                    stands: [f64::INFINITY, f64::NEG_INFINITY],
                };
                for (point, normal) in self.border(face) {
                    let (along, off) = about.split(point);
                    lie.widest = lie.widest.max(norm(off));
                    if dot(unit(off), normal) > 0.3 {
                        lie.stands = [lie.stands[0].min(along), lie.stands[1].max(along)];
                    }
                }
                *place.insert(lie)
            }
        };
        if lie.widest > limit {
            return None;
        }
        let turn = dot(about.axis, wall.axis).signum();
        let from = wall.split(about.point).0;
        let [low, high] = lie.stands.map(|along| turn * along + from);
        Some(Lie {
            stands: if turn < 0.0 { [high, low] } else { [low, high] },
            ..lie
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
    /// One in a sealed hollow is left out.
    fn rounds(&self, dec: &Decider) -> Result<Vec<Round>, Refusal> {
        let faces = &self.skin.faces;
        let hollow: Vec<Option<bool>> = (0..faces.len())
            .map(|face| {
                let wall = faces[face].wall.as_ref()?;
                if self.skin.hollows[faces[face].shell] {
                    return None;
                }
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
            dec.check_deadline()?;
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
        Ok(rounds)
    }

    /// Looks all the way round a wall for its two ends.
    fn round(&self, wall: Wall, hollow: bool, faces: BTreeSet<usize>) -> Option<Round> {
        let (x, y) = across_of(wall.axis);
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
        let [mut open, mut closed, mut unknown] = [0_usize; 3];
        let [mut low, mut high, mut sum, mut count] = [f64::INFINITY, f64::NEG_INFINITY, 0.0, 0.0];
        let mut lead_of: HashMap<((usize, usize), usize), Option<bool>> = HashMap::new();
        for hit in border.iter().flatten().map(|hits| hits[side]) {
            low = low.min(hit.along);
            high = high.max(hit.along);
            sum += hit.along;
            count += 1.0;
            let Some(at) = hit.at else {
                closed += 1;
                continue;
            };
            let mut told = false;
            for next in self.across(at.0, faces) {
                let leads_out = *lead_of
                    .entry((at, next))
                    .or_insert_with(|| self.leads_out(wall, faces, at, next, side));
                match leads_out {
                    Some(true) => {
                        open += 1;
                        end.out.insert(next);
                    }
                    Some(false) => {
                        closed += 1;
                        end.inward.insert(next);
                    }
                    None => continue,
                }
                told = true;
            }
            unknown += usize::from(!told);
        }
        end.square = high - low <= SAME * wall.radius_at(low).abs();
        end.along = if high - low <= 1e-9 { low } else { sum / count };
        // Only a face that says so opens or closes it, and what cannot be told
        // may not be the greater part.
        end.past = if unknown >= open + closed {
            Past::Unknown
        } else if closed > open {
            Past::Closed
        } else {
            Past::Open
        };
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
        // It carries straight on. Its other border says where it goes: wider,
        // or on at this width, and the hole is open there. Where that is
        // narrower, or there is none, it closes over the hole, as a round
        // bottom does.
        let radius = norm(wall.split(middle).1);
        let own: HashSet<usize> = faces.iter().flat_map(|face| self.edges(*face)).collect();
        let (mut off, mut count) = (0.0, 0.0);
        for edge in self.edges(next).filter(|edge| !own.contains(edge)) {
            for point in &self.skin.edges[edge] {
                off += norm(wall.split(*point).1) - radius;
                count += 1.0;
            }
        }
        Some(count > 0.0 && off > -SAME * radius * count)
    }

    /// How far away from a wall's axis a face leads at the middle of an edge:
    /// one straight out, minus one straight in.
    fn lead(&self, wall: &Wall, edge: usize, face: usize) -> f64 {
        let points = &self.skin.edges[edge];
        let middle = points[(points.len() - 1) / 2];
        let ahead = self.ahead(edge, face);
        ahead.map_or(0.0, |ahead| dot(ahead, unit(wall.split(middle).1)))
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
        let half = (0.5 - SAME) * round.length();
        let mut seen: HashSet<usize> = round.faces.iter().copied().collect();
        let mut stack: Vec<usize> = round.faces.iter().copied().collect();
        let mut stands: Vec<[f64; 2]> = Vec::new();
        while let Some(face) = stack.pop() {
            for edge in self.edges(face) {
                for &(next, _) in &self.uses[edge] {
                    if seen.contains(&next) {
                        continue;
                    }
                    let Some(lie) = self.lie(wall, next, limit) else {
                        continue;
                    };
                    if self.lead(wall, edge, next) > STRAIGHT_ON {
                        continue;
                    }
                    if !self.skin.faces[next].sought {
                        self.needed.borrow_mut().insert(next);
                    }
                    seen.insert(next);
                    stack.push(next);
                    let low = lie.stands[0].max(round.ends[0].along);
                    let high = lie.stands[1].min(round.ends[1].along);
                    if high - low >= half {
                        return true;
                    }
                    if low < high {
                        stands.push([low, high]);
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
        filled >= half
    }

    /// Whether a hollow wall is a hole's.
    fn is_hole(&self, round: &Round, of: &[Option<&Round>]) -> bool {
        if round.gap >= GAP
            || round.length() <= SAME * round.radius()
            || round.ends(Past::Open).next().is_none()
            || (2 * round.covered < TURN && !self.gaps_widen(round))
            || self.is_filled(round)
        {
            return false;
        }
        if round.is_cylinder() {
            return true;
        }
        // A cone beside a steeper wall is that hole's countersink, step or
        // point, unless it holds a pin itself: it closes no faster than a taper
        // made to hold one and is at least half as long as it is wide. One
        // alone is a hole when it goes through or is deeper than it is wide on
        // each side.
        let steep = round.wall.slope.abs();
        let narrow = round.ends.each_ref();
        let narrow = narrow.map(|end| round.wall.radius_at(end.along).abs());
        if steep < TAPER && round.length() >= narrow[0].min(narrow[1]) {
            return true;
        }
        let mut edges = round.faces.iter().flat_map(|face| self.edges(*face));
        let flank = edges.any(|edge| {
            self.across(edge, &round.faces).any(|next| {
                of[next].is_some_and(|next| {
                    let near = self.skin.edges[edge][0];
                    next.hollow
                        && next.wall.slope.abs() < steep
                        && same_axis(&next.wall, &round.wall, near, SAME)
                })
            })
        });
        !flank && (round.ends(Past::Closed).next().is_none() || steep < 1.0 - PARALLEL)
    }

    /// Whether a face crosses a wall's axis between two places along it.
    /// `None` where one does that may do so there: neither flat nor round, it
    /// does not say where.
    ///
    /// A line crosses a face as often, counting its sides apart, as the face's
    /// border goes round the line. Where it does follows from the surface.
    fn is_barred(&self, wall: &Wall, [from, to]: [f64; 2]) -> Option<bool> {
        let (x, y) = across_of(wall.axis);
        let ends = [from, to].map(|along| add(wall.point, scale(wall.axis, along)));
        let crosses = |face: usize| {
            let places = self.crossings(wall, face);
            if places.is_some_and(|places| {
                let mut places = places.into_iter().flatten();
                !places.any(|at| from < at && at < to)
            }) {
                return false;
            }
            let [low, high] = self.boxes[face];
            // A face can bulge past its border.
            let slack = 0.5 * norm(sub(high, low));
            if (0..3).any(|i| {
                ends[0][i].max(ends[1][i]) < low[i] - slack
                    || ends[0][i].min(ends[1][i]) > high[i] + slack
            }) {
                return false;
            }
            let mut turns = 0.0;
            for usage in &self.skin.faces[face].uses {
                let way = if usage.forward { 1.0 } else { -1.0 };
                for pair in self.skin.edges[usage.edge].windows(2) {
                    let [a, b] = [pair[0], pair[1]].map(|point| {
                        let off = wall.split(point).1;
                        libm::atan2(dot(off, y), dot(off, x))
                    });
                    turns += way * (b - a - libm::round((b - a) / TAU) * TAU);
                }
            }
            turns.abs() > 0.5 * TAU
        };
        let mut unknown = false;
        for face in (0..self.skin.faces.len()).filter(|face| crosses(*face)) {
            if self.crossings(wall, face).is_some() {
                return Some(true);
            }
            unknown = true;
        }
        (!unknown).then_some(false)
    }

    /// Where a wall's axis meets the plane, cylinder or cone a face lies on.
    /// `None` for a face on none of these.
    fn crossings(&self, wall: &Wall, face: usize) -> Option<[Option<f64>; 2]> {
        if let Some((point, normal)) = self.plane(face) {
            let square = dot(normal, wall.axis);
            let along = dot(normal, sub(point, wall.point)) / square;
            return Some([(square.abs() > PARALLEL).then_some(along), None]);
        }
        let other = self.skin.faces[face].wall.as_ref()?;
        // With t along the axis, off + t across is as long as r + t g.
        let (along, off) = other.split(wall.point);
        let gain = dot(wall.axis, other.axis);
        let across = sub(wall.axis, scale(other.axis, gain));
        let (r, g) = (other.radius_at(along), other.slope * gain);
        let a = dot(across, across) - g * g;
        let b = dot(off, across) - r * g;
        let c = dot(off, off) - r * r;
        let square = b * b - a * c;
        if square < 0.0 || a.abs() < PARALLEL * PARALLEL {
            return Some([None; 2]);
        }
        Some([-1.0, 1.0].map(|way| Some((-b + way * libm::sqrt(square)) / a)))
    }

    /// The faces each hole comes out on past its countersinks, rounded rims and
    /// counterbores, at both ends.
    fn mouths(
        &self,
        holes: &[&Round],
        of: &[Option<&Round>],
        dec: &Decider,
    ) -> Result<Vec<BTreeSet<usize>>, Refusal> {
        // Widest first, so that a step asks the next one what it found.
        let mut order: Vec<usize> = (0..holes.len()).collect();
        order.sort_by(|a, b| holes[*b].radius().total_cmp(&holes[*a].radius()));
        let mut mouths = vec![BTreeSet::new(); holes.len()];
        let mut known: HashMap<usize, usize> = HashMap::new();
        for index in order {
            dec.check_deadline()?;
            let wider = |round: &Round| known.get(round.faces.first()?).map(|at| &mouths[*at]);
            mouths[index] = self.mouths_of(holes[index], of, wider);
            known.extend(holes[index].faces.first().map(|face| (*face, index)));
        }
        Ok(mouths)
    }

    fn mouths_of<'b>(
        &self,
        round: &Round,
        of: &[Option<&Round>],
        known: impl Fn(&Round) -> Option<&'b BTreeSet<usize>>,
    ) -> BTreeSet<usize> {
        let mut mouths = BTreeSet::new();
        let mut seen = round.faces.clone();
        // Each face with the radius up to which the hole has already led.
        let mut stack: Vec<(usize, f64)> = Vec::new();
        let out = |round: &Round, stack: &mut Vec<(usize, f64)>| {
            for end in round.ends(Past::Open) {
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
                let next = of[face]?;
                (next.hollow && same_axis(&next.wall, &round.wall, near, SAME)).then_some(next)
            };
            if let Some(next) = wider(face).filter(|next| next.is_cylinder()) {
                seen.extend(&next.faces);
                match known(next) {
                    Some(found) => mouths.extend(found),
                    None => out(next, &mut stack),
                }
                continue;
            }
            let flat = self.flat[face]
                .is_some_and(|normal| norm(cross(normal, round.wall.axis)) <= PARALLEL);
            // A face turned about the axis has normals in planes through it.
            let turned = flat
                || self.border(face).all(|(point, normal)| {
                    let off = unit(round.wall.split(point).1);
                    if !self.skin.faces[face].sought {
                        self.needed.borrow_mut().insert(face);
                    }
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

    /// Sorts walls into those on one cylinder or cone.
    fn families(parts: &[&Round], within: f64) -> Vec<Vec<usize>> {
        // One number for each axis and the radius where it passes the origin
        // brings equal walls together.
        let key = |round: &Round| {
            let wall = &round.wall;
            let past = dot(wall.point, wall.axis);
            let foot = sub(wall.point, scale(wall.axis, past));
            dot(foot, [0.64, 0.32, 0.7]) + 0.267_949 * wall.radius_at(-past).abs()
        };
        let mut order: Vec<(f64, usize)> = parts
            .iter()
            .enumerate()
            .map(|(index, round)| (key(round), index))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut taken = vec![false; parts.len()];
        let mut families = Vec::new();
        for (from, &(first, index)) in order.iter().enumerate() {
            if taken[index] {
                continue;
            }
            let lead = parts[index];
            let mut family = vec![index];
            let window = 4.0 * within * lead.radius();
            let near = order[from + 1..].iter();
            for &(_, other) in near.take_while(|(next, _)| next - first <= window) {
                let part = parts[other];
                let place = add(part.wall.point, scale(part.wall.axis, part.ends[0].along));
                if !taken[other] && same_wall(&lead.wall, &part.wall, place, within) {
                    taken[other] = true;
                    family.push(other);
                }
            }
            families.push(family);
        }
        families
    }

    /// Joins the parts of one wall that keyways or slots cut from each other
    /// along its length.
    fn joined(&self, parts: &[&Round]) -> Vec<Round> {
        let mut found = Vec::new();
        for family in Self::families(parts, PARTS) {
            let lead = &parts[family[0]].wall;
            let mut spans: Vec<([f64; 2], usize)> = family
                .into_iter()
                .map(|index| (parts[index].along(lead).map(|(along, _)| along), index))
                .collect();
            spans.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
            let mut spans = spans.into_iter().peekable();
            while let Some(([_, mut upto], index)) = spans.next() {
                let mut faces = parts[index].faces.clone();
                let alone = faces.len();
                while let Some((span, other)) = spans.next_if(|(span, _)| span[0] < upto) {
                    upto = upto.max(span[1]);
                    faces.extend(&parts[other].faces);
                }
                if faces.len() > alone {
                    found.extend(self.round(parts[index].wall, true, faces));
                }
            }
        }
        found
    }

    /// Whether two ends open into one cut: a face at one belongs to the lining a
    /// face at the other does.
    fn is_one_cut(&self, near: &End, far: &End) -> bool {
        let linings = |end: &End| -> BTreeSet<usize> {
            end.out.iter().map(|face| self.linings[*face]).collect()
        };
        !linings(near).is_disjoint(&linings(far))
    }

    /// Joins holes that are one, cut across by a groove or another hole. Gives
    /// each with the holes it stands for.
    fn mended(&self, holes: &[&Round]) -> Vec<(Round, Vec<usize>)> {
        let shell = |round: &Round| {
            let face = round.faces.first().copied();
            face.map(|face| self.skin.faces[face].shell)
        };
        let mut found = Vec::new();
        for family in Self::families(holes, SAME) {
            if family.len() < 2 {
                continue;
            }
            let lead = &holes[family[0]].wall;
            let mut spans: Vec<_> = family
                .into_iter()
                .map(|index| (holes[index].along(lead), index))
                .collect();
            spans.sort_by(|a, b| a.0[0].0.total_cmp(&b.0[0].0));
            let one = |a: &([(f64, &End); 2], usize), b: &([(f64, &End); 2], usize)| {
                let ([(start, _), (from, near)], (to, far), end) = (a.0, b.0[0], b.0[1].0);
                near.past == Past::Open
                    && far.past == Past::Open
                    && shell(holes[a.1]) == shell(holes[b.1])
                    && 2.0 * (to - from) < (from - start) + (end - to)
                    && !self
                        .is_barred(lead, [from, to])
                        .unwrap_or_else(|| !self.is_one_cut(near, far))
            };
            for run in spans.chunk_by(one).filter(|run| run.len() > 1) {
                let parts: Vec<usize> = run.iter().map(|(_, index)| *index).collect();
                let faces = parts.iter().flat_map(|index| &holes[*index].faces);
                let whole = self.round(*lead, true, faces.copied().collect());
                found.extend(whole.map(|whole| (whole, parts)));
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
            let told = walls.iter().all(|edge| self.uses[*edge].len() > 1);
            slots.push(Slot {
                flats,
                ends: [near, far].map(|end| end.faces.iter().copied().collect()),
                width: 2.0 * radius,
                length: norm(across) + 2.0 * radius,
                through: if floored {
                    Some(false)
                } else {
                    told.then_some(true)
                },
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
    let past = round.ends.each_ref().map(|end| end.past);
    let start = usize::from(past[0] != Past::Open);
    let wall = &round.wall;
    let [narrow, wide] = {
        let ends = round
            .ends
            .each_ref()
            .map(|end| wall.radius_at(end.along).abs());
        [ends[0].min(ends[1]), ends[0].max(ends[1])]
    };
    let gather = |past: Past, pick: fn(&End) -> &BTreeSet<usize>| {
        let faces: BTreeSet<usize> = round.ends(past).flat_map(pick).copied().collect();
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
        through: match past {
            [Past::Open, Past::Open] => Some(true),
            [Past::Closed, _] | [_, Past::Closed] => Some(false),
            _ => None,
        },
        depth: round.span(),
        opens_onto: gather(Past::Open, |end| &end.out),
        bottoms: gather(Past::Closed, |end| &end.inward),
    }
}

/// Equal holes with parallel axes that come out on the same faces and end the
/// same way.
fn patterns(holes: &[Hole<usize>], mouths: Vec<BTreeSet<usize>>) -> Vec<Vec<usize>> {
    // By the faces they come out on, whether they go through and taper.
    type Ways = (BTreeSet<usize>, Option<bool>, bool);
    let mut beside: BTreeMap<Ways, Vec<Vec<usize>>> = BTreeMap::new();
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

/// The features of a boundary, and the faces that have to be asked for their
/// normals before they hold.
fn read<F: Clone>(
    skin: &Skin<F>,
    dec: &Decider,
) -> Result<(Recognised<F>, BTreeSet<usize>), Refusal> {
    let reader = Reader::new(skin);
    let rounds = reader.rounds(dec)?;
    let mut of: Vec<Option<&Round>> = vec![None; skin.faces.len()];
    for round in &rounds {
        for face in &round.faces {
            of[*face] = Some(round);
        }
    }
    let mut holes: Vec<&Round> = Vec::new();
    let mut open: Vec<&Round> = Vec::new();
    let mut bosses = Vec::new();
    for round in &rounds {
        dec.check_deadline()?;
        if round.hollow {
            if reader.is_hole(round, &of) {
                holes.push(round);
            } else if round.gap >= GAP && round.is_cylinder() {
                open.push(round);
            }
        } else if round.is_cylinder()
            && round.gap == 0
            && let (Some(base), Some(top)) = (
                round.ends(Past::Open).next(),
                round.ends(Past::Closed).next(),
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
    holes.extend(joined.iter().filter(|round| reader.is_hole(round, &of)));
    dec.check_deadline()?;
    let mended = reader.mended(&holes);
    let parts: BTreeSet<usize> = mended
        .iter()
        .flat_map(|(_, parts)| parts)
        .copied()
        .collect();
    let mut place = 0;
    holes.retain(|_| {
        place += 1;
        !parts.contains(&(place - 1))
    });
    holes.extend(mended.iter().map(|(whole, _)| whole));
    holes.sort_by_key(|round| round.faces.first().copied());
    for round in &holes {
        for face in &round.faces {
            of[*face] = Some(round);
        }
    }
    let within: BTreeSet<usize> = holes
        .iter()
        .flat_map(|round| &round.faces)
        .copied()
        .collect();
    open.retain(|round| round.faces.is_disjoint(&within));
    let mouths = reader.mouths(&holes, &of, dec)?;
    let slots = reader.slots(&open);
    let holes: Vec<Hole<usize>> = holes.iter().map(|round| hole(round, skin.origin)).collect();
    let hole_patterns = patterns(&holes, mouths);

    let name = |face: usize| skin.faces[face].face.clone();
    let names = |faces: Vec<usize>| faces.into_iter().map(name).collect::<Vec<F>>();
    let found = Recognised {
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
    };
    Ok((found, reader.needed.into_inner()))
}

#[cfg(test)]
mod tests {
    use catallax_features::evaluate;
    use catallax_mesh::skin::{SkinFace, SkinUse};
    use catallax_recipe::Recipe;

    use super::*;

    /// A 30 x 10 x 6 block with two blind holes of 4 mm, 4 deep, and in the
    /// second case a round groove about a square post as well.
    fn skin(post: bool) -> Skin {
        let mut steps = vec![
            r#"{"id":"s0","op":"block","size":["30","10","6"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}"#
                .to_owned(),
        ];
        let mut cut = |kind: &str, tool: &str, at: [&str; 3]| {
            let n = steps.len() / 2;
            steps.push(format!(
                r#"{{"id":"t{n}",{tool},"pose":{{"rotation":["1","0","0","0"],"translation":["{}"]}}}}"#,
                at.join("\",\"")
            ));
            steps.push(format!(
                r#"{{"id":"s{}","op":"boolean","kind":"{kind}","target":"s{n}","tool":"t{n}"}}"#,
                n + 1
            ));
        };
        let drill = r#""op":"cylinder","radius":"2","height":"5""#;
        cut("subtract", drill, ["5", "5", "2"]);
        cut("subtract", drill, ["12", "5", "2"]);
        if post {
            let wide = r#""op":"cylinder","radius":"4","height":"5""#;
            cut("subtract", wide, ["22", "5", "2"]);
            let square = r#""op":"block","size":["2","2","4"]"#;
            cut("union", square, ["21", "4", "2"]);
        }
        let last = steps.len() / 2;
        let text = format!(
            r#"{{"format":"catallax-recipe/3","name":"part","steps":[{}],"result":"s{last}"}}"#,
            steps.join(",")
        );
        let built = evaluate(&Recipe::parse(&text).unwrap(), &mut Decider::default()).unwrap();
        skin_body(&built.model, built.result).unwrap()
    }

    fn found(skin: &Skin) -> Recognised {
        read(skin, &Decider::default()).unwrap().0
    }

    /// The boundary without one face, as where that could not be read.
    fn without(skin: &Skin, face: FaceId) -> Skin {
        let mut skin = skin.clone();
        skin.faces.retain(|kept| kept.face != face);
        skin.unread.push(face);
        skin
    }

    #[test]
    fn an_end_nobody_could_read_is_not_said_to_be_open() {
        let whole = skin(false);
        let told = found(&whole);
        assert_eq!((told.holes.len(), told.hole_patterns.len()), (2, 1));

        // Without its floor it is still a hole, and nobody knows how it ends.
        let floor = found(&without(&whole, told.holes[0].bottoms[0]));
        assert_eq!(floor.holes.len(), 2, "{floor:?}");
        assert_eq!(floor.holes[0].through, None);
        assert!(floor.holes[0].bottoms.is_empty());
        assert_eq!(floor.holes[1].through, Some(false));
        assert!(floor.hole_patterns.is_empty());

        // Without the face both come out on, neither has a way in.
        let mouth = found(&without(&whole, told.holes[0].opens_onto[0]));
        assert!(mouth.holes.is_empty(), "{mouth:?}");
        assert_eq!(mouth.unread.len(), 1);
    }

    #[test]
    fn a_rim_a_hair_off_keeps_the_depth_and_the_pattern() {
        for off in [1e-7, 1e-5, 5e-4] {
            let mut skin = skin(false);
            let floor = found(&skin).holes[0].bottoms[0];
            let place = skin.faces.iter().position(|face| face.face == floor);
            let edge = skin.faces[place.unwrap()].uses[0].edge;
            // Tilted, so that the rim is no longer square to the axis.
            for point in &mut skin.edges[edge] {
                point[2] += off * point[0].sin();
            }
            let told = found(&skin);
            let depth = told.holes[0].depth.expect("a depth");
            assert!((depth - 4.0).abs() <= 2.0 * off + 1e-9, "{off}: {depth}");
            assert_eq!(told.hole_patterns.len(), 1, "{off}");
        }
    }

    #[test]
    fn a_face_whose_normals_were_not_sought_is_asked_for() {
        let mut skin = skin(true);
        assert_eq!(found(&skin).holes.len(), 2);
        // The post's sides, as a tolerant body leaves them at first.
        let sides: Vec<usize> = (0..skin.faces.len())
            .filter(|face| {
                let border = skin.faces[*face].uses.iter();
                let mut points = border.flat_map(|usage| &skin.edges[usage.edge]);
                let origin = skin.origin;
                points.all(|p| (20.9..23.1).contains(&(p[0] + origin[0])))
                    && skin.faces[*face].uses[0].normals[0][2].abs() < 0.5
            })
            .collect();
        assert_eq!(sides.len(), 4);
        for side in &sides {
            skin.faces[*side].sought = false;
            for usage in &mut skin.faces[*side].uses {
                usage.normals.fill([0.0; 3]);
            }
        }
        let (_, needed) = read(&skin, &Decider::default()).unwrap();
        assert_eq!(needed.into_iter().collect::<Vec<_>>(), sides);
    }

    /// Rings cut into a disc, one inside the other: each wall is looked at
    /// once, not every face inside it.
    #[test]
    fn many_rings_do_not_look_at_each_other() {
        let looked = |rings: usize| {
            let mut skin = skin(true);
            let first = skin.edges.len();
            let circle = |radius: f64, z: f64| -> Vec<Xyz> {
                let turn = |i: u32| f64::from(i) * TAU / 64.0;
                (0..=64)
                    .map(|i| [radius * turn(i).cos(), radius * turn(i).sin(), z])
                    .collect()
            };
            let face = skin.faces[0].face;
            skin.faces.clear();
            let radial = |points: &[Xyz], way: f64| -> Vec<Xyz> {
                points
                    .iter()
                    .map(|p| scale(unit([p[0], p[1], 0.0]), way))
                    .collect()
            };
            let add_face = |skin: &mut Skin, wall, uses| {
                skin.faces.push(SkinFace {
                    face,
                    wall,
                    shell: 0,
                    sought: true,
                    uses,
                });
            };
            for ring in 0..rings {
                let inner = 10.0 + 3.0 * ring as f64;
                let base = first + 4 * ring;
                for (radius, z) in [
                    (inner, 0.0),
                    (inner, 1.0),
                    (inner + 1.0, 0.0),
                    (inner + 1.0, 1.0),
                ] {
                    skin.edges.push(circle(radius, z));
                }
                let usage = |edge: usize, forward, normals| SkinUse {
                    edge,
                    forward,
                    normals,
                };
                let up = vec![[0.0, 0.0, 1.0]; 65];
                let wall = |radius| {
                    Some(Wall {
                        point: [0.0; 3],
                        axis: [0.0, 0.0, 1.0],
                        radius,
                        slope: 0.0,
                    })
                };
                for (side, radius, way) in [(0, inner, 1.0), (2, inner + 1.0, -1.0)] {
                    let normals = radial(&skin.edges[base + side], way);
                    let uses = vec![
                        usage(base + side, way > 0.0, normals.clone()),
                        usage(base + side + 1, way < 0.0, normals),
                    ];
                    add_face(&mut skin, wall(radius), uses);
                }
                // The floor, and the land on to the next ring.
                let floor = vec![
                    usage(base, false, up.clone()),
                    usage(base + 2, true, up.clone()),
                ];
                add_face(&mut skin, None, floor);
                let mut land = vec![usage(base + 3, false, up.clone())];
                if ring + 1 < rings {
                    land.push(usage(base + 5, true, up));
                }
                add_face(&mut skin, None, land);
            }
            let reader = Reader::new(&skin);
            let rounds = reader.rounds(&Decider::default()).unwrap();
            assert_eq!(rounds.len(), 2 * rings);
            for round in rounds.iter().filter(|round| round.hollow) {
                assert!(reader.is_filled(round));
            }
            let axes = reader.axes.borrow();
            axes.values().map(|(_, lies)| lies.len()).sum::<usize>()
        };
        assert!(looked(100) <= 4 * 100);
    }
}
