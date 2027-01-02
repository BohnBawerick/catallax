//! Puts the marks of every solid right before anything reads them.
//!
//! A solid is what closes, whatever its file declares it to be: the reader takes a surface
//! model whose faces close for a solid too. A sheet has no side to be wrong about.
//!
//! The sense of a face and the flags of its bounds say which side of it is material.
//! Files get them wrong, and each reader would find another way round that. So where the
//! faces lie says it here, once for all readers ([`crate::tolerant::edit::sides`]), and
//! the graph is given the marks that say the same.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{
    OperationAllowance, Rational, cap_attempt, capped_attempt, current_operation_work,
    uncharged_memo,
};
use catallax_topology::numerical as n;

use super::placed::{Holders, reaches_far, way_home};
use super::*;
use crate::tolerant::{self, edit};

/// A face whose marks in the file were wrong.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct TurnedFace {
    /// The face, by its source entity name.
    pub face: String,
    /// Whether its normal was the other way.
    pub normal: bool,
    /// The bounds that went round it the other way, by their place in the face.
    pub bounds: Vec<usize>,
}

/// A solid of which it is not sure what is material.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct UnsureSide {
    /// A face that nothing sure can be said of, by its source entity name.
    pub face: String,
    /// Why.
    pub reason: String,
    /// Whether only the marks leave it open: the faces do bound a solid, and could bound
    /// another one. Whatever is found wrong with the solid as it is marked comes of the
    /// marks then. Else no choice of sides makes a solid of the faces.
    pub only_marks: bool,
    /// What a person can do about it.
    pub advice: String,
}

/// What can be done where only the marks of a file leave a side open.
const MARKS_ADVICE: &str =
    "Only the file could say which solid is meant. Export it again from the program that made it";

impl UnsureSide {
    /// What is the matter with the body and what can be done, for a person.
    pub(crate) fn told(&self) -> String {
        format!("face {}: {}. {}", self.face, self.reason, self.advice)
    }

    /// The same of the face of a body that it was found of.
    pub(crate) fn of(body: &tolerant::draft::Draft, own: edit::sides::Unsure) -> Self {
        Self::named(face_name(body, own.face), own)
    }

    /// The same of a face with this name.
    pub(crate) fn named(face: String, own: edit::sides::Unsure) -> Self {
        Self {
            face,
            advice: match (own.only_marks, own.thin) {
                (true, _) => MARKS_ADVICE,
                (_, true) => {
                    "It encloses nothing. Leave the body out, or draw it again with a thickness"
                }
                _ => {
                    "No choice of sides makes a solid of its faces, so it is shown as surfaces. \
                     Mend it in the program that made it, or export it from there again"
                }
            }
            .into(),
            reason: own.why,
            only_marks: own.only_marks,
        }
    }

    /// Why there is no exact form of the solid.
    pub(crate) fn refusal(&self) -> ImportRefusal {
        ImportRefusal::NotSolid {
            detail: self.told(),
            refusal: None,
        }
    }
}

/// The source entity name of a face of a body, by its place among all of them.
pub(crate) fn face_name(body: &tolerant::draft::Draft, place: usize) -> String {
    let mut faces = body.shells.iter().flat_map(|shell| &shell.faces);
    faces
        .nth(place)
        .map_or_else(String::new, |face| face.name.clone())
}

/// What was found of the solids of a file.
#[derive(Clone, Default, PartialEq, Eq, Debug)]
pub(super) struct Marks {
    turned: BTreeMap<EntityId, Vec<TurnedFace>>,
    unsure: BTreeMap<EntityId, UnsureSide>,
    /// The solids that were too much work to look at while the file is opened.
    unread: BTreeSet<EntityId>,
    /// The bodies whose edges do not close as the file writes them. What the reader sews
    /// of one may be a solid, and only then can it be told where its material is.
    open: BTreeSet<EntityId>,
    /// The solids of which this is so only with their lines between their own corners.
    straight: BTreeSet<EntityId>,
    /// Whether all of them were too much work.
    none_read: bool,
}

impl Marks {
    /// Those of a file that nothing has looked at.
    pub(super) fn unread() -> Self {
        Self {
            none_read: true,
            ..Self::default()
        }
    }

    /// What was found, said of every body that an assembly makes of the ones it was found
    /// of. Each map gives what one motion makes of each entity it takes.
    pub(super) fn carried<'a>(
        &self,
        motions: impl Iterator<Item = &'a BTreeMap<EntityId, EntityId>>,
    ) -> Self {
        let mut all = self.clone();
        for becomes in motions {
            let of = |solid: &EntityId| becomes.get(solid).copied();
            let face = |name: &str| {
                let own = number(name).and_then(|id| of(&id));
                own.map_or_else(|| name.to_owned(), |id| format!("#{id}"))
            };
            for (solid, faces) in &self.turned {
                if let Some(to) = of(solid) {
                    let faces = faces.iter().map(|turned| TurnedFace {
                        face: face(&turned.face),
                        ..turned.clone()
                    });
                    all.turned.insert(to, faces.collect());
                }
            }
            for (solid, side) in &self.unsure {
                if let Some(to) = of(solid) {
                    let face = face(&side.face);
                    let side = side.clone();
                    all.unsure.insert(to, UnsureSide { face, ..side });
                }
            }
            all.unread.extend(self.unread.iter().filter_map(of));
            all.open.extend(self.open.iter().filter_map(of));
            all.straight.extend(self.straight.iter().filter_map(of));
        }
        all
    }
}

/// A body with what its faces say of their marks, where they can say anything.
type Looked = (tolerant::draft::Draft, Option<edit::sides::Sides>);

/// The work that looking at the solids of a file of no great size may take: a fortieth of
/// what a request has by default. It hangs on the file and never on what is left, so that
/// reading a file costs the same whatever the request has. What does not fit is looked at
/// when the body is weighed or edited.
pub(crate) const WORK: u64 = n::DEFAULT_WORK / 40;
/// What a file of many faces may take for each of them, and for all of them.
const FACE_WORK: u64 = 2_000;
const MOST_WORK: u64 = n::DEFAULT_WORK / 12;
/// What a face of a large body takes: a body that would run out is not begun.
const FACE_TAKES: u64 = 500;
/// A face has at least so many entities with its edges, so that a file of few entities needs
/// no counting.
const FACE_ENTITIES: u64 = 20;

/// The source entity that a name such as `#12` gives.
fn number(name: &str) -> Option<EntityId> {
    name.strip_prefix('#')?.parse().ok()
}

/// The last value of a face or a bound, which is its flag.
fn flag(entity: &mut Entity) -> Option<&mut crate::part21::Name> {
    entity
        .parts
        .iter_mut()
        .find_map(|(_, values)| match values.last_mut() {
            Some(Param::Enum(value)) if value == "T" || value == "F" => Some(value),
            _ => None,
        })
}

impl ParsedStep {
    /// The faces of a solid whose marks the file has wrong.
    pub fn turned_faces(&self, solid: EntityId) -> &[TurnedFace] {
        self.source
            .marks
            .turned
            .get(&solid)
            .map_or(&[], Vec::as_slice)
    }

    /// A face of any solid whose marks the file has wrong.
    pub(crate) fn first_turned(&self) -> Option<&str> {
        let mut all = self.source.marks.turned.values().flatten();
        all.next().map(|turned| turned.face.as_str())
    }

    /// The face of a solid whose material side nothing tells for sure, if it has one.
    pub fn unsure_side(&self, solid: EntityId) -> Option<&UnsureSide> {
        self.source.marks.unsure.get(&solid)
    }

    /// Whether nothing has told yet if the marks of a solid are right: it was too much work
    /// to look at while the file is opened, or its edges close only once it is sewn.
    /// Whoever proves or weighs it looks at the body it takes.
    pub(crate) fn sides_unread(&self, solid: EntityId) -> bool {
        self.too_much(solid) || self.source.marks.open.contains(&solid)
    }

    /// Whether the edges of a body close only once it is sewn, so that nothing could tell
    /// yet how its faces lie.
    pub(crate) fn closes_once_sewn(&self, solid: EntityId) -> bool {
        self.source.marks.open.contains(&solid)
    }

    /// Whether the lines of a solid cross where their corners do not, so that it is a
    /// solid only with each drawn from corner to corner.
    pub(crate) fn lines_cross(&self, solid: EntityId) -> bool {
        self.source.marks.straight.contains(&solid)
    }

    /// Whether looking at a body takes more than this work, as far as its faces tell.
    fn takes_more(&self, body: EntityId, work: u64) -> bool {
        self.graph.len() as u64 / FACE_ENTITIES * FACE_TAKES > work
            && self.faces_of(body).saturating_mul(FACE_TAKES) > work
    }

    /// How many faces a body has.
    fn faces_of(&self, body: EntityId) -> u64 {
        fn references(value: &crate::part21::Param, out: &mut Vec<EntityId>) {
            match value {
                crate::part21::Param::Ref(id) => out.push(*id),
                value => {
                    for value in value.inner().unwrap_or_default() {
                        references(value, out);
                    }
                }
            }
        }
        let (mut seen, mut left) = (BTreeSet::new(), vec![body]);
        let mut faces = 0;
        while let Some(id) = left.pop() {
            let Some(entity) = self.graph.get(&id).filter(|_| seen.insert(id)) else {
                continue;
            };
            if entity.type_name().ends_with("_FACE") || entity.type_name() == "FACE_SURFACE" {
                faces += 1;
                continue;
            }
            for (_, values) in &entity.parts {
                values.iter().for_each(|value| references(value, &mut left));
            }
        }
        faces
    }

    fn too_much(&self, solid: EntityId) -> bool {
        self.source.marks.none_read || self.source.marks.unread.contains(&solid)
    }

    /// A reading of this file, with each solid told which of its faces is not sure.
    pub(crate) fn noted(&self, mut file: crate::StepFile) -> crate::StepFile {
        for solid in &mut file.solids {
            let side = number(&solid.name).and_then(|id| self.unsure_side(id));
            solid.unsure = side.cloned();
        }
        file
    }

    /// The file with the marks of every solid put right. `false` beside it where a solid
    /// could not be read yet.
    pub(super) fn sided(self, dec: &mut Decider) -> Result<(Self, bool), ImportRefusal> {
        let mut work = WORK;
        if self.graph.len() as u64 / FACE_ENTITIES * FACE_TAKES > WORK {
            let faces = self.graph.values();
            let faces = faces.filter(|entity| entity.type_name() == "ADVANCED_FACE");
            work = FACE_WORK.saturating_mul(faces.count() as u64);
        }
        if work <= WORK {
            return self.look(None, WORK, dec);
        }
        // Beside the request that opens the file, as a proof is. A step on a large part
        // needs all that the request has, and the part may have no wrong mark at all.
        uncharged_memo(|| {
            OperationAllowance::aside(n::DEFAULT_WORK)
                .run(|| self.look(None, work.min(MOST_WORK), dec))
                .0
        })
    }

    /// The file with the marks of one body, or of every body, put right whatever work it
    /// takes. For a reader that gives a body out as it is marked: what was too much to
    /// look at beside all else would go out unseen. Of the other bodies nothing is said.
    pub(crate) fn settled(
        self,
        only: Option<EntityId>,
        dec: &mut Decider,
    ) -> Result<Self, ImportRefusal> {
        let unread = |source: &Self| {
            let marks = &source.source.marks;
            only.map_or(marks.none_read || !marks.unread.is_empty(), |id| {
                source.too_much(id)
            })
        };
        if !unread(&self) {
            return Ok(self);
        }
        let (looked, _) = self.look(only, u64::MAX, dec)?;
        if unread(&looked) {
            return Err(ImportRefusal::ResourceLimit);
        }
        Ok(looked)
    }

    /// [`Self::sided`] for one solid or all of them, within some work.
    fn look(
        self,
        only: Option<EntityId>,
        work: u64,
        dec: &mut Decider,
    ) -> Result<(Self, bool), ImportRefusal> {
        let start = current_operation_work().used;
        // The list of the solids is looked for together with the first of them. Where that
        // one is too much, as in a file of one large solid, neither is paid for.
        let first = capped_attempt(|| {
            cap_attempt(work);
            Ok(self.native_inventory(dec).map(|(scale, declarations, _)| {
                let unit = scale.to_f64_nearest();
                let far = self
                    .corner_box(None)
                    .filter(|ends| reaches_far(*ends, unit));
                let far = far.map(|_| self.holders());
                // The declared solids come first, so a sheet takes nothing from them.
                let bodies = declarations
                    .into_iter()
                    .filter(|model| model.kind != ModelDeclarationKind::Geometry)
                    .map(|model| (model.entity, model.kind == ModelDeclarationKind::Solid));
                let (asked, others): (Vec<_>, Vec<_>) =
                    bodies.partition(|(id, _)| only.is_none_or(|own| own == *id));
                // One that is too large to be looked at is not begun.
                let own = asked.first();
                let own = own.filter(|(id, _)| !self.takes_more(*id, work));
                let own = own.map(|body| self.sides_at_home(*body, &scale, far.as_ref(), dec));
                (scale, far, asked, others, own)
            }))
        });
        let (scale, far, asked, others, mut first) = match first {
            Ok(Ok(first)) => first,
            Ok(Err(ImportRefusal::ResourceLimit)) => return Err(ImportRefusal::ResourceLimit),
            // Whoever reads it finds the same and says so.
            Ok(Err(_)) => return Ok((self.with_none_read(false), false)),
            Err(_) => return Ok((self.with_none_read(true), true)),
        };
        let mut marks = Marks {
            turned: self.source.marks.turned.clone(),
            unread: others.into_iter().map(|(id, _)| id).collect(),
            open: self.source.marks.open.clone(),
            straight: self.source.marks.straight.clone(),
            ..Marks::default()
        };
        let mut stopped = false;
        let mut turns = BTreeMap::<EntityId, bool>::new();
        for (id, solid) in asked {
            // One that is too much stops the looking, so that it is paid for once.
            let spent = current_operation_work().used.saturating_sub(start);
            let left = work.saturating_sub(spent);
            if first.is_none() && !stopped && self.takes_more(id, left) {
                marks.unread.insert(id);
                continue;
            }
            let looked = (!stopped).then(|| {
                first.take().map_or_else(
                    || {
                        capped_attempt(|| {
                            cap_attempt(left);
                            Ok(self.sides_at_home((id, solid), &scale, far.as_ref(), dec))
                        })
                    },
                    Ok,
                )
            });
            let Some(Ok(found)) = looked else {
                stopped = true;
                marks.unread.insert(id);
                continue;
            };
            let Some((body, sides)) = found.map_err(|_| ImportRefusal::ResourceLimit)? else {
                continue;
            };
            if !body.closes() {
                marks.open.insert(id);
            }
            let Some(sides) = sides else { continue };
            if let Some(own) = sides.unsure {
                marks.unsure.insert(id, UnsureSide::of(&body, own));
                continue;
            }
            if sides.straight {
                marks.straight.insert(id);
            }
            let faces = body.shells.iter().flat_map(|shell| &shell.faces);
            for (face, turn) in faces.zip(sides.turns) {
                dec.charge_work(1)
                    .map_err(|_| ImportRefusal::ResourceLimit)?;
                // Only the loops that have an edge were read.
                let rows = face.loops.iter().enumerate();
                let rows = rows.filter(|(_, own)| own.vertex.is_none() && !own.edges.is_empty());
                let bounds: Vec<usize> = rows
                    .zip(&turn.loops)
                    .filter_map(|((place, _), turn)| turn.then_some(place))
                    .collect();
                // What the file says of this face is what it says for every solid that
                // has it.
                let mut agrees = true;
                let mut want = |entity: EntityId, turn: bool| {
                    agrees &= *turns.entry(entity).or_insert(turn) == turn;
                };
                let written = self.written_face(&face.name, dec)?;
                if let Some((own, all)) = &written {
                    want(*own, turn.normal);
                    for (place, bound) in all.iter().enumerate() {
                        want(*bound, bounds.contains(&place));
                    }
                }
                if !agrees || written.is_none() && !turn.is_none() {
                    marks.unsure.insert(
                        id,
                        UnsureSide {
                            face: face.name.clone(),
                            reason: "its marks cannot be put right for every body that has it"
                                .into(),
                            only_marks: true,
                            advice: MARKS_ADVICE.into(),
                        },
                    );
                }
                if !turn.is_none() {
                    marks.turned.entry(id).or_default().push(TurnedFace {
                        face: face.name.clone(),
                        normal: turn.normal,
                        bounds,
                    });
                }
            }
        }
        let clean = marks.unsure.is_empty();
        let Self {
            mut graph,
            mut source,
        } = self;
        if turns.values().any(|turn| *turn) {
            let graph = Arc::make_mut(&mut graph);
            for (entity, _) in turns.into_iter().filter(|(_, turn)| *turn) {
                if let Some(value) = graph.get_mut(&entity).and_then(flag) {
                    *value = if value == "T" { "F" } else { "T" }.into();
                }
            }
        }
        Arc::make_mut(&mut source).marks = marks;
        Ok((Self { graph, source }, clean))
    }

    fn with_none_read(self, none_read: bool) -> Self {
        let Self { graph, mut source } = self;
        Arc::make_mut(&mut source).marks.none_read = none_read;
        Self { graph, source }
    }

    /// A body as its file has it, with what its faces say of their marks. `None` where it
    /// cannot be read so, and an error only where the work or the time is spent. Nothing
    /// is said of a surface model that does not close: it may be a sheet.
    /// [`Self::sides_of`] read where the body's numbers hold it: a body that stands far from
    /// the origin, in a file that does, is read on a copy of its own brought home.
    fn sides_at_home(
        &self,
        body: (EntityId, bool),
        scale: &Rational,
        far: Option<&Holders>,
        dec: &mut Decider,
    ) -> Result<Option<Looked>, tolerant::Error> {
        let off = far.and_then(|holders| {
            let ends = self.corner_box(Some(body.0))?;
            Some((way_home(ends, scale)?, holders))
        });
        let Some((off, holders)) = off else {
            return self.sides_of(body, scale, dec);
        };
        let near = self.body_brought(body.0, off, holders, scale, dec)?;
        near.sides_of(body, scale, dec)
    }

    fn sides_of(
        &self,
        (id, solid): (EntityId, bool),
        scale: &catallax_numbers::Rational,
        dec: &mut Decider,
    ) -> Result<Option<Looked>, tolerant::Error> {
        let read = (|| {
            let definition = self.body_definition(id, solid, scale, true, dec)?;
            let body = tolerant::draft::Draft::decoded(definition, &Default::default(), dec)?;
            if !solid && !body.closes() {
                return Ok(Some((body, None)));
            }
            let angles = self.retained_body(id, scale).angles()?;
            let sides = edit::sides_of(&body, self, scale, &angles, dec)?;
            Ok(sides.map(|sides| (body, Some(sides))))
        })();
        match read {
            Err(error) if !tolerant::is_limit(&error) => Ok(None),
            read => read,
        }
    }

    /// The face that carries a surface and its sense, with its bounds, below any
    /// `ORIENTED_FACE`. `None` where the file gives it no sense.
    fn written_face(
        &self,
        name: &str,
        dec: &mut Decider,
    ) -> Result<Option<(EntityId, Vec<EntityId>)>, ImportRefusal> {
        let Some(mut id) = number(name) else {
            return Ok(None);
        };
        // The reader of the body has seen that it does not go round for ever.
        loop {
            match self.topology(id, dec)? {
                Topology::OrientedFace(parent, _) => id = parent,
                Topology::Face {
                    bounds,
                    same_sense: Some(_),
                    ..
                } => return Ok(Some((id, bounds))),
                _ => return Ok(None),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    /// A file of many faces has its marks looked at to the last body, and whoever opens it
    /// has as much left for the next step as with a small file.
    #[test]
    fn a_large_file_is_looked_at_beside_the_allowance_of_the_request() {
        use crate::fixtures::{BoxFixture, boxes_step, r};
        let boxes: Vec<BoxFixture> = (0..300)
            .map(|k| BoxFixture {
                origin: [r(&(5 * k).to_string()), r("0"), r("0")],
                ..BoxFixture::new(["2", "3", "4"])
            })
            .collect();
        let text = boxes_step(&boxes);
        let start = text.rfind("ADVANCED_FACE").unwrap();
        let end = start + text[start..].find(';').unwrap() - 4;
        let other = [".T.", ".F."][usize::from(&text[end..end + 3] == ".T.")];
        let wrong = format!("{}{other}{}", &text[..end], &text[end + 3..]);
        let parsed = ParsedStep::from_graph(crate::part21::parse(wrong.as_bytes()).unwrap());
        let dec = &mut Decider::default();
        let (looked, work) = with_operation_budget(n::DEFAULT_WORK, || parsed.sided(dec).unwrap());
        assert!(looked.1, "nothing is unsure");
        assert_eq!(looked.0.source.marks.turned.len(), 1);
        assert!(looked.0.source.marks.unread.is_empty());
        assert!(work.used <= WORK, "{} work units", work.used);
    }

    /// A body that is too much to look at beside all else that opening does is said to be
    /// unread, and a reader that gives it out has it put right first.
    #[test]
    fn a_body_that_was_too_much_to_look_at_is_put_right_when_it_is_asked_for() {
        let text = include_str!("../../tests/fixtures/sides/plate-with-a-boss.step");
        let start = text.find("ADVANCED_FACE").unwrap();
        let end = start + text[start..].find(';').unwrap() - 4;
        let other = [".T.", ".F."][usize::from(&text[end..end + 3] == ".T.")];
        let wrong = format!("{}{other}{}", &text[..end], &text[end + 3..]);
        let graph = |text: &str| crate::part21::parse(text.as_bytes()).unwrap();
        let right = graph(text);
        with_operation_budget(n::DEFAULT_WORK, || {
            let dec = &mut Decider::default();
            let solids = ParsedStep::from_graph(graph(&wrong));
            let (_, declarations, _) = solids.native_inventory(dec).unwrap();
            let id = declarations[0].entity;
            let (unread, _) = solids.look(None, 10, dec).unwrap();
            assert!(unread.sides_unread(id));
            assert_ne!(unread.source_graph(), &right);
            for only in [None, Some(id)] {
                let settled = unread.clone().settled(only, dec).unwrap();
                assert!(!settled.sides_unread(id));
                assert_eq!(settled.turned_faces(id).len(), 1);
                assert_eq!(settled.source_graph(), &right);
            }
        });
    }
}
