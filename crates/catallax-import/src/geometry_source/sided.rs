//! Puts the marks of every solid right before anything reads them.
//!
//! The sense of a face and the flags of its bounds say which side of it is material.
//! Files get them wrong, and each reader would find another way round that. So where the
//! faces lie says it here, once for all readers ([`crate::tolerant::edit::sides`]), and
//! the graph is given the marks that say the same.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{cap_attempt, capped_attempt, current_operation_work};
use catallax_topology::numerical as n;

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
}

/// What was found of the solids of a file.
#[derive(Clone, Default, PartialEq, Eq, Debug)]
pub(super) struct Marks {
    turned: BTreeMap<EntityId, Vec<TurnedFace>>,
    unsure: BTreeMap<EntityId, UnsureSide>,
    /// The solids that were too much work to look at while the file is opened.
    unread: BTreeSet<EntityId>,
    /// Whether that is so of all of them.
    none_read: bool,
}

/// The work that looking at the solids of one file may take: a fortieth of what a request
/// has by default. It is a number and no share of what is left, so that reading a file
/// costs the same whatever the request has. What does not fit is looked at when the body
/// is weighed.
const WORK: u64 = n::DEFAULT_WORK / 40;

/// The source entity that a name such as `#12` gives.
fn number(name: &str) -> Option<EntityId> {
    name.strip_prefix('#')?.parse().ok()
}

/// The last value of a face or a bound, which is its flag.
fn flag(entity: &mut Entity) -> Option<&mut String> {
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

    /// Whether the marks of a solid are still those of its file, because it was too much
    /// work to look at it while the file is opened.
    pub(crate) fn sides_unread(&self, solid: EntityId) -> bool {
        self.source.marks.none_read || self.source.marks.unread.contains(&solid)
    }

    /// The first of the faces that [`Self::unsure_side`] gives.
    pub(crate) fn first_unsure(&self) -> Option<&UnsureSide> {
        self.source.marks.unsure.values().next()
    }

    /// The file with the marks of every solid put right. `false` beside it where a solid
    /// could not be read yet.
    pub(super) fn sided(self, dec: &mut Decider) -> Result<(Self, bool), ImportRefusal> {
        let start = current_operation_work().used;
        // The list of the solids is looked for together with the first of them. Where that
        // one is too much, as in a file of one large solid, neither is paid for.
        let first = capped_attempt(|| {
            cap_attempt(WORK);
            Ok(self
                .native_inventory(dec)
                .map(|(scale, mut declarations, _)| {
                    declarations.retain(|model| model.kind == ModelDeclarationKind::Solid);
                    let own = declarations.first();
                    let own = own.map(|solid| self.sides_of(solid.entity, &scale, dec));
                    (scale, declarations, own)
                }))
        });
        let (scale, declarations, mut first) = match first {
            Ok(Ok(first)) => first,
            Ok(Err(ImportRefusal::ResourceLimit)) => return Err(ImportRefusal::ResourceLimit),
            Ok(Err(_)) => return Ok((self, false)),
            Err(_) => {
                let Self { graph, mut source } = self;
                Arc::make_mut(&mut source).marks.none_read = true;
                return Ok((Self { graph, source }, true));
            }
        };
        let mut marks = Marks {
            turned: self.source.marks.turned.clone(),
            ..Marks::default()
        };
        let mut turns = BTreeMap::<EntityId, bool>::new();
        for solid in declarations {
            let id = solid.entity;
            // One that is too much stops the looking, so that it is paid for once.
            let spent = current_operation_work().used.saturating_sub(start);
            let looked = marks.unread.is_empty().then(|| {
                first.take().map_or_else(
                    || {
                        capped_attempt(|| {
                            cap_attempt(WORK.saturating_sub(spent));
                            Ok(self.sides_of(id, &scale, dec))
                        })
                    },
                    Ok,
                )
            });
            let Some(Ok(found)) = looked else {
                marks.unread.insert(id);
                continue;
            };
            let Some((body, sides)) = found.map_err(|_| ImportRefusal::ResourceLimit)? else {
                continue;
            };
            let faces = body.shells().iter().flat_map(|shell| &shell.faces);
            if let Some((face, reason)) = sides.unsure {
                let face = faces
                    .map(|face| face.name.clone())
                    .nth(face)
                    .unwrap_or_default();
                marks.unsure.insert(id, UnsureSide { face, reason });
                continue;
            }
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

    /// A solid as its file has it, with what its faces say of their marks. `None` where it
    /// cannot be read so, and an error only where the work or the time is spent.
    fn sides_of(
        &self,
        id: EntityId,
        scale: &catallax_numbers::Rational,
        dec: &mut Decider,
    ) -> Result<Option<(tolerant::TolerantBody, edit::sides::Sides)>, tolerant::Error> {
        let read = (|| {
            let definition = self
                .body_definition(id, true, scale, true, dec)
                .map_err(|failure| failure.error)?;
            let angles = self.retained_body(id, scale).angles()?;
            let body = tolerant::TolerantBody::decoded(definition, &Default::default(), dec)?;
            let sides = edit::sides_of(&body, self, scale, &angles, dec)?;
            Ok(sides.map(|sides| (body, sides)))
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
