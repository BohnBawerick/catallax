//! A file with every body where its assembly puts it.
//!
//! A STEP file writes a part once, in coordinates of its own, and says apart
//! from it where the part goes: by usages in the product structure, by mapped
//! items and by relationships of representations, one inside another.
//! [`ParsedStep::assembled`] follows all of them from the top and gives the file
//! that says the same with nothing left to place. What reads bodies after it,
//! the exact recogniser, the binary64 reader, the display and the STEP writers
//! alike, has them in place and needs to know of no assembly.
//!
//! - **A part placed once** keeps its entity numbers, and so its names. Only
//!   its points and directions move.
//! - **A part placed again** is written again, under numbers after the file's
//!   last. An entity that two places share is written once for each.
//! - **Units.** Every body is given the length and angle units of the first.
//! - **A mirror or a scale** has no placement in STEP, whose frames are square
//!   and right-handed, so it goes into the numbers: see [`Placing::reshape`].
//!
//! The links that placed something are then taken out, with what hangs on them.
//! A file whose bodies are all in place already is given back as it is.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::Rational;

use super::placed::{
    AXES, CAMERA, DIRECTION, Frames, Motion, OPERATOR, Placing, REPOSITIONED, all_references,
    field, held, is_repositioned, real, references, slot, table, unit, written,
};
use super::*;
use crate::assembly::tree::is_shape;
use crate::assembly::{Place, Tree, lists_items, tree};
use crate::recognize::source_error;

const MAPPED: &str = "MAPPED_ITEM";
const USAGE: &str = "NEXT_ASSEMBLY_USAGE_OCCURRENCE";
const TRANSFORMED: &str = "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION";
const RELATED: &str = "SHAPE_REPRESENTATION_RELATIONSHIP";
/// More placed products and shapes than this, or a deeper nest, is not an
/// assembly to open.
const MOST: usize = 1_000_000;
const DEEPEST: usize = 256;

/// The length and angle units of the representations.
struct Units {
    /// Millimetres and radians to one unit, by context.
    contexts: BTreeMap<EntityId, (Option<Rational>, Rational)>,
    /// The context every body is given.
    target: Option<EntityId>,
    length: Rational,
    angle: Rational,
}

impl Units {
    /// Whether all bodies' contexts are written with the same units, which costs
    /// nothing to see in most files.
    fn agree(source: &ParsedStep, contexts: &BTreeSet<EntityId>) -> bool {
        fn write(graph: &Graph, values: &[Param], depth: usize, out: &mut String) {
            for value in values {
                match value {
                    Param::Ref(id) => {
                        let parts = graph.get(id).filter(|_| depth < 8).map(|e| &e.parts);
                        for (kind, values) in parts.into_iter().flatten() {
                            out.push_str(kind);
                            write(graph, values, depth + 1, out);
                        }
                    }
                    Param::List(values) => write(graph, values, depth, out),
                    Param::Typed(typed) => write(graph, &typed.1, depth, out),
                    Param::Number(number) => {
                        out.push(' ');
                        out.push_str(&number.text());
                    }
                    Param::Str(text) => {
                        out.push(' ');
                        out.push_str(text);
                    }
                    Param::Enum(name) => {
                        out.push(' ');
                        out.push_str(name);
                    }
                    Param::Unset | Param::Derived => out.push('-'),
                }
            }
        }
        let said = |context: &EntityId| {
            let units = source
                .representation_context(*context)
                .map(|context| context.units)
                .unwrap_or_default();
            let mut said: Vec<String> = units
                .into_iter()
                .filter(|unit| {
                    source.graph.get(unit).is_some_and(|unit| {
                        unit.part("LENGTH_UNIT").is_some()
                            || unit.part("PLANE_ANGLE_UNIT").is_some()
                    })
                })
                .map(|unit| {
                    let mut out = String::new();
                    write(&source.graph, &[Param::Ref(unit)], 0, &mut out);
                    out
                })
                .collect();
            said.sort_unstable();
            said
        };
        let mut said = contexts.iter().map(said);
        let first = said.next();
        said.all(|other| Some(other) == first)
    }

    fn read(
        source: &ParsedStep,
        first: Option<EntityId>,
        dec: &mut Decider,
    ) -> Result<Self, ImportRefusal> {
        let mut units = Self {
            contexts: BTreeMap::new(),
            target: None,
            length: Rational::one(),
            angle: Rational::one(),
        };
        let all: BTreeSet<EntityId> = source
            .graph
            .keys()
            .filter_map(|&id| tree::representation(&source.graph, id))
            .map(|(_, context)| context)
            .collect();
        for context in all {
            let Ok(said) = source.context_units(context, dec) else {
                continue;
            };
            let angle = match said.plane_angle {
                Some(AngleUnit::ScaledRadians(angle)) => angle,
                _ => Rational::one(),
            };
            units.contexts.insert(context, (said.length_mm, angle));
        }
        let found = first
            .filter(|context| matches!(units.contexts.get(context), Some((Some(_), _))))
            .map(|context| (context, units.contexts[&context].clone()));
        if let Some((context, (length, angle))) = found {
            units.target = Some(context);
            units.length = length.unwrap_or_else(Rational::one);
            units.angle = angle;
        } else if let Ok(length) = crate::recognize::source_length_scale(&source.graph, dec) {
            units.length = length;
        }
        Ok(units)
    }

    fn of(&self, source: &ParsedStep, representation: Option<EntityId>) -> (Rational, Rational) {
        let context = representation
            .and_then(|id| tree::representation(&source.graph, id))
            .map(|(_, context)| context);
        match context.and_then(|context| self.contexts.get(&context)) {
            Some((Some(length), angle)) => (length.clone(), angle.clone()),
            _ => (self.length.clone(), self.angle.clone()),
        }
    }
}

/// One item of a representation, where an occurrence of it goes.
struct Placed {
    item: EntityId,
    representation: Option<EntityId>,
    place: Place,
    /// By the assembly, and not for want of anything that does.
    stated: bool,
}

struct Walk<'a> {
    source: &'a ParsedStep,
    tree: &'a Tree,
    units: &'a Units,
    /// Usages by parent definition.
    usages: BTreeMap<EntityId, Vec<usize>>,
    placed: Vec<Placed>,
    /// Where each definition is first placed.
    homes: BTreeMap<EntityId, Place>,
    /// Definitions and representations being placed now.
    open: Vec<EntityId>,
    /// How many were placed so far.
    visits: usize,
    /// Mapped items followed, with the representations they join.
    mapped: BTreeMap<EntityId, [EntityId; 2]>,
}

impl Walk<'_> {
    fn enter(&mut self, id: EntityId) -> Result<(), ImportRefusal> {
        if self.open.contains(&id) {
            return Err(malformed(
                id,
                "this assembly contains itself, so its parts have no place",
            ));
        }
        self.visits += 1;
        if self.open.len() >= DEEPEST || self.visits > MOST {
            return Err(ImportRefusal::ResourceLimit);
        }
        self.open.push(id);
        Ok(())
    }

    fn child(
        &self,
        placement: tree::Placement,
        dec: &mut Decider,
    ) -> Result<Option<Place>, ImportRefusal> {
        let unit = |representation| self.units.of(self.source, Some(representation)).0;
        let place = Place::of_child(self.source, placement, unit, dec);
        dec.check_deadline_if_set().map_err(source_error)?;
        Ok(place)
    }

    /// Refuses a position that could not be read, if anything has it.
    fn read(&self, entity: EntityId, readable: bool, before: usize) -> Result<(), ImportRefusal> {
        if readable || self.placed.len() == before {
            return Ok(());
        }
        Err(malformed(
            entity,
            "the position this assembly gives a part cannot be read",
        ))
    }

    fn definition(
        &mut self,
        id: EntityId,
        place: &Place,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        self.enter(id)?;
        let tree = self.tree;
        self.homes.entry(id).or_insert_with(|| place.clone());
        // What another definition places is not placed here as well.
        let mut seen = tree.idle.get(&id).cloned().unwrap_or_default();
        for &representation in &tree.definitions[&id].representations {
            self.representation(representation, place, &mut seen, dec)?;
        }
        for index in self.usages.get(&id).cloned().unwrap_or_default() {
            let usage = &tree.usages[index];
            let own = match usage.placement {
                Ok(Some(placement)) => self.child(placement, dec)?,
                Ok(None) => Some(Place::identity()),
                Err(_) => None,
            };
            let (readable, before) = (own.is_some(), self.placed.len());
            let place = own.map_or_else(Place::identity, |own| own.then(place));
            self.definition(usage.child, &place, dec)?;
            self.read(usage.entity, readable, before)?;
        }
        self.open.pop();
        Ok(())
    }

    fn representation(
        &mut self,
        id: EntityId,
        place: &Place,
        seen: &mut BTreeSet<EntityId>,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        self.enter(id)?;
        let source = self.source;
        let graph = &source.graph;
        let mut inside = self.tree.inner.get(&id).cloned().unwrap_or_default();
        for item in tree::representation(graph, id).map_or_else(Vec::new, |(items, _)| items) {
            dec.charge_work(1).map_err(source_error)?;
            let Some(entity) = graph.get(&item) else {
                continue;
            };
            if entity.part(MAPPED).is_some() {
                if !self.tree.mapped.contains(&item)
                    && seen.insert(item)
                    && let Some(found) = tree::mapped_item(graph, id, item)
                {
                    inside.push(found);
                }
            } else if entity.part(AXES).is_none() && seen.insert(item) {
                self.placed.push(Placed {
                    item,
                    representation: Some(id),
                    place: place.clone(),
                    stated: true,
                });
            }
        }
        for found in inside {
            let own = self.child(found.placement, dec)?;
            let (readable, before) = (own.is_some(), self.placed.len());
            let place = own.map_or_else(Place::identity, |own| own.then(place));
            if graph[&found.entity].part(MAPPED).is_some() {
                self.mapped
                    .insert(found.entity, [found.parent, found.child]);
            }
            self.group(found.child, &place, dec)?;
            self.read(found.entity, readable, before)?;
        }
        self.open.pop();
        Ok(())
    }

    /// Places a representation of no definition, with those that belong to it.
    fn group(
        &mut self,
        id: EntityId,
        place: &Place,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        let tree = self.tree;
        let mut seen = BTreeSet::new();
        for &member in tree.groups.get(&id).into_iter().flatten() {
            self.representation(member, place, &mut seen, dec)?;
        }
        Ok(())
    }

    /// Everything the file places, products first.
    fn all(&mut self, dec: &mut Decider) -> Result<(), ImportRefusal> {
        let still = Place::identity();
        let tree = self.tree;
        for id in tree.tops() {
            self.definition(id, &still, dec)?;
        }
        // Representations that place others and belong to no product. One that
        // shows what a product has does not place it, and two that belong
        // together are one.
        let products: BTreeSet<EntityId> = self.placed.iter().map(|one| one.item).collect();
        let mut listed = BTreeSet::new();
        let mut rooted = BTreeSet::new();
        for &root in &tree.roots {
            if rooted.contains(&root) {
                continue;
            }
            let group = &tree.groups[&root];
            rooted.extend(group.iter().copied());
            let (start, mapped) = (self.placed.len(), self.mapped.clone());
            self.group(root, &still, dec)?;
            let found = self.placed.split_off(start);
            self.placed.extend(found.into_iter().filter(|one| {
                let own = one.representation.is_some_and(|id| group.contains(&id));
                !products.contains(&one.item) && !(own && !listed.insert(one.item))
            }));
            if self.placed.len() == start {
                self.mapped = mapped;
            }
        }
        Ok(())
    }

    /// A body nothing places is where it is written.
    fn rest(&mut self, bodies: &[ModelDeclaration]) {
        let graph = &self.source.graph;
        let still = Place::identity();
        let found: BTreeSet<EntityId> = self.placed.iter().map(|placed| placed.item).collect();
        let mut holders = BTreeMap::new();
        for &id in graph.keys() {
            for item in tree::representation(graph, id).map_or_else(Vec::new, |(items, _)| items) {
                holders.entry(item).or_insert(id);
            }
        }
        for body in bodies.iter().filter(|body| !found.contains(&body.entity)) {
            let holder = holders.get(&body.entity).copied();
            // The curves of a note are no shape.
            let drawn = body.kind == ModelDeclarationKind::Geometry;
            if drawn && !holder.is_some_and(|id| is_shape(&graph[&id])) {
                continue;
            }
            self.placed.push(Placed {
                item: body.entity,
                representation: holder,
                place: still.clone(),
                stated: false,
            });
        }
    }
}

/// The items one motion takes together, and the entity each of theirs becomes.
struct Group {
    motion: Motion,
    items: Vec<(EntityId, Option<EntityId>)>,
    /// What else goes with them, with the representations that hold it.
    followers: Vec<(EntityId, EntityId)>,
    becomes: BTreeMap<EntityId, EntityId>,
    /// Curves on surfaces that give way to their curve in space.
    instead: BTreeMap<EntityId, EntityId>,
}

impl Group {
    fn of(motion: Motion) -> Self {
        Self {
            motion,
            items: Vec::new(),
            followers: Vec::new(),
            becomes: BTreeMap::new(),
            instead: BTreeMap::new(),
        }
    }

    /// All it takes, its shapes first.
    fn all(&self) -> impl Iterator<Item = EntityId> + '_ {
        let shapes = self.items.iter().map(|item| item.0);
        shapes.chain(self.followers.iter().map(|item| item.0))
    }

    fn target(&self, mut id: EntityId) -> EntityId {
        while let Some(&other) = self.instead.get(&id) {
            id = other;
        }
        self.becomes.get(&id).copied().unwrap_or(id)
    }
}

/// The curve in space of a curve on surfaces.
fn curve_in_space(entity: &Entity) -> Option<EntityId> {
    let args = entity.part("SURFACE_CURVE").or_else(|| {
        ["SEAM_CURVE", "INTERSECTION_CURVE", "BOUNDED_SURFACE_CURVE"]
            .iter()
            .find_map(|kind| entity.part(kind))
    })?;
    match args.get(usize::from(entity.parts.len() == 1)) {
        Some(Param::Ref(id)) => Some(*id),
        _ => None,
    }
}

fn unsupported(id: EntityId, entity: &Entity) -> ImportRefusal {
    ImportRefusal::Unsupported {
        entity: format!("#{id}"),
        type_name: entity.type_name().into(),
        refusal: None,
    }
}

impl ParsedStep {
    /// The file with every body where its assembly puts it, in one unit. `shape`
    /// mirrors or scales all of it about the origin after that. `loose` takes the
    /// placing links out where they move nothing too, for a caller that moves the
    /// file next.
    pub(crate) fn assembled(
        &self,
        shape: Option<&Place>,
        loose: bool,
        dec: &mut Decider,
    ) -> Result<Self, ImportRefusal> {
        self.gathered(shape, loose, true, dec)
    }

    /// The file with every part at its own origin, in one unit and each of them once, for
    /// the reader of [`Unplaced::file`].
    pub(crate) fn apart(&self, dec: &mut Decider) -> Result<Self, ImportRefusal> {
        self.gathered(None, false, false, dec)
    }

    fn gathered(
        &self,
        shape: Option<&Place>,
        loose: bool,
        assembled: bool,
        dec: &mut Decider,
    ) -> Result<Self, ImportRefusal> {
        let graph = &*self.graph;
        let places = graph.values().any(|entity| {
            [USAGE, MAPPED, TRANSFORMED]
                .iter()
                .any(|kind| entity.part(kind).is_some())
        });
        let bodies: BTreeSet<EntityId> = graph
            .iter()
            .filter(|(_, entity)| declared(entity).is_some())
            .map(|(&id, _)| id)
            .collect();
        // The contexts each body is in.
        let mut contexts = BTreeMap::<EntityId, BTreeSet<EntityId>>::new();
        for &id in graph.keys() {
            if let Some((items, context)) = tree::representation(graph, id) {
                for item in items.into_iter().filter(|item| bodies.contains(item)) {
                    contexts.entry(item).or_default().insert(context);
                }
            }
        }
        if !places && shape.is_none() {
            let all: BTreeSet<EntityId> = contexts.values().flatten().copied().collect();
            if all.len() < 2 || Units::agree(self, &all) {
                return Ok(self.clone());
            }
        }
        dec.charge_work(graph.len() as u64).map_err(source_error)?;
        let mut declarations = self.model_declarations(dec)?;
        declarations.sort_by_key(|body| body.kind != ModelDeclarationKind::Solid);
        let first = declarations
            .iter()
            .find_map(|body| contexts.get(&body.entity)?.first().copied());
        let units = Units::read(self, first, dec)?;
        for said in contexts.values() {
            let mut said = said.iter().filter_map(|id| units.contexts.get(id));
            let Some((length, angle)) = said.next() else {
                continue;
            };
            for (other_length, other_angle) in said {
                if other_length != length {
                    return Err(ImportRefusal::UnknownUnit {
                        found: "conflicting length units".into(),
                    });
                }
                if other_angle != angle {
                    // Every reader refuses a body whose angles read two ways.
                    return Ok(self.clone());
                }
            }
        }

        let tree = Tree::read(self, dec);
        let mut walk = Walk {
            source: self,
            tree: &tree,
            units: &units,
            usages: BTreeMap::new(),
            placed: Vec::new(),
            homes: BTreeMap::new(),
            open: Vec::new(),
            visits: 0,
            mapped: BTreeMap::new(),
        };
        for (index, usage) in tree.usages.iter().enumerate() {
            walk.usages.entry(usage.parent).or_default().push(index);
        }
        if assembled {
            walk.all(dec)?;
        }
        walk.rest(&declarations);
        let (mut placed, mapped, mut homes) = (walk.placed, walk.mapped, walk.homes);
        // A definition is where its first item is, which another may place.
        let mut firsts = BTreeMap::new();
        for one in &placed {
            firsts.entry(one.item).or_insert(&one.place);
            if let Some(id) = one.representation.filter(|_| one.stated) {
                homes.entry(id).or_insert_with(|| one.place.clone());
            }
        }
        for (&id, idle) in &tree.idle {
            if let Some(place) = idle.iter().find_map(|item| firsts.get(item)) {
                homes.insert(id, (*place).clone());
            }
        }
        let shapes = firsts.into_keys().collect();
        let followers = self.followers(&tree, &homes, &shapes, dec)?;
        for one in placed.iter_mut().filter(|one| !one.stated) {
            let followed = one.representation.and_then(|id| followers.places.get(&id));
            if let Some(place) = followed {
                one.place = place.clone();
            }
        }

        // What moves the same way moves together. An item met again is another
        // body, also where it goes the same way.
        let mut times = BTreeMap::<EntityId, usize>::new();
        let mut keys = BTreeMap::<(Motion, usize), usize>::new();
        let mut groups = Vec::<Group>::new();
        for one in placed {
            let place = match shape {
                Some(shape) => one.place.then(shape),
                None => one.place,
            };
            let (length, angle) = units.of(self, one.representation);
            let motion = Motion {
                rows: place.rows,
                shift: place.shift.map(|c| &c / &units.length),
                scale: &(&place.scale * &length) / &units.length,
                angle: &angle / &units.angle,
            };
            let time = times.entry(one.item).or_default();
            let index = *keys.entry((motion.clone(), *time)).or_insert_with(|| {
                groups.push(Group::of(motion));
                groups.len() - 1
            });
            *time += 1;
            groups[index].items.push((one.item, one.representation));
        }
        // These keep the units of their own contexts.
        for one in followers.items {
            let place = match shape {
                Some(shape) => one.place.then(shape),
                None => one.place,
            };
            let length = match units.contexts.get(&one.context) {
                Some((Some(length), _)) => length,
                _ => &units.length,
            };
            let motion = Motion {
                rows: place.rows,
                shift: place.shift.map(|c| &c / length),
                scale: place.scale,
                angle: Rational::one(),
            };
            let index = *keys.entry((motion.clone(), 0)).or_insert_with(|| {
                groups.push(Group::of(motion));
                groups.len() - 1
            });
            groups[index].followers.push((one.item, one.representation));
        }
        let still = groups.iter().all(|group| group.motion.is_identity());
        if still && times.values().all(|&times| times == 1) && !(loose && places) {
            return Ok(Self {
                graph: Arc::clone(&self.graph),
                source: Arc::new(SourceIdentity {
                    assembly: places,
                    ..(*self.source).clone()
                }),
            });
        }

        let rescaled = groups.iter().any(|g| g.motion.scale != Rational::one());
        let mut placing = Placing::of(self);
        let items = groups.iter().flat_map(Group::all).collect();
        let frames = Frames::under(self, items, dec).map_err(source_error)?;
        placing
            .keep_own_frames(&frames, dec)
            .map_err(source_error)?;
        placing.write_groups(&mut groups, dec)?;
        for group in &groups {
            if group.motion.is_identity() {
                continue;
            }
            for (&from, &to) in &group.becomes {
                dec.charge_work(1).map_err(source_error)?;
                placing
                    .put([from, to], &group.motion, &frames, dec)
                    .map_err(source_error)?;
                if !group.motion.is_rigid() {
                    placing.reshape([from, to], &group.motion, dec)?;
                }
            }
        }
        placing.list_copies(&groups);
        for group in &groups {
            for &(item, representation) in &group.followers {
                let to = group.target(item);
                if let Some(Param::List(items)) = placing
                    .graph
                    .get_mut(&representation)
                    .filter(|_| to != item)
                    .and_then(|entity| representation_field(entity, 1))
                {
                    references(items, &mut |id| {
                        if *id == item {
                            *id = to;
                        }
                    });
                }
            }
        }
        placing.settle(&times, &tree, units.target);
        placing.unlink(&tree, &mapped);
        dec.check_deadline_if_set().map_err(source_error)?;
        let written_tolerance = self.source.written_tolerance.clone();
        let occurrences = |group: &Group| -> Vec<_> {
            let items = group.items.iter();
            items.map(|item| (group.target(item.0), item.0)).collect()
        };
        let unplaced = (assembled && places && shape.is_none()).then(|| {
            Arc::new(Unplaced {
                file: self.clone(),
                bodies: groups.iter().flat_map(occurrences).collect(),
            })
        });
        Ok(Self {
            graph: Arc::new(placing.graph),
            source: Arc::new(SourceIdentity {
                // A tolerance of the numbers as they were.
                written_tolerance: written_tolerance.filter(|_| !rescaled),
                assembly: places || self.source.assembly,
                unplaced,
                marks: self
                    .source
                    .marks
                    .carried(groups.iter().map(|group| &group.becomes)),
                // That is of the bodies where they were.
                laid: crate::tolerant::LaidBodies::default(),
                ..(*self.source).clone()
            }),
        })
    }
}

impl Placing<'_> {
    /// Writes each group's entities. The first group to reach an entity has it
    /// under its own number, and every other group has a copy.
    fn write_groups(
        &mut self,
        groups: &mut [Group],
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        let mut owners = BTreeSet::new();
        for group in &mut *groups {
            let flattens = !group.motion.is_rigid();
            let mut pending: Vec<EntityId> = group.all().collect();
            while let Some(id) = pending.pop() {
                let Entry::Vacant(becomes) = group.becomes.entry(id) else {
                    continue;
                };
                let Some(entity) = self.graph.get(&id) else {
                    continue;
                };
                if flattens {
                    if group.instead.contains_key(&id) {
                        continue;
                    }
                    if let Some(curve) = curve_in_space(entity) {
                        group.instead.insert(id, curve);
                        pending.push(curve);
                        continue;
                    }
                    let own = |(kind, _): &(Name, Vec<Param>)| {
                        kind == "PCURVE" || kind.ends_with("_REPLICA")
                    };
                    let angles = group.motion.angle != Rational::one();
                    if entity
                        .parts
                        .iter()
                        .any(|part| own(part) && (angles || part.0 == "PCURVE"))
                    {
                        return Err(unsupported(id, entity));
                    }
                }
                dec.charge_work(1).map_err(source_error)?;
                becomes.insert(if owners.insert(id) {
                    id
                } else {
                    self.next += 1;
                    self.next
                });
                pending.extend(held(entity, false).in_space);
            }
        }
        let mut rewritten = Vec::new();
        for group in &*groups {
            for (from, &to) in &group.becomes {
                let mut entity = self.graph[from].clone();
                for (_, values) in &mut entity.parts {
                    references(values, &mut |id| *id = group.target(*id));
                }
                rewritten.push((to, entity));
            }
        }
        self.graph.extend(rewritten);
        Ok(())
    }

    /// Puts a mirror, a scale and a change of angle unit into the numbers of an
    /// entity whose points and directions have moved.
    ///
    /// A frame in STEP is right-handed, so the mirror image of one is another
    /// frame with one axis turned round, and a carrier on it runs the other way
    /// in one parameter:
    ///
    /// - A conic keeps its parameter and its x axis, and its axis turns round.
    /// - A plane, a cylinder, a cone, a ball, a ring and a turned surface keep
    ///   both axes. The normal of the image is the image of the normal.
    /// - A spline, a swept surface and a replica keep both parameters. The normal
    ///   turns round, so a face on one has the other sense.
    ///
    /// Every boundary runs the other way about its face. Curves in a surface's
    /// parameters are left out ([`curve_in_space`]); the readers find them.
    fn reshape(
        &mut self,
        [from, to]: [EntityId; 2],
        motion: &Motion,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        // Lengths, by kind, with the fields a simple instance inherits.
        const LENGTHS: [(&str, usize, &[usize]); 14] = [
            ("VECTOR", 1, &[1]),
            ("CIRCLE", 2, &[0]),
            ("ELLIPSE", 2, &[0, 1]),
            ("HYPERBOLA", 2, &[0, 1]),
            ("PARABOLA", 2, &[0]),
            ("CYLINDRICAL_SURFACE", 2, &[0]),
            ("SPHERICAL_SURFACE", 2, &[0]),
            ("CONICAL_SURFACE", 2, &[0]),
            ("TOROIDAL_SURFACE", 2, &[0, 1]),
            ("DEGENERATE_TOROIDAL_SURFACE", 2, &[0, 1]),
            ("OFFSET_SURFACE", 1, &[1]),
            ("OFFSET_CURVE_3D", 1, &[1]),
            ("PLANAR_EXTENT", 1, &[0, 1]),
            ("PLANAR_BOX", 1, &[0, 1]),
        ];
        let mirrored = motion.mirrored();
        let simple = self.graph[&to].parts.len() == 1;
        let has = |placing: &Self, kind: &str| placing.graph[&to].part(kind).is_some();
        for (kind, inherited, fields) in LENGTHS {
            // A complex instance has these numbers in the supertype's part.
            let above = ["DEGENERATE_TOROIDAL_SURFACE", "PLANAR_BOX"].contains(&kind);
            if !has(self, kind) || (!simple && above) {
                continue;
            }
            let at = field(&self.graph[&to], inherited);
            for index in fields {
                self.multiply(to, kind, at + index, &motion.scale)?;
            }
        }
        if has(self, "CONICAL_SURFACE") {
            let at = field(&self.graph[&to], 2) + 1;
            self.multiply(to, "CONICAL_SURFACE", at, &motion.angle)?;
        }
        if has(self, OPERATOR) {
            let (kind, at) = if simple {
                (OPERATOR, self.graph[&to].parts[0].1.len().saturating_sub(2))
            } else {
                ("CARTESIAN_TRANSFORMATION_OPERATOR", 3)
            };
            if let Some(scale) = self.graph.get_mut(&to).and_then(|e| slot(e, kind, at))
                && *scale == Param::Unset
            {
                *scale = real(&Rational::one());
            }
            self.multiply(to, kind, at, &motion.scale)?;
        }
        if self.graph[&to]
            .parts
            .iter()
            .any(|(kind, _)| kind.starts_with(CAMERA))
        {
            self.reshape_camera([from, to], motion, dec)?;
        }
        if is_repositioned(&self.graph[&to]) {
            self.reshape_repositioned([from, to], motion, dec)?;
        }
        match self.source.geometry(from, dec) {
            Ok(Geometry::Curve(Curve::Trimmed(basis, ..))) if motion.angle != Rational::one() => {
                if self.on_a_conic(basis, dec)? {
                    let named = usize::from(simple);
                    for at in [named + 1, named + 2] {
                        self.multiply_trim(to, at, &motion.angle)?;
                    }
                }
            }
            Ok(Geometry::Surface(Surface::RectangularTrim(basis, limits, _))) => {
                self.reshape_limits(to, basis, limits, motion, dec)?;
            }
            Ok(Geometry::Surface(Surface::RectangularComposite(_))) if mirrored => {
                return Err(unsupported(to, &self.graph[&to]));
            }
            _ => {}
        }
        if !mirrored {
            return Ok(());
        }
        if ["CIRCLE", "ELLIPSE", "HYPERBOLA", "PARABOLA"]
            .iter()
            .any(|kind| has(self, kind))
        {
            self.turn_conic([from, to], motion, dec)?;
        }
        if has(self, "OFFSET_CURVE_3D") {
            let at = field(&self.graph[&to], 1) + 1;
            self.multiply(to, "OFFSET_CURVE_3D", at, &Rational::from_i64(-1))?;
        }
        if let Ok(Geometry::Surface(Surface::Offset(basis, ..))) = self.source.geometry(from, dec)
            && self.turns_over(basis, dec)?
        {
            let at = field(&self.graph[&to], 1) + 1;
            self.multiply(to, "OFFSET_SURFACE", at, &Rational::from_i64(-1))?;
        }
        match self.source.topology(from, dec) {
            Ok(Topology::FaceBound { .. }) => {
                let kind = if simple {
                    self.graph[&to].type_name().to_owned()
                } else {
                    "FACE_BOUND".into()
                };
                self.negate(to, &kind, if simple { 2 } else { 1 });
            }
            Ok(Topology::Face {
                surface: Some(surface),
                ..
            }) if self.turns_over(surface, dec)? => {
                let kind = if simple {
                    self.graph[&to].type_name().to_owned()
                } else {
                    "FACE_SURFACE".into()
                };
                self.negate(to, &kind, if simple { 3 } else { 1 });
            }
            _ => {}
        }
        Ok(())
    }

    fn multiply(
        &mut self,
        id: EntityId,
        kind: &str,
        index: usize,
        by: &Rational,
    ) -> Result<(), ImportRefusal> {
        if *by != Rational::one()
            && let Some(value) = self.graph.get_mut(&id).and_then(|e| slot(e, kind, index))
        {
            *value = real(&(&decode::number(value, id)? * by));
        }
        Ok(())
    }

    fn multiply_trim(
        &mut self,
        id: EntityId,
        index: usize,
        by: &Rational,
    ) -> Result<(), ImportRefusal> {
        let trims = self.graph.get_mut(&id);
        if let Some(Param::List(trims)) = trims.and_then(|e| slot(e, "TRIMMED_CURVE", index)) {
            for trim in trims {
                if let Param::Typed(typed) = trim
                    && let [value] = typed.1.as_mut_slice()
                {
                    *value = real(&(&decode::number(value, id)? * by));
                }
            }
        }
        Ok(())
    }

    fn negate(&mut self, id: EntityId, kind: &str, index: usize) {
        if let Some(Param::Enum(value)) = self.graph.get_mut(&id).and_then(|e| slot(e, kind, index))
        {
            *value = if value == "T" { "F" } else { "T" }.into();
        }
    }

    /// Whether a curve's parameter is an angle.
    fn on_a_conic(&self, id: EntityId, dec: &mut Decider) -> Result<bool, ImportRefusal> {
        Ok(match self.source.geometry(id, dec)? {
            Geometry::Curve(Curve::Circle(..) | Curve::Ellipse(..)) => true,
            Geometry::Curve(Curve::Trimmed(basis, ..)) if basis != id => {
                self.on_a_conic(basis, dec)?
            }
            _ => false,
        })
    }

    /// Whether the image of a surface in a mirror has the other normal, as
    /// [`Self::reshape`] writes it.
    fn turns_over(&self, id: EntityId, dec: &mut Decider) -> Result<bool, ImportRefusal> {
        let Geometry::Surface(surface) = self.source.geometry(id, dec)? else {
            return Ok(false);
        };
        Ok(match surface {
            Surface::BSpline(_) | Surface::Extrusion(..) | Surface::Replica(..) => true,
            Surface::Offset(basis, ..)
            | Surface::RectangularTrim(basis, ..)
            | Surface::CurveBounded(basis, ..)
                if basis != id =>
            {
                self.turns_over(basis, dec)?
            }
            _ => false,
        })
    }

    /// The limits of a surface cut to a rectangle of its parameters.
    fn reshape_limits(
        &mut self,
        id: EntityId,
        basis: EntityId,
        limits: [Rational; 4],
        motion: &Motion,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        let one = Rational::one();
        let (length, angle) = (&motion.scale, &motion.angle);
        // What each parameter is multiplied by, and which one a mirror reverses.
        let (by, reversed) = match self.source.geometry(basis, dec)? {
            Geometry::Surface(Surface::Plane(_)) => ([length, length], Some(1)),
            Geometry::Surface(Surface::Cylinder(..) | Surface::Cone(..)) => {
                ([angle, length], Some(0))
            }
            Geometry::Surface(Surface::Sphere(..) | Surface::Torus(..)) => {
                ([angle, angle], Some(0))
            }
            Geometry::Surface(Surface::Revolution(..)) if *angle == one => ([&one, &one], Some(0)),
            Geometry::Surface(Surface::BSpline(_) | Surface::Extrusion(..)) if *angle == one => {
                ([&one, &one], None)
            }
            _ => return Err(unsupported(id, &self.graph[&id])),
        };
        let [u1, u2, v1, v2] = limits;
        let named = usize::from(self.graph[&id].parts.len() == 1);
        for (axis, ends) in [[u1, u2], [v1, v2]].into_iter().enumerate() {
            let mut ends = ends.map(|end| &end * by[axis]);
            if motion.mirrored() && reversed == Some(axis) {
                ends = [-&ends[1], -&ends[0]];
            }
            for (offset, end) in ends.iter().enumerate() {
                let at = named + 1 + 2 * axis + offset;
                let entity = self.graph.get_mut(&id);
                if let Some(value) = entity.and_then(|e| slot(e, "RECTANGULAR_TRIMMED_SURFACE", at))
                {
                    *value = real(end);
                }
            }
        }
        Ok(())
    }

    /// Gives a conic the frame of its image: its own x axis, and its axis
    /// turned round.
    fn turn_conic(
        &mut self,
        [from, to]: [EntityId; 2],
        motion: &Motion,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        let Geometry::Curve(
            Curve::Circle(frame, _)
            | Curve::Ellipse(frame, ..)
            | Curve::Hyperbola(frame, ..)
            | Curve::Parabola(frame, _),
        ) = self.source.geometry(from, dec)?
        else {
            return Ok(());
        };
        let simple = self.graph[&to].parts.len() == 1;
        let kind = if simple {
            self.graph[&to].type_name().to_owned()
        } else {
            "CONIC".into()
        };
        self.turn_frame(
            [frame, to],
            (&kind, usize::from(simple)),
            [-1, 1],
            motion,
            dec,
        )
    }

    /// Gives an entity its own copy of the image of a frame, with its axis and its
    /// reference turned round as `signs` says. The field names the frame where
    /// this graph has it, and `source` is the frame as the file writes it.
    fn turn_frame(
        &mut self,
        [source, to]: [EntityId; 2],
        (kind, at): (&str, usize),
        signs: [i64; 2],
        motion: &Motion,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        let Geometry::Axis2Placement3d(_, z, x) = self.source.geometry(source, dec)? else {
            return Err(unsupported(to, &self.graph[&to]));
        };
        let mut ratios = |id: Option<EntityId>| {
            id.map(|id| self.source.direction_ratios(id, dec))
                .transpose()
                .map_err(|_| malformed(to, "its axes cannot be read"))
        };
        let z = ratios(z)?.unwrap_or_else(|| unit(2));
        let x = crate::recognize::placement_reference(&z, ratios(x)?)
            .ok_or_else(|| malformed(to, "its axes cannot be read"))?;
        let Some(&Param::Ref(moved)) = self.graph[&to].part(kind).and_then(|args| args.get(at))
        else {
            return Err(malformed(to, "its frame cannot be read"));
        };
        let origin = match &self.graph[&moved] {
            entity if entity.parts.len() == 1 => entity.parts[0].1.get(1),
            entity => entity.part("PLACEMENT").and_then(<[Param]>::first),
        };
        let origin = origin
            .cloned()
            .ok_or_else(|| malformed(to, "its frame cannot be read"))?;
        let [axis, reference] = [(z, signs[0]), (x, signs[1])].map(|(v, sign)| {
            let sign = Rational::from_i64(sign);
            self.add(written(DIRECTION, &motion.turned(&v).map(|c| &c * &sign)))
        });
        let frame = self.add(Entity {
            parts: vec![(
                AXES.into(),
                vec![
                    Param::Str("".into()),
                    origin,
                    Param::Ref(axis),
                    Param::Ref(reference),
                ],
            )],
        });
        if let Some(value) = self.graph.get_mut(&to).and_then(|e| slot(e, kind, at)) {
            *value = Param::Ref(frame);
        }
        Ok(())
    }

    /// Gives a camera the view of the image: turned round about the way it looks
    /// where a mirror would put it upside down, and with a view volume, which is
    /// in the camera's own frame, of the new size.
    fn reshape_camera(
        &mut self,
        [from, to]: [EntityId; 2],
        motion: &Motion,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        let field = |entity: &Entity, offset: usize| {
            entity.parts.iter().find_map(|(kind, args)| {
                let first = args.iter().position(|v| tree::as_ref(v).is_some())?;
                let at = first + offset;
                let held = args.get(at).and_then(tree::as_ref)?;
                kind.starts_with(CAMERA).then(|| (kind.clone(), at, held))
            })
        };
        if motion.mirrored()
            && let Some((kind, at, frame)) = field(&self.source.graph[&from], 0)
        {
            self.turn_frame([frame, to], (&kind, at), [1, -1], motion, dec)?;
        }
        if motion.scale != Rational::one()
            && let Some((kind, at, volume)) = field(&self.graph[&to], 1)
        {
            let volume = self.resized(volume, &motion.scale, false, 0)?;
            if let Some(value) = self.graph.get_mut(&to).and_then(|e| slot(e, &kind, at)) {
                *value = Param::Ref(volume);
            }
        }
        Ok(())
    }

    /// Gives tessellated geometry with a frame of its own the image of the frame,
    /// with x turned round in a mirror, and its points the new size and side in it.
    fn reshape_repositioned(
        &mut self,
        [from, to]: [EntityId; 2],
        motion: &Motion,
        dec: &mut Decider,
    ) -> Result<(), ImportRefusal> {
        let mirrored = motion.mirrored();
        let frame = self.source.graph[&from]
            .parts
            .iter()
            .find_map(|(kind, args)| {
                let at = args.iter().rposition(|v| tree::as_ref(v).is_some())?;
                let frame = tree::as_ref(&args[at])?;
                kind.starts_with(REPOSITIONED)
                    .then(|| (kind.clone(), at, frame))
            });
        if mirrored && let Some((kind, at, frame)) = frame {
            self.turn_frame([frame, to], (&kind, at), [1, -1], motion, dec)?;
        }
        if !mirrored && motion.scale == Rational::one() {
            return Ok(());
        }
        let mut entity = self.graph[&to].clone();
        for value in entity.parts.iter_mut().flat_map(|(_, args)| args) {
            if let Param::List(items) = value {
                for item in items {
                    if let Param::Ref(id) = item {
                        *id = self.resized(*id, &motion.scale, mirrored, 0)?;
                    }
                }
            }
        }
        self.graph.insert(to, entity);
        Ok(())
    }

    /// A copy of something in a frame of its own with its lengths multiplied, and
    /// with x turned round in a `mirror`.
    fn resized(
        &mut self,
        id: EntityId,
        by: &Rational,
        mirror: bool,
        depth: usize,
    ) -> Result<EntityId, ImportRefusal> {
        let Some(mut entity) = self.graph.get(&id).filter(|_| depth < 8).cloned() else {
            return Err(malformed(id, "this frame's contents cannot be read"));
        };
        let turned = |numbers: &mut [Param], by: &Rational| {
            for (axis, number) in numbers.iter_mut().enumerate() {
                let value = &decode::number(number, id)? * by;
                *number = real(&if mirror && axis == 0 { -&value } else { value });
            }
            Ok::<_, ImportRefusal>(())
        };
        let one = Rational::one();
        if let Some((points, rows)) = table(&mut entity) {
            for row in rows {
                if let Param::List(numbers) = row {
                    turned(numbers, if points { by } else { &one })?;
                }
            }
        }
        let mut inner = BTreeMap::new();
        for used in all_references(&entity) {
            inner.insert(used, self.resized(used, by, mirror, depth + 1)?);
        }
        for (kind, values) in &mut entity.parts {
            references(values, &mut |id| *id = inner[id]);
            let lengths: &[usize] = match kind.as_str() {
                "VIEW_VOLUME" => &[2, 3, 5],
                "PLANAR_EXTENT" | "PLANAR_BOX" => &[0, 1, 2],
                "CARTESIAN_POINT" => {
                    if let Some(Param::List(numbers)) = values.last_mut() {
                        turned(numbers, by)?;
                    }
                    &[]
                }
                _ => &[],
            };
            for &at in lengths {
                if let Some(value @ Param::Number(_)) = values.get_mut(at) {
                    *value = real(&(&decode::number(value, id)? * by));
                }
            }
        }
        Ok(self.add(entity))
    }

    /// Lists copies wherever the file lists what they are copies of: in its
    /// representations, and with its colours and layers.
    fn list_copies(&mut self, groups: &[Group]) {
        let mut copies = BTreeMap::<EntityId, Vec<EntityId>>::new();
        for group in groups {
            for (&from, &to) in &group.becomes {
                if from != to {
                    copies.entry(from).or_default().push(to);
                }
            }
            for &(item, representation) in &group.items {
                let to = group.target(item);
                if let Some(id) = representation.filter(|_| to != item) {
                    self.list(id, to);
                }
            }
        }
        if copies.is_empty() {
            return;
        }
        let styled: Vec<(EntityId, Entity, EntityId)> = self
            .graph
            .iter()
            .filter_map(|(&id, entity)| {
                let args = match entity.part("STYLED_ITEM") {
                    Some(args) => args,
                    None if entity.parts.len() == 1 => entity.part("OVER_RIDING_STYLED_ITEM")?,
                    None => return None,
                };
                match args.get(2) {
                    Some(Param::Ref(item)) => Some((id, entity.clone(), *item)),
                    _ => None,
                }
            })
            .collect();
        for (id, entity, item) in styled {
            for to in copies.get(&item).cloned().unwrap_or_default() {
                let mut entity = entity.clone();
                for (_, values) in &mut entity.parts {
                    references(values, &mut |id| {
                        if *id == item {
                            *id = to;
                        }
                    });
                }
                let copy = self.add(entity);
                copies.entry(id).or_default().push(copy);
            }
        }
        for entity in self.graph.values_mut().filter(|entity| lists_items(entity)) {
            for value in entity.parts.iter_mut().flat_map(|(_, values)| values) {
                if let Param::List(items) = value {
                    let more: Vec<Param> = items
                        .iter()
                        .filter_map(tree::as_ref)
                        .filter_map(|id| copies.get(&id))
                        .flatten()
                        .map(|&id| Param::Ref(id))
                        .collect();
                    items.extend(more);
                }
            }
        }
    }

    /// Adds an item to a representation.
    fn list(&mut self, representation: EntityId, item: EntityId) {
        if let Some(Param::List(items)) = self
            .graph
            .get_mut(&representation)
            .and_then(|entity| representation_field(entity, 1))
        {
            items.push(Param::Ref(item));
        }
    }

    /// Leaves what is placed as the only thing its representations say: they get
    /// the context whose units its numbers now have, and lose the frames that
    /// placed it or were placed. One kept beside a body that moved would say the
    /// body is somewhere else, and OpenCASCADE takes it so. Contexts nothing uses
    /// any more are dropped.
    fn settle(&mut self, items: &BTreeMap<EntityId, usize>, tree: &Tree, target: Option<EntityId>) {
        let source = self.source;
        let graph = &source.graph;
        let is = |item: &EntityId, kind| graph.get(item).is_some_and(|e| e.part(kind).is_some());
        // The frames of a datum target or another feature are no placement.
        let definitions = tree.definitions.values().map(|d| &d.representations);
        let assembled: BTreeSet<EntityId> = definitions
            .chain(tree.groups.values())
            .flatten()
            .copied()
            .collect();
        let mut left = BTreeSet::new();
        let mut empty = Vec::new();
        for (&id, entity) in graph.iter() {
            let Some((held, context)) = tree::representation(graph, id) else {
                continue;
            };
            let places = |item| is(item, AXES) || is(item, MAPPED);
            if !is_shape(entity)
                || !(held.iter().any(|item| items.contains_key(item))
                    || assembled.contains(&id) && held.iter().all(places))
            {
                continue;
            }
            let Some(entity) = self.graph.get_mut(&id) else {
                continue;
            };
            if let Some(Param::List(listed)) = representation_field(entity, 1) {
                listed.retain(|item| !tree::as_ref(item).is_some_and(|item| is(&item, AXES)));
                if listed.is_empty() {
                    empty.push(id);
                }
            }
            if let Some(target) = target.filter(|target| *target != context)
                && let Some(value) = representation_field(entity, 2)
            {
                *value = Param::Ref(target);
                left.insert(context);
            }
        }
        self.fill(empty);
        if left.is_empty() {
            return;
        }
        for entity in self.graph.values() {
            for used in all_references(entity) {
                left.remove(&used);
            }
        }
        self.graph.retain(|id, _| !left.contains(id));
    }

    /// Gives representations left without an item, which each must have, a frame
    /// at the origin.
    fn fill(&mut self, representations: impl IntoIterator<Item = EntityId>) {
        for id in representations {
            let still = std::array::from_fn(|_| Rational::zero());
            let origin = self.add(written("CARTESIAN_POINT", &still));
            let frame = self.add(Entity {
                parts: vec![(
                    AXES.into(),
                    vec![
                        Param::Str("".into()),
                        Param::Ref(origin),
                        Param::Unset,
                        Param::Unset,
                    ],
                )],
            });
            self.list(id, frame);
        }
    }

    /// Takes out what placed something, and what says something of that alone.
    /// Representations that belong together stay related.
    fn unlink(&mut self, tree: &Tree, mapped: &BTreeMap<EntityId, [EntityId; 2]>) {
        let mut dead: BTreeSet<EntityId> = mapped.keys().chain(&tree.mapped).copied().collect();
        dead.extend(tree.usages.iter().map(|usage| usage.entity));
        let mapped_item =
            |id: &&EntityId| self.graph.get(id).is_some_and(|e| e.part(MAPPED).is_some());
        dead.extend(tree.idle.values().flatten().filter(mapped_item));
        for (&id, entity) in &self.graph {
            if entity.part(USAGE).is_some() {
                dead.insert(id);
            }
            if let Some([Param::Ref(relationship), ..]) =
                entity.part("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
            {
                dead.insert(*relationship);
            }
        }
        for (&id, entity) in &mut self.graph {
            if dead.contains(&id) || entity.part(TRANSFORMED).is_none() {
                continue;
            }
            let args = entity
                .part("REPRESENTATION_RELATIONSHIP")
                .unwrap_or(&entity.parts[0].1);
            let args = args.iter().take(4).cloned().collect();
            entity.parts = vec![(RELATED.into(), args)];
        }
        for ends in mapped.values() {
            let text = || Param::Str("".into());
            let mut args = vec![text(), text()];
            args.extend(ends.iter().map(|&id| Param::Ref(id)));
            self.add(Entity {
                parts: vec![(RELATED.into(), args)],
            });
        }

        let mut users = BTreeMap::<EntityId, Vec<EntityId>>::new();
        for (&id, entity) in &self.graph {
            for used in all_references(entity) {
                users.entry(used).or_default().push(id);
            }
        }
        // A product whose shape another one places would show it again.
        for (id, idle) in &tree.idle {
            for &(link, shape, shaped) in &tree.definitions[id].shapes {
                let items = tree::representation(&self.source.graph, shaped);
                let items = items.map_or_else(Vec::new, |(items, _)| items);
                let is_frame = |item| {
                    self.source
                        .graph
                        .get(item)
                        .is_none_or(|e| e.part(AXES).is_some())
                };
                if users.get(&shape).is_some_and(|users| *users == [link])
                    && items
                        .iter()
                        .all(|item| idle.contains(item) || is_frame(item))
                {
                    dead.insert(link);
                }
            }
        }
        let mut pending: Vec<EntityId> = dead.iter().copied().collect();
        let mut emptied = BTreeSet::new();
        while let Some(gone) = pending.pop() {
            for &user in users.get(&gone).into_iter().flatten() {
                if dead.contains(&user) {
                    continue;
                }
                let Some(entity) = self.graph.get_mut(&user) else {
                    continue;
                };
                let holds = tree_representation(entity);
                let (mut direct, mut empty) = (false, false);
                for value in entity.parts.iter_mut().flat_map(|(_, values)| values) {
                    match value {
                        Param::List(items) => {
                            let before = items.len();
                            items.retain(|item| tree::as_ref(item) != Some(gone));
                            empty |= items.is_empty() && before > 0;
                        }
                        value => direct |= tree::as_ref(value) == Some(gone),
                    }
                }
                if direct || empty && !holds {
                    dead.insert(user);
                    pending.push(user);
                } else if empty {
                    emptied.insert(user);
                }
            }
        }
        self.graph.retain(|id, _| !dead.contains(id));
        emptied.retain(|id| !dead.contains(id));
        self.fill(emptied);
    }
}

fn tree_representation(entity: &Entity) -> bool {
    entity
        .parts
        .iter()
        .any(|(kind, _)| kind.ends_with("REPRESENTATION"))
}

/// The items (1) or the context (2) of a representation.
fn representation_field(entity: &mut Entity, index: usize) -> Option<&mut Param> {
    let simple = entity.parts.len() == 1;
    entity
        .parts
        .iter_mut()
        .find(|(kind, _)| simple || kind == "REPRESENTATION")?
        .1
        .get_mut(index)
}
