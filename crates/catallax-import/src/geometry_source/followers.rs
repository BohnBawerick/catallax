//! What a file says of a part in the part's own coordinates, besides its shape.
//!
//! Notes and saved views, the frames of datum targets, construction geometry
//! and the centre a writer checks a part by lie in representations of their own.
//! No assembly places those: ISO 10303-43 relates them to the part's shape, and
//! ISO 10303-41 to its definition, so they are where the part is.
//! [`ParsedStep::followers`] finds the part of each. A part placed several times
//! has them at its first place, whose faces keep the names they refer to.
//!
//! One that the file relates to an assembly's shape is in the assembly's
//! coordinates, and one it relates to parts in different places, or to none,
//! stays as it is written.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::Rational;

use super::placed::{AXES, held, is_placed, is_short};
use super::*;
use crate::assembly::tree::{is_shape, mapped_item, related};
use crate::assembly::{Place, Tree};
use crate::recognize::source_error;

/// An item of a representation that follows a part.
pub(super) struct Follower {
    pub item: EntityId,
    pub representation: EntityId,
    pub context: EntityId,
    pub place: Place,
}

/// The items and the context of any representation, a drawing's too.
fn contents(entity: &Entity) -> Option<(Vec<EntityId>, EntityId)> {
    let args = entity
        .part("REPRESENTATION")
        .or_else(|| match entity.parts.as_slice() {
            [(kind, args)] if kind.contains("REPRESENTATION") || kind == DRAWING => Some(args),
            _ => None,
        })?;
    let [_, Param::List(items), Param::Ref(context), ..] = args else {
        return None;
    };
    let items = items.iter().filter_map(crate::assembly::tree::as_ref);
    Some((items.collect(), *context))
}

const DRAWING: &str = "DRAUGHTING_MODEL";

/// How an item is written.
enum Kind {
    /// Points and directions in space that belong to nothing with a shape.
    Free,
    /// Something of a body, or nothing with a place.
    Bound,
    /// Partly in a plane, which a motion in space does not take.
    Flat,
}

impl ParsedStep {
    /// `homes` is where each definition and each representation of a shape is
    /// first placed, `shapes` all items of shapes.
    pub(super) fn followers(
        &self,
        tree: &Tree,
        homes: &BTreeMap<EntityId, Place>,
        shapes: &BTreeSet<EntityId>,
        dec: &mut Decider,
    ) -> Result<Vec<Follower>, ImportRefusal> {
        let graph = &self.graph;
        let still = Place::identity();
        if homes.values().all(|place| *place == still) {
            return Ok(Vec::new());
        }
        let mut owners = BTreeMap::<EntityId, Vec<EntityId>>::new();
        for (&id, definition) in &tree.definitions {
            for &shaped in &definition.representations {
                owners.entry(shaped).or_default().push(id);
            }
        }
        let mut found = BTreeMap::new();
        let mut near = BTreeMap::<EntityId, Vec<EntityId>>::new();
        for (&id, entity) in graph.iter() {
            dec.charge_work(1).map_err(source_error)?;
            if let Some((items, context)) = contents(entity).filter(|_| !is_shape(entity))
                && self
                    .representation_context(context)
                    .is_ok_and(|c| c.dimension == Some(3))
            {
                found.insert(id, (items, context));
            }
            let relates = entity.parts.iter().any(|(kind, _)| {
                kind.ends_with("REPRESENTATION_RELATIONSHIP")
                    || kind == "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP"
            });
            if relates && let Some((a, b, None)) = related(graph, id) {
                near.entry(a).or_default().push(b);
                near.entry(b).or_default().push(a);
            }
        }
        // What the file says each is about, and what only its items are about.
        let mut about = BTreeMap::<EntityId, BTreeSet<EntityId>>::new();
        let mut items_about = BTreeMap::<EntityId, BTreeSet<EntityId>>::new();
        for entity in graph.values() {
            let property = entity
                .part("SHAPE_DEFINITION_REPRESENTATION")
                .or_else(|| entity.part("PROPERTY_DEFINITION_REPRESENTATION"));
            let associated = entity
                .part("DRAUGHTING_MODEL_ITEM_ASSOCIATION")
                .or_else(|| entity.part("ITEM_IDENTIFIED_REPRESENTATION_USAGE"));
            let (list, what, id) = match (property, associated) {
                (Some([Param::Ref(what), Param::Ref(id), ..]), _) => (&mut about, what, id),
                (_, Some([_, _, Param::Ref(what), Param::Ref(id), ..])) => {
                    (&mut items_about, what, id)
                }
                _ => continue,
            };
            if found.contains_key(id) {
                let definitions = self.definitions_of(*what, dec)?;
                list.entry(*id).or_default().extend(definitions);
            }
        }
        for (&id, (items, _)) in &found {
            for shown in items
                .iter()
                .filter_map(|&item| mapped_item(graph, id, item))
            {
                let unit = |_| Rational::one();
                let place = Place::of_child(self, shown.placement, unit, dec);
                if place.is_some_and(|place| place.is_near(&still)) {
                    let shown = owners.get(&shown.child).into_iter().flatten();
                    items_about.entry(id).or_default().extend(shown);
                }
            }
        }

        let place = |id: EntityId, said: &BTreeMap<EntityId, BTreeSet<EntityId>>| {
            let (mut level, mut seen) = (vec![id], BTreeSet::from([id]));
            while !level.is_empty() {
                let mut places = Vec::<&Place>::new();
                for id in &level {
                    let said = said.get(id).into_iter().flatten();
                    let known = said.chain(owners.get(id).into_iter().flatten());
                    let mut known: Vec<&Place> = known.filter_map(|id| homes.get(id)).collect();
                    if known.is_empty() {
                        known.extend(homes.get(id));
                    }
                    for place in known {
                        if !places.iter().any(|other| other.is_near(place)) {
                            places.push(place);
                        }
                    }
                }
                if let Some(first) = places.first() {
                    return Some((places.len() == 1).then(|| (*first).clone()));
                }
                let next = level.iter().filter_map(|id| near.get(id)).flatten();
                level = next.copied().filter(|id| seen.insert(*id)).collect();
            }
            None
        };
        let mut followers = Vec::new();
        for (&id, (items, context)) in &found {
            let place = place(id, &about).or_else(|| place(id, &items_about));
            let place = place.flatten().unwrap_or_else(|| still.clone());
            let drawing = graph[&id].part(DRAWING).is_some();
            let mut free = Vec::new();
            for &item in items {
                // A drawing lists the frames it shows shapes at.
                let frame = graph.get(&item).is_none_or(|e| e.part(AXES).is_some());
                if drawing && frame {
                    continue;
                }
                match self.kind(item, shapes, dec)? {
                    Kind::Free => free.push(item),
                    Kind::Bound => {}
                    Kind::Flat => {
                        free.clear();
                        break;
                    }
                }
            }
            followers.extend(free.into_iter().map(|item| Follower {
                item,
                representation: id,
                context: *context,
                place: place.clone(),
            }));
        }
        Ok(followers)
    }

    /// The definitions a property, a feature or a note is about.
    fn definitions_of(
        &self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<BTreeSet<EntityId>, ImportRefusal> {
        let (mut found, mut seen) = (BTreeSet::new(), BTreeSet::new());
        let mut pending = vec![id];
        while let Some(id) = pending.pop() {
            let Some(entity) = self.graph.get(&id).filter(|_| seen.insert(id)) else {
                continue;
            };
            dec.charge_work(1).map_err(source_error)?;
            if entity.type_name().starts_with("PRODUCT_DEFINITION")
                && entity.type_name() != "PRODUCT_DEFINITION_SHAPE"
            {
                found.insert(id);
            } else if contents(entity).is_none() && entity.part(OCCURRENCE).is_none() {
                pending.extend(held(entity, false).in_space);
            }
        }
        Ok(found)
    }

    fn kind(
        &self,
        item: EntityId,
        shapes: &BTreeSet<EntityId>,
        dec: &mut Decider,
    ) -> Result<Kind, ImportRefusal> {
        let topology = |(kind, _): &(String, Vec<Param>)| {
            ["_FACE", "_SHELL", "_BREP", "_POINT", "_LOOP", "_EDGE"]
                .iter()
                .any(|end| kind.ends_with(end) && kind != "CARTESIAN_POINT")
                || matches!(kind.as_str(), "FACE_SURFACE" | "EDGE_CURVE" | "MAPPED_ITEM")
        };
        let (mut seen, mut pending) = (BTreeSet::new(), vec![item]);
        let mut kind = Kind::Bound;
        while let Some(id) = pending.pop() {
            let Some(entity) = self.graph.get(&id).filter(|_| seen.insert(id)) else {
                continue;
            };
            dec.charge_work(1).map_err(source_error)?;
            if shapes.contains(&id)
                || contents(entity).is_some()
                || entity.parts.iter().any(topology)
            {
                return Ok(Kind::Bound);
            }
            if is_short(entity)
                || entity
                    .parts
                    .iter()
                    .any(|(kind, _)| kind.ends_with("PCURVE"))
            {
                return Ok(Kind::Flat);
            }
            if is_placed(entity) || entity.part("COORDINATES_LIST").is_some() {
                kind = Kind::Free;
            }
            pending.extend(held(entity, false).in_space);
        }
        Ok(kind)
    }
}

const OCCURRENCE: &str = "NEXT_ASSEMBLY_USAGE_OCCURRENCE";
