//! A file moved by a rigid pose, on its own numbers.
//!
//! [`ParsedStep::placed`] turns and shifts every point and direction the file
//! writes in space, exactly. All that reads the file afterwards, the exact
//! recogniser, the binary64 reader, the display and the STEP writer alike, then
//! sees the placed body and needs no pose of its own.
//!
//! Four things in a file are more than plain points and directions in space:
//!
//! - **Axes left out.** ISO 10303-42 gives a placement without them those of
//!   space, which a turn moves. They are written out first.
//! - **A frame of its own.** A `PCURVE` lies in its surface's parameters, the
//!   parent of a replica lies where the operator finds it, a camera's view volume
//!   lies in the camera's frame, the points of a repositioned tessellated item in
//!   that item's, and a representation
//!   in a context that is not three-dimensional has a plane of its own. All of
//!   these stay. What is also used in space is copied, and the copy stays.
//! - **Numbers left out.** How an entity is reached says whether it is in space,
//!   not how many numbers it has. The readers take a missing number as zero, so
//!   a short point or direction that a body or a three-dimensional
//!   representation reaches is filled up the same way and moved. One reached
//!   only from a representation that does not say its dimension is refused.
//!
//! Where a file places its parts in an assembly, [`ParsedStep::assembled`] has
//! put every body in its place before, with the same moves.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Rational, Refusal};
use catallax_recipe::Pose;

use super::*;
use crate::Vec3;
use crate::part21::{Entity, Graph, Name, Param};

const POINT: &str = "CARTESIAN_POINT";
pub(super) const DIRECTION: &str = "DIRECTION";
const AXIS: &str = "AXIS1_PLACEMENT";
pub(super) const AXES: &str = "AXIS2_PLACEMENT_3D";
pub(super) const OPERATOR: &str = "CARTESIAN_TRANSFORMATION_OPERATOR_3D";
/// `CAMERA_MODEL_D3` and its subtypes.
pub(super) const CAMERA: &str = "CAMERA_MODEL_D3";
/// `REPOSITIONED_TESSELLATED_ITEM` and its subtypes.
pub(super) const REPOSITIONED: &str = "REPOSITIONED_TESSELLATED";

/// A motion of numbers a file has, in its own lengths.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Motion {
    /// Exactly orthonormal, of determinant -1 for a mirror.
    pub rows: [Vec3; 3],
    pub shift: Vec3,
    /// What lengths are multiplied by before the turn.
    pub scale: Rational,
    /// What angles are multiplied by, between two angle units.
    pub angle: Rational,
}

impl Motion {
    pub fn turned(&self, v: &Vec3) -> Vec3 {
        self.rows.each_ref().map(|row| crate::exact::dot(row, v))
    }
    fn moved(&self, p: &Vec3) -> Vec3 {
        let mut turned = self.turned(p);
        if self.scale != Rational::one() {
            turned = turned.map(|c| &c * &self.scale);
        }
        std::array::from_fn(|i| &turned[i] + &self.shift[i])
    }
    /// Whether it keeps lengths, angles and handedness.
    pub fn is_rigid(&self) -> bool {
        self.scale == Rational::one() && self.angle == Rational::one() && !self.mirrored()
    }
    pub fn mirrored(&self) -> bool {
        let [x, y, z] = &self.rows;
        crate::exact::dot(&crate::exact::cross(x, y), z) < Rational::zero()
    }
    pub fn is_identity(&self) -> bool {
        self.shift.iter().all(Rational::is_zero)
            && (0..3).all(|i| self.rows[i] == unit(i))
            && self.is_rigid()
    }
}

pub(super) fn unit(axis: usize) -> Vec3 {
    std::array::from_fn(|i| Rational::from_i64(i64::from(i == axis)))
}

/// A coordinate as a STEP real, or as `n/d` where no decimal is equal to it.
/// The writer rounds the second kind.
pub(super) fn real(value: &Rational) -> Param {
    Param::number(&match value.to_decimal_exact() {
        Some(text) if text.contains('.') => text,
        Some(text) => text + ".",
        None => value.to_string(),
    })
}

pub(super) fn written(kind: &str, value: &Vec3) -> Entity {
    let numbers = Param::List(value.iter().map(real).collect());
    Entity {
        parts: vec![(kind.into(), vec![Param::Str("".into()), numbers])],
    }
}

/// A body whose middle is farther than this from the origin, in millimetres along an axis,
/// is read and weighed from a copy of its file that is brought home. Binary64 holds a
/// hundred metres to a hundred-billionth of a millimetre and three hundred kilometres only
/// to a ten-millionth, which is as large as the tolerances some files state.
pub(crate) const FAR_MM: f64 = 1e5;

/// What is taken off a far body is a whole number of these, in millimetres, so that bodies
/// that stand together are brought home together.
const HOME_MM: i64 = 1024;

/// What is taken off a file, in millimetres, to bring home what lies in a box of its
/// lengths. `None` where the middle of the box is within [`FAR_MM`] of the origin.
pub(crate) fn way_home(ends: [[f64; 3]; 2], mm_per_unit: &Rational) -> Option<[i64; 3]> {
    let unit = mm_per_unit.to_f64_nearest();
    let middle: [f64; 3] = std::array::from_fn(|i| 0.5 * (ends[0][i] + ends[1][i]) * unit);
    let far = middle.iter().any(|x| x.abs() > FAR_MM);
    // The numbers of a file are no farther off than the ends of this.
    let whole = |x: f64| (x / HOME_MM as f64).round().clamp(-1e15, 1e15) as i64 * HOME_MM;
    (far && middle.iter().all(|x| x.is_finite())).then(|| middle.map(whole))
}

/// Whether anything in a box of a file's lengths can be farther than [`FAR_MM`] from the
/// origin, where a length of the file is so many millimetres.
pub(crate) fn reaches_far(ends: [[f64; 3]; 2], mm_per_unit: f64) -> bool {
    (ends.iter().flatten()).any(|x| x.abs() * mm_per_unit > FAR_MM)
}

impl ParsedStep {
    /// The corner that a `VERTEX_POINT` is at, in the file's lengths.
    fn corner(&self, entity: &Entity) -> Option<[f64; 3]> {
        let Some(Param::Ref(point)) = entity.part("VERTEX_POINT")?.last() else {
            return None;
        };
        let at = triple(self.graph.get(point)?, POINT, *point)?;
        Some(at.map(|x| x.to_f64_nearest()))
    }

    /// The box about the corners that `body` reaches, or about all of the file's, in the
    /// file's lengths. `None` where there are none.
    pub(crate) fn corner_box(&self, body: Option<EntityId>) -> Option<[[f64; 3]; 2]> {
        let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        let mut take = |at: [f64; 3]| {
            for i in 0..3 {
                ends[0][i] = ends[0][i].min(at[i]);
                ends[1][i] = ends[1][i].max(at[i]);
            }
        };
        if let Some(body) = body {
            let (mut seen, mut left) = (BTreeSet::from([body]), vec![body]);
            while let Some(id) = left.pop() {
                let Some(entity) = self.graph.get(&id) else {
                    continue;
                };
                if let Some(at) = self.corner(entity) {
                    take(at);
                } else {
                    let on = all_references(entity).into_iter();
                    left.extend(on.filter(|id| seen.insert(*id)));
                }
            }
        } else {
            self.graph
                .values()
                .filter_map(|entity| self.corner(entity))
                .for_each(take);
        }
        (ends[0][0] <= ends[1][0]).then_some(ends)
    }

    /// What holds what in the file, read once for those who read its bodies one by one.
    pub(crate) fn holders(&self) -> Holders {
        let mut holders = Holders::default();
        for (&id, entity) in self.graph.iter() {
            for (kind, args) in &entity.parts {
                if kind.ends_with("REPRESENTATION")
                    && let Some(Param::List(items)) = args.get(1)
                {
                    for item in items {
                        if let Param::Ref(item) = item {
                            holders.of.entry(*item).or_default().push(id);
                        }
                    }
                }
            }
            if entity.part("GEOMETRIC_REPRESENTATION_CONTEXT").is_some() {
                holders.contexts.push(id);
            }
        }
        holders
    }

    /// The entities that a body reaches, the representations that hold it with no
    /// other item, and their units.
    pub(super) fn body_alone(
        &self,
        body: EntityId,
        holders: &Holders,
        dec: &mut Decider,
    ) -> Result<Graph, Refusal> {
        let mut own = Graph::new();
        let mut left = vec![body];
        left.extend(holders.contexts.iter().copied());
        for &id in holders.of.get(&body).into_iter().flatten() {
            let mut representation = self.graph[&id].clone();
            for (kind, args) in &mut representation.parts {
                if kind.ends_with("REPRESENTATION")
                    && let Some(Param::List(items)) = args.get_mut(1)
                {
                    items.retain(|item| *item == Param::Ref(body));
                }
            }
            left.extend(all_references(&representation));
            own.insert(id, representation);
        }
        while let Some(id) = left.pop() {
            if let Some(entity) = self.graph.get(&id)
                && let std::collections::btree_map::Entry::Vacant(slot) = own.entry(id)
            {
                dec.charge_work(1)?;
                left.extend(all_references(entity));
                slot.insert(entity.clone());
            }
        }
        Ok(own)
    }

    /// `body` alone, with all that says what it is, and `off` millimetres taken off every
    /// place of it, exactly. It holds the entities that the body reaches, the
    /// representations that hold it with no other item, and their units: as much as one
    /// who reads this body reads, so that a file of many far bodies is read once for each.
    /// What is stored of it is of the copy and not of the body where it stands.
    pub(crate) fn body_brought(
        &self,
        body: EntityId,
        off: [i64; 3],
        holders: &Holders,
        mm_per_unit: &Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let own = Self {
            graph: Arc::new(self.body_alone(body, holders, dec)?),
            source: Arc::clone(&self.source),
        };
        let motion = Motion {
            rows: std::array::from_fn(unit),
            shift: off.map(|x| {
                Rational::from_i64(-x)
                    .checked_div(mm_per_unit)
                    .expect("a length unit is positive")
            }),
            scale: Rational::one(),
            angle: Rational::one(),
        };
        let mut placing = Placing::of(&own);
        let frames = Frames::under(&own, vec![body], dec)?;
        placing.keep_own_frames(&frames, dec)?;
        for &id in &frames.space {
            placing.put([id, id], &motion, &frames, dec)?;
        }
        Ok(Self {
            graph: Arc::new(placing.graph),
            source: Arc::new(SourceIdentity {
                laid: crate::tolerant::LaidBodies::default(),
                ..(*own.source).clone()
            }),
        })
    }
}

/// The representations that hold each item of a file, and its geometric contexts.
#[derive(Debug, Default)]
pub(crate) struct Holders {
    of: BTreeMap<EntityId, Vec<EntityId>>,
    contexts: Vec<EntityId>,
}

/// The numbers of a point or a direction, with zeros for those left out, as the
/// readers fill them.
fn triple(entity: &Entity, kind: &str, id: EntityId) -> Option<Vec3> {
    let Some(Param::List(numbers)) = entity.part(kind)?.last() else {
        return None;
    };
    if numbers.is_empty() || numbers.len() > 3 {
        return None;
    }
    let mut read = [0; 3].map(|_| Rational::zero());
    for (value, number) in read.iter_mut().zip(numbers) {
        *value = decode::number(number, id).ok()?;
    }
    Some(read)
}

/// Whether the entity is written with fewer than three dimensions.
pub(super) fn is_short(entity: &Entity) -> bool {
    let few = |kind| match entity.part(kind).and_then(<[Param]>::last) {
        Some(Param::List(numbers)) => numbers.len() < 3,
        _ => false,
    };
    few(POINT) || few(DIRECTION) || is_flat(entity)
}

/// Whether the entity is of a kind that a plane has and space does not.
fn is_flat(entity: &Entity) -> bool {
    ["AXIS2_PLACEMENT_2D", "CARTESIAN_TRANSFORMATION_OPERATOR_2D"]
        .iter()
        .any(|kind| entity.part(kind).is_some())
}

/// The lists of a tessellated item: its points, or its normals.
pub(super) fn table(entity: &mut Entity) -> Option<(bool, &mut Vec<Param>)> {
    entity.parts.iter_mut().find_map(|(kind, args)| {
        let points = kind == "COORDINATES_LIST";
        let value = if points {
            args.last_mut()
        } else if kind.ends_with("TRIANGULATED_FACE") || kind.ends_with("TRIANGULATED_SURFACE_SET")
        {
            args.get_mut(3)
        } else {
            None
        };
        match value {
            Some(Param::List(rows)) => Some((points, rows)),
            _ => None,
        }
    })
}

/// Whether the entity says where or which way something is in space.
pub(super) fn is_placed(entity: &Entity) -> bool {
    [POINT, DIRECTION, AXIS, AXES, OPERATOR]
        .iter()
        .any(|kind| entity.part(kind).is_some())
}

/// Whether the entity is tessellated geometry with a frame of its own.
pub(super) fn is_repositioned(entity: &Entity) -> bool {
    let kind = |(kind, _): &(Name, Vec<Param>)| kind.starts_with(REPOSITIONED);
    entity.parts.iter().any(kind)
}

/// Calls `visit` for each reference in the values.
pub(super) fn references(values: &mut [Param], visit: &mut impl FnMut(&mut EntityId)) {
    for value in values {
        match value {
            Param::Ref(id) => visit(id),
            value => {
                if let Some(inner) = value.inner_mut() {
                    references(inner, visit);
                }
            }
        }
    }
}

pub(super) fn all_references(entity: &Entity) -> Vec<EntityId> {
    let mut found = Vec::new();
    let mut pending: Vec<&Param> = entity.parts.iter().flat_map(|(_, a)| a).collect();
    while let Some(value) = pending.pop() {
        match value {
            Param::Ref(id) => found.push(*id),
            value => {
                if let Some(inner) = value.inner() {
                    pending.extend(inner);
                }
            }
        }
    }
    found
}

/// What the entity holds in a frame of its own: a curve's form in a surface's
/// parameters, the parent of a replica, what a camera sees, what a repositioned
/// item lists, or the items of a representation that is `flat`.
fn own_frame(entity: &mut Entity, flat: bool) -> Vec<&mut EntityId> {
    let mut found = Vec::new();
    if is_repositioned(entity) {
        let lists = entity.parts.iter_mut().flat_map(|(_, args)| args);
        for list in lists {
            if let Param::List(items) = list {
                found.extend(items.iter_mut().filter_map(reference_in));
            }
        }
        return found;
    }
    for (kind, args) in &mut entity.parts {
        if flat && kind.ends_with("REPRESENTATION") {
            if let Some(Param::List(items)) = args.get_mut(1) {
                found.extend(items.iter_mut().filter_map(reference_in));
            }
            continue;
        }
        let mut held = args.iter_mut().filter_map(reference_in);
        found.extend(match kind.as_str() {
            "PCURVE" | "DEGENERATE_PCURVE" => held.next_back(),
            _ if kind.starts_with(CAMERA) => held.next_back(),
            "CURVE_REPLICA" | "SURFACE_REPLICA" => held.next(),
            _ => None,
        });
    }
    found
}

fn reference_in(value: &mut Param) -> Option<&mut EntityId> {
    match value {
        Param::Ref(id) => Some(id),
        _ => None,
    }
}

/// The two kinds of reference an entity makes.
pub(super) struct Held {
    own_frame: Vec<EntityId>,
    pub in_space: Vec<EntityId>,
}

pub(super) fn held(entity: &Entity, flat: bool) -> Held {
    let mut in_space = all_references(entity);
    let apart = flat
        || is_repositioned(entity)
        || entity.parts.iter().any(|(kind, _)| {
            kind.ends_with("PCURVE") || kind.ends_with("_REPLICA") || kind.starts_with(CAMERA)
        });
    let own_frame: Vec<EntityId> = if apart {
        let mut entity = entity.clone();
        own_frame(&mut entity, flat)
            .into_iter()
            .map(|id| *id)
            .collect()
    } else {
        Vec::new()
    };
    for id in &own_frame {
        if let Some(index) = in_space.iter().position(|other| other == id) {
            in_space.swap_remove(index);
        }
    }
    Held {
        own_frame,
        in_space,
    }
}

/// Where an entity's fields begin in a part: after the name and what a simple
/// instance inherits, or at the start of a complex one's own part.
pub(super) fn field(entity: &Entity, inherited: usize) -> usize {
    if entity.parts.len() == 1 {
        inherited
    } else {
        0
    }
}

pub(super) fn slot<'a>(entity: &'a mut Entity, kind: &str, index: usize) -> Option<&'a mut Param> {
    entity
        .parts
        .iter_mut()
        .find(|(name, _)| name == kind)?
        .1
        .get_mut(index)
}

/// Which entities lie in space and which in a frame of their own.
pub(super) struct Frames {
    /// Representations whose items have a plane of their own.
    flat: BTreeSet<EntityId>,
    /// Reached other than through a frame of its own.
    space: BTreeSet<EntityId>,
    /// Reached so from a body or a three-dimensional representation.
    solid: BTreeSet<EntityId>,
    /// Reached so from a representation that does not say its dimension.
    unsaid: BTreeSet<EntityId>,
    /// Reached through a frame of its own.
    apart: BTreeSet<EntityId>,
}

impl Frames {
    fn of(source: &ParsedStep, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut flat = BTreeSet::new();
        let (mut solid, mut unsaid) = (Vec::new(), Vec::new());
        for (&id, entity) in source.graph.iter() {
            dec.charge_work(1)?;
            if !entity
                .parts
                .iter()
                .any(|(kind, _)| kind.ends_with("REPRESENTATION"))
            {
                continue;
            }
            // Other kinds end that way too, and hold no items.
            let Ok(representation) = source.representation(id) else {
                continue;
            };
            let context = representation.context;
            let dimension = source
                .representation_context(context)
                .ok()
                .and_then(|context| context.dimension);
            let parametric = source
                .entity(context)
                .is_ok_and(|entity| entity.part("PARAMETRIC_REPRESENTATION_CONTEXT").is_some());
            match dimension {
                Some(3) => solid.extend(representation.items),
                None if !parametric => unsaid.extend(representation.items),
                _ => {
                    flat.insert(id);
                }
            }
        }
        let bodies = source.model_declarations(dec).unwrap_or_default();
        solid.extend(bodies.into_iter().map(|body| body.entity));

        let mut frames = Self {
            flat,
            space: BTreeSet::new(),
            solid: BTreeSet::new(),
            unsaid: BTreeSet::new(),
            apart: BTreeSet::new(),
        };
        let mut entered = Vec::new();
        for (id, entity) in source.graph.iter() {
            dec.charge_work(1)?;
            entered.extend(held(entity, frames.flat.contains(id)).own_frame);
        }
        frames.enter(source, entered, dec)?;
        let others = source.graph.keys().filter(|id| !frames.apart.contains(id));
        let others = others.copied().collect();
        frames.space = frames.reached(source, others, dec)?;
        frames.solid = frames.reached(source, solid, dec)?;
        frames.unsaid = frames.reached(source, unsaid, dec)?;
        Ok(frames)
    }

    /// The frames of what these items are made of, and of nothing else.
    pub(super) fn under(
        source: &ParsedStep,
        items: Vec<EntityId>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut frames = Self {
            flat: BTreeSet::new(),
            space: BTreeSet::new(),
            solid: BTreeSet::new(),
            unsaid: BTreeSet::new(),
            apart: BTreeSet::new(),
        };
        frames.space = frames.reached(source, items, dec)?;
        frames.solid.clone_from(&frames.space);
        let inside = frames.space.iter();
        let entered = inside.flat_map(|id| held(&source.graph[id], false).own_frame);
        let entered = entered.collect();
        frames.enter(source, entered, dec)?;
        Ok(frames)
    }

    /// Whatever lies inside a frame of its own is in it, by any reference.
    fn enter(
        &mut self,
        source: &ParsedStep,
        mut entered: Vec<EntityId>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        while let Some(id) = entered.pop() {
            if let Some(entity) = source.graph.get(&id)
                && self.apart.insert(id)
            {
                dec.charge_work(1)?;
                entered.extend(all_references(entity));
            }
        }
        Ok(())
    }

    /// All that the roots reach without entering a frame of its own.
    fn reached(
        &self,
        source: &ParsedStep,
        mut pending: Vec<EntityId>,
        dec: &mut Decider,
    ) -> Result<BTreeSet<EntityId>, Refusal> {
        let mut seen = BTreeSet::new();
        while let Some(id) = pending.pop() {
            if let Some(entity) = source.graph.get(&id)
                && seen.insert(id)
            {
                dec.charge_work(1)?;
                pending.extend(held(entity, self.flat.contains(&id)).in_space);
            }
        }
        Ok(seen)
    }

    /// Whether the motion moves the entity. Refuses one that a motion cannot
    /// move, or that nothing says how to read.
    fn moves(&self, id: EntityId, entity: &Entity) -> Result<bool, Refusal> {
        if !self.space.contains(&id) || !(is_placed(entity) || is_flat(entity)) {
            return Ok(false);
        }
        if !is_short(entity) {
            return Ok(true);
        }
        let refuse = |why: &str| Err(Refusal::new("import.file-pose", format!("#{id} {why}")));
        if self.solid.contains(&id) {
            if is_flat(entity) {
                return refuse("is a placement in a plane used in space, which a pose cannot move");
            }
            return Ok(true);
        }
        if self.unsaid.contains(&id) {
            return refuse("has fewer than three numbers, and its context does not say why");
        }
        // Nothing with a shape reaches it.
        Ok(false)
    }
}

pub(super) struct Placing<'a> {
    pub source: &'a ParsedStep,
    pub graph: Graph,
    pub next: EntityId,
}

impl<'a> Placing<'a> {
    pub fn of(source: &'a ParsedStep) -> Self {
        Self {
            source,
            graph: (*source.graph).clone(),
            next: source.graph.keys().next_back().copied().unwrap_or(0),
        }
    }

    pub fn add(&mut self, entity: Entity) -> EntityId {
        self.next += 1;
        self.graph.insert(self.next, entity);
        self.next
    }

    /// Gives what lies both in space and in a frame of its own a copy for the
    /// second, which will not move.
    pub fn keep_own_frames(&mut self, frames: &Frames, dec: &mut Decider) -> Result<(), Refusal> {
        let mut holders: BTreeMap<EntityId, Vec<EntityId>> = BTreeMap::new();
        let mut shared = Vec::new();
        for &id in &frames.apart {
            dec.charge_work(1)?;
            let entity = &self.graph[&id];
            if frames.moves(id, entity)? {
                shared.push(id);
            }
            for inner in all_references(entity) {
                holders.entry(inner).or_default().push(id);
            }
        }
        if shared.is_empty() {
            return Ok(());
        }
        // Each holder of a copy must hold the copy: as a copy itself where it
        // too is used in space, and as it stands where it is not.
        let mut changed = BTreeSet::new();
        let mut copies: BTreeMap<EntityId, EntityId> = BTreeMap::new();
        while let Some(id) = shared.pop() {
            if !changed.insert(id) {
                continue;
            }
            if frames.space.contains(&id) {
                self.next += 1;
                copies.insert(id, self.next);
            }
            shared.extend(holders.get(&id).into_iter().flatten());
        }
        let point = |inner: &mut EntityId| {
            if let Some(copy) = copies.get(inner) {
                *inner = *copy;
            }
        };
        for &id in &changed {
            dec.charge_work(1)?;
            let mut entity = self.graph[&id].clone();
            for (_, values) in &mut entity.parts {
                references(values, &mut |inner| point(inner));
            }
            self.graph
                .insert(copies.get(&id).copied().unwrap_or(id), entity);
        }
        for id in &frames.space {
            if let Some(entity) = self.graph.get_mut(id) {
                for inner in own_frame(entity, frames.flat.contains(id)) {
                    point(inner);
                }
            }
        }
        Ok(())
    }

    /// Writes axes, already turned, into the fields that name them.
    fn write_axes(
        &mut self,
        id: EntityId,
        motion: &Motion,
        axes: impl IntoIterator<Item = (&'static str, usize, Vec3)>,
    ) {
        for (kind, index, axis) in axes {
            let turned = motion.turned(&axis);
            let direction = self.add(written(DIRECTION, &turned));
            if let Some(field) = self
                .graph
                .get_mut(&id)
                .and_then(|entity| slot(entity, kind, index))
            {
                *field = Param::Ref(direction);
            }
        }
    }

    /// Moves what the source writes as `source` and this graph as `id`.
    pub fn put(
        &mut self,
        [source, id]: [EntityId; 2],
        motion: &Motion,
        frames: &Frames,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let entity = &self.graph[&id];
        if !frames.moves(source, entity)? {
            if let Some(entity) = self.graph.get_mut(&id) {
                move_table(motion, entity, id, dec)?;
            }
            return Ok(());
        }
        let moved = if let Some(p) = triple(entity, POINT, id) {
            Some((POINT, motion.moved(&p)))
        } else {
            triple(entity, DIRECTION, id).map(|v| (DIRECTION, motion.turned(&v)))
        };
        if let Some((kind, value)) = moved {
            // Nine products and as many sums on numbers of this size.
            let size = value.iter().map(Rational::limbs).max().unwrap_or(1);
            dec.charge_work(size.saturating_mul(size).div_ceil(4).saturating_mul(18))?;
            let index = entity.part(kind).map_or(0, <[Param]>::len) - 1;
            if let Some(numbers) = self
                .graph
                .get_mut(&id)
                .and_then(|entity| slot(entity, kind, index))
            {
                *numbers = Param::List(value.iter().map(real).collect());
            }
        } else {
            self.write_defaults([source, id], motion, dec);
        }
        Ok(())
    }

    /// Writes out the axes a placement leaves to space. One that cannot be read
    /// stays as it is, for its reader to refuse.
    fn write_defaults(&mut self, [source, id]: [EntityId; 2], motion: &Motion, dec: &mut Decider) {
        let entity = &self.graph[&id];
        let ratios = |id: Option<EntityId>, dec: &mut Decider| {
            id.map(|id| self.source.direction_ratios(id, dec))
                .transpose()
        };
        match self.source.geometry(source, dec) {
            Ok(Geometry::Axis1Placement(_, None)) => {
                let at = field(entity, 2);
                self.write_axes(id, motion, [(AXIS, at, unit(2))]);
            }
            Ok(Geometry::Axis2Placement3d(_, axis, reference)) => {
                let at = field(entity, 2);
                let (Ok(z), Ok(x)) = (ratios(axis, dec), ratios(reference, dec)) else {
                    return;
                };
                let implied = z.is_none();
                let z = z.unwrap_or_else(|| unit(2));
                // A reference along the axis says nothing, so space's stands in.
                let says = x.is_some_and(|x| crate::recognize::leaves(&z, &x));
                let Some(x) = crate::recognize::placement_reference(&z, None) else {
                    return;
                };
                let axes = [(implied, 0, z), (!says, 1, x)];
                self.write_axes(
                    id,
                    motion,
                    axes.into_iter()
                        .filter(|(missing, ..)| *missing)
                        .map(|(_, offset, axis)| (AXES, at + offset, axis)),
                );
            }
            Ok(Geometry::Transformation(operator)) if entity.part(OPERATOR).is_some() => {
                let [first, second, third] = operator.axes;
                let (Ok(first), Ok(second), Ok(third)) =
                    (ratios(first, dec), ratios(second, dec), ratios(third, dec))
                else {
                    return;
                };
                let Some([x, y, z]) = rules::moved_axes([first, second, third]) else {
                    return;
                };
                const BASE: &str = "CARTESIAN_TRANSFORMATION_OPERATOR";
                let fields = if entity.parts.len() == 1 {
                    let at = entity.parts[0].1.len() - 5;
                    [(OPERATOR, at), (OPERATOR, at + 1), (OPERATOR, at + 4)]
                } else {
                    [(BASE, 0), (BASE, 1), (OPERATOR, 0)]
                };
                let axes = fields.into_iter().zip([x, y, z]);
                self.write_axes(id, motion, axes.map(|((kind, at), axis)| (kind, at, axis)));
            }
            _ => {}
        }
    }
}

/// Moves the rows of a tessellated item.
fn move_table(
    motion: &Motion,
    entity: &mut Entity,
    id: EntityId,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let Some((points, rows)) = table(entity) else {
        return Ok(());
    };
    for row in rows {
        let Param::List(numbers) = row else { continue };
        let read = |i: usize| decode::number(numbers.get(i)?, id).ok();
        let (Some(x), Some(y), Some(z), 3) = (read(0), read(1), read(2), numbers.len()) else {
            continue;
        };
        let written = [x, y, z];
        dec.charge_work(18)?;
        let moved = if points {
            motion.moved(&written)
        } else {
            motion.turned(&written)
        };
        *numbers = moved.iter().map(real).collect();
    }
    Ok(())
}

impl ParsedStep {
    /// The pose this file was read in, when it was moved.
    pub(crate) fn pose(&self) -> Option<&Pose> {
        self.source.pose.as_ref()
    }

    /// The file with everything it places in space moved by `pose`. The
    /// identity gives the file back untouched.
    pub(crate) fn placed(
        &self,
        pose: &Pose,
        mm_per_unit: &Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let motion = Motion {
            rows: crate::scan::rotation(pose)?,
            shift: pose.translation.0.each_ref().map(|t| {
                t.value()
                    .checked_div(mm_per_unit)
                    .expect("a length unit is positive")
            }),
            scale: Rational::one(),
            angle: Rational::one(),
        };
        if motion.is_identity() {
            return Ok(self.clone());
        }
        let mut placing = Placing::of(self);
        let frames = Frames::of(self, dec)?;
        placing.keep_own_frames(&frames, dec)?;
        for &id in &frames.space {
            dec.charge_work(1)?;
            placing.put([id, id], &motion, &frames, dec)?;
        }
        dec.check_deadline_if_set()?;
        Ok(Self {
            graph: Arc::new(placing.graph),
            source: Arc::new(SourceIdentity {
                pose: Some(pose.clone()),
                laid: crate::tolerant::LaidBodies::default(),
                unplaced: None,
                ..(*self.source).clone()
            }),
        })
    }
}
