//! A file moved by a rigid pose, on its own numbers.
//!
//! [`ParsedStep::placed`] turns and shifts every point and direction the file
//! writes in space, exactly. All that reads the file afterwards, the exact
//! recogniser, the binary64 reader, the display and the STEP writer alike, then
//! sees the placed body and needs no pose of its own.
//!
//! Three things in a file are more than plain points and directions in space:
//!
//! - **Axes left out.** ISO 10303-42 gives a placement without them those of
//!   space, which a turn moves. They are written out first.
//! - **A frame of its own.** A `PCURVE` lies in its surface's parameters, and
//!   the parent of a replica lies where the operator finds it. Both stay. One
//!   that a face also uses in space is copied, and the copy stays.
//! - **Occurrences.** An occurrence takes one placement to another. Moving both
//!   moves the assembly as one. An operator in their place is refused, because
//!   the moved one has no exact form.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Rational, Refusal};
use catallax_recipe::Pose;

use super::*;
use crate::Vec3;
use crate::part21::{Entity, Graph, Param};

const POINT: &str = "CARTESIAN_POINT";
const DIRECTION: &str = "DIRECTION";
const AXIS: &str = "AXIS1_PLACEMENT";
const AXES: &str = "AXIS2_PLACEMENT_3D";
const OPERATOR: &str = "CARTESIAN_TRANSFORMATION_OPERATOR_3D";

/// A rigid motion in the file's own lengths.
struct Motion {
    rows: [Vec3; 3],
    shift: Vec3,
}

impl Motion {
    fn turned(&self, v: &Vec3) -> Vec3 {
        self.rows.each_ref().map(|row| crate::exact::dot(row, v))
    }
    fn moved(&self, p: &Vec3) -> Vec3 {
        let turned = self.turned(p);
        std::array::from_fn(|i| &turned[i] + &self.shift[i])
    }
    fn is_identity(&self) -> bool {
        self.shift.iter().all(Rational::is_zero) && (0..3).all(|i| self.rows[i] == unit(i))
    }
}

fn unit(axis: usize) -> Vec3 {
    std::array::from_fn(|i| Rational::from_i64(i64::from(i == axis)))
}

/// A coordinate as a STEP real, or as `n/d` where no decimal is equal to it.
/// The writer rounds the second kind.
fn real(value: &Rational) -> Param {
    Param::Number(match value.to_decimal_exact() {
        Some(text) if text.contains('.') => text,
        Some(text) => text + ".",
        None => value.to_string(),
    })
}

fn written(kind: &str, value: &Vec3) -> Entity {
    let numbers = Param::List(value.iter().map(real).collect());
    Entity {
        parts: vec![(kind.into(), vec![Param::Str(String::new()), numbers])],
    }
}

/// The three numbers of a point or a direction in space.
fn triple(entity: &Entity, kind: &str, id: EntityId) -> Option<Vec3> {
    let Some(Param::List(numbers)) = entity.part(kind)?.last() else {
        return None;
    };
    let [x, y, z] = numbers.as_slice() else {
        return None;
    };
    let read = |p| decode::number(p, id).ok();
    Some([read(x)?, read(y)?, read(z)?])
}

/// The lists of a tessellated item: its points, or its normals.
fn table(entity: &mut Entity) -> Option<(bool, &mut Vec<Param>)> {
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
fn is_placed(entity: &Entity) -> bool {
    let spatial = |kind| match entity.part(kind).and_then(<[Param]>::last) {
        Some(Param::List(numbers)) => numbers.len() == 3,
        _ => false,
    };
    spatial(POINT)
        || spatial(DIRECTION)
        || [AXIS, AXES, OPERATOR]
            .iter()
            .any(|kind| entity.part(kind).is_some())
}

/// Calls `visit` for each reference in the values.
fn references(values: &mut [Param], visit: &mut impl FnMut(&mut EntityId)) {
    for value in values {
        match value {
            Param::Ref(id) => visit(id),
            Param::List(inner) | Param::Typed(_, inner) => references(inner, visit),
            _ => {}
        }
    }
}

fn all_references(entity: &Entity) -> Vec<EntityId> {
    let mut found = Vec::new();
    let mut pending: Vec<&Param> = entity.parts.iter().flat_map(|(_, a)| a).collect();
    while let Some(value) = pending.pop() {
        match value {
            Param::Ref(id) => found.push(*id),
            Param::List(inner) | Param::Typed(_, inner) => pending.extend(inner),
            _ => {}
        }
    }
    found
}

/// What the entity holds in a frame of its own: a curve's form in a surface's
/// parameters, or the parent of a replica.
fn own_frame(entity: &mut Entity) -> impl Iterator<Item = &mut EntityId> {
    entity.parts.iter_mut().filter_map(|(kind, args)| {
        let mut held = args.iter_mut().filter_map(|value| match value {
            Param::Ref(id) => Some(id),
            _ => None,
        });
        match kind.as_str() {
            "PCURVE" | "DEGENERATE_PCURVE" => held.next_back(),
            "CURVE_REPLICA" | "SURFACE_REPLICA" => held.next(),
            _ => None,
        }
    })
}

/// Where an entity's fields begin in a part: after the name and what a simple
/// instance inherits, or at the start of a complex one's own part.
fn field(entity: &Entity, inherited: usize) -> usize {
    if entity.parts.len() == 1 {
        inherited
    } else {
        0
    }
}

fn slot<'a>(entity: &'a mut Entity, kind: &str, index: usize) -> Option<&'a mut Param> {
    entity
        .parts
        .iter_mut()
        .find(|(name, _)| name == kind)?
        .1
        .get_mut(index)
}

struct Placing<'a> {
    source: &'a ParsedStep,
    motion: Motion,
    graph: Graph,
    next: EntityId,
    /// Copies that stay in a frame of their own.
    kept: BTreeSet<EntityId>,
}

impl Placing<'_> {
    fn add(&mut self, entity: Entity) -> EntityId {
        self.next += 1;
        self.graph.insert(self.next, entity);
        self.next
    }

    /// Gives what lies in a frame of its own copies that will not move.
    fn keep_own_frames(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        let mut pending = Vec::new();
        for entity in self.graph.values_mut() {
            dec.charge_work(1)?;
            pending.extend(own_frame(entity).map(|id| *id));
        }
        // All they hold, and who holds what.
        let mut held = BTreeSet::new();
        let mut holders: BTreeMap<EntityId, Vec<EntityId>> = BTreeMap::new();
        let mut moving = Vec::new();
        while let Some(id) = pending.pop() {
            let Some(entity) = self.graph.get(&id) else {
                continue;
            };
            if !held.insert(id) {
                continue;
            }
            dec.charge_work(1)?;
            if is_placed(entity) {
                moving.push(id);
            }
            for inner in all_references(entity) {
                holders.entry(inner).or_default().push(id);
                pending.push(inner);
            }
        }
        // Only what the motion would reach needs a copy.
        let mut copies: BTreeMap<EntityId, EntityId> = BTreeMap::new();
        while let Some(id) = moving.pop() {
            if copies.contains_key(&id) {
                continue;
            }
            self.next += 1;
            copies.insert(id, self.next);
            moving.extend(holders.get(&id).into_iter().flatten());
        }
        for (&id, &copy) in &copies {
            dec.charge_work(1)?;
            let mut entity = self.graph[&id].clone();
            for (_, values) in &mut entity.parts {
                references(values, &mut |inner| {
                    if let Some(copy) = copies.get(inner) {
                        *inner = *copy;
                    }
                });
            }
            self.graph.insert(copy, entity);
            self.kept.insert(copy);
        }
        if !copies.is_empty() {
            for (id, entity) in &mut self.graph {
                if !self.kept.contains(id) {
                    for inner in own_frame(entity) {
                        if let Some(copy) = copies.get(inner) {
                            *inner = *copy;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Writes axes, already turned, into the fields that name them.
    fn write_axes(
        &mut self,
        id: EntityId,
        axes: impl IntoIterator<Item = (&'static str, usize, Vec3)>,
    ) {
        for (kind, index, axis) in axes {
            let turned = self.motion.turned(&axis);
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

    /// Writes out the axes a placement leaves to space. One that cannot be read
    /// stays as it is, for its reader to refuse.
    fn write_defaults(&mut self, id: EntityId, dec: &mut Decider) {
        let entity = &self.graph[&id];
        let ratios = |id: Option<EntityId>, dec: &mut Decider| {
            id.map(|id| self.source.direction_ratios(id, dec))
                .transpose()
        };
        match self.source.geometry(id, dec) {
            Ok(Geometry::Axis1Placement(_, None)) => {
                let at = field(entity, 2);
                self.write_axes(id, [(AXIS, at, unit(2))]);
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
                self.write_axes(id, axes.map(|((kind, at), axis)| (kind, at, axis)));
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
        };
        if motion.is_identity() {
            return Ok(self.clone());
        }
        let operator = |id| {
            self.graph
                .get(&id)
                .is_some_and(|entity: &Entity| entity.part(OPERATOR).is_some())
        };
        for (&id, entity) in self.graph.iter() {
            dec.charge_work(1)?;
            if entity
                .part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
                .is_some()
                && all_references(entity).into_iter().any(operator)
            {
                return Err(Refusal::new(
                    "import.file-pose",
                    format!("#{id} places a part by an operator, which a pose cannot move exactly"),
                ));
            }
        }
        let mut placing = Placing {
            source: self,
            motion,
            graph: (*self.graph).clone(),
            next: self.graph.keys().next_back().copied().unwrap_or(0),
            kept: BTreeSet::new(),
        };
        placing.keep_own_frames(dec)?;
        for &id in self.graph.keys() {
            dec.charge_work(1)?;
            let entity = &placing.graph[&id];
            let moved = if let Some(p) = triple(entity, POINT, id) {
                Some((POINT, placing.motion.moved(&p)))
            } else {
                triple(entity, DIRECTION, id).map(|v| (DIRECTION, placing.motion.turned(&v)))
            };
            if let Some((kind, value)) = moved {
                // Nine products and as many sums on numbers of this size.
                let size = value.iter().map(Rational::limbs).max().unwrap_or(1);
                dec.charge_work(size.saturating_mul(size).saturating_mul(18))?;
                let index = entity.part(kind).map_or(0, <[Param]>::len) - 1;
                if let Some(numbers) = placing
                    .graph
                    .get_mut(&id)
                    .and_then(|entity| slot(entity, kind, index))
                {
                    *numbers = Param::List(value.iter().map(real).collect());
                }
            } else if is_placed(entity) {
                placing.write_defaults(id, dec);
            } else if let Some(entity) = placing.graph.get_mut(&id) {
                move_table(&placing.motion, entity, id, dec)?;
            }
        }
        dec.check_deadline_if_set()?;
        Ok(Self {
            graph: Arc::new(placing.graph),
            source: Arc::new(SourceIdentity {
                pose: Some(pose.clone()),
                ..(*self.source).clone()
            }),
        })
    }
}
