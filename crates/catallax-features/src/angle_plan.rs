//! One construction for each angle a recipe asks for.
//!
//! A wall drafted by 20 degrees and a wedge revolved by 20 degrees must meet on
//! one plane, so they need one turn. The plan is read from the recipe alone,
//! before anything is built, and every step takes its angles from it. Feature
//! order, threads and checkpoints cannot change it.
//!
//! An asked angle is built at a rational turn just past it ([`Angle::near`])
//! unless the recipe ties it to others. The ties are read from the tilts the
//! recipe's faces can have: a wall adds its angle once either way, a revolve
//! turns its end, and copy `k` of a circular pattern adds `k` angles to every
//! tilt of its seed. Two tilts that differ by a multiple of 90 degrees put
//! faces on parallel or square planes, so the built turns must differ by
//! exactly that. Each such pair is a relation: a whole number of each angle
//! that adds up to a multiple of 90 degrees, zero included.
//!
//! The relations are solved in whole numbers:
//!
//! - One angle alone in a relation closes a circle, as twenty copies at 18
//!   degrees do. It is built exactly. A closing angle of `n` copies has the
//!   degree of a turn by `1/n`, which is low for the counts people use.
//! - An angle that a relation holds once is the exact sum of the others: 18 as
//!   15 and 3, 89 as 90 less 1. It stays as cheap as they are.
//! - Angles that a relation holds only more than once each are built exactly.
//!
//! Angles whose tangent is at most a square root are exact in any case.

use catallax_numbers::{Angle, Decider, Rational, Refusal};
use catallax_recipe::{HoleDepth, HoleHead, HoleTip, Operation, PatternLayout, Recipe, StepId};
use std::collections::{BTreeMap, BTreeSet};

/// Tilts followed through one recipe. A recipe with more builds every angle
/// exactly, which needs no relation to be right.
const MAX_TILTS: usize = 16_384;

/// A whole number of each angle, by its place among the recipe's angles.
type Sum = BTreeMap<usize, i64>;

/// The turn built for every angle a recipe asks for.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AnglePlan {
    /// By the size of the angle; a hole's cone counts half its full angle.
    angles: BTreeMap<Rational, Angle>,
}

/// An angle a step asks for that is not built exactly as asked.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BuiltAngle {
    /// The step that asks for the angle.
    pub step: StepId,
    /// The angle as the step states it, in degrees: the full cone angle for a
    /// hole, and the angle between copies for a circular pattern.
    pub asked_degrees: Rational,
    /// The built angle less the asked one lies between these, in degrees.
    pub difference_degrees: [Rational; 2],
}

/// The angles an operation asks for, each with how many of it the step states:
/// two for a hole's cone, whose wall leans by half its full angle.
fn asked(op: &Operation) -> Vec<(Rational, i64)> {
    match op {
        Operation::ExtrudeTapered { angle, .. }
        | Operation::Draft { angle, .. }
        | Operation::Revolve { angle, .. }
        | Operation::Pattern {
            layout: PatternLayout::Circular { angle, .. },
            ..
        } => vec![(angle.value().clone(), 1)],
        Operation::Hole {
            depth, tip, head, ..
        } => {
            let mut cones = Vec::new();
            if let Some(HoleHead::Countersink { angle, .. }) = head {
                cones.push((angle.value().mul_pow2(-1), 2));
            }
            if let (HoleDepth::Blind(_), HoleTip::Cone(angle)) = (depth, tip) {
                cones.push((angle.value().mul_pow2(-1), 2));
            }
            cones
        }
        _ => Vec::new(),
    }
}

fn plus(sum: &Sum, angle: usize, count: i64) -> Sum {
    let mut sum = sum.clone();
    let entry = sum.entry(angle).or_default();
    *entry += count;
    if *entry == 0 {
        sum.remove(&angle);
    }
    sum
}

fn degrees(sum: &Sum, sizes: &[Rational]) -> Rational {
    sum.iter()
        .fold(Rational::zero(), |total, (&angle, &count)| {
            &total + &(&sizes[angle] * &Rational::from_i64(count))
        })
}

/// `value` less the multiple of 90 degrees below it.
fn within_quarter(value: &Rational) -> Rational {
    let quarter = Rational::from_i64(90);
    value - &(&quarter * &Rational::from((value / &quarter).floor()))
}

/// Every relation between the angles that the recipe's tilts make, or none
/// past [`MAX_TILTS`].
fn relations(recipe: &Recipe, sizes: &[Rational]) -> Option<BTreeSet<Vec<(usize, i64)>>> {
    let place = |size: &Rational| {
        sizes
            .binary_search(&size.abs())
            .expect("every asked angle has a place")
    };
    let mut tilts: BTreeMap<&StepId, BTreeSet<Sum>> = BTreeMap::new();
    let mut all = BTreeSet::from([Sum::new()]);
    let mut found = BTreeSet::new();
    for step in &recipe.steps {
        let mut own = BTreeSet::from([Sum::new()]);
        for (input, _) in step.op.inputs() {
            own.extend(tilts.get(input).into_iter().flatten().cloned());
        }
        if let Operation::Pattern {
            layout: PatternLayout::Circular { angle, count, .. },
            ..
        } = &step.op
        {
            let turn = place(angle.value());
            let count = i64::from(*count);
            // The ring closes when one more copy would land on a quarter.
            let ring = plus(&Sum::new(), turn, count);
            if within_quarter(&degrees(&ring, sizes)).is_zero() {
                found.insert(ring.into_iter().collect());
            }
            let seed = own.clone();
            for copy in 1..count {
                for tilt in &seed {
                    catallax_numbers::tick();
                    if own.len() >= MAX_TILTS {
                        return None;
                    }
                    own.insert(plus(tilt, turn, copy));
                    own.insert(plus(tilt, turn, -copy));
                }
            }
        } else {
            for (size, _) in asked(&step.op) {
                let angle = place(&size);
                own.insert(plus(&Sum::new(), angle, 1));
                own.insert(plus(&Sum::new(), angle, -1));
            }
        }
        all.extend(own.iter().cloned());
        if all.len() > MAX_TILTS {
            return None;
        }
        tilts.insert(&step.id, own);
    }
    let mut seen: BTreeMap<Rational, &Sum> = BTreeMap::new();
    for tilt in &all {
        let first = *seen
            .entry(within_quarter(&degrees(tilt, sizes)))
            .or_insert(tilt);
        let mut relation = tilt.clone();
        for (&angle, &count) in first {
            relation = plus(&relation, angle, -count);
        }
        if !relation.is_empty() {
            found.insert(relation.into_iter().collect());
        }
    }
    Some(found)
}

/// How an angle is built.
enum Build {
    Exact,
    /// An exact turn by these degrees and a whole number of other angles.
    Sum(Rational, Sum),
}

/// Solves the relations in whole numbers. An angle it leaves out is free.
fn solve(
    relations: BTreeSet<Vec<(usize, i64)>>,
    sizes: &[Rational],
) -> (BTreeMap<usize, Build>, Vec<usize>) {
    let mut builds: BTreeMap<usize, Build> = BTreeMap::new();
    let mut order = Vec::new();
    let mut rows: BTreeSet<Vec<(usize, i64)>> = relations
        .into_iter()
        .map(|row| {
            row.into_iter()
                .filter(|(angle, _)| !Angle::is_simple(&sizes[*angle]))
                .collect()
        })
        .collect();
    loop {
        catallax_numbers::tick();
        rows.remove(&Vec::new());
        // The shortest relation first, so that sums stay short.
        let Some(row) = rows
            .iter()
            .min_by_key(|row| {
                let size: i64 = row.iter().map(|(_, count)| count.abs()).sum();
                (row.len(), size, (*row).clone())
            })
            .cloned()
        else {
            return (builds, order);
        };
        let once = row
            .iter()
            .filter(|(_, count)| count.abs() == 1)
            .map(|(angle, count)| (*angle, *count))
            .next_back();
        let closes = row.len() == 1;
        if let (false, Some((angle, sign))) = (closes, once) {
            // sign * angle + rest = turn, a multiple of 90 degrees and of
            // the exact angles taken out before.
            let rest: Sum = row
                .iter()
                .filter(|(other, _)| *other != angle)
                .map(|(other, count)| (*other, -sign * count))
                .collect();
            let turn = &sizes[angle] - &degrees(&rest, sizes);
            rows = rows
                .into_iter()
                .map(|row| {
                    let mut sum: Sum = row.into_iter().collect();
                    if let Some(count) = sum.remove(&angle) {
                        for (&other, &each) in &rest {
                            sum = plus(&sum, other, count * each);
                        }
                    }
                    sum.into_iter().collect()
                })
                .collect();
            builds.insert(angle, Build::Sum(turn, rest));
            order.push(angle);
        } else {
            let exact: BTreeSet<usize> = row.iter().map(|(angle, _)| *angle).collect();
            rows = rows
                .into_iter()
                .map(|row| {
                    row.into_iter()
                        .filter(|(angle, _)| !exact.contains(angle))
                        .collect()
                })
                .collect();
            for angle in exact {
                builds.insert(angle, Build::Exact);
            }
        }
    }
}

impl AnglePlan {
    /// The plan of a whole recipe. A part of a recipe, such as the steps
    /// before a hole, must be built with the plan of the whole.
    pub fn of(recipe: &Recipe, dec: &mut Decider) -> Result<Self, Refusal> {
        let sizes: BTreeSet<Rational> = recipe
            .steps
            .iter()
            .flat_map(|step| asked(&step.op))
            .map(|(size, _)| size.abs())
            .collect();
        let sizes: Vec<Rational> = sizes.into_iter().collect();
        if sizes.iter().all(Angle::is_simple) {
            return Ok(Self::default());
        }
        let Some(relations) = relations(recipe, &sizes) else {
            return Ok(Self {
                angles: sizes
                    .into_iter()
                    .map(|size| (size.clone(), Angle::exact(&size)))
                    .collect(),
            });
        };
        dec.charge_traversal(relations.len() as u64)?;
        let (builds, order) = solve(relations, &sizes);
        let mut angles: Vec<Option<Angle>> = Vec::with_capacity(sizes.len());
        for (place, size) in sizes.iter().enumerate() {
            angles.push(match builds.get(&place) {
                None => Some(Angle::near(size, dec)?),
                Some(Build::Exact) => Some(Angle::exact(size)),
                Some(Build::Sum(..)) => None,
            });
        }
        // A sum can hold angles that a later relation took out, never earlier.
        for place in order.into_iter().rev() {
            let Some(Build::Sum(turn, rest)) = builds.get(&place) else {
                continue;
            };
            let sum = rest
                .iter()
                .fold(Angle::exact(turn), |sum, (&other, &count)| {
                    let other = angles[other].as_ref().expect("a later sum is built first");
                    sum.then(&other.times(count))
                });
            debug_assert_eq!(*sum.asked_degrees(), sizes[place]);
            angles[place] = Some(sum);
        }
        Ok(Self {
            angles: sizes
                .into_iter()
                .zip(angles.into_iter().flatten())
                .collect(),
        })
    }

    /// The turn for an angle in degrees, with its sign. An angle the recipe
    /// does not ask for stands alone, tied to nothing.
    pub fn angle(&self, degrees: &Rational, dec: &mut Decider) -> Result<Angle, Refusal> {
        let Some(angle) = self.angles.get(&degrees.abs()) else {
            return Angle::near(degrees, dec);
        };
        Ok(if *degrees < Rational::zero() {
            angle.reversed()
        } else {
            angle.clone()
        })
    }

    /// Whether `other` builds every angle of an operation the same way.
    pub(crate) fn agrees(&self, other: &Self, op: &Operation) -> bool {
        asked(op)
            .iter()
            .all(|(size, _)| self.angles.get(&size.abs()) == other.angles.get(&size.abs()))
    }

    /// Every angle of the recipe that is not built exactly as asked, in step
    /// order.
    pub fn built(&self, recipe: &Recipe, dec: &mut Decider) -> Result<Vec<BuiltAngle>, Refusal> {
        let mut found = Vec::new();
        for step in &recipe.steps {
            for (size, count) in asked(&step.op) {
                let angle = self.angle(&size, dec)?.times(count);
                if !angle.is_exact() {
                    found.push(BuiltAngle {
                        step: step.id.clone(),
                        asked_degrees: angle.asked_degrees().clone(),
                        difference_degrees: angle.difference_degrees().clone(),
                    });
                }
            }
        }
        Ok(found)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};

    fn q(text: &str) -> Rational {
        Rational::parse(text).unwrap()
    }
    fn plan(steps: Vec<Value>) -> AnglePlan {
        let last = steps.last().unwrap()["id"].clone();
        let recipe = json!({"format":"catallax-recipe/6","name":"p","steps":steps,"result":last});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        AnglePlan::of(&recipe, &mut Decider::default()).unwrap()
    }
    fn sketch() -> Value {
        json!({"id":"s","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
            "loops":[[{"kind":"circle","id":"c","centre":["9","0"],"radius":"4"}]]})
    }
    fn wall(id: &str, angle: &str) -> Value {
        json!({"id":id,"op":"extrude_tapered","profile":"s","distance":"1","angle":angle})
    }
    fn ring(id: &str, body: &str, count: u32, angle: &str) -> Value {
        json!({"id":id,"op":"pattern","body":body,"layout":{"circular":{
            "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"count":count,"angle":angle}}})
    }
    fn turned(id: &str, angle: &str) -> Value {
        json!({"id":id,"op":"revolve","profile":"s","angle":angle,
            "axis":{"point":["0","0","0"],"direction":["0","1","0"]}})
    }

    #[test]
    fn a_ring_that_closes_is_exact_for_the_walls_of_its_angle_too() {
        for (count, angle) in [(3, "120"), (10, "36"), (20, "18"), (9, "40"), (7, "360/7")] {
            let plan = plan(vec![
                sketch(),
                wall("w", angle_below(angle)),
                ring("r", "w", count, angle),
            ]);
            let dec = &mut Decider::default();
            assert!(plan.angle(&q(angle), dec).unwrap().is_exact(), "{count}");
        }
        let plan = plan(vec![
            sketch(),
            wall("w", "18"),
            wall("v", "3"),
            ring("r", "w", 20, "18"),
        ]);
        let dec = &mut Decider::default();
        assert!(plan.angle(&q("-18"), dec).unwrap().is_exact());
        assert!(!plan.angle(&q("3"), dec).unwrap().is_exact());
    }
    fn angle_below(angle: &str) -> &str {
        if angle == "120" { "1" } else { angle }
    }

    #[test]
    fn a_ring_that_stays_open_and_a_lone_turn_are_rational() {
        let plan = plan(vec![
            sketch(),
            wall("w", "20"),
            ring("r", "w", 3, "20"),
            turned("t", "100"),
        ]);
        let dec = &mut Decider::default();
        for angle in ["20", "100"] {
            let angle = plan.angle(&q(angle), dec).unwrap();
            assert!(!angle.is_exact());
            assert!(angle.sin_cos(dec).unwrap()[0].as_rational().is_some());
        }
        // 100 is 5 times 20, but no tilt here reaches it that way.
        assert_eq!(
            plan.angle(&q("100"), dec).unwrap(),
            Angle::near(&q("100"), dec).unwrap()
        );
    }

    #[test]
    fn sums_multiples_and_complements_hold_exactly() {
        let dec = &mut Decider::default();
        // A wall of 3 on copies 7 apart leans 10 on the second copy.
        let plan = plan(vec![
            sketch(),
            wall("w", "3"),
            ring("r", "w", 3, "7"),
            turned("t", "10"),
            wall("c", "80"),
            turned("d", "17"),
        ]);
        let angle = |text: &str| plan.angle(&q(text), &mut Decider::default()).unwrap();
        let sum = angle("3").then(&angle("7"));
        assert_eq!(angle("10"), sum);
        assert_eq!(angle("17"), sum.then(&angle("7")));
        let square = angle("10").then(&angle("80"));
        assert!(square.is_exact());
        assert!(
            square.sin_cos(dec).unwrap()[1]
                .as_rational()
                .unwrap()
                .is_zero()
        );
        assert_eq!(angle("-10"), sum.reversed());
    }

    #[test]
    fn a_recipe_with_too_many_tilts_builds_every_angle_exactly() {
        let plan = plan(vec![sketch(), wall("w", "3"), ring("r", "w", 9_000, "7")]);
        let dec = &mut Decider::default();
        for angle in ["3", "7"] {
            assert!(plan.angle(&q(angle), dec).unwrap().is_exact());
        }
    }

    #[test]
    fn a_hole_cone_leans_by_half_its_angle() {
        let recipe = Recipe::parse(&json!({"format":"catallax-recipe/6","name":"p","result":"h","steps":[
            {"id":"b","op":"block","size":["20","20","20"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
            sketch(), wall("w", "41"),
            {"id":"h","op":"hole","target":"b","diameter":"4","depth":{"blind":"10"},"tip":{"cone":"120"},
             "at":[{"id":"a","point":["10","10","20"],"direction":["0","0","-1"]}],
             "head":{"countersink":{"diameter":"8","angle":"82"}}}]}).to_string()).unwrap();
        let dec = &mut Decider::default();
        let plan = AnglePlan::of(&recipe, dec).unwrap();
        let built = plan.built(&recipe, dec).unwrap();
        let asked: Vec<_> = built.iter().map(|b| b.asked_degrees.to_string()).collect();
        assert_eq!(asked, ["41", "82"]);
        let [wall, cone] = [0, 1].map(|i| built[i].difference_degrees[1].clone());
        assert!(cone == &wall + &wall && wall > q("0") && wall < q("41").mul_pow2(-53));
    }
}
