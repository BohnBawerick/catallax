//! Relations of parts the B-rep holds only between two solids.
//!
//! A part whose recipe has a field-only lattice or gyroid step is carried in
//! the B-rep by its region's envelope ([`super::field_only_envelope`]). The
//! envelope holds all the part's material and the part's solid steps without
//! the field-only ones hold none that is not material, so the part's gap to
//! another solid lies between the envelope's gap and the core's, and its
//! overlap between the core's and the envelope's. SMLib and OpenCASCADE have
//! no field-only material; this is the inner and outer approximation of a
//! set by two solids, as interval arithmetic bounds a number.
//!
//! A body built with a construction distance bound, such as a fitted
//! rolling-ball fillet, stands for a definition whose faces lie within that
//! bound of its own, face by face with the same topology. Its definition is
//! then within the bound of the built solid, and a gap moves by at most the
//! bound. Only the cheapest proofs run on such a body: the fitted faces have
//! no exact predicates of their own, and the general searches on them spend
//! the allowance or run without charging it.

use std::collections::BTreeMap;

use catallax_boolean::{BoolOp, Interiors, boolean, face_point, share_no_interior};
use catallax_features::Built;
use catallax_measure::{Accuracy, Enclosure};
use catallax_numbers::{Answer, Answered, Ball, Decider, MarkLog, Rational, Refusal};
use catallax_recipe::{BooleanKind, Operation, StepId};
use catallax_shapes::{Isometry, Point3};
use catallax_topology::{BodyId, FaceId, Loop, Model, transformed_body};

use super::{
    BodyRelation, QueryRefusal, Slack, arrangement, body_relation_within, envelope_steps,
    mark_width, query, separation::separation, touch,
};

/// What the B-rep holds of one placed part's material.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MaterialBounds {
    /// A solid holding all of the part's material: the part itself, or the
    /// body that carries a field-only region's envelope in its place.
    pub envelope: BodyId,
    /// A solid that is material throughout: the part itself, or its solid
    /// steps without the field-only ones. `None` when no material lies
    /// outside the field-only steps.
    pub core: Option<BodyId>,
}

impl MaterialBounds {
    /// A part the B-rep holds exactly.
    pub fn exact(body: BodyId) -> Self {
        Self {
            envelope: body,
            core: Some(body),
        }
    }

    /// Whether the B-rep holds the part exactly.
    pub fn is_exact(&self) -> bool {
        self.core == Some(self.envelope)
    }

    /// Both solids moved by one rigid motion, as a placed copy of the part.
    pub fn placed(&self, model: &mut Model, map: &Isometry) -> Self {
        let envelope = transformed_body(model, self.envelope, map, Clone::clone);
        let core = match self.core {
            Some(core) if core == self.envelope => Some(envelope),
            Some(core) => Some(transformed_body(model, core, map, Clone::clone)),
            None => None,
        };
        Self { envelope, core }
    }
}

/// What the B-rep holds of `step`'s material. A step that reads no
/// field-only step is exact. Otherwise its core is built into `built`'s model
/// from the Boolean steps between the field-only steps and `step`, with each
/// field-only step's material taken as empty: a union keeps the other
/// operand's core, a subtraction removes its solid tool, and an
/// intersection needs both cores. A subtraction whose tool reads a
/// field-only step, and any other step that reads one, refuses
/// `app.relation-envelope` with its name: the body of a step that subtracts
/// field-only material holds less than the material.
pub fn material_bounds(
    built: &mut Built,
    step: &StepId,
    dec: &mut Decider,
) -> Result<MaterialBounds, Refusal> {
    let Some(&body) = built.bodies.get(step) else {
        return Err(Refusal::new(
            "app.relation-step",
            format!("{step} has no body in this build"),
        ));
    };
    let envelopes = envelope_steps(built);
    if !envelopes.contains_key(step) {
        return Ok(MaterialBounds::exact(body));
    }
    if built.stand_ins.iter().any(|s| s.step == *step) {
        return Ok(MaterialBounds {
            envelope: body,
            core: None,
        });
    }
    // Every step's core: `None` is no material.
    let mut cores: BTreeMap<StepId, Option<BodyId>> = built
        .stand_ins
        .iter()
        .map(|s| (s.step.clone(), None))
        .collect();
    let steps = built.recipe().steps.clone();
    for s in &steps {
        if cores.contains_key(&s.id) || !envelopes.contains_key(&s.id) {
            continue;
        }
        let core_of = |id: &StepId| -> Option<BodyId> {
            match cores.get(id) {
                Some(core) => *core,
                None => built.bodies.get(id).copied(),
            }
        };
        let Operation::Boolean { kind, target, tool } = &s.op else {
            return Err(Refusal::new(
                "app.relation-envelope",
                format!(
                    "{} reads the field-only step {} through a {} step, whose solid core is not derived",
                    s.id,
                    envelopes[&s.id],
                    s.op.name()
                ),
            ));
        };
        if *kind == BooleanKind::Subtract && envelopes.contains_key(tool) {
            return Err(Refusal::new(
                "app.relation-envelope",
                format!(
                    "{} subtracts the field-only material of {}, so its body holds less than the material and is no outer bound",
                    s.id, envelopes[tool]
                ),
            ));
        }
        let (target_core, tool_core) = (core_of(target), core_of(tool));
        let pair = match kind {
            BooleanKind::Union => match (target_core, tool_core) {
                (Some(a), Some(b)) => Some((a, b, BoolOp::Unite)),
                (one, None) | (None, one) => {
                    cores.insert(s.id.clone(), one);
                    None
                }
            },
            BooleanKind::Subtract => match (target_core, tool_core) {
                (Some(a), Some(b)) => Some((a, b, BoolOp::Subtract)),
                (core, _) => {
                    cores.insert(s.id.clone(), core);
                    None
                }
            },
            BooleanKind::Intersect => match (target_core, tool_core) {
                (Some(a), Some(b)) => Some((a, b, BoolOp::Intersect)),
                _ => {
                    cores.insert(s.id.clone(), None);
                    None
                }
            },
        };
        if let Some((a, b, op)) = pair {
            let result = boolean(&mut built.model, a, b, op, dec).map_err(|e| e.refusal)?;
            let core = (!built.model.faces_of_body(result.body).is_empty()).then_some(result.body);
            cores.insert(s.id.clone(), core);
        }
        if s.id == *step {
            break;
        }
    }
    Ok(MaterialBounds {
        envelope: body,
        core: cores.get(step).copied().flatten(),
    })
}

/// The relation of two placed parts, each held between its envelope and its
/// core ([`MaterialBounds`]). Exact parts answer as [`super::body_relation`].
/// Otherwise the envelopes' relation and the cores' relation bound the
/// parts': a gap between the envelopes' lower end and the cores' upper end,
/// an overlap between the cores' lower end and the envelopes' upper end, and
/// contact where both touch. A pair the two relations do not settle, such
/// as cores apart while the envelopes overlap, refuses
/// `app.relation-envelope` and says which way each went.
pub fn relation_within_bounds(
    model: &Model,
    first: &MaterialBounds,
    second: &MaterialBounds,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Answer<BodyRelation>, QueryRefusal> {
    material_relation(model, first, second, &Rational::zero(), accuracy, dec)
}

/// [`relation_within_bounds`] with a contact tolerance, as
/// [`body_relation_within`] takes one.
pub fn material_relation(
    model: &Model,
    first: &MaterialBounds,
    second: &MaterialBounds,
    tolerance: &Rational,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Result<Answer<BodyRelation>, QueryRefusal> {
    let relate = |a: BodyId, b: BodyId, dec: &mut Decider| {
        body_relation_within(model, a, b, tolerance, accuracy, dec)
    };
    if first.is_exact() && second.is_exact() {
        return relate(first.envelope, second.envelope, dec);
    }
    query(model, &[first.envelope, second.envelope], || {
        let outer = relate(first.envelope, second.envelope, dec).map_err(|e| e.refusal);
        let inner = match (first.core, second.core) {
            (Some(a), Some(b)) => Some(relate(a, b, dec).map_err(|e| e.refusal)),
            _ => None,
        };
        let undecided = |why: String| {
            Err(Refusal::new(
                "app.relation-envelope",
                format!("a field-only envelope holds material the B-rep does not; {why}"),
            ))
        };
        let describe = |r: &Answered<BodyRelation>| match r {
            Ok(a) => match &a.value {
                BodyRelation::Clash { overlap } => {
                    format!(
                        "overlap [{}, {}] mm^3",
                        overlap.lo.to_decimal_bounds(6).0,
                        overlap.hi.to_decimal_bounds(6).1
                    )
                }
                BodyRelation::Clear { gap } => {
                    format!(
                        "gap [{}, {}] mm",
                        gap.lo.to_decimal_bounds(6).0,
                        gap.hi.to_decimal_bounds(6).1
                    )
                }
                BodyRelation::Contact => "contact".to_string(),
            },
            Err(r) => format!("refused {}: {}", r.code, r.detail),
        };
        let Some(inner) = inner else {
            return undecided(format!(
                "no material lies outside the field-only steps; envelopes: {}",
                describe(&outer)
            ));
        };
        let mut marks = MarkLog::new();
        for a in [&outer, &inner].into_iter().flatten() {
            marks.extend(&a.marks);
        }
        match (&outer, &inner) {
            (Ok(o), Ok(i)) => match (&o.value, &i.value) {
                (BodyRelation::Clear { gap: g }, BodyRelation::Clear { gap: h }) => {
                    let gap = Enclosure {
                        lo: g.lo.clone(),
                        hi: h.hi.clone(),
                    };
                    mark_width(
                        &mut marks,
                        &gap,
                        accuracy,
                        "minimum gap lies between the envelopes' and the cores' gaps",
                    );
                    Ok(Answer::with_marks(BodyRelation::Clear { gap }, marks))
                }
                (BodyRelation::Contact, BodyRelation::Contact) => {
                    Ok(Answer::with_marks(BodyRelation::Contact, marks))
                }
                (BodyRelation::Clash { overlap: x }, BodyRelation::Clash { overlap: y }) => {
                    let overlap = Enclosure {
                        lo: y.lo.clone(),
                        hi: x.hi.clone(),
                    };
                    mark_width(
                        &mut marks,
                        &overlap,
                        accuracy,
                        "overlap lies between the cores' and the envelopes' overlaps",
                    );
                    Ok(Answer::with_marks(BodyRelation::Clash { overlap }, marks))
                }
                _ => undecided(format!(
                    "envelopes: {}; cores: {}",
                    describe(&outer),
                    describe(&inner)
                )),
            },
            _ => undecided(format!(
                "envelopes: {}; cores: {}",
                describe(&outer),
                describe(&inner)
            )),
        }
    })
}

/// The relation of two solids, one at least with a construction distance
/// bound. Solids proven apart by more than `slack`, the two bodies' bounds
/// together, are clear. The gap's lower end is the separation less the slack;
/// its upper end is the nearest pair of boundary samples, vertices or else one
/// point inside each face, plus the slack. Nearer solids are in contact where
/// the places where they meet prove it, with the bounds of the faces there,
/// and clash where a ball larger than the slack lies inside both. Otherwise the
/// pair refuses `app.relation-construction-bound`.
pub(super) fn tolerant_relation(
    model: &Model,
    first: BodyId,
    second: BodyId,
    slack: &Slack,
    tolerance: &Rational,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<BodyRelation> {
    let Slack { total, what, .. } = slack;
    let refuse = |why: &str| {
        Err(Refusal::new(
            "app.relation-construction-bound",
            format!(
                "{what}; the definition lies within {} mm of the built faces, and {why}",
                total.to_decimal_bounds(10).1
            ),
        ))
    };
    let mut scratch = model.clone();
    let floor = separation(model, &mut scratch, first, second, true, dec)?;
    let floor = floor.filter(|f| f > total).or_else(|| {
        super::separation::passage(model, &mut scratch, first, second, dec).filter(|f| f > total)
    });
    dec.check_deadline()?;
    let mut marks = model.body(first).marks.clone();
    marks.extend(&model.body(second).marks);
    let Some(floor) = floor else {
        let bounds = slack.faces(model);
        let bound = |face: FaceId| bounds[&face].clone();
        let contact = share_no_interior(model, first, second, &bound, tolerance, dec)?;
        let Interiors::Disjoint(contact) = contact else {
            return match arrangement::deeper_than(model, [first, second], total, accuracy, dec)? {
                Some(clash) => Ok(clash),
                None => refuse("the solids are not proven apart by more than that"),
            };
        };
        let gap = if contact.touching {
            Ok(Answer::exact(Enclosure {
                lo: Rational::zero(),
                hi: Rational::zero(),
            }))
        } else {
            catallax_measure::solid_gap(model, first, second, accuracy, dec)
        };
        dec.check_deadline()?;
        // Nearer than the faces that meet are known, the parts touch as far as
        // anyone can say.
        if gap.as_ref().is_ok_and(|gap| gap.value.hi <= contact.within) {
            return Ok(touch(marks, contact.within));
        }
        return match gap {
            Ok(gap) if gap.value.lo > *total => {
                let gap = Enclosure {
                    lo: &gap.value.lo - total,
                    hi: &gap.value.hi + total,
                };
                mark_width(
                    &mut marks,
                    &gap,
                    accuracy,
                    "minimum gap of the built solids, widened by the construction bound",
                );
                Ok(Answer::with_marks(BodyRelation::Clear { gap }, marks))
            }
            _ => refuse("the gap is not proven larger than that"),
        };
    };
    let Some(nearest) = nearest_samples(&mut scratch, first, second, dec)? else {
        return refuse("no boundary sample bounds the gap from above");
    };
    let gap = Enclosure {
        lo: &floor - total,
        hi: &nearest + total,
    };
    mark_width(
        &mut marks,
        &gap,
        accuracy,
        "minimum gap is bounded by a separation and boundary samples, widened by the construction bound",
    );
    Ok(Answer::with_marks(BodyRelation::Clear { gap }, marks))
}

/// Bits of the sample enclosures, as `super::arrangement` encloses samples.
const BITS: u32 = 128;

/// Boundary points of a body: its vertices, or one point strictly inside
/// each face when it has none.
fn samples(model: &mut Model, body: BodyId, dec: &mut Decider) -> Result<Vec<[Ball; 3]>, Refusal> {
    let enclose = |p: &Point3, dec: &mut Decider| -> Result<[Ball; 3], Refusal> {
        Ok([
            dec.enclose_budgeted_at(&p.x, BITS)?,
            dec.enclose_budgeted_at(&p.y, BITS)?,
            dec.enclose_budgeted_at(&p.z, BITS)?,
        ])
    };
    let mut out = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    for face in model.faces_of_body(body) {
        for lp in &model.face(face).loops {
            let vertices: Vec<_> = match model.loop_(*lp) {
                Loop::Vertex(v) => vec![*v],
                Loop::Coedges(coedges) => coedges
                    .iter()
                    .flat_map(|c| {
                        let edge = model.edge(model.coedge(*c).edge);
                        [edge.start, edge.end]
                    })
                    .flatten()
                    .collect(),
            };
            for v in vertices {
                if seen.insert(v) {
                    let p = model.geom().position(model.vertex(v).point);
                    out.push(enclose(&p, dec)?);
                }
            }
        }
    }
    if out.is_empty() {
        for face in model.faces_of_body(body) {
            if let Ok(p) = face_point(model, face, dec) {
                out.push(enclose(&p.value, dec)?);
            }
            dec.check_deadline()?;
        }
    }
    Ok(out)
}

/// An upper bound of the distance between the nearest pair of boundary
/// samples of two bodies.
fn nearest_samples(
    model: &mut Model,
    first: BodyId,
    second: BodyId,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    let a = samples(model, first, dec)?;
    let b = samples(model, second, dec)?;
    let mut best: Option<Rational> = None;
    for p in &a {
        for q in &b {
            let square = |i: usize| (&p[i] - &q[i]).square();
            let d2 = &(&square(0) + &square(1)) + &square(2);
            if let Some(d) = d2.sqrt() {
                let hi = d.hi();
                if best.as_ref().is_none_or(|b| hi < *b) {
                    best = Some(hi);
                }
            }
        }
    }
    Ok(best)
}
