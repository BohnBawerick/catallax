//! One reported enclosure for independent answers on the same placed definition.
//!
//! Agreement is at the requested numeric resolution, not a proof that arbitrary
//! models have equal geometry. Callers must query the same recipe, placement and
//! density in both kernels. The reported hull encloses both values, even if the
//! underlying definitions differ within their construction bounds. Disjoint or
//! excessively wide enclosures refuse; intersecting intervals alone do not pass.

use catallax_features::Built;
pub use catallax_field::assembly::Mass;
use catallax_field::{assembly::Relation, mass};
use catallax_measure::{Accuracy, Enclosure};
use catallax_numbers::{
    Answer, Decider, OperationWork, Rational, Refusal, current_operation_work,
    operation_budget_active, with_operation_budget,
};
use catallax_topology::Model;

use crate::queries::{
    BodyRelation, MaterialBounds, QueryRefusal, query, query_refusal, relation_within_bounds,
};

/// Which proven queries supplied the reported mass.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MassSource {
    /// A B-rep mass, with the unavailable field query recorded separately.
    Brep,
    /// An independent field mass, without treating an envelope as B-rep mass.
    Field,
    /// Both independent values agree within the requested numeric widths.
    Agreed,
}

/// One reported mass with its proof source and the other route's failure.
#[derive(Clone, Debug)]
pub struct ResolvedMass {
    /// Proven grams and world centre of gravity.
    pub mass: Mass,
    /// Single-source proof or independent agreement.
    pub source: MassSource,
    /// The original refusal of the unavailable route. Absent for agreement.
    pub unavailable: Option<Refusal>,
}

/// Report one bounded value from independent queries on the same definition,
/// placement and density. Two proven values must pass [`mass_agreement`]; a
/// disagreement never falls back to either number. One proven route keeps the
/// other route's original refusal and does not claim independent agreement.
/// Callers retain their complete construction/query records, including operand
/// counts. This function performs no build and creates no arithmetic allowance.
pub fn resolve_mass(
    brep: Result<&Answer<Mass>, &Refusal>,
    field: Result<&Mass, &Refusal>,
    density: &Rational,
    accuracy: &mass::Accuracy,
) -> Result<Answer<ResolvedMass>, Refusal> {
    if density <= &Rational::zero() {
        return Err(Refusal::new(
            "assembly.density",
            "density must be positive in g/mm^3",
        ));
    }
    validate(&accuracy.volume)?;
    validate(&accuracy.centroid)?;
    let (value, source, unavailable) = match (brep, field) {
        (Ok(a), Ok(b)) => (
            mass_agreement(a, b, density, accuracy)?,
            MassSource::Agreed,
            None,
        ),
        (Ok(a), Err(r)) => (
            mass_agreement(a, &a.value, density, accuracy)?,
            MassSource::Brep,
            Some(r.clone()),
        ),
        (Err(r), Ok(b)) => (
            mass_agreement(&Answer::exact(b.clone()), b, density, accuracy)?,
            MassSource::Field,
            Some(r.clone()),
        ),
        (Err(a), Err(b)) => {
            return Err(Refusal::new(
                "assembly.mass-unresolved",
                format!("B-rep: {a}; field: {b}"),
            )
            .keeping_any(a.undecided().or_else(|| b.undecided()).cloned()));
        }
    };
    Ok(value.map(|mass| ResolvedMass {
        mass,
        source,
        unavailable,
    }))
}

/// Uniform mass of the retained B-rep without requesting inertia. A field-only
/// region envelope cannot supply mass for its lattice or gyroid material.
/// The caller's volume and centroid accuracies keep their respective units.
pub fn uniform_mass(
    built: &Built,
    density: &Rational,
    accuracy: &mass::Accuracy,
    dec: &mut Decider,
) -> Result<Answer<Mass>, QueryRefusal> {
    query(&built.model, &[built.result], || {
        if density <= &Rational::zero() {
            return Err(Refusal::new(
                "assembly.density",
                "density must be positive in g/mm^3",
            ));
        }
        validate(&accuracy.volume)?;
        validate(&accuracy.centroid)?;
        if !built.stand_ins.is_empty() {
            return Err(Refusal::new(
                "assembly.mass-envelope",
                format!(
                    "{} field-only steps have region envelopes, not material mass",
                    built.stand_ins.len()
                ),
            ));
        }
        let volume = catallax_measure::volume(&built.model, built.result, &accuracy.volume, dec)?;
        let centroid =
            catallax_measure::centroid(&built.model, built.result, &accuracy.centroid, dec)?;
        require_width(&volume.value, &accuracy.volume, "volume in mm^3")?;
        if let Some(centre) = &centroid.value {
            for (i, coordinate) in centre.iter().enumerate() {
                require_width(
                    coordinate,
                    &accuracy.centroid,
                    &format!("centre coordinate {i} in mm"),
                )?;
            }
        }
        let mut marks = volume.marks;
        marks.extend(&centroid.marks);
        Ok(Answer::with_marks(
            Mass {
                grams: Enclosure {
                    lo: &volume.value.lo * density,
                    hi: &volume.value.hi * density,
                },
                centre_of_gravity: centroid.value,
            },
            marks,
        ))
    })
}

fn validate(accuracy: &Accuracy) -> Result<(), Refusal> {
    if accuracy.relative < Rational::zero() || accuracy.absolute < Rational::zero() {
        Err(Refusal::new(
            "assembly.agreement-accuracy",
            "accuracy must be nonnegative",
        ))
    } else {
        Ok(())
    }
}

fn allowed_width(value: &Enclosure, accuracy: &Accuracy) -> Rational {
    let magnitude = if value.lo <= Rational::zero() && value.hi >= Rational::zero() {
        Rational::zero()
    } else {
        value.lo.abs().min(value.hi.abs())
    };
    accuracy
        .absolute
        .clone()
        .max(&accuracy.relative * &magnitude)
}

fn bounds(value: &Enclosure) -> String {
    format!(
        "[{}, {}]",
        value.lo.to_decimal_bounds(10).0,
        value.hi.to_decimal_bounds(10).1
    )
}

fn require_width(value: &Enclosure, accuracy: &Accuracy, quantity: &str) -> Result<(), Refusal> {
    let allowed = allowed_width(value, accuracy);
    if value.width() > allowed {
        Err(Refusal::new(
            "assembly.mass-accuracy",
            format!(
                "{quantity}: enclosure {}; width exceeds {}",
                bounds(value),
                allowed.to_decimal_bounds(10).1
            ),
        ))
    } else {
        Ok(())
    }
}

fn agreed(
    a: &Enclosure,
    b: &Enclosure,
    accuracy: &Accuracy,
    quantity: &str,
) -> Result<Enclosure, Refusal> {
    validate(accuracy)?;
    if a.lo > a.hi || b.lo > b.hi {
        return Err(Refusal::new(
            "assembly.agreement-enclosure",
            "inverted enclosure",
        ));
    }
    if a.hi < b.lo || b.hi < a.lo {
        return Err(Refusal::new(
            "assembly.disagreement",
            format!("{quantity}: B-rep {}; field {}", bounds(a), bounds(b)),
        ));
    }
    let hull = Enclosure {
        lo: a.lo.clone().min(b.lo.clone()),
        hi: a.hi.clone().max(b.hi.clone()),
    };
    let allowed = allowed_width(&hull, accuracy);
    if hull.width() > allowed {
        return Err(Refusal::new(
            "assembly.agreement-width",
            format!(
                "{quantity}: B-rep {}; field {}; combined width {} exceeds {}",
                bounds(a),
                bounds(b),
                hull.width().to_decimal_bounds(10).1,
                allowed.to_decimal_bounds(10).1
            ),
        ));
    }
    Ok(hull)
}

/// Reconcile two proven mass answers for the same density and world placement.
/// Returns one enclosure per quantity, preserving B-rep construction marks.
/// The gram accuracy is the requested volume accuracy multiplied by density.
/// A refusal in either query must be handled before calling this function.
pub fn mass_agreement(
    brep: &Answer<Mass>,
    field: &Mass,
    density: &Rational,
    accuracy: &mass::Accuracy,
) -> Result<Answer<Mass>, Refusal> {
    if density <= &Rational::zero() {
        return Err(Refusal::new(
            "assembly.density",
            "density must be positive in g/mm^3",
        ));
    }
    validate(&accuracy.volume)?;
    validate(&accuracy.centroid)?;
    let grams = agreed(
        &brep.value.grams,
        &field.grams,
        &Accuracy {
            relative: accuracy.volume.relative.clone(),
            absolute: &accuracy.volume.absolute * density,
        },
        "mass in grams",
    )?;
    let centre_of_gravity = match (&brep.value.centre_of_gravity, &field.centre_of_gravity) {
        (None, None) if grams.lo.is_zero() && grams.hi.is_zero() => None,
        (Some(a), Some(b)) if grams.lo > Rational::zero() => Some([
            agreed(&a[0], &b[0], &accuracy.centroid, "centre x in mm")?,
            agreed(&a[1], &b[1], &accuracy.centroid, "centre y in mm")?,
            agreed(&a[2], &b[2], &accuracy.centroid, "centre z in mm")?,
        ]),
        _ => {
            return Err(Refusal::new(
                "assembly.mass-centroid",
                "mass and centroid presence disagree or positive mass is unresolved",
            ));
        }
    };
    Ok(Answer::with_marks(
        Mass {
            grams,
            centre_of_gravity,
        },
        brep.marks.clone(),
    ))
}

/// Reconcile independent clash or clear results on the same placed operands.
/// A field refusal propagates unchanged. A clear answer has one bounded gap.
pub fn relation_agreement(
    brep: &Answer<BodyRelation>,
    field: &Relation,
    accuracy: &Accuracy,
) -> Result<Answer<BodyRelation>, Refusal> {
    validate(accuracy)?;
    let value = match (&brep.value, field) {
        (_, Relation::Unresolved(r)) => return Err(r.clone()),
        (BodyRelation::Clash { overlap }, Relation::Clash { .. })
            if overlap.as_ref().is_none_or(|x| x.lo > Rational::zero()) =>
        {
            brep.value.clone()
        }
        // A gap of unknown size says nothing against the field's.
        (BodyRelation::Clear { gap: None, .. }, Relation::Clear { gap })
            if gap.lo > Rational::zero() =>
        {
            brep.value.clone()
        }
        (BodyRelation::Clear { gap: Some(a), .. }, Relation::Clear { gap: b })
            if a.lo > Rational::zero() && b.lo > Rational::zero() =>
        {
            let gap = agreed(a, b, accuracy, "minimum gap in mm")?;
            BodyRelation::Clear {
                at_least: gap.lo.clone(),
                gap: Some(gap),
            }
        }
        _ => {
            return Err(Refusal::new(
                "assembly.relation-disagreement",
                format!("B-rep {:?}; field {field:?}", brep.value),
            ));
        }
    };
    Ok(Answer::with_marks(value, brep.marks.clone()))
}

/// One pair of an [`interference`] report.
#[derive(Clone, Debug)]
pub struct PairRelation {
    /// Index of the first part.
    pub first: usize,
    /// Index of the second part, after the first.
    pub second: usize,
    /// Clash, contact, a proven gap, or the typed cause the pair is
    /// unresolved.
    pub relation: Result<Answer<BodyRelation>, QueryRefusal>,
    /// The work the pair spent.
    pub work: OperationWork,
}

/// Relates every pair of placed parts in one model and lists each pair's
/// answer, never stopping at one: a pair the kernel cannot decide keeps its
/// typed refusal, which names the cause. Pairs come in order, (0, 1), (0, 2)
/// and so on, each under an allowance of `pair_work` of its own, so one
/// costly pair cannot starve the others and the report is the same on every
/// machine. Inside a caller's allowance every pair shares that allowance
/// instead.
pub fn interference(
    model: &Model,
    parts: &[MaterialBounds],
    accuracy: &Accuracy,
    pair_work: u64,
) -> Vec<PairRelation> {
    let mut report = Vec::new();
    for first in 0..parts.len() {
        for second in first + 1..parts.len() {
            let run = || {
                relation_within_bounds(
                    model,
                    &parts[first],
                    &parts[second],
                    accuracy,
                    &mut Decider::default(),
                )
            };
            let (relation, work) = if operation_budget_active() {
                let before = current_operation_work();
                let relation = run();
                let after = current_operation_work();
                let work = OperationWork {
                    used: after.used.saturating_sub(before.used),
                    exhausted: after.exhausted && !before.exhausted,
                    refunded: after.refunded.saturating_sub(before.refunded),
                    uncharged: after.uncharged.saturating_sub(before.uncharged),
                };
                (relation, work)
            } else {
                with_operation_budget(pair_work, run)
            };
            let relation = match relation {
                Ok(_) if work.exhausted => Err(query_refusal(
                    model,
                    &[parts[first].envelope, parts[second].envelope],
                    Refusal::new("application.work-limit", "aggregate query work exhausted"),
                )),
                relation => relation,
            };
            report.push(PairRelation {
                first,
                second,
                relation,
                work,
            });
        }
    }
    report
}
