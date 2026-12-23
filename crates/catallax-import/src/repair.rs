//! Applying the repair policy: automatic closure, accepted proposals and declines.
//!
//! A repair moves whole vertices of one side of a gap onto their partners and
//! refits each planar face through its moved vertices. Both sides are tried and
//! the one that keeps every face exactly planar with the smaller movement wins.
//! The result is rebuilt and checked before anything is returned; a gap that no
//! side can close without changing a surface stays unrepaired.

use std::collections::{BTreeMap, BTreeSet};

use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use catallax_topology::{BodyId, Model};

use crate::exact::{cross, dot, is_zero, sub};
use crate::gap::{Gap, ImportOptions, decimal, measure, proposals, sqrt_enclosure};
use crate::{
    Approval, Bounds, Change, Curve, Decision, DerivativeRef, Disposition, FaceTolerance, GapKind,
    ImportRefusal, Placement, REPAIR_FORMAT, RepairRecord, Solid, SourceFormat, SourceRef,
    StepFile, Surface, Vec3, build_solid, sha256_hex,
};

/// What an import produced.
#[derive(Clone, Debug)]
pub struct Imported {
    /// Solid entity name and body, for every solid that is closed after the decisions.
    pub bodies: Vec<(String, BodyId)>,
    /// Solids still open because a gap was declined. They are not built.
    pub left_open: Vec<String>,
    /// The change record to persist beside the recipe.
    pub record: RepairRecord,
    /// Canonical bytes of the derivative, when geometry was repaired.
    pub derivative: Option<Vec<u8>>,
    // Producer-owned accepted definitions. Public repair records and entity
    // numbers alone cannot authorize a replacement correspondence.
    pub(crate) comparison: crate::correspondence::SourceSnapshot,
}

fn invalid(id: &str, detail: impl Into<String>) -> ImportRefusal {
    ImportRefusal::InvalidDecision {
        id: id.to_string(),
        detail: detail.into(),
    }
}

fn failed(id: &str, detail: impl Into<String>) -> ImportRefusal {
    ImportRefusal::ValidationFailed {
        id: id.to_string(),
        detail: detail.into(),
    }
}

/// Reads the source, applies automatic repairs and the application's decisions,
/// and builds the closed solids into `model`.
///
/// Every `ask` proposal needs a decision. Only a decline is accepted for an
/// automatic proposal, and an opening can only be declined: closing one is never
/// done. The source bytes are never changed.
pub fn apply(
    model: &mut Model,
    source: &[u8],
    name: &str,
    options: &ImportOptions,
    decisions: &[Decision],
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    apply_source(
        model,
        SourceFormat::Step,
        source,
        name,
        options,
        decisions,
        step,
    )
}

/// [`apply`] for a source in either exchange format. The repair, record and
/// any repaired derivative are the same; a derivative is always STEP.
///
/// Both the exact attempt and the cleaned retry build into a scratch copy of
/// the caller's model. A failed attempt is discarded whole, so it commits
/// nothing; only a successful candidate is copied back into `model`.
///
/// Where a curved face meets another at points no decimal can hold, every
/// attempt rebuilds the file's rounded edges and vertices there on the faces'
/// exact carriers, within 1 nm of the written ones. The carriers are the file's
/// own, so this changes nothing the file defines and adds nothing to the record.
///
/// A file none of these admits, whose flats and cylinders miss their own
/// vertices, has them refitted through those vertices within the tolerance the
/// file states. The record then bounds the movement of every face that moved.
pub fn apply_source(
    model: &mut Model,
    format: SourceFormat,
    source: &[u8],
    name: &str,
    options: &ImportOptions,
    decisions: &[Decision],
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    // Every attempt below may rebuild rounded vertices and edges on their
    // exact carriers; see `build::derived`.
    let _rebuild = crate::build::derived::scope();
    // The faces are checked before the repairs and again by the build. Their
    // pairs are proved once.
    let _verdicts = crate::intersect::verdict_scope();
    let sha = sha256_hex(source);
    let mut candidate = model.clone();
    let exact = format.read(source).and_then(|file| {
        apply_file(
            &mut candidate,
            file,
            &sha,
            name,
            options,
            decisions,
            step,
            Attempt::Written,
        )
    });
    let error = match exact {
        Ok(imported) => {
            *model = candidate;
            return Ok(imported);
        }
        Err(error) if crate::clean::retries(&error) => error,
        exact => return exact,
    };
    // Keep the established cleanup first, including its records and work.
    let cleaned = crate::clean::read(format, source)
        .ok()
        .flatten()
        .and_then(|(file, cleaned)| {
            let (moved, feature) = crate::clean::bound(&file, &cleaned)?;
            (moved <= crate::gap::auto_cap()
                && &(&moved * &moved) * &Rational::from_i64(100) <= feature)
                .then_some((file, moved, feature))
        });
    if let Some((file, moved, feature)) = &cleaned {
        let mut candidate = model.clone();
        if let Ok(imported) = apply_file(
            &mut candidate,
            file.clone(),
            &sha,
            name,
            options,
            decisions,
            step,
            Attempt::Cleaned {
                moved: moved.clone(),
                feature: feature.clone(),
            },
        )
            // Two movements are never added up: a cleanup that answers a refused
            // planar repair must leave no planar repair to make.
            && (!matches!(error, ImportRefusal::PlanarRepairNotVerified { .. })
                || imported.record.source_incidence.is_empty())
        {
            *model = candidate;
            return Ok(imported);
        }
    }
    if let Ok(file) = format.read(source)
        && let Some(prepared) = crate::cylinder_radius::prepare(&file)?
    {
        let mut candidate = model.clone();
        let mut imported = apply_file(
            &mut candidate,
            prepared.file.clone(),
            &sha,
            name,
            options,
            decisions,
            step,
            Attempt::Written,
        ).map_err(|error| match error {
            ImportRefusal::ResourceLimit => error,
            error => failed(&prepared.record.face, format!(
                "cylinder radius candidate with {} mm whole-face bound did not certify: {error:?}",
                prepared.tolerance.deviation_upper_mm,
            )),
        })?;
        for (_, body) in &imported.bodies {
            if candidate.body(*body).kind == catallax_topology::BodyKind::Surface {
                continue;
            }
            let measured = volume(
                &candidate,
                *body,
                &Accuracy::default(),
                &mut crate::request::decider(),
            )
            .map_err(|_| {
                failed(
                    &prepared.record.face,
                    "the repaired volume could not be measured",
                )
            })?;
            if measured.value.lo.sign() != catallax_numbers::Sign::Positive {
                return Err(failed(
                    &prepared.record.face,
                    "the repaired cylinder is inside out or empty",
                ));
            }
        }
        let derivative = canonical_bytes(&prepared.file);
        imported.record.format = crate::CYLINDER_REPAIR_FORMAT.into();
        imported.record.cylinder_radius.push(prepared.record);
        imported.record.face_tolerances.push(prepared.tolerance);
        imported.record.derivative = Some(DerivativeRef {
            sha256: sha256_hex(&derivative),
        });
        imported.derivative = Some(derivative);
        *model = candidate;
        return Ok(imported);
    }
    // The written file is refitted first, then the cleaned one, whose own
    // movement counts towards the same limit.
    let written = format
        .read(source)
        .ok()
        .map(|file| (file, Rational::zero(), None));
    let cleaned = cleaned.map(|(file, moved, feature)| (file, moved, Some(feature)));
    let readings: Vec<_> = written.into_iter().chain(cleaned).collect();
    // Vertices that no refitted flat or cylinder holds are placed where their
    // edges and faces meet, once keeping every vertex has failed.
    for placed in [false, true] {
        for (file, moved, feature) in &readings {
            if format != SourceFormat::Step {
                break;
            }
            let attempt = catallax_numbers::refund_on_refusal(|| {
                let tolerances = refit_file(file, source, moved, placed).ok_or(())?;
                let mut candidate = model.clone();
                let imported = apply_file(
                    &mut candidate,
                    file.clone(),
                    &sha,
                    name,
                    options,
                    decisions,
                    step,
                    Attempt::Refitted {
                        tolerances,
                        cleaned: feature.clone().map(|feature| (moved.clone(), feature)),
                    },
                )
                .map_err(|_| ())?;
                Ok::<_, ()>((candidate, imported))
            });
            if let Ok((candidate, imported)) = attempt {
                *model = candidate;
                return Ok(imported);
            }
        }
    }
    Err(error)
}

/// Refits every solid of `file` that misses its own vertices, for the builds
/// of the open scope, and gives the movement of each face. `None` unless every
/// miss is refitted within the tolerance the file states, counting the distance
/// a cleanup already `moved` its faces. With `placed`, a vertex no refitted
/// face holds goes where its edges and faces meet. Refits of an earlier attempt
/// are dropped first, and none is kept unless every one succeeds.
fn refit_file(
    file: &StepFile,
    source: &[u8],
    moved: &Rational,
    placed: bool,
) -> Option<Vec<FaceTolerance>> {
    if !file.surface_models.is_empty() {
        return None;
    }
    crate::build::derived::forget_refits();
    let missing: Vec<&Solid> = file
        .solids
        .iter()
        .filter(|solid| {
            crate::build::check_incidence(solid).is_err()
                || (placed && crate::build::lacks_conics(solid))
        })
        .collect();
    if missing.is_empty() {
        return None;
    }
    let stated = crate::recognize::stated_tolerance_mm(source)?;
    let mut dec = crate::request::decider();
    let refits = missing
        .into_iter()
        .map(|solid| {
            let refit = crate::build::refit::refit(solid, &stated, moved, placed, &mut dec)?;
            Some((solid, refit))
        })
        .collect::<Option<Vec<_>>>()?;
    let mut tolerances = Vec::new();
    for (solid, refit) in refits {
        crate::build::derived::keep_refit(&solid.faces, refit.derived);
        tolerances.extend(refit.tolerances);
    }
    Some(tolerances)
}

/// Which reading of a source [`apply_file`] is given.
pub(crate) enum Attempt {
    /// The written file, for a caller that continues a refusal numerically.
    Continued,
    /// The written file, or one with a cylinder's radius repaired.
    Written,
    /// A binary-noise cleanup, with its proven movement and squared feature
    /// size, recorded for every face.
    Cleaned { moved: Rational, feature: Rational },
    /// The written or cleaned file, whose solids were refitted for this scope,
    /// with the movement of each refitted face and the cleanup's own.
    Refitted {
        tolerances: Vec<FaceTolerance>,
        cleaned: Option<(Rational, Rational)>,
    },
}

/// The repair of one read source.
#[allow(clippy::too_many_arguments)]
pub(crate) fn apply_file(
    model: &mut Model,
    file: StepFile,
    sha: &str,
    name: &str,
    options: &ImportOptions,
    decisions: &[Decision],
    step: Option<&StepId>,
    attempt: Attempt,
) -> Result<Imported, ImportRefusal> {
    let sha = sha.to_string();
    let prepared = if matches!(attempt, Attempt::Refitted { .. }) {
        // The refit already put every flat through its vertices.
        crate::planar_incidence::Prepared {
            file: file.clone(),
            methods: BTreeMap::new(),
            plans: Vec::new(),
        }
    } else {
        crate::planar_incidence::prepare(&file, &sha)?
    };
    // A solid with no gap to close must be built as it stands, so an edge off
    // its face refuses it whatever the face pairs do. That costs little to
    // find. The pair proofs of near-tangent faces can cost the whole allowance,
    // which the cleanup and the refit still need.
    if matches!(attempt, Attempt::Written | Attempt::Cleaned { .. })
        && measure(&prepared.file, &options.search_radius_mm).is_ok_and(|gaps| gaps.is_empty())
    {
        prepared
            .file
            .solids
            .iter()
            .try_for_each(crate::build::check_incidence)?;
    }
    crate::check_self_intersection(&prepared.file)?;
    let gaps = measure(&prepared.file, &options.search_radius_mm)?;
    let props = proposals(&prepared.file, &sha, &gaps);

    let mut by_id: BTreeMap<&str, &Decision> = BTreeMap::new();
    for d in decisions {
        let id = match d {
            Decision::Accept { id, .. } | Decision::Decline { id } => id.as_str(),
        };
        if !props.iter().any(|p| p.id == id) && !prepared.plans.iter().any(|p| p.proposal.id == id)
        {
            return Err(invalid(id, "no such proposal"));
        }
        if by_id.insert(id, d).is_some() {
            return Err(invalid(id, "decided twice"));
        }
    }

    let mut incidence_declined = BTreeSet::new();
    for plan in &prepared.plans {
        match by_id.get(plan.proposal.id.as_str()) {
            Some(Decision::Decline { .. }) => {
                incidence_declined.insert(plan.solid);
            }
            Some(Decision::Accept { .. }) => {
                return Err(invalid(
                    &plan.proposal.id,
                    "automatic planar repairs take no acceptance; only a decline",
                ));
            }
            None => {}
        }
    }

    // What each gap asks for: Some(tolerance, approver) to repair, None for a decline.
    struct Plan {
        repair: Option<(Rational, Option<String>)>,
    }
    let mut plans = Vec::new();
    for (p, gap) in props.iter().zip(&gaps) {
        let plan = if incidence_declined.contains(&gap.solid) {
            if matches!(by_id.get(p.id.as_str()), Some(Decision::Accept { .. })) {
                return Err(invalid(
                    &p.id,
                    "the solid's planar incidence repair was declined",
                ));
            }
            Plan { repair: None }
        } else {
            match (by_id.get(p.id.as_str()), p.disposition) {
                (Some(Decision::Decline { .. }), _) => Plan { repair: None },
                (None, Disposition::Auto) => Plan {
                    repair: Some((crate::gap::auto_cap(), None)),
                },
                (None, Disposition::Ask) => return Err(invalid(&p.id, "needs a decision")),
                (Some(Decision::Accept { .. }), Disposition::Auto) => {
                    return Err(invalid(
                        &p.id,
                        "automatic repairs take no acceptance; only a decline",
                    ));
                }
                (
                    Some(Decision::Accept {
                        tolerance_mm,
                        approver,
                        ..
                    }),
                    Disposition::Ask,
                ) => {
                    if gap.kind != GapKind::SeamClose {
                        return Err(invalid(
                            &p.id,
                            "closing an opening is not supported; decline",
                        ));
                    }
                    let tol = Rational::parse(tolerance_mm)
                        .map_err(|_| invalid(&p.id, "tolerance is not a decimal"))?;
                    let (_, hi) = sqrt_enclosure(&gap.d2);
                    if tol.to_decimal_exact().is_none() {
                        return Err(invalid(
                            &p.id,
                            "tolerance must have an exact decimal representation",
                        ));
                    }
                    if tol < hi {
                        return Err(invalid(&p.id, "tolerance is below the measured distance"));
                    }
                    if approver.is_empty() {
                        return Err(invalid(&p.id, "an approver is required"));
                    }
                    Plan {
                        repair: Some((tol, Some(approver.clone()))),
                    }
                }
            }
        };
        plans.push(plan);
    }

    // Incidence plans share vertices. A declined dependent repair leaves that
    // whole solid unchanged, rather than persisting a partly certified derivative.
    for (gap, plan) in gaps.iter().zip(&plans) {
        if prepared.methods.contains_key(&gap.solid) && plan.repair.is_none() {
            incidence_declined.insert(gap.solid);
        }
    }
    for (gap, plan) in gaps.iter().zip(&mut plans) {
        if incidence_declined.contains(&gap.solid) {
            plan.repair = None;
        }
    }

    // Repair per solid on a working copy.
    let crate::planar_incidence::Prepared {
        file: mut work,
        methods,
        plans: incidence_plans,
    } = prepared;
    let has_incidence = !incidence_plans.is_empty();
    let mut changes = Vec::new();
    let mut open = incidence_declined.clone();
    let mut repaired: BTreeSet<usize> = methods
        .keys()
        .copied()
        .filter(|i| !incidence_declined.contains(i))
        .collect();
    for plan in &incidence_plans {
        let declined = incidence_declined.contains(&plan.solid);
        if declined {
            work.solids[plan.solid] = file.solids[plan.solid].clone();
        }
        changes.push(Change {
            id: plan.proposal.id.clone(),
            entities: plan.proposal.entities.clone(),
            kind: GapKind::PlanarIncidence,
            bounds_before: bounds(&file.solids[plan.solid]),
            bounds_after: bounds(&work.solids[plan.solid]),
            max_movement_mm: if declined {
                "0".into()
            } else {
                plan.record.vertex_movement_upper_mm.clone()
            },
            tolerance_mm: crate::AUTO_CAP_MM.to_string(),
            reason: if declined {
                "planar repair left unapplied because a linked repair was declined".into()
            } else {
                plan.proposal.reason.clone()
            },
            approval: if declined {
                Approval::Declined
            } else {
                Approval::Automatic
            },
            approver: None,
        });
    }
    for ((p, gap), plan) in props.iter().zip(&gaps).zip(&plans) {
        let before = bounds(if methods.contains_key(&gap.solid) {
            &work.solids[gap.solid]
        } else {
            &file.solids[gap.solid]
        });
        let (movement, after, approval, approver, tol) = match &plan.repair {
            None => {
                open.insert(gap.solid);
                (
                    Rational::zero(),
                    before.clone(),
                    Approval::Declined,
                    None,
                    Rational::parse(&p.tolerance_mm).expect("decimal"),
                )
            }
            Some((tol, approver)) => {
                let (solid, move2) =
                    best_repair(&work.solids[gap.solid], gap).map_err(|detail| {
                        failed(
                            &p.id,
                            format!("gap {} ({}): {detail}", p.id, p.entities.join(", ")),
                        )
                    })?;
                if move2 > tol * tol {
                    return Err(failed(&p.id, "measured movement exceeds the tolerance"));
                }
                work.solids[gap.solid] = solid;
                repaired.insert(gap.solid);
                let after = bounds(&work.solids[gap.solid]);
                (
                    move2,
                    after,
                    if approver.is_some() {
                        Approval::User
                    } else {
                        Approval::Automatic
                    },
                    approver.clone(),
                    tol.clone(),
                )
            }
        };
        let (_, hi) = sqrt_enclosure(&movement);
        changes.push(Change {
            id: p.id.clone(),
            entities: p.entities.clone(),
            kind: p.kind,
            bounds_before: before,
            bounds_after: after,
            max_movement_mm: decimal(&hi),
            tolerance_mm: decimal(&tol),
            reason: match approval {
                Approval::Declined if incidence_declined.contains(&gap.solid) => {
                    "left unapplied because a linked planar repair was declined".into()
                }
                Approval::Declined => format!("declined: {}", p.reason),
                Approval::User => format!("approved: {}", p.reason),
                Approval::Automatic => p.reason.clone(),
            },
            approval,
            approver,
        });
    }

    // Refit and validate every repaired solid, then build the closed ones.
    let mut bodies = Vec::new();
    let mut face_tolerances = Vec::new();
    let mut source_incidence = Vec::new();
    let mut left_open = Vec::new();
    let mut built_model = model.clone();
    for (si, solid) in work.solids.iter().enumerate() {
        if open.contains(&si) {
            left_open.push(solid.name.clone());
            continue;
        }
        if let Some(method) = methods.get(&si) {
            let (bounds, source_bounds) =
                crate::deviation::certify_incidence(&file.solids[si], solid, *method)?;
            face_tolerances.extend(bounds);
            source_incidence.extend(source_bounds);
        } else if repaired.contains(&si) {
            let cap = gaps
                .iter()
                .zip(&plans)
                .filter(|(gap, _)| gap.solid == si)
                .filter_map(|(_, plan)| plan.repair.as_ref().map(|(tol, _)| tol.clone()))
                .max()
                .expect("repaired solid has an approval");
            face_tolerances.extend(
                crate::deviation::certify(&file.solids[si], solid, &cap)
                    .map_err(|detail| failed(&solid.name, detail))?,
            );
        }
        let first = props
            .iter()
            .zip(&gaps)
            .find(|(_, g)| g.solid == si)
            .map(|(p, _)| p.id.clone())
            .or_else(|| {
                incidence_plans
                    .iter()
                    .find(|p| p.solid == si)
                    .map(|p| p.proposal.id.clone())
            });
        if let Some(id) = &first {
            let mut scratch = Model::new();
            let body = build_solid(&mut scratch, solid, None).map_err(|e| match e {
                e @ ImportRefusal::SelfIntersecting { .. } => e,
                e => failed(id, format!("the repaired solid is not valid: {e:?}")),
            })?;
            let v = volume(
                &scratch,
                body,
                &Accuracy::default(),
                &mut crate::request::decider(),
            )
            .map_err(|_| failed(id, "the repaired volume could not be measured"))?;
            if v.value.lo.sign() != catallax_numbers::Sign::Positive {
                return Err(failed(id, "the repaired solid is inside out or empty"));
            }
        }
        // Rim-defined cones carry their certified deviation as a local tolerance.
        face_tolerances.extend(crate::cone::tolerances(solid)?);
        bodies.push((
            solid.name.clone(),
            build_solid(&mut built_model, solid, step)?,
        ));
    }

    for surface in &work.surface_models {
        bodies.push((
            surface.name.clone(),
            crate::build_surface_model(&mut built_model, surface, step)?,
        ));
    }

    let (refits, cleaned) = match attempt {
        Attempt::Continued | Attempt::Written => (Vec::new(), None),
        Attempt::Cleaned { moved, feature } => (Vec::new(), Some((moved, feature))),
        Attempt::Refitted {
            tolerances,
            cleaned,
        } => (tolerances, cleaned),
    };
    let refitted: BTreeSet<String> = refits.iter().map(|t| t.solid.clone()).collect();
    if let Some((moved, feature)) = &cleaned {
        // Outward: the recorded bound is never below the proven movement.
        let upper = moved.to_decimal_bounds(20).1;
        for solid in &work.solids {
            for face in &solid.faces {
                if refits
                    .iter()
                    .any(|t| t.solid == solid.name && t.face == face.name)
                {
                    continue;
                }
                face_tolerances.push(crate::FaceTolerance {
                    solid: solid.name.clone(),
                    face: face.name.clone(),
                    deviation_lower_mm: "0".into(),
                    deviation_upper_mm: upper.clone(),
                    approved_tolerance_mm: decimal(&crate::gap::auto_cap()),
                    feature_size_squared_mm2: feature.to_string(),
                });
            }
        }
    }
    face_tolerances.extend(refits);
    let derivative = (!repaired.is_empty() || cleaned.is_some()).then(|| canonical_bytes(&work));
    let record = RepairRecord {
        format: if has_incidence {
            crate::INCIDENCE_REPAIR_FORMAT
        } else {
            REPAIR_FORMAT
        }
        .to_string(),
        source: SourceRef {
            name: name.to_string(),
            sha256: sha,
        },
        derivative: derivative.as_ref().map(|b| DerivativeRef {
            sha256: sha256_hex(b),
        }),
        changes,
        face_tolerances,
        source_incidence,
        cylinder_radius: Vec::new(),
        iges_repair: None,
    };
    crate::request::decider()
        .check_deadline()
        .map_err(|_| ImportRefusal::ResourceLimit)?;
    let comparison = crate::correspondence::SourceSnapshot::new(
        record.source.sha256.clone(),
        work,
        &bodies,
        &left_open,
        &refitted,
        &built_model,
    );
    *model = built_model;
    Ok(Imported {
        bodies,
        left_open,
        record,
        derivative,
        comparison,
    })
}

fn bounds(solid: &Solid) -> Bounds {
    let mut lo: Option<Vec3> = None;
    let mut hi: Option<Vec3> = None;
    for face in &solid.faces {
        for bound in &face.loops {
            for e in &bound.edges {
                for p in [&e.start.point, &e.end.point] {
                    let l = lo.get_or_insert_with(|| p.clone());
                    let h = hi.get_or_insert_with(|| p.clone());
                    for i in 0..3 {
                        if p[i] < l[i] {
                            l[i] = p[i].clone();
                        }
                        if p[i] > h[i] {
                            h[i] = p[i].clone();
                        }
                    }
                }
            }
        }
    }
    let text = |v: Option<Vec3>| -> [String; 3] {
        v.map(|v| v.map(|c| c.to_decimal_exact().unwrap_or_else(|| c.to_string())))
            .unwrap_or_else(|| std::array::from_fn(|_| "0".to_string()))
    };
    [text(lo), text(hi)]
}

/// Tries moving each side of the gap and returns the valid repair that moves least.
///
/// Fewer changed surfaces wins first, so a seam is closed by extending faces along
/// their own surfaces where that works; smaller movement breaks ties.
fn best_repair(solid: &Solid, gap: &Gap) -> Result<(Solid, Rational), String> {
    let mut best: Option<(Solid, Rational, usize)> = None;
    let mut last = String::new();
    for mover in [0u8, 1u8] {
        match try_move(solid, gap, mover) {
            Ok((s, move2)) => {
                let changed = s
                    .faces
                    .iter()
                    .zip(&solid.faces)
                    .filter(|(a, b)| !same_surface(&a.surface, &b.surface))
                    .count();
                if best
                    .as_ref()
                    .is_none_or(|(_, m, c)| (changed, &move2) < (*c, m))
                {
                    best = Some((s, move2, changed));
                }
            }
            Err(e) => last = e,
        }
    }
    best.map(|(s, m, _)| (s, m)).ok_or(last)
}

fn same_surface(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Plane(a), Surface::Plane(b)) => {
            is_zero(&cross(&a.axis, &b.axis)) && dot(&sub(&a.origin, &b.origin), &b.axis).is_zero()
        }
        _ => a == b,
    }
}

fn try_move(solid: &Solid, gap: &Gap, mover: u8) -> Result<(Solid, Rational), String> {
    // Two-colour the faces joined by paired edges.
    let mut color: BTreeMap<usize, u8> = BTreeMap::new();
    let mut changed = true;
    if let Some(p) = gap.pairs.first() {
        color.insert(p.a.face, 0);
    }
    while changed {
        changed = false;
        for p in &gap.pairs {
            for (x, y) in [(p.a.face, p.b.face), (p.b.face, p.a.face)] {
                if let Some(&c) = color.get(&x) {
                    match color.get(&y) {
                        None => {
                            color.insert(y, 1 - c);
                            changed = true;
                        }
                        Some(&d) if d == c => {
                            return Err(
                                "the faces around the gap cannot be split into two sides".into()
                            );
                        }
                        _ => {}
                    }
                }
            }
        }
    }
    let mut moves: BTreeMap<Vec3, Vec3> = BTreeMap::new();
    for p in &gap.pairs {
        for (x, y) in [(&p.a.from, &p.b.to), (&p.a.to, &p.b.from)] {
            let (from, to) = if color[&p.a.face] == mover {
                (x, y)
            } else {
                (y, x)
            };
            if let Some(prev) = moves.insert(from.clone(), to.clone())
                && prev != *to
            {
                return Err("a vertex has two different partners".into());
            }
        }
    }
    let mut out = solid.clone();
    let mut move2 = Rational::zero();
    for (from, to) in &moves {
        let d = sub(from, to);
        move2 = move2.max(dot(&d, &d));
    }
    for (fi, face) in out.faces.iter_mut().enumerate() {
        let touched = face
            .loops
            .iter()
            .flat_map(|l| &l.edges)
            .any(|e| moves.contains_key(&e.start.point) || moves.contains_key(&e.end.point));
        if let Some(&c) = color.get(&fi)
            && c != mover
            && touched
        {
            return Err("a moved vertex belongs to a face on the other side".into());
        }
        if !touched {
            continue;
        }
        for bound in &mut face.loops {
            for e in &mut bound.edges {
                let moved = moves.contains_key(&e.start.point) || moves.contains_key(&e.end.point);
                for v in [&mut e.start, &mut e.end] {
                    if let Some(to) = moves.get(&v.point) {
                        v.point = to.clone();
                    }
                }
                if moved {
                    let Curve::Line(origin, dir) = &mut e.curve else {
                        return Err(format!(
                            "curved edge {} would have to move; curved gaps are outside the first path",
                            e.edge
                        ));
                    };
                    let d = sub(&e.end.point, &e.start.point);
                    if is_zero(&d) {
                        return Err("an edge would collapse".into());
                    }
                    *origin = e.start.point.clone();
                    *dir = if e.curve_same_sense { d } else { d.map(|c| -c) };
                }
            }
        }
        refit(face)?;
    }
    // Edges are shared by name across faces; keep every occurrence consistent.
    let mut edges: BTreeMap<String, (Vec3, Vec3)> = BTreeMap::new();
    for face in &out.faces {
        for e in face.loops.iter().flat_map(|l| &l.edges) {
            let ends = (e.start.point.clone(), e.end.point.clone());
            if let Some(prev) = edges.insert(e.edge.clone(), ends.clone())
                && prev != ends
            {
                return Err("an edge shared by faces would end in two places".into());
            }
        }
    }
    Ok((out, move2))
}

/// Refits a planar face through its current vertices, which must stay coplanar.
pub(crate) fn refit(face: &mut crate::Face) -> Result<(), String> {
    let Surface::Plane(old) = &face.surface else {
        return Err(format!(
            "curved face {} would have to move; curved gaps are outside the first path",
            face.name
        ));
    };
    let points: Vec<Vec3> = face
        .loops
        .iter()
        .flat_map(|l| &l.edges)
        .flat_map(|e| [e.start.point.clone(), e.end.point.clone()])
        .collect();
    let p0 = points[0].clone();
    let Some(p1) = points.iter().find(|p| **p != p0).cloned() else {
        return Err("a face would collapse".into());
    };
    let Some(normal) = points
        .iter()
        .map(|p| cross(&sub(&p1, &p0), &sub(p, &p0)))
        .find(|n| !is_zero(n))
    else {
        return Err("a face would collapse to a line".into());
    };
    if points.iter().any(|p| !dot(&sub(p, &p0), &normal).is_zero()) {
        return Err("the moved vertices of a face are no longer coplanar".into());
    }
    let sign = dot(&normal, &old.axis);
    let axis = if sign.sign() == catallax_numbers::Sign::Negative {
        normal.map(|c| -c)
    } else if sign.is_zero() {
        return Err("a face would turn through a right angle".into());
    } else {
        normal
    };
    let ref_dir = if dot(&old.ref_dir, &axis).is_zero() {
        old.ref_dir.clone()
    } else {
        sub(&p1, &p0)
    };
    face.surface = Surface::Plane(Placement {
        origin: p0,
        axis,
        ref_dir,
    });
    Ok(())
}

fn v3(v: &Vec3) -> String {
    format!("{} {} {}", v[0], v[1], v[2])
}

fn placement(p: &Placement) -> String {
    format!("{}|{}|{}", v3(&p.origin), v3(&p.axis), v3(&p.ref_dir))
}

fn spline_numbers(values: &[Rational]) -> String {
    values
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",")
}
fn spline_points(values: &[Vec3]) -> String {
    values.iter().map(v3).collect::<Vec<_>>().join(";")
}
fn spline_flags(values: &[Option<bool>]) -> String {
    values
        .iter()
        .map(|v| match v {
            Some(true) => "T",
            Some(false) => "F",
            None => "U",
        })
        .collect::<Vec<_>>()
        .join(",")
}

/// Canonical text of recognised data: the bytes the derivative hash covers.
pub fn canonical_bytes(file: &StepFile) -> Vec<u8> {
    let mut out = String::from("catallax-import-derivative/1\n");
    out.push_str(&format!("unit {}\n", file.mm_per_unit));
    for solid in &file.solids {
        out.push_str(&format!("solid {}\n", solid.name));
        canonical_faces(&mut out, &solid.faces);
        for start in &solid.voids {
            out.push_str(&format!("void {start}\n"));
        }
    }
    for surface in &file.surface_models {
        out.push_str(&format!("surface {}\n", surface.name));
        for shell in &surface.shells {
            out.push_str(&format!("shell {} {}\n", shell.name, shell.closed));
            canonical_faces(&mut out, &shell.faces);
        }
    }
    out.into_bytes()
}

fn canonical_faces(out: &mut String, faces: &[crate::Face]) {
    for face in faces {
        let surface = match &face.surface {
            Surface::Retained(source) => format!("retained {}", source.identity()),
            Surface::Plane(p) => format!("plane {}", placement(p)),
            Surface::Cylinder(p, r) => format!("cylinder {} {r}", placement(p)),
            Surface::Cone45(p, r) => format!("cone45 {} {r}", placement(p)),
            Surface::Cone(p, r, a) => format!(
                "cone {} {r} {} {}",
                placement(p),
                a.value,
                if a.degrees { "deg" } else { "rad" }
            ),
            Surface::Sphere(p, r) => format!("sphere {} {r}", placement(p)),
            Surface::Torus(p, a, b) => format!("torus {} {a} {b}", placement(p)),
            Surface::TorusSheet(p, a, b) => format!("torus-sheet {} {a} {b}", placement(p)),
            Surface::BSpline(s) => format!(
                "spline {} {} {} {} {} {}|{}",
                s.geometry.degrees()[0],
                s.geometry.degrees()[1],
                spline_numbers(s.geometry.knots()[0]),
                spline_numbers(s.geometry.knots()[1]),
                spline_points(s.geometry.controls()),
                spline_numbers(s.geometry.weights()),
                spline_flags(&[s.closed[0], s.closed[1], s.self_intersect])
            ),
        };
        out.push_str(&format!(
            "face {} {} {surface}\n",
            face.name, face.same_sense
        ));
        for bound in &face.loops {
            out.push_str(&format!("bound {} {}\n", bound.outer, bound.orientation));
            if let Some(v) = &bound.vertex {
                out.push_str(&format!("vertex {}|{}\n", v.name, v3(&v.point)));
            }
            for e in &bound.edges {
                let curve = match &e.curve {
                    Curve::Retained(source) => format!("retained {}", source.identity()),
                    Curve::Line(o, d) => format!("line {}|{}", v3(o), v3(d)),
                    Curve::Circle(p, r) => format!("circle {} {r}", placement(p)),
                    Curve::Ellipse(p, a, b) => format!("ellipse {} {a} {b}", placement(p)),
                    Curve::Hyperbola(p, a, b) => {
                        format!("hyperbola {} {a} {b}", placement(p))
                    }
                    Curve::BSpline(c) => format!(
                        "spline {} {} {} {}|{}",
                        c.geometry.degree(),
                        spline_numbers(c.geometry.knots()),
                        spline_points(c.geometry.controls()),
                        spline_numbers(c.geometry.weights()),
                        spline_flags(&[c.closed, c.self_intersect])
                    ),
                };
                out.push_str(&format!(
                    "edge {} {} {} {}|{} {}|{} {curve}\n",
                    e.edge,
                    e.forward,
                    e.curve_same_sense,
                    e.start.name,
                    v3(&e.start.point),
                    e.end.name,
                    v3(&e.end.point)
                ));
            }
        }
    }
}

/// Rebuilds a STEP import from the source bytes and a persisted record.
///
/// [`rebuild_source`] for [`SourceFormat::Step`]. The format is given by the
/// caller, never guessed from the bytes or the file name.
pub fn rebuild(
    model: &mut Model,
    source: &[u8],
    options: &ImportOptions,
    record: &RepairRecord,
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    rebuild_source(model, SourceFormat::Step, source, options, record, step)
}

/// Rebuilds an import in `format` from the source bytes and a persisted record.
///
/// The record's approvals become the decisions, the repair runs again through
/// the same reader as the original import, and the result must reproduce the
/// record exactly, derivative hash included. Bytes that are not the recorded
/// source are a hash mismatch, as is a derivative that differs from the
/// recorded one. The record itself carries no format, so the caller names it.
pub fn rebuild_source(
    model: &mut Model,
    format: SourceFormat,
    source: &[u8],
    options: &ImportOptions,
    record: &RepairRecord,
    step: Option<&StepId>,
) -> Result<Imported, ImportRefusal> {
    // An IGES repair replays by reopening the source under its own policy.
    match (&record.iges_repair, format) {
        (Some(iges), SourceFormat::Iges) if record.format == crate::IGES_REPAIR_FORMAT => {
            let opened = crate::iges_repair::reopen_iges(source, iges, &Decider::default())?;
            let imported = crate::iges_repair::imported(model, opened, step)?;
            if imported.record != *record {
                return Err(failed("", "the record does not match the repair"));
            }
            return Ok(imported);
        }
        (None, _) if record.format != crate::IGES_REPAIR_FORMAT => {}
        _ => {
            return Err(ImportRefusal::Malformed {
                detail: "an IGES repair record replays only its IGES source".into(),
            });
        }
    }
    if record.format != REPAIR_FORMAT
        && record.format != crate::INCIDENCE_REPAIR_FORMAT
        && record.format != crate::CYLINDER_REPAIR_FORMAT
    {
        return Err(ImportRefusal::Malformed {
            detail: format!("unknown repair record format `{}`", record.format),
        });
    }
    let actual = sha256_hex(source);
    if actual != record.source.sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: record.source.sha256.clone(),
            actual,
        });
    }
    let decisions: Vec<Decision> = record
        .changes
        .iter()
        .filter_map(|c| match c.approval {
            Approval::Automatic => None,
            Approval::Declined => Some(Decision::Decline { id: c.id.clone() }),
            Approval::User => Some(Decision::Accept {
                id: c.id.clone(),
                tolerance_mm: c.tolerance_mm.clone(),
                approver: c.approver.clone().unwrap_or_default(),
            }),
        })
        .collect();
    let mut built_model = model.clone();
    let imported = apply_source(
        &mut built_model,
        format,
        source,
        &record.source.name,
        options,
        &decisions,
        step,
    )?;
    if imported.record.format != record.format {
        return Err(failed(
            "",
            "the record format does not match its source repair",
        ));
    }
    let hash = |r: &RepairRecord| r.derivative.as_ref().map(|d| d.sha256.clone());
    if hash(&imported.record) != hash(record) {
        return Err(ImportRefusal::HashMismatch {
            expected: hash(record).unwrap_or_else(|| "none".into()),
            actual: hash(&imported.record).unwrap_or_else(|| "none".into()),
        });
    }
    if let Some(change) = record
        .changes
        .iter()
        .zip(&imported.record.changes)
        .find(|(a, b)| a != b)
    {
        return Err(failed(&change.0.id, "the record does not match the repair"));
    }
    if record.changes.len() != imported.record.changes.len() {
        return Err(failed("", "the record lists a different set of gaps"));
    }
    if record.face_tolerances != imported.record.face_tolerances {
        return Err(failed("", "the local tolerances do not match the repair"));
    }
    if record.source_incidence != imported.record.source_incidence {
        return Err(failed(
            "",
            "the source-incidence bounds do not match the repair",
        ));
    }
    if record.cylinder_radius != imported.record.cylinder_radius {
        return Err(failed(
            "",
            "the cylinder source interpretation does not match the repair",
        ));
    }
    Decider::default()
        .check_deadline()
        .map_err(|_| ImportRefusal::ResourceLimit)?;
    *model = built_model;
    Ok(imported)
}
