//! Admission's use of the edge-gap checker: one measured, stored tolerance
//! per edge use.

use super::gap::{self, EdgeCopies, FaceCopyRef, GapCurve, GapSurface, Hints, Limits};
use super::*;
use catallax_numbers::Real;
use catallax_shapes::BSplineCurve;

/// Source: rule T4 of the tolerance rules: the stored tolerance is 1.1 times
/// the measured gap plus the measurement error. As a rational, for the one
/// case decided on an exact value.
pub(super) fn margin() -> Rational {
    Rational::from_ratio(11, 10).expect("nonzero")
}

pub(super) fn exact(value: f64) -> Result<Rational, Refusal> {
    Rational::from_f64_exact(value).ok_or_else(|| bad("trim", "an edge gap is not a finite number"))
}

/// A 128-bit upper bound of the gap at one parameter, from the exact
/// definitions. This is the evaluation admission made at every sample before
/// it measured; it now runs only where a measurement straddles the limit.
pub(super) fn upper_at(
    curve: &Curve,
    surface: &Surface,
    copy: &FaceCopyRef<'_>,
    ends: [&Rational; 2],
    t: &Rational,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let p = curve_at(curve, t, dec)?
        .ok_or_else(|| bad("unsupported", "edge has no parameter evaluator"))?;
    let at: [Real; 2] = match copy {
        FaceCopyRef::Native(copy) => {
            let point = copy.point_at(&Real::from(t.clone()), dec)?;
            [point.x, point.y]
        }
        FaceCopyRef::Linear(uv) => {
            let share = (t - ends[0]) / (ends[1] - ends[0]);
            std::array::from_fn(|axis| {
                Real::from(&uv[0][axis] + &(&share * &(&uv[1][axis] - &uv[0][axis])))
            })
        }
        FaceCopyRef::Projected => curved::parameters(surface, &p, dec)?.map(Real::from),
    };
    let q = native::point(surface, &at, dec)?;
    Ok(distance(&p, &q))
}

/// The tolerance stored for one reading (decision Q6, section 4.2 steps 7
/// and 8): 1.1 times the reported gap.
///
/// Precision escalates in one case only: the stored tolerance is over the
/// limit, and it would be at or under it if the binary64 rounding error of
/// the measurement were taken off. `enclose` then gives the gap at the
/// reported parameter at 128 bits, and the upper end of that enclosure
/// replaces the binary64 value. What the samples left unresolved stays in the
/// tolerance; a higher precision does not remove it.
pub(super) fn settled(
    found: &gap::GapMeasure,
    limit: &Rational,
    enclose: impl FnOnce() -> Result<Rational, Refusal>,
) -> Result<Rational, Refusal> {
    let stored = exact(found.stored_mm())?;
    let unresolved = exact((found.error_mm - found.noise_mm).max(0.0))?;
    let least = margin() * (exact(found.raw_mm - found.noise_mm)? + unresolved.clone());
    if stored <= *limit || least > *limit {
        return Ok(stored);
    }
    Ok(margin() * (enclose()? + unresolved))
}

/// Settles every reading of one edge use and returns the one with the largest
/// stored tolerance, with the parameter it was read at. A reading that looks
/// largest in binary64 can fall under the limit at higher precision while
/// another stays over it, so none is dropped before it is settled.
fn largest_settled<'a, T: Copy>(
    candidates: &'a [(T, gap::GapMeasure)],
    mut settle: impl FnMut(&T, &'a gap::GapMeasure) -> Result<(Rational, Rational), Refusal>,
) -> Result<(T, Rational, Rational), Refusal> {
    let mut largest: Option<(T, Rational, Rational)> = None;
    for (which, found) in candidates {
        let (parameter, stored) = settle(which, found)?;
        if largest.as_ref().is_none_or(|(.., best)| stored > *best) {
            largest = Some((*which, parameter, stored));
        }
    }
    largest.ok_or_else(|| bad("trim", "an edge use has no gap reading"))
}

/// The work allowance of one edge across an admission.
///
/// Section 4.2 step 8: "A hard per-edge work cap refuses by name." The edge
/// is the topological edge. Every use of it, on each of its faces, draws on
/// this one allowance, and so does everything an admission does with a use:
/// the checker's reading of its same-parameter gap, the geometric reading
/// and the change of parameter of the gap rule for imports (decision Q9),
/// and a refit of its face copy (rules T3, T7 and T8). Each step is given
/// what the steps before it left, on this use and on the edge's other uses.
/// The uses are read in definition order, so what a use is left with is the
/// same on every run.
#[derive(Clone, Debug)]
struct EdgeAccount {
    /// The one allowance of the edge.
    limit: u64,
    /// What every reading of every use so far has counted against it.
    spent: u64,
}

/// What the checker has read of one edge use so far in an admission, and
/// what the use has counted against its edge's allowance.
///
/// A reading that is kept here is not taken again. A later step of the same
/// admission uses it as it stands, so no copy is read twice and no reading
/// starts a new cap.
#[derive(Clone, Debug)]
struct UseAccount {
    /// The edge of the use, as its place in the definition's edge table.
    /// `None` for a use that names an edge the definition does not have,
    /// which admission refuses before it reads anything.
    edge: Option<usize>,
    /// What the readings of this use have counted.
    spent: u64,
    /// The checker's readings of the copy the use has now: the copy itself
    /// and, for a projected copy, its two declared ends. `None` before the
    /// use is read, and for a derived copy, which is not measured.
    readings: Option<Vec<gap::GapMeasure>>,
    /// The readings of the copy as imported, for an admission that goes
    /// back to it after a new copy was tried.
    imported: Option<Vec<gap::GapMeasure>>,
}

/// The work accounts of one admission: one allowance per edge, and what was
/// read and counted of each edge use, in definition order.
#[derive(Clone, Debug)]
pub(super) struct Accounts {
    edges: Vec<EdgeAccount>,
    uses: Vec<UseAccount>,
    pub(super) refitted_bounds: edge_proof::EdgeUseBounds,
}

impl Accounts {
    /// The accounts of a definition none of whose uses has been read, with
    /// the allowance `each_edge` for every edge.
    pub(super) fn for_definition(definition: &NumericalDefinition, each_edge: Limits) -> Self {
        let edges = vec![
            EdgeAccount {
                limit: each_edge.work,
                spent: 0,
            };
            definition.edges.len()
        ];
        let uses = definition
            .faces
            .iter()
            .flat_map(|face| face.loops.iter().flatten())
            .map(|trim| UseAccount {
                edge: (trim.edge < definition.edges.len()).then_some(trim.edge),
                spent: 0,
                readings: None,
                imported: None,
            })
            .collect();
        Self {
            edges,
            uses,
            refitted_bounds: Default::default(),
        }
    }

    /// The accounts of one use that is read by itself, on an edge that has
    /// `left` of its allowance.
    pub(super) fn of_one_use(left: Limits) -> Self {
        Self {
            edges: vec![EdgeAccount {
                limit: left.work,
                spent: 0,
            }],
            uses: vec![UseAccount {
                edge: Some(0),
                spent: 0,
                readings: None,
                imported: None,
            }],
            refitted_bounds: Default::default(),
        }
    }

    /// The use at `slot` in definition order, to read it on its edge's
    /// allowance.
    pub(super) fn draw(&mut self, slot: usize) -> Result<UseDraw<'_>, Refusal> {
        let missing = || bad("definition", "an edge use has no work account");
        let account = self.uses.get_mut(slot).ok_or_else(missing)?;
        let edge = account
            .edge
            .and_then(|edge| self.edges.get_mut(edge))
            .ok_or_else(missing)?;
        Ok(UseDraw { edge, account })
    }

    /// The work the readings of the use at `slot` have counted.
    pub(super) fn spent_by_use(&self, slot: usize) -> u64 {
        self.uses.get(slot).map_or(0, |account| account.spent)
    }

    /// The work counted against the allowance of the edge at `edge` in the
    /// definition's edge table, by all of its uses together.
    #[cfg(test)]
    pub(super) fn spent_by_edge(&self, edge: usize) -> u64 {
        self.edges.get(edge).map_or(0, |account| account.spent)
    }

    /// Gives the edge at `edge` the allowance `work` in place of the one it
    /// has. For the tests that spend an allowance.
    #[cfg(test)]
    pub(super) fn limit_edge(&mut self, edge: usize, work: u64) {
        self.edges[edge].limit = work;
    }

    /// The kept reading of the copy the use at `slot` has now.
    #[cfg(test)]
    pub(super) fn reading_of(&self, slot: usize) -> Option<&gap::GapMeasure> {
        self.uses[slot].readings.as_ref()?.first()
    }

    /// How many edge uses the accounts hold.
    #[cfg(test)]
    pub(super) fn uses(&self) -> usize {
        self.uses.len()
    }

    /// Goes back to the copies as imported: the readings of every use are
    /// the kept ones again. Only a use whose copy was replaced changes. What
    /// was counted stays counted.
    pub(super) fn back_to_imported(&mut self) {
        self.refitted_bounds.clear();
        for account in &mut self.uses {
            account.readings = account.imported.clone();
        }
    }
}

/// One edge use being read: its own record, and the allowance of its edge.
pub(super) struct UseDraw<'a> {
    edge: &'a mut EdgeAccount,
    account: &'a mut UseAccount,
}

impl UseDraw<'_> {
    /// What the edge has left of its allowance.
    pub(super) fn left(&self) -> Limits {
        Limits {
            work: self.edge.limit.saturating_sub(self.edge.spent),
        }
    }

    /// The work this use has counted so far.
    pub(super) fn spent(&self) -> u64 {
        self.account.spent
    }

    /// Counts work that a reading of this use took from [`Self::left`].
    fn spend(&mut self, work: u64) {
        self.account.spent = self.account.spent.saturating_add(work);
        self.edge.spent = self.edge.spent.saturating_add(work);
    }

    /// Runs one reading of this use under what its edge has left, and takes
    /// what the reading counted off the edge's allowance.
    ///
    /// `read` is given the limits and a count to add its work to. The count
    /// is taken off whether the reading finished or was refused: a reading
    /// that is refused has still spent what it counted, and the edge's
    /// other uses do not get those units again.
    pub(super) fn draw_on<T>(
        &mut self,
        read: impl FnOnce(Limits, &mut u64) -> Result<T, Refusal>,
    ) -> Result<T, Refusal> {
        let mut counted = 0;
        let found = read(self.left(), &mut counted);
        self.spend(counted);
        found
    }

    /// The checker's reading of the copy the use has now, where one is
    /// kept.
    pub(super) fn reading(&self) -> Option<&gap::GapMeasure> {
        self.account.readings.as_ref().and_then(|kept| kept.first())
    }

    /// Every kept reading of the copy the use has now.
    fn readings(&self) -> Option<&[gap::GapMeasure]> {
        self.account.readings.as_deref()
    }

    /// Keeps readings of the copy as imported. Their work was counted when
    /// they were taken ([`Self::draw_on`]).
    pub(super) fn keep(&mut self, readings: &[gap::GapMeasure]) {
        self.account.readings = Some(readings.to_vec());
        self.account.imported = self.account.readings.clone();
    }

    /// Keeps `reading` as the reading of a new copy of the use, in place of
    /// the old copy's. Its work was counted when it was taken.
    pub(super) fn replace(&mut self, reading: gap::GapMeasure) {
        self.account.readings = Some(vec![reading]);
    }
}

/// The edge's two parameters in the order this use runs through them.
pub(super) fn traversal<'a>(trim: &NumericalTrim, edge: &'a NumericalEdge) -> [&'a Rational; 2] {
    if trim.sense == Sense::Same {
        edge.parameters.each_ref()
    } else {
        [&edge.parameters[1], &edge.parameters[0]]
    }
}

/// The face copy of one edge use: the retained native curve where there is
/// one, the projection for a circle or spline on a plane, and the straight
/// u/v segment otherwise.
pub(super) fn face_copy<'a>(
    face: &NumericalFace,
    trim: &'a NumericalTrim,
    edge: &NumericalEdge,
    native: Option<&'a BSplineCurve>,
) -> FaceCopyRef<'a> {
    match native {
        Some(curve) => FaceCopyRef::Native(curve),
        None if analytic::projected_edge(face, edge) => FaceCopyRef::Projected,
        None => FaceCopyRef::Linear(&trim.uv),
    }
}

/// The checker's reading of one edge use against its face copy, under
/// `limits`, for the audit of derived copies. Admission does not read
/// through here: it takes its readings in [`stored_sample`].
fn audit_reading<'a>(
    face: &'a NumericalFace,
    trim: &'a NumericalTrim,
    edge: &'a NumericalEdge,
    native: Option<&'a BSplineCurve>,
    limits: Limits,
    spent: &mut u64,
    dec: &mut Decider,
) -> Result<(FaceCopyRef<'a>, gap::GapMeasure), Refusal> {
    let copy = face_copy(face, trim, edge, native);
    let copies = EdgeCopies {
        curve: GapCurve::Kernel(&edge.curve),
        parameters: traversal(trim, edge),
        surface: GapSurface::Kernel(&face.surface),
        face_copy: copy,
    };
    let found = gap::measure_counted(&copies, &Hints::default(), limits, spent, dec)?;
    Ok((copy, found))
}

/// The checker's readings of one measured edge use under `limits`, what its
/// edge has left of its one allowance: the copy itself and, for a projected
/// copy, its two declared ends. What the readings count is added to
/// `spent`, also where one is refused.
///
/// A projected copy has no u/v of its own between its ends, but its two
/// declared end values are part of the trim and are measured. It is the same
/// edge use, so that second reading draws on what the first one left. A copy
/// that leaves its surface's domain is refused by the caller, and its ends
/// are not read.
fn take_readings(
    copies: &EdgeCopies<'_>,
    trim: &NumericalTrim,
    projected: bool,
    limits: Limits,
    spent: &mut u64,
    dec: &mut Decider,
) -> Result<Vec<gap::GapMeasure>, Refusal> {
    let found = gap::measure_counted(copies, &Hints::default(), limits, spent, dec)?;
    if !projected || found.domain_exit.is_some() {
        return Ok(vec![found]);
    }
    let declared = EdgeCopies {
        face_copy: FaceCopyRef::Linear(&trim.uv),
        ..*copies
    };
    let left = Limits {
        work: limits.work.saturating_sub(found.work),
    };
    let ends = gap::measure_ends_counted(&declared, left, spent, dec)?;
    Ok(vec![found, ends])
}

/// Refits the face copy of one edge use from its 3D curve (rules T3, T7 and
/// T8) until rule T4's stored tolerance is at most `target_mm`. `None` for a
/// curve projected on a plane, which has no u/v copy of its own.
///
/// `account` is the use in the accounts of its admission. The refit draws on
/// what the use's edge has left of its one allowance, and its work is
/// counted there with or without a new copy, and where it is refused.
pub(super) fn refit_use(
    face: &NumericalFace,
    trim: &NumericalTrim,
    edge: &NumericalEdge,
    native: Option<&BSplineCurve>,
    target_mm: f64,
    account: &mut UseDraw<'_>,
    dec: &mut Decider,
) -> Result<Option<gap::refit::Refit>, Refusal> {
    let copy = match native {
        Some(curve) => FaceCopyRef::Native(curve),
        None if analytic::projected_edge(face, edge) => return Ok(None),
        None => FaceCopyRef::Linear(&trim.uv),
    };
    let copies = EdgeCopies {
        curve: GapCurve::Kernel(&edge.curve),
        parameters: traversal(trim, edge),
        surface: GapSurface::Kernel(&face.surface),
        face_copy: copy,
    };
    let fit = account.draw_on(|limits, spent| {
        gap::refit::refit_within_counted(&copies, target_mm, limits, spent, dec)
    })?;
    Ok(fit.copy)
}

/// One derived copy as the full check reads it.
#[derive(Clone, Debug)]
pub struct DerivedCopyAudit {
    /// Key of the face of the use.
    pub face: String,
    /// Key of the edge.
    pub edge: String,
    /// The rule the copy's tag names.
    pub rule: CopyRule,
    /// The bound the tag states, in millimetres.
    pub bound_mm: Rational,
    /// The largest gap the checker found, in millimetres.
    pub measured_mm: Rational,
    /// The measurement error of that reading, in millimetres.
    pub error_mm: Rational,
}

impl DerivedCopyAudit {
    /// Whether the measured gap is inside the stated bound plus the
    /// measurement error. A copy that fails this carries a wrong tag.
    pub fn holds(&self) -> bool {
        self.measured_mm <= &self.bound_mm + &self.error_mm
    }
}

/// The audit of decision Q8 (section 4.4): runs the full check on every
/// derived copy of a body, the copies admission did not measure.
///
/// Returns one row per derived copy. A caller fails when a row does not
/// [`hold`](DerivedCopyAudit::holds). Plane-projected uses are left out:
/// admission measures them whatever their tag says.
///
/// The audit is one pass over the body, so each edge has one work allowance
/// for it, shared by the edge's derived uses (section 4.2 step 8).
pub fn audit_derived_copies(
    body: &NumericalBody,
    dec: &mut Decider,
) -> Result<Vec<DerivedCopyAudit>, Refusal> {
    let definition = body.definition();
    let index = native::Index::new(
        definition,
        body.native_trims(),
        body.sampled_carriers(),
        dec,
    )?;
    let mut rows = Vec::new();
    let mut accounts = Accounts::for_definition(definition, Limits::default());
    let mut slot = 0;
    for (face_index, face) in definition.faces.iter().enumerate() {
        for (boundary, row) in face.loops.iter().enumerate() {
            for (use_index, trim) in row.iter().enumerate() {
                let mut account = accounts.draw(slot)?;
                slot += 1;
                let edge = &definition.edges[trim.edge];
                let native = index.get(face_index, boundary, use_index);
                let tag = index
                    .tag(face_index, boundary, use_index)
                    .unwrap_or(&trim.tag);
                let CopyTag::Derived { rule, bound, .. } = tag else {
                    continue;
                };
                if native.is_none() && analytic::projected_edge(face, edge) {
                    continue;
                }
                let (_, found) = account.draw_on(|limits, spent| {
                    audit_reading(face, trim, edge, native, limits, spent, dec)
                })?;
                rows.push(DerivedCopyAudit {
                    face: face.key.clone(),
                    edge: edge.key.clone(),
                    rule: *rule,
                    bound_mm: bound.clone(),
                    measured_mm: exact(found.raw_mm)?,
                    error_mm: exact(found.error_mm)?,
                });
            }
        }
    }
    Ok(rows)
}

/// The record admission stores for one edge use, and whether it is the bound
/// of a derived copy (`true`) or a measurement (`false`).
///
/// A measured record holds the parameter of the largest gap and the
/// tolerance of rule T4, 1.1 times the reported gap. `NumericalEvidence` then
/// compares that tolerance with the body's limit, as it compared every
/// sample before.
///
/// A plane-projected use has two readings, the projected curve and its two
/// declared ends. Both are settled by [`settled`] and the larger is stored.
///
/// `account` is the use in the accounts of its admission. The readings are
/// taken under what the use's edge has left of its one allowance, counted
/// and kept. Where the account already keeps the readings of this copy,
/// they are used as they stand and the checker does not read the use again.
#[allow(clippy::too_many_arguments)]
pub(super) fn stored_sample(
    face: &NumericalFace,
    trim: &NumericalTrim,
    edge: &NumericalEdge,
    native: Option<&BSplineCurve>,
    tag: &CopyTag,
    limit: &Rational,
    mut account: UseDraw<'_>,
    dec: &mut Decider,
) -> Result<(bool, NumericalSample), Refusal> {
    let ends = traversal(trim, edge);
    let projected = native.is_none() && analytic::projected_edge(face, edge);
    if let (CopyTag::Derived { bound, .. }, false) = (tag, projected) {
        // A derived copy is not measured. Its rule states the bound, and
        // the bound is what is stored: the margin of rule T4 is for fresh
        // measurements only. A projected copy is always measured, whatever
        // its tag says, because that reading is the only check that the 3D
        // curve lies on the plane.
        if *bound < Rational::zero() {
            return Err(bad(
                "definition",
                format!(
                    "edge {:?} states a negative bound for a derived copy",
                    edge.key
                ),
            ));
        }
        // The record names the range of the edge the bound covers.
        return Ok((
            true,
            NumericalSample {
                parameters: ends.map(Clone::clone).to_vec(),
                distance_upper_mm: bound.clone(),
            },
        ));
    }
    let copy = face_copy(face, trim, edge, native);
    let copies = EdgeCopies {
        curve: GapCurve::Kernel(&edge.curve),
        parameters: ends,
        surface: GapSurface::Kernel(&face.surface),
        face_copy: copy,
    };
    let readings = match account.readings() {
        Some(kept) => kept.to_vec(),
        None => {
            let taken = account.draw_on(|limits, spent| {
                take_readings(&copies, trim, projected, limits, spent, dec)
            })?;
            account.keep(&taken);
            taken
        }
    };
    if let Some(exit) = readings.first().and_then(|found| found.domain_exit) {
        return Err(bad(
            "trim",
            format!(
                "the face copy of edge {:?} leaves the surface of face {:?} at parameter {exit}",
                edge.key, face.key
            ),
        ));
    }
    // The copy itself, then the declared ends of a projected copy.
    let candidates: Vec<(FaceCopyRef<'_>, gap::GapMeasure)> = [copy, FaceCopyRef::Linear(&trim.uv)]
        .into_iter()
        .zip(readings)
        .collect();
    // Every reading goes through the decision near the limit on its own, and
    // the largest result is stored with its own parameter.
    let (decided_on, parameter, distance_upper_mm) =
        largest_settled(&candidates, |copy, found| {
            let parameter = exact(found.parameter)?
                .max(ends[0].min(ends[1]).clone())
                .min(ends[0].max(ends[1]).clone());
            let upper = |dec: &mut Decider| {
                upper_at(&edge.curve, &face.surface, copy, ends, &parameter, dec)
            };
            let stored = settled(found, limit, || upper(dec))?;
            Ok((parameter, stored))
        })?;
    // A straight face copy has exact u/v at the reported parameter; they
    // follow it in the record, as they followed every sample before.
    let mut parameters = vec![parameter.clone()];
    if let FaceCopyRef::Linear(uv) = decided_on {
        let share = (&parameter - ends[0]) / (ends[1] - ends[0]);
        parameters
            .extend((0..2).map(|axis| &uv[0][axis] + &(&share * &(&uv[1][axis] - &uv[0][axis]))));
    }
    Ok((
        false,
        NumericalSample {
            parameters,
            distance_upper_mm,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::Rational;

    fn q(text: &str) -> Rational {
        text.parse().expect("a rational")
    }

    fn reading(raw_mm: f64, noise_mm: f64, parameter: f64) -> gap::GapMeasure {
        gap::GapMeasure {
            raw_mm,
            error_mm: noise_mm,
            noise_mm,
            parameter,
            domain_exit: None,
            method: gap::Method::EndsOnly,
            plan: Vec::new(),
            refinements: Vec::new(),
            evaluations: 0,
            work: 0,
        }
    }

    /// Two readings of one edge use, both over a 0.01 mm limit in binary64
    /// and both within their rounding error of it. The first has the larger
    /// rounding error, so it looks larger. At 128 bits it is 1e-16 mm under
    /// the gap that stores exactly the limit, and the second is 1e-16 mm
    /// over. The second must be the one stored, with its own parameter.
    #[test]
    fn a_reading_that_drops_under_the_limit_does_not_hide_one_that_stays_over() {
        let limit = q("0.01");
        let at_limit = q("1/110");
        let raw = 1.0 / 110.0;
        let candidates = [
            ("projected", reading(raw, 1e-13, 0.25)),
            ("declared ends", reading(raw, 1e-14, 1.0)),
        ];
        // In binary64 the first is the larger and both are over the limit.
        let stored: Vec<_> = candidates
            .iter()
            .map(|(_, found)| exact(found.stored_mm()).expect("finite"))
            .collect();
        assert!(stored[0] > stored[1] && stored[1] > limit);
        let mut enclosed = Vec::new();
        let (which, parameter, value) = largest_settled(&candidates, |which, found| {
            let value = settled(found, &limit, || {
                enclosed.push(*which);
                Ok(if *which == "projected" {
                    &at_limit - &q("1e-16")
                } else {
                    &at_limit + &q("1e-16")
                })
            })?;
            Ok((exact(found.parameter)?, value))
        })
        .expect("settled");
        // Both were decided at the higher precision, and the one still over
        // the limit is stored.
        assert_eq!(enclosed, ["projected", "declared ends"]);
        assert_eq!(which, "declared ends");
        assert_eq!(parameter, q("1"));
        assert!(value > limit);
        assert_eq!(value, margin() * (&at_limit + &q("1e-16")));
    }

    /// A reading that is over the limit by more than its rounding error is
    /// stored as measured, and one that is under it is too: neither is
    /// enclosed.
    #[test]
    fn a_reading_clear_of_the_limit_is_not_escalated() {
        let limit = q("0.01");
        for raw in [0.005, 0.02] {
            let found = reading(raw, 1e-13, 0.5);
            let value = settled(&found, &limit, || panic!("escalated")).expect("settled");
            assert_eq!(value, exact(found.stored_mm()).expect("finite"));
        }
    }
}
