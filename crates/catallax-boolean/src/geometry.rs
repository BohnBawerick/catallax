//! Certified helpers shared by the stages and point queries.

use catallax_intersect::{Cyclic, curve_is_closed, cyclic_order, on_curve, order_on_curve};
use catallax_numbers::{
    Decider, Fact, FactKind, FactOrigin, NotExact, Outcome, Rational, Real, RealPoly, Refusal,
    Sign, StrictOrder, StrictSign, ZeroProof,
};
use catallax_shapes::{Curve, CurveId, GeomKey, PointId, RVector3, Surface, Torus, Vector3};
use catallax_topology::{EdgeId, Model, Sense};

// Geometric search counts are independent of arithmetic working precision.
// Exhausting these searches refuses; it never turns an unresolved sign into
// a geometric answer.
pub(crate) const DIRECTION_ATTEMPTS: u32 = 64;
pub(crate) const PROBE_DEPTHS: u32 = 256;

/// The chart carrier used for membership in a trimmed face. An outer torus
/// sheet has the ring torus's `(u, v)` chart; its trims keep the face where
/// `major + minor cos v > 0`, and a queried point is already on the sheet.
pub(crate) fn chart(surface: &Surface) -> std::borrow::Cow<'_, Surface> {
    match surface {
        Surface::TorusSheet(s) => std::borrow::Cow::Owned(Surface::Torus(Torus {
            center: s.center.clone(),
            axis: s.axis.clone(),
            major: s.major.clone(),
            minor: s.minor.clone(),
            ref_dir: s.ref_dir.clone(),
        })),
        _ => std::borrow::Cow::Borrowed(surface),
    }
}

/// Whether a pair curve refined on whole source spans trims the face.
pub(crate) fn trimmed_by_refined_pair_curve(
    model: &catallax_topology::Model,
    face: catallax_topology::FaceId,
) -> bool {
    model
        .face(face)
        .loops
        .iter()
        .any(|&lp| match model.loop_(lp) {
            catallax_topology::Loop::Coedges(coedges) => coedges.iter().any(|&coedge| {
                matches!(
                    model
                        .geom()
                        .curve(model.edge(model.coedge(coedge).edge).curve),
                    catallax_shapes::Curve::PatchPair(curve) if curve.is_refined()
                )
            }),
            catallax_topology::Loop::Vertex(_) => false,
        })
}

pub(crate) fn refusal(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

/// Refuses with a boolean code, keeping the undecided decision and its detail.
pub(crate) fn undecided(code: &'static str, decision: NotExact) -> Refusal {
    Refusal::from(decision).with_code(code)
}

#[cfg_attr(feature = "work-span", track_caller)]
pub(crate) fn sign(x: &Real, dec: &mut Decider, code: &'static str) -> Result<Sign, Refusal> {
    match dec.sign(x) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(_) => Ok(Sign::Zero),
        Outcome::NotExact(n) => Err(undecided(code, n)),
        Outcome::Refused(r) => Err(r),
    }
}

pub(crate) fn coincident<T>(outcome: Outcome<T>, code: &'static str) -> Result<bool, Refusal> {
    match outcome {
        Outcome::Proven(_) => Ok(false),
        Outcome::ProvenCoincident(_) => Ok(true),
        Outcome::NotExact(n) => Err(undecided(code, n)),
        Outcome::Refused(r) => Err(r),
    }
}

pub(crate) fn curve_coincidence_origin(
    outcome: Outcome<catallax_shapes::Apart>,
) -> Result<Option<FactOrigin>, Refusal> {
    let proof = match &outcome {
        Outcome::ProvenCoincident(proof) if proof.proof == ZeroProof::SharedSphereEllipse => {
            proof.proof
        }
        _ => ZeroProof::Algebraic,
    };
    Ok(coincident(outcome, "boolean.imprint-ambiguous")?.then_some(FactOrigin::Proof(proof)))
}

/// Implicit equations of a spline curve that is one rational conic or one
/// straight span: its plane and the quadric through it, or two planes. The
/// equations hold on the whole conic, as a circle's hold on the whole circle.
/// `None` for any other curve.
pub(crate) fn conic_equations(
    curve: &catallax_shapes::Curve,
    dec: &mut Decider,
) -> Result<Option<Vec<catallax_numbers::RealPoly>>, Refusal> {
    use catallax_numbers::RealPoly;
    let catallax_shapes::Curve::BSpline(spline) = curve else {
        return Ok(None);
    };
    let degree = spline.degree();
    if degree > 2 || spline.control_count() != degree + 1 {
        return Ok(None);
    }
    let controls: Vec<_> = spline.controls().cloned().collect();
    let weights: Vec<_> = spline.weights().cloned().collect();
    // x, y, z as polynomials, and an affine functional n . (x - p).
    let coordinate = |axis: usize| RealPoly::var(3, axis);
    let along = |normal: &Vector3, through: &catallax_shapes::Point3| {
        coordinate(0).scale(&normal.x)
            + coordinate(1).scale(&normal.y)
            + coordinate(2).scale(&normal.z)
            - RealPoly::constant(
                3,
                &(&normal.x * &through.x)
                    + &(&(&normal.y * &through.y) + &(&normal.z * &through.z)),
            )
    };
    let first = controls[degree].minus(&controls[0]);
    let planes_of_line =
        |direction: &Vector3, dec: &mut Decider| -> Result<Option<Vec<RealPoly>>, Refusal> {
            let mut planes = Vec::new();
            for axis in 0..3 {
                let normal = direction.cross(&unit(axis));
                if sign(&normal.norm_squared(), dec, "boolean.imprint-ambiguous")? != Sign::Zero {
                    planes.push(along(&normal, &controls[0]));
                }
            }
            Ok((planes.len() >= 2).then_some(planes))
        };
    if degree == 1 {
        return planes_of_line(&first, dec);
    }
    let e1 = controls[1].minus(&controls[0]);
    let e2 = controls[2].minus(&controls[0]);
    let normal = e1.cross(&e2);
    let size = normal.norm_squared();
    if sign(&size, dec, "boolean.imprint-ambiguous")? == Sign::Zero {
        // Collinear controls trace a straight segment.
        return planes_of_line(&first, dec);
    }
    // Barycentric coordinates on the control triangle, times |n|^2:
    // t1 = (x - p0) . (e2 x n), t2 = (x - p0) . (n x e1), t0 = |n|^2 - t1 - t2.
    let t1 = along(&e2.cross(&normal), &controls[0]);
    let t2 = along(&normal.cross(&e1), &controls[0]);
    let t0 = RealPoly::constant(3, size) - t1.clone() - t2.clone();
    // On the conic t0 : t1 : t2 = w0 (1-t)^2 : 2 w1 t (1-t) : w2 t^2, so
    // w0 w2 t1^2 = 4 w1^2 t0 t2.
    let quadric = (&t1 * &t1).scale(&(&weights[0] * &weights[2]))
        - (&t0 * &t2).scale(&(&(&weights[1] * &weights[1]) * &Real::from_i64(4)));
    Ok(Some(vec![along(&normal, &controls[0]), quadric]))
}

/// Whether a point lies on a rational patch or atlas support by its own
/// definition: it is a meeting of a curve with that support, a point recorded
/// on it, or a point of a curve that lies on it, by its definition or a
/// proved incidence. A point
/// recorded as coincident with such a point is on the support too. No preimage is solved. `patches` are the support's
/// charts, which a section branch on the support shares definitions with.
pub(crate) fn defined_on_patches(
    model: &Model,
    surface: catallax_shapes::SurfaceId,
    patches: &[&catallax_shapes::RationalPatch],
    point: PointId,
) -> bool {
    use catallax_shapes::{Curve, GeomKey};
    let lies = |curve: CurveId| {
        model.geom().facts().holds(
            FactKind::Incident,
            GeomKey::Curve(curve),
            GeomKey::Surface(surface),
        ) || matches!(
            model.geom().curve(curve),
            Curve::PatchSection(branch)
                if branch.charts().iter().any(|chart| {
                    patches.iter().any(|patch| chart.shares_definition_nodes(patch))
                })
        )
    };
    defined_on(model, surface, point, true, lies)
}

/// Whether `point` is defined on a patch-pair curve that lies on `surface`:
/// the complete pair search proved the curve a component of the meeting of
/// its two supports, so its points are on both without a preimage solve.
pub(crate) fn defined_on_pair_curve(
    model: &Model,
    surface: catallax_shapes::SurfaceId,
    point: PointId,
) -> bool {
    use catallax_shapes::{Curve, GeomKey};
    let lies = |curve: CurveId| {
        matches!(model.geom().curve(curve), Curve::PatchPair(_))
            && model.geom().facts().holds(
                FactKind::Incident,
                GeomKey::Curve(curve),
                GeomKey::Surface(surface),
            )
    };
    defined_on(model, surface, point, false, lies)
}

/// Whether `point` is defined on a curve with a recorded incidence on
/// `surface`, or as a curve's meeting with `surface` itself.
pub(crate) fn defined_on_incident_curve(
    model: &Model,
    surface: catallax_shapes::SurfaceId,
    point: PointId,
) -> bool {
    use catallax_shapes::GeomKey;
    defined_on(model, surface, point, true, |curve| {
        model.geom().facts().holds(
            FactKind::Incident,
            GeomKey::Curve(curve),
            GeomKey::Surface(surface),
        )
    })
}

/// Whether `point` is defined as a meeting on a curve that `lies` on
/// `surface`, or with `own_meetings` as a curve's meeting with `surface`
/// itself, directly or through a coincident point.
fn defined_on(
    model: &Model,
    surface: catallax_shapes::SurfaceId,
    point: PointId,
    own_meetings: bool,
    lies: impl Fn(CurveId) -> bool,
) -> bool {
    use catallax_shapes::{GeomKey, Meet, MeetOf, PointDef};
    let defined = |id: PointId| match model.geom().point(id) {
        PointDef::Meet(Meet {
            of: MeetOf::CurveSurface(curve, on),
            ..
        }) => (own_meetings && *on == surface) || lies(*curve),
        PointDef::Meet(Meet {
            of: MeetOf::Curves(a, b),
            ..
        }) => lies(*a) || lies(*b),
        _ => false,
    };
    defined(point)
        || model.geom().facts().holds(
            FactKind::Incident,
            GeomKey::Point(point),
            GeomKey::Surface(surface),
        )
        || model
            .geom()
            .facts()
            .facts_about(GeomKey::Point(point))
            .into_iter()
            .any(|fact| match (fact.kind, fact.a, fact.b) {
                (FactKind::Coincident, GeomKey::Point(a), GeomKey::Point(b)) => {
                    defined(if a == point { b } else { a })
                }
                // A point proved on a curve that lies on the support.
                (FactKind::Incident, GeomKey::Point(p), GeomKey::Curve(curve)) if p == point => {
                    lies(curve)
                }
                _ => false,
            })
}

/// Coordinates enclosed this tightly need no second enclosure: a net that
/// does not exclude them will not exclude a narrower box either.
const NARROW: f64 = 1e-9;
/// Working precision of the one enclosure taken before preimages.
const OPEN_CHART_BITS: u32 = 64;

/// The charts whose control nets do not exclude `position`. A chart's patch
/// lies in the hull of its net, so an excluded chart holds no preimage. When
/// some chart stays open and the cached box is wide, as for a point placed
/// by an isolated root, one charged enclosure narrows it before the caller
/// pays a preimage solve per chart.
fn open_charts(
    patches: &[&catallax_shapes::RationalPatch],
    position: &catallax_shapes::Point3,
    dec: &mut Decider,
) -> Result<Vec<usize>, Refusal> {
    use crate::carrier_bounds::Net;
    let nets: Vec<_> = patches.iter().map(|patch| Net::of_patch(patch)).collect();
    let mut open: Vec<usize> = (0..patches.len())
        .filter(|&chart| {
            !nets[chart]
                .as_ref()
                .is_some_and(|net| net.misses_point(position))
        })
        .collect();
    let coordinates = [&position.x, &position.y, &position.z];
    let wide = coordinates.iter().any(|value| {
        let approx = value.approx();
        approx.hi() - approx.lo() > NARROW * (1.0 + approx.mid().abs())
    });
    if open.is_empty() || !wide || open.iter().all(|&chart| nets[chart].is_none()) {
        return Ok(open);
    }
    let mut tight = [catallax_numbers::Interval::entire(); 3];
    for (axis, value) in coordinates.into_iter().enumerate() {
        tight[axis] = dec
            .enclose_budgeted_at(value, OPEN_CHART_BITS)?
            .to_interval();
    }
    open.retain(|&chart| {
        !nets[chart]
            .as_ref()
            .is_some_and(|net| net.misses_box(&tight))
    });
    Ok(open)
}

pub(crate) fn on_surface(
    model: &Model,
    surface: catallax_shapes::SurfaceId,
    point: PointId,
    dec: &mut Decider,
    code: &'static str,
) -> Result<bool, Refusal> {
    // A control net clear of the point proves it off a patch without a
    // preimage solve. The nets are hardware intervals and charge no work, so
    // a far point costs the same wherever a probe happened to land.
    if let Surface::BSpline(catallax_shapes::SplineSupport::RationalAtlas(support)) =
        model.geom().surface(surface)
    {
        let patches: Vec<_> = support.charts().iter().map(|chart| chart.patch()).collect();
        if defined_on_patches(model, surface, &patches, point)
            || defined_on_pair_curve(model, surface, point)
        {
            dec.note_fact_decision();
            return Ok(true);
        }
        let position = model.geom().position(point);
        for chart in open_charts(&patches, &position, dec)? {
            if patches[chart].parameters_at(&position, dec)?.is_some() {
                return Ok(true);
            }
        }
        return Ok(false);
    }
    if let Surface::BSpline(catallax_shapes::SplineSupport::RationalPatch(support)) =
        model.geom().surface(surface)
    {
        if defined_on_patches(model, surface, &[support], point) {
            dec.note_fact_decision();
            return Ok(true);
        }
        let position = model.geom().position(point);
        if crate::carrier_bounds::point_misses_chart(support, &position) {
            return Ok(false);
        }
        return Ok(support.parameters_at(&position, dec)?.is_some());
    }
    if let Surface::BSpline(catallax_shapes::SplineSupport::BezierExtrusion(support)) =
        model.geom().surface(surface)
    {
        if defined_on_pair_curve(model, surface, point) {
            dec.note_fact_decision();
            return Ok(true);
        }
        return Ok(support
            .parameters_at(&model.geom().position(point), dec)?
            .is_some());
    }
    let side = model.geom().side(surface, point, dec);
    if let Outcome::Refused(error) = &side
        && error.code == "shapes.bspline-domain"
        && let Surface::BSpline(support @ catallax_shapes::SplineSupport::RollingEnvelope(_)) =
            model.geom().surface(surface)
        && support.misses_point(&model.geom().position(point), dec)?
    {
        // Incidence needs no global side once the finite carrier is proved absent.
        return Ok(false);
    }
    coincident(side, code)
}

#[cfg(test)]
mod finite_incidence_tests {
    use super::*;
    use catallax_numbers::with_operation_budget;
    use catallax_shapes::{Point3, PointDef, RollingEnvelope, RollingEnvelopeDefinition};

    #[test]
    fn a_point_outside_the_fitted_chart_is_not_incident() {
        let (_, work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let definition = RollingEnvelopeDefinition::new(
                Point3::new(0.into(), 5.into(), 0.into()),
                RVector3::new(0.into(), 1.into(), 0.into()).to_real(),
                RVector3::new(1.into(), 0.into(), 0.into()).to_real(),
                12.into(),
                4.into(),
                17.into(),
                2.into(),
                [Real::one(), Real::one()],
                &mut dec,
            )
            .unwrap();
            let on = definition.corners(Sign::Positive)[0].clone();
            let envelope = RollingEnvelope::fit(definition, &mut dec).unwrap();
            let mut model = Model::new();
            let surface = model
                .geom_mut()
                .add_surface(Surface::BSpline(envelope.into()));
            let off = model
                .geom_mut()
                .add_point(PointDef::Explicit(Point3::origin()));
            assert!(matches!(
                model.geom().side(surface, off, &mut dec),
                Outcome::Refused(ref error) if error.code == "shapes.bspline-domain"
            ));
            assert!(!on_surface(&model, surface, off, &mut dec, "test.incidence").unwrap());
            let on = model.geom_mut().add_point(PointDef::Explicit(on));
            assert!(on_surface(&model, surface, on, &mut dec, "test.incidence").unwrap());
        });
        assert!(!work.exhausted);
    }
}

pub(crate) fn reverse(sense: Sense) -> Sense {
    match sense {
        Sense::Same => Sense::Reversed,
        Sense::Reversed => Sense::Same,
    }
}

pub(crate) fn product(a: Sense, b: Sense) -> Sense {
    if a == b { Sense::Same } else { Sense::Reversed }
}

pub(crate) fn oriented(v: &Vector3, sense: Sense) -> Vector3 {
    if sense == Sense::Same {
        v.clone()
    } else {
        v.scaled(&Real::from_i64(-1))
    }
}

pub(crate) fn natural_ends(model: &Model, edge: EdgeId) -> (Option<PointId>, Option<PointId>) {
    let edge = model.edge(edge);
    let a = edge.start.map(|v| model.vertex(v).point);
    let b = edge.end.map(|v| model.vertex(v).point);
    if edge.sense == Sense::Same {
        (a, b)
    } else {
        (b, a)
    }
}

/// Whether `point` is defined or recorded on `curve`.
fn defined_on_curve(model: &Model, curve: CurveId, point: PointId) -> bool {
    use catallax_shapes::{GeomKey, Meet, MeetOf, PointDef};
    matches!(
        model.geom().point(point),
        PointDef::Meet(Meet {
            of: MeetOf::Curves(a, b),
            ..
        }) if *a == curve || *b == curve
    ) || matches!(
        model.geom().point(point),
        PointDef::Meet(Meet {
            of: MeetOf::CurveSurface(on, _),
            ..
        }) if *on == curve
    ) || model.geom().facts().holds(
        FactKind::Incident,
        GeomKey::Point(point),
        GeomKey::Curve(curve),
    )
}

/// Whether the control nets of a section branch's charts prove `point` off
/// the branch, which lies on those charts. A point defined or recorded on the
/// branch is left to the exact test, which answers it from that record.
pub(crate) fn section_excludes(
    model: &Model,
    curve: CurveId,
    point: PointId,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let Curve::PatchSection(branch) = model.geom().curve(curve) else {
        return Ok(false);
    };
    if defined_on_curve(model, curve, point) {
        return Ok(false);
    }
    let patches: Vec<_> = branch.charts().iter().collect();
    Ok(open_charts(&patches, &model.geom().position(point), dec)?.is_empty())
}

pub(crate) fn on_arc(
    model: &Model,
    curve: CurveId,
    from: Option<PointId>,
    to: Option<PointId>,
    point: PointId,
    dec: &mut Decider,
    code: &'static str,
) -> Result<bool, Refusal> {
    if section_excludes(model, curve, point, dec)?
        || !coincident(on_curve(model.geom(), curve, point, dec), code)?
    {
        return Ok(false);
    }
    let (Some(a), Some(b)) = (from, to) else {
        if from.is_some() || to.is_some() {
            return Err(refusal(
                "boolean.arc-ends",
                "an edge needs both of its ends, or neither for a whole curve",
            ));
        }
        return Ok(true);
    };
    if same_point(model, a, point, dec, code)? || same_point(model, b, point, dec, code)? {
        return Ok(true);
    }
    if same_point(model, a, b, dec, code)? {
        return Ok(true);
    }
    if !curve_is_closed(model.geom(), curve, dec)? {
        let after = match order_on_curve(model.geom(), curve, a, point, dec) {
            Outcome::Proven(StrictOrder::Less) => true,
            Outcome::Proven(_) | Outcome::ProvenCoincident(_) => false,
            Outcome::NotExact(n) => return Err(undecided(code, n)),
            Outcome::Refused(r) => return Err(r),
        };
        let before = match order_on_curve(model.geom(), curve, point, b, dec) {
            Outcome::Proven(StrictOrder::Less) => true,
            Outcome::Proven(_) | Outcome::ProvenCoincident(_) => false,
            Outcome::NotExact(n) => return Err(undecided(code, n)),
            Outcome::Refused(r) => return Err(r),
        };
        Ok(after && before)
    } else {
        match cyclic_order(model.geom(), curve, [a, point, b], dec) {
            Outcome::Proven(Cyclic::Forward) => Ok(true),
            Outcome::Proven(Cyclic::Backward) => Ok(false),
            Outcome::ProvenCoincident(_) => Ok(true),
            Outcome::NotExact(n) => Err(undecided(code, n)),
            Outcome::Refused(r) => Err(r),
        }
    }
}

/// Runs `work` on a copy of the model, then does to the model, in order,
/// what the work did to its copy, and returns the work's value with its new
/// handles where the model now has them.
///
/// The model ends as if the work had run on it: every entity, fact and name
/// the work added is added again through the same methods, in the same
/// order. This is the form a loop item must have before another thread can
/// run it, and the request's own thread runs its items this way too, so that
/// one thread and many do the same thing to the model.
pub(crate) fn on_a_copy<T: catallax_topology::Relocate>(
    model: &mut Model,
    work: impl FnOnce(&mut Model) -> T,
) -> T {
    let mut copy = model.clone();
    copy.journal_begin();
    let value = work(&mut copy);
    let journal = copy.journal_end();
    // The copy goes first: while it lives it shares the model's storage, and
    // every table the replay adds to would be copied before it is written.
    drop(copy);
    let remap = model.replay(&journal);
    value.relocate(&remap)
}

/// What another thread hands back for a loop item that adds to the model:
/// the item's value, what the item added to its own copy of the model, and
/// what it asked that copy that later additions can change the answer to.
pub(crate) struct Planned<T> {
    value: T,
    journal: catallax_topology::Journal,
    reads: catallax_topology::Reads,
    // The model the copy was taken from.
    base: std::sync::Arc<Model>,
}

/// Runs a loop item on a copy of `base`, on a thread that is ahead of the
/// writer. The writer [`Planned::commit`]s the result when it reaches the
/// item, if it [`Planned::holds`] then.
pub(crate) fn plan<T>(
    base: &std::sync::Arc<Model>,
    work: impl FnOnce(&mut Model) -> T,
) -> Planned<T> {
    let mut copy = Model::clone(base);
    copy.journal_begin();
    copy.watch();
    let value = work(&mut copy);
    let reads = copy.watched();
    let journal = copy.journal_end();
    Planned {
        value,
        journal,
        reads,
        base: base.clone(),
    }
}

impl<T: catallax_topology::Relocate> Planned<T> {
    /// The item's value, with the handles its copy gave what it made.
    pub(crate) fn value(&self) -> &T {
        &self.value
    }

    /// Whether the item would have done on `model` what it did on its copy.
    /// `model` has grown from the item's base by what earlier items added.
    /// The item would have done the same when everything it asked its copy
    /// has the same answer on `model`.
    pub(crate) fn holds(&self, model: &Model) -> bool {
        model.unchanged_where_read(&self.base, &self.reads)
    }

    /// Does to `model`, in order, what the item did to its copy, and returns
    /// the item's value with its new handles where `model` now has them.
    /// Only for a result that [`Planned::holds`] on `model`.
    pub(crate) fn commit(self, model: &mut Model) -> T {
        let remap = model.replay(&self.journal);
        self.value.relocate(&remap)
    }
}

pub(crate) fn record_incident(model: &mut Model, a: GeomKey, b: GeomKey) {
    if !model.geom().facts().holds(FactKind::Incident, a, b) {
        model.geom_mut().record_fact(Fact {
            kind: FactKind::Incident,
            a,
            b,
            at: None,
            origin: FactOrigin::Construction("boolean.sew"),
        });
    }
}

pub(crate) fn record_same_point(model: &mut Model, a: PointId, b: PointId) {
    if a != b {
        model.geom_mut().record_fact(Fact {
            kind: FactKind::Coincident,
            a: GeomKey::Point(a),
            b: GeomKey::Point(b),
            at: None,
            origin: FactOrigin::Proof(catallax_numbers::ZeroProof::Algebraic),
        });
    }
}

/// Whether an existing exact relation proves this equation zero at the source.
/// This says nothing about a different selected component or the rest of a path.
pub(crate) fn equation_is_source_contact(
    model: &Model,
    source: PointId,
    source_curve: CurveId,
    barrier: CurveId,
    equation_index: usize,
    equation: &RealPoly,
    source_equations: &[RealPoly],
) -> bool {
    let facts = model.geom().facts();
    if facts.holds(
        FactKind::Coincident,
        GeomKey::Curve(source_curve),
        GeomKey::Curve(barrier),
    ) || facts.holds(
        FactKind::Incident,
        GeomKey::Point(source),
        GeomKey::Curve(barrier),
    ) || source_equations.iter().any(|e| e.same_definition(equation))
    {
        return true;
    }
    if let Curve::Intersection(branch) = model.geom().curve(barrier) {
        let surface = GeomKey::Surface(branch.surfaces[equation_index]);
        if facts.holds(FactKind::Incident, GeomKey::Point(source), surface)
            || facts.holds(FactKind::Incident, GeomKey::Curve(source_curve), surface)
        {
            return true;
        }
    }
    let opposite = -equation;
    source_equations
        .iter()
        .any(|e| e.same_definition(&opposite))
}

pub(crate) fn canonical_point(
    model: &mut Model,
    points: &mut Vec<PointId>,
    point: PointId,
    dec: &mut Decider,
    code: &'static str,
) -> Result<PointId, Refusal> {
    // The first equal point ends the search. A comparison is a value of what
    // every thread shares, so other threads make later ones whole and this
    // one adopts them in order. Merging a point into the shared list is an
    // ordered append.
    #[cfg(feature = "work-span")]
    let _append = catallax_numbers::work_span::append();
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::search("point merge");
    // A body of many walls has far more known points than near ones.
    let near: Vec<PointId> = {
        let geom = model.geom();
        let position = geom.position(point);
        points
            .iter()
            .copied()
            .filter(|&known| !geom.position(known).plainly_apart(&position))
            .collect()
    };
    let mut ahead = catallax_numbers::values_ahead!(dec, near.len());
    for (index, &existing) in near.iter().enumerate() {
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        let adopted = ahead.take(index, dec, || {
            let (model, near) = (model.clone(), near.clone());
            move |index: usize, dec: &mut Decider| {
                same_canonical_point(&model, near[index], point, dec, code)
            }
        });
        let same = match adopted {
            Some(same) => same,
            None => same_canonical_point(model, existing, point, dec, code),
        }?;
        if same {
            drop(ahead);
            record_same_point(model, existing, point);
            return Ok(existing);
        }
    }
    drop(ahead);
    points.push(point);
    Ok(point)
}

/// Whether an incoming point is the canonical point `existing`.
fn same_canonical_point(
    model: &Model,
    existing: PointId,
    point: PointId,
    dec: &mut Decider,
    code: &'static str,
) -> Result<bool, Refusal> {
    let identity = if model.geom().facts().holds(
        FactKind::Coincident,
        GeomKey::Point(existing),
        GeomKey::Point(point),
    ) {
        None
    } else {
        match crate::point_identity::same_cylinder_point(model.geom(), existing, point, dec)? {
            None => crate::point_identity::same_patch_point(model.geom(), existing, point, dec)?,
            known => known,
        }
    };
    match identity {
        Some(equal) => Ok(equal),
        None => coincident(model.geom().same_point(existing, point, dec), code),
    }
}

/// Whether two points are the same, by the surfaces they lie on where those
/// tell and by their coordinates otherwise.
pub(crate) fn same_point(
    model: &Model,
    a: PointId,
    b: PointId,
    dec: &mut Decider,
    code: &'static str,
) -> Result<bool, Refusal> {
    let geom = model.geom();
    let known = a == b
        || geom
            .facts()
            .holds(FactKind::Coincident, GeomKey::Point(a), GeomKey::Point(b))
        || geom.position(a).plainly_apart(&geom.position(b));
    if !known && let Some(same) = crate::point_identity::same_patch_point(geom, a, b, dec)? {
        return Ok(same);
    }
    coincident(geom.same_point(a, b, dec), code)
}

pub(crate) fn r(n: i64) -> Rational {
    Rational::from_i64(n)
}
pub(crate) fn unit(axis: usize) -> Vector3 {
    RVector3::new(
        r(i64::from(axis == 0)),
        r(i64::from(axis == 1)),
        r(i64::from(axis == 2)),
    )
    .to_real()
}

pub(crate) fn perpendicular(
    vector: &Vector3,
    dec: &mut Decider,
    code: &'static str,
) -> Result<Vector3, Refusal> {
    transverse(vector, dec, code)?
        .ok_or_else(|| refusal(code, "zero direction has no transverse axis"))
}

/// A direction perpendicular to `vector`, or `None` when `vector` is
/// exactly zero. The decisions are those of [`perpendicular`].
pub(crate) fn transverse(
    vector: &Vector3,
    dec: &mut Decider,
    code: &'static str,
) -> Result<Option<Vector3>, Refusal> {
    for axis in 0..3 {
        let direction = vector.cross(&unit(axis));
        if sign(&direction.norm_squared(), dec, code)? != Sign::Zero {
            return Ok(Some(direction));
        }
    }
    Ok(None)
}

/// A diagonal enumeration of two signed Calkin-Wilf sequences. Its rational
/// pairs are dense, unlike a single polynomial family of ray directions.
pub(crate) fn probe_parameters(index: u32) -> (Rational, Rational) {
    fn fraction(index: u64) -> Rational {
        if index == 0 {
            return Rational::zero();
        }
        let positive = index.div_ceil(2);
        let mut numerator = 1i64;
        let mut denominator = 1i64;
        let highest = 63 - positive.leading_zeros();
        for bit in (0..highest).rev() {
            if positive & (1u64 << bit) == 0 {
                denominator += numerator;
            } else {
                numerator += denominator;
            }
        }
        if index.is_multiple_of(2) {
            numerator = -numerator;
        }
        Rational::from_ratio(numerator, denominator).expect("positive Calkin-Wilf denominator")
    }
    let index = u64::from(index);
    let diagonal = ((index * 8 + 1).isqrt() - 1) / 2;
    let left = index - diagonal * (diagonal + 1) / 2;
    (fraction(left), fraction(diagonal - left))
}

#[cfg(test)]
mod contact_fact_tests {
    use super::*;
    use catallax_shapes::{Circle, Line, Plane, Point3, PointDef, Surface};

    fn fixture() -> (Model, PointId, CurveId, CurveId) {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let source = model.geom_mut().add_curve(Curve::Line(
            Line::new(Point3::origin(), unit(0), &mut dec).unwrap(),
        ));
        let barrier = model.geom_mut().add_curve(Curve::Circle(
            Circle::new(Point3::origin(), unit(2), Real::one(), unit(0), &mut dec).unwrap(),
        ));
        let point = model.geom_mut().add_point(PointDef::Explicit(Point3::new(
            Real::one(),
            Real::zero(),
            Real::zero(),
        )));
        (model, point, source, barrier)
    }
    #[test]
    fn direct_point_curve_fact_retains_analytic_contact() {
        let (mut model, point, source, barrier) = fixture();
        let source_equations = model.geom().curve(source).equations(model.geom()).unwrap();
        let equations = model.geom().curve(barrier).equations(model.geom()).unwrap();
        assert!(!equation_is_source_contact(
            &model,
            point,
            source,
            barrier,
            1,
            &equations[1],
            &source_equations
        ));
        model.geom_mut().record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Point(point),
            b: GeomKey::Curve(barrier),
            at: None,
            origin: FactOrigin::Proof(catallax_numbers::ZeroProof::ExactArithmetic),
        });
        assert!(equation_is_source_contact(
            &model,
            point,
            source,
            barrier,
            1,
            &equations[1],
            &source_equations
        ));
    }
    #[test]
    fn a_shared_plane_does_not_prove_the_other_circle_equation() {
        let (mut model, _, source, barrier) = fixture();
        let point = model
            .geom_mut()
            .add_point(PointDef::Explicit(Point3::origin()));
        let plane = model.geom_mut().add_surface(Surface::Plane(
            Plane::new(Point3::origin(), unit(2), unit(0), &mut Decider::default()).unwrap(),
        ));
        model.geom_mut().record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Point(point),
            b: GeomKey::Surface(plane),
            at: None,
            origin: FactOrigin::Proof(catallax_numbers::ZeroProof::ExactArithmetic),
        });
        let source_equations = model.geom().curve(source).equations(model.geom()).unwrap();
        let equations = model.geom().curve(barrier).equations(model.geom()).unwrap();
        assert!(!equation_is_source_contact(
            &model,
            point,
            source,
            barrier,
            1,
            &equations[1],
            &source_equations
        ));
    }
    #[test]
    fn opposite_source_equation_retains_the_same_zero_contact() {
        let (model, point, source, barrier) = fixture();
        let equations = model.geom().curve(barrier).equations(model.geom()).unwrap();
        let opposite = -&equations[0];
        assert!(equation_is_source_contact(
            &model,
            point,
            source,
            barrier,
            0,
            &equations[0],
            &[opposite]
        ));
    }
    #[test]
    fn coincident_curve_fact_retains_contact_under_a_different_definition() {
        let (mut model, point, source, _) = fixture();
        let barrier = model.geom_mut().add_curve(Curve::Line(
            Line::new(
                Point3::new(Real::from_i64(2), Real::zero(), Real::zero()),
                unit(0).scaled(&Real::from_i64(2)),
                &mut Decider::default(),
            )
            .unwrap(),
        ));
        model.geom_mut().record_fact(Fact {
            kind: FactKind::Coincident,
            a: GeomKey::Curve(source),
            b: GeomKey::Curve(barrier),
            at: None,
            origin: FactOrigin::Proof(catallax_numbers::ZeroProof::ExactArithmetic),
        });
        let source_equations = model.geom().curve(source).equations(model.geom()).unwrap();
        let equations = model.geom().curve(barrier).equations(model.geom()).unwrap();
        for (index, equation) in equations.iter().enumerate() {
            assert!(equation_is_source_contact(
                &model,
                point,
                source,
                barrier,
                index,
                equation,
                &source_equations
            ));
        }
    }
}

/// A starved decision must reach the caller with its code and bound intact,
/// whatever code this wrapper reports. See docs/NOT-EXACT-INVENTORY.md.
#[cfg(test)]
mod undecided_evidence {
    use super::*;
    use catallax_numbers::{BudgetPolicy, Decider, NotExact, Outcome, Real};

    fn starved() -> Decider {
        Decider::new(BudgetPolicy {
            max_precision_bits: 64,
            max_work: 0,
        })
    }

    fn undecided(value: &Real) -> NotExact {
        match starved().sign(value) {
            Outcome::NotExact(decision) => decision,
            other => panic!("an empty allowance must stop undecided: {other:?}"),
        }
    }

    #[test]
    fn boolean_sign_keeps_the_decision() {
        let value = Real::from(2).sqrt();
        let decision = undecided(&value);
        let refusal = sign(&value, &mut starved(), "boolean.classify-ambiguous").unwrap_err();
        assert_eq!(refusal.code, "boolean.classify-ambiguous");
        assert_eq!(refusal.undecided(), Some(&decision));
    }

    #[test]
    fn boolean_sameness_keeps_the_decision() {
        let value = Real::from(2).sqrt();
        let decision = undecided(&value);
        let refusal = coincident(
            Outcome::<()>::NotExact(decision.clone()),
            "boolean.merge-ambiguous",
        )
        .unwrap_err();
        assert_eq!(refusal.code, "boolean.merge-ambiguous");
        assert_eq!(refusal.undecided(), Some(&decision));
    }
}

#[cfg(test)]
mod net_exclusion_tests {
    use super::*;
    use catallax_numbers::{Rational, Real, with_operation_budget};
    use catallax_shapes::{BSplineSurface, Point3, PointDef, RationalPatch};

    fn q(n: i64, d: i64) -> Real {
        Rational::from_ratio(n, d).unwrap().into()
    }

    #[test]
    fn a_point_clear_of_a_patch_net_needs_no_preimage() {
        // A face probe can land anywhere, such as on the axis a thread winds
        // round. Its incidence with a patch whose net it misses is settled
        // without a preimage solve, so it charges nothing.
        let mut dec = Decider::default();
        let controls = vec![
            Point3::new(q(4, 1), q(0, 1), q(6, 1)),
            Point3::new(q(4, 1), q(0, 1), q(8, 1)),
            Point3::new(q(0, 1), q(4, 1), q(7, 1)),
            Point3::new(q(0, 1), q(4, 1), q(9, 1)),
        ];
        let knots = || [0, 0, 1, 1].map(Rational::from_i64).to_vec();
        let carrier = BSplineSurface::new(
            [1, 1],
            [knots(), knots()],
            [2, 2],
            controls,
            vec![Real::one(); 4],
            &mut dec,
        )
        .unwrap();
        let patch = RationalPatch::new(carrier, &mut dec).unwrap();
        let on = patch.point_at(&[q(1, 3), q(1, 2)], &mut dec).unwrap();
        let mut model = Model::new();
        let surface = model.geom_mut().add_surface(Surface::BSpline(patch.into()));
        let axis =
            model
                .geom_mut()
                .add_point(PointDef::Explicit(Point3::new(q(0, 1), q(0, 1), q(0, 1))));
        let (clear, work) = with_operation_budget(1_000, || {
            on_surface(
                &model,
                surface,
                axis,
                &mut Decider::default(),
                "test.incidence",
            )
        });
        assert!(!clear.unwrap());
        assert_eq!(work.used, 0, "{work:?}");
        let on = model.geom_mut().add_point(PointDef::Explicit(on));
        assert!(on_surface(&model, surface, on, &mut dec, "test.incidence").unwrap());
    }
}
