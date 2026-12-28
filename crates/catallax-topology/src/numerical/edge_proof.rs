//! Whole-edge distance certificates, independent of sampled admission.

#[cfg(test)]
mod tests;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicBool, Ordering};

use catallax_numbers::{Ball, Decider, FactKind, Rational, Refusal};
use catallax_shapes::{BSplineCurve, Circle, Curve, GeomKey, ParamKind, Point3, Surface, Vector3};

use super::edge_gap::{face_copy, traversal};
use super::gap::FaceCopyRef;
use super::{
    BITS, NumericalBody, NumericalDefinition, NumericalEdge, NumericalFace, NumericalNativeTrim,
    NumericalTrim,
};
use crate::{BodyId, EdgeId, Loop, Model, Tolerance};

/// The edge's identifier in the part passed to the proof request.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EdgeProofKey {
    /// Handle in the exact part's model.
    Exact(EdgeId),
    /// Stable edge key in the numerical definition.
    Numerical(String),
}

/// Why an edge did not receive a whole-edge certificate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeProofFailure {
    /// A certified lower bound at some parameter exceeded the requested limit.
    AboveLimit,
    /// The edge used its share of the requested work cap.
    WorkCap,
    /// The caller cancelled before this edge was proved.
    Cancelled,
    /// There is no supported face copy or exact incidence proof for a use.
    Unsupported,
    /// A range could not be isolated at the working precision and subdivision depth.
    Unresolved,
}

/// Result for an entire edge, including all its face uses.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EdgeProofOutcome {
    /// A whole-edge certificate within the requested gap limit.
    Proved {
        /// Outward upper bound on the maximum gap, in millimetres.
        upper_mm: Rational,
    },
    /// No bound within the requested limit was proved for the whole edge.
    CouldNotProve(EdgeProofFailure),
}

/// A proof result tied to one edge of the input part.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EdgeProof {
    /// Which body of the part the edge is in, counted as the part holds its
    /// bodies: 0 for a part that is one body. An opened file holds each body
    /// as it opened, and an exact body's edge handles are its own model's, so
    /// two bodies may give the same key.
    pub body: usize,
    /// Edge identifier in that body.
    pub edge: EdgeProofKey,
    /// Result after checking the edge's face uses.
    pub outcome: EdgeProofOutcome,
}

/// Request-local results. No part, tolerance or admission evidence is modified.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EdgeProofReport {
    /// One row per edge in the exact model or numerical definition order.
    pub edges: Vec<EdgeProof>,
    /// Number of work units spent across the part.
    pub work: u64,
}

#[derive(Clone, Copy)]
struct Work<'a> {
    left: u64,
    cancel: &'a AtomicBool,
    charged: bool,
}

impl Work<'_> {
    fn check_cancel(&self) -> Result<(), EdgeProofFailure> {
        if self.cancel.load(Ordering::Relaxed) {
            return Err(EdgeProofFailure::Cancelled);
        }
        Ok(())
    }

    fn spend(&mut self, dec: Option<&mut Decider>) -> Result<(), EdgeProofFailure> {
        self.check_cancel()?;
        self.left = self.left.checked_sub(1).ok_or(EdgeProofFailure::WorkCap)?;
        if self.charged
            && let Some(dec) = dec
        {
            dec.charge_traversal(1)
                .map_err(|_| EdgeProofFailure::WorkCap)?;
        }
        Ok(())
    }

    // A hard use cannot consume the whole part's allowance before other edges are tried.
    fn edge(
        &mut self,
        remaining_edges: usize,
        prove: impl FnOnce(&mut Self) -> Result<Rational, EdgeProofFailure>,
    ) -> EdgeProofOutcome {
        let slice = self.left.div_ceil(remaining_edges as u64);
        let mut work = Self {
            left: slice,
            ..*self
        };
        let result = work.check_cancel().and_then(|()| prove(&mut work));
        self.left -= slice - work.left;
        match work.check_cancel().and(result) {
            Ok(upper_mm) => EdgeProofOutcome::Proved { upper_mm },
            Err(reason) => EdgeProofOutcome::CouldNotProve(reason),
        }
    }
}

/// Proves zero gap from whole-carrier incidence for the edges of an exact part.
/// One work unit checks one edge use. A stored tolerance is not a proof.
pub fn prove_exact_edges(
    model: &Model,
    body: BodyId,
    work_cap: u64,
    cancel: &AtomicBool,
) -> EdgeProofReport {
    let edges = model.edges_of_body(body);
    let mut uses = Vec::new();
    for face in model.faces_of_body(body) {
        for boundary in &model.face(face).loops {
            if let Loop::Coedges(coedges) = model.loop_(*boundary) {
                uses.extend(coedges.iter().map(|id| (model.coedge(*id).edge, face)));
            }
        }
    }
    uses.sort_unstable();
    let mut work = Work {
        left: work_cap,
        cancel,
        charged: false,
    };
    let mut report = Vec::with_capacity(edges.len());
    for (i, &id) in edges.iter().enumerate() {
        let begin = uses.partition_point(|&(edge, _)| edge < id);
        let end = uses.partition_point(|&(edge, _)| edge <= id);
        let adjacent = &uses[begin..end];
        let outcome = work.edge(edges.len() - i, |work| {
            let edge = model.edge(id);
            if adjacent.is_empty() || edge.tolerance.is_some() {
                return Err(EdgeProofFailure::Unsupported);
            }
            for &(_, face) in adjacent {
                work.spend(None)?;
                let face = model.face(face);
                if face.tolerance.is_some()
                    || !model.geom().facts().holds(
                        FactKind::Incident,
                        GeomKey::Curve(edge.curve),
                        GeomKey::Surface(face.surface),
                    )
                {
                    return Err(EdgeProofFailure::Unsupported);
                }
            }
            Ok(Rational::zero())
        });
        report.push(EdgeProof {
            body: 0,
            edge: EdgeProofKey::Exact(id),
            outcome,
        });
    }
    EdgeProofReport {
        edges: report,
        work: work_cap - work.left,
    }
}

pub(super) type FaceUse = (usize, usize, usize);
pub(super) type UseBounds = BTreeMap<FaceUse, Rational>;
pub(super) type EdgeUseBounds = BTreeMap<usize, UseBounds>;

/// Proves a distance upper bound no greater than `limit` for each numerical edge.
/// One work unit visits one parameter interval, projected trim endpoint or control.
/// Cancellation is observed between visits. Spline range evaluations within a
/// visit are synchronous. The result never relies on admission samples or tags.
pub fn prove_numerical_edges(
    body: &NumericalBody,
    limit: &Tolerance,
    work_cap: u64,
    cancel: &AtomicBool,
) -> EdgeProofReport {
    prove_numerical_selection(
        body.definition(),
        body.native_trims(),
        limit,
        work_cap,
        cancel,
        None,
        None,
        ProofMode::General,
        &mut Decider::default(),
    )
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum ProofMode {
    General,
    Boolean,
    /// As [`ProofMode::Boolean`], with each use proved cell by cell from a
    /// predicted depth. Only for new edges on certified sections.
    Sectioned,
    EdgeEdit,
}

impl ProofMode {
    /// Whether the Boolean enclosures apply.
    fn boolean(self) -> bool {
        matches!(self, Self::Boolean | Self::Sectioned)
    }
}

#[allow(clippy::too_many_arguments)]
fn prove_numerical_selection(
    definition: &NumericalDefinition,
    native_trims: &[NumericalNativeTrim],
    limit: &Tolerance,
    work_cap: u64,
    cancel: &AtomicBool,
    selected: Option<&BTreeSet<usize>>,
    mut bounds: Option<&mut EdgeUseBounds>,
    mode: ProofMode,
    dec: &mut Decider,
) -> EdgeProofReport {
    let native: BTreeMap<_, _> = native_trims
        .iter()
        .map(|trim| {
            (
                (trim.face.as_str(), trim.boundary, trim.use_index),
                &trim.curve,
            )
        })
        .collect();
    let includes = |index| selected.is_none_or(|edges| edges.contains(&index));
    let mut uses = Vec::new();
    for (face_index, face) in definition.faces.iter().enumerate() {
        for (boundary, trims) in face.loops.iter().enumerate() {
            for (slot, trim) in trims.iter().enumerate() {
                if includes(trim.edge) {
                    uses.push((trim.edge, face_index, boundary, slot));
                }
            }
        }
    }
    uses.sort_unstable();
    let mut uses = uses.as_slice();
    let limit_sq = limit.mm() * limit.mm();
    let mut work = Work {
        left: work_cap,
        cancel,
        charged: selected.is_some(),
    };
    let mut remaining = (0..definition.edges.len()).filter(|&i| includes(i)).count();
    let mut report = Vec::with_capacity(remaining);
    for (i, edge) in definition
        .edges
        .iter()
        .enumerate()
        .filter(|(i, _)| includes(*i))
    {
        let (adjacent, rest) = uses.split_at(uses.partition_point(|&(edge, ..)| edge <= i));
        uses = rest;
        let outcome = work.edge(remaining, |work| {
            if adjacent.is_empty() {
                return Err(EdgeProofFailure::Unsupported);
            }
            let mut upper = Rational::zero();
            for &(_, face_index, boundary, slot) in adjacent {
                work.check_cancel()?;
                let face = &definition.faces[face_index];
                let trim = &face.loops[boundary][slot];
                let native = native.get(&(face.key.as_str(), boundary, slot)).copied();
                let squared = prove_use_on(edge, face, trim, native, &limit_sq, work, dec, mode)?;
                if let Some(bounds) = bounds.as_deref_mut() {
                    bounds.entry(i).or_default().insert(
                        (face_index, boundary, slot),
                        distance_bound(&squared, limit.mm()),
                    );
                }
                upper = upper.max(squared);
            }
            Ok(distance_bound(&upper, limit.mm()))
        });
        remaining -= 1;
        report.push(EdgeProof {
            body: 0,
            edge: EdgeProofKey::Numerical(edge.key.clone()),
            outcome,
        });
    }
    EdgeProofReport {
        edges: report,
        work: work_cap - work.left,
    }
}

pub(super) fn certified_bounds(
    definition: &NumericalDefinition,
    native_trims: &[NumericalNativeTrim],
    selected: &BTreeSet<usize>,
    limit: &Rational,
    mode: ProofMode,
    dec: &mut Decider,
) -> Result<EdgeUseBounds, Refusal> {
    if selected.is_empty() {
        return Ok(BTreeMap::new());
    }
    if selected
        .last()
        .is_some_and(|last| *last >= definition.edges.len())
    {
        return Err(Refusal::new(
            "numerical.edge-proof",
            "a selected edge is absent",
        ));
    }
    let mut bounds = BTreeMap::new();
    let report = prove_numerical_selection(
        definition,
        native_trims,
        &Tolerance::new(limit.clone())?,
        super::DEFAULT_WORK,
        &AtomicBool::new(false),
        Some(selected),
        Some(&mut bounds),
        mode,
        dec,
    );
    dec.charge_traversal(0)?;
    for proof in report.edges {
        if !matches!(proof.outcome, EdgeProofOutcome::Proved { .. }) {
            return Err(Refusal::new(
                "numerical.edge-proof",
                format!(
                    "no whole-edge bound within the cap for {:?}: {:?}",
                    proof.edge, proof.outcome
                ),
            ));
        }
    }
    Ok(bounds)
}

pub(super) fn certified_refit_bound(
    edge: &NumericalEdge,
    face: &NumericalFace,
    trim: &NumericalTrim,
    curve: &BSplineCurve,
    cap: &Rational,
    account: &mut super::edge_gap::UseDraw<'_>,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    account.draw_on(|limits, spent| {
        let mut work = Work {
            left: limits.work,
            cancel: &AtomicBool::new(false),
            charged: true,
        };
        catallax_numbers::reuse_operation_enclosures();
        let proof = prove_use_on(
            edge,
            face,
            trim,
            Some(curve),
            &(cap * cap),
            &mut work,
            dec,
            ProofMode::General,
        );
        *spent = limits.work - work.left;
        dec.charge_traversal(0)?;
        Ok(proof.ok().map(|squared| distance_bound(&squared, cap)))
    })
}

fn distance_bound(squared: &Rational, cap: &Rational) -> Rational {
    ball(squared)
        .sqrt()
        .expect("nonnegative squared gap")
        .hi()
        .min(cap.clone())
}

fn ball(q: &Rational) -> Ball {
    Ball::from_rational(q, BITS)
}

fn range(bounds: [&Rational; 2]) -> Ball {
    ball(bounds[0]).hull(&ball(bounds[1]))
}

fn vector(values: [&catallax_numbers::Real; 3], dec: &Decider) -> Result<[Ball; 3], Refusal> {
    let [x, y, z] = values;
    Ok([
        dec.enclose_at(x, BITS)?,
        dec.enclose_at(y, BITS)?,
        dec.enclose_at(z, BITS)?,
    ])
}

fn delta(a: &[Ball; 3], b: &[Ball; 3]) -> [Ball; 3] {
    std::array::from_fn(|i| &a[i] - &b[i])
}

fn norm_squared(a: &[Ball; 3]) -> Ball {
    a[0].square() + a[1].square() + a[2].square()
}

fn position(
    curve: &Curve,
    t: [&Rational; 2],
    bits: u32,
    dec: &Decider,
) -> Result<[Ball; 3], Refusal> {
    match curve {
        Curve::BSpline(spline) => spline.evaluate_box(t, bits, dec),
        _ => curve
            .evaluate(&range(t).with_precision(bits), dec)?
            .ok_or_else(|| {
                Refusal::new("topology.edge-proof-curve", "curve has no range evaluator")
            }),
    }
}

type UvBox = [[Rational; 2]; 2];

fn chart(surface: &Surface, uv: &UvBox, bits: u32, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    if let Surface::BSpline(s) = surface {
        return s
            .carrier()
            .evaluate_box(uv[0].each_ref(), uv[1].each_ref(), bits, dec);
    }
    check_chart_domain(surface, uv)?;
    surface.evaluate(
        &range(uv[0].each_ref()).with_precision(bits),
        &range(uv[1].each_ref()).with_precision(bits),
        dec,
    )
}

fn check_chart_domain(surface: &Surface, uv: &UvBox) -> Result<(), Refusal> {
    for ([lo, hi], domain) in uv.iter().zip(surface.domain()) {
        let inside = match domain {
            ParamKind::Ray => lo >= &Rational::zero(),
            ParamKind::Latitude => {
                let pole = &Ball::pi(BITS).lo() / &Rational::from(2);
                lo >= &(-&pole) && hi <= &pole
            }
            _ => true,
        };
        if !inside {
            return Err(Refusal::new(
                "topology.edge-proof-domain",
                "box may leave the chart",
            ));
        }
    }
    Ok(())
}

enum ParameterMap<'a> {
    Linear {
        start: &'a Rational,
        uv: &'a [Rational; 2],
        slope: [Rational; 2],
    },
    Native(&'a BSplineCurve),
    Projected(&'a PlaneProjection),
}

struct PlaneProjection {
    origin: [Ball; 3],
    normal: [Ball; 3],
}

impl ParameterMap<'_> {
    fn monotone_uv(&self) -> bool {
        let Self::Native(spline) = self else {
            return false;
        };
        let one = Rational::one();
        if !spline
            .weights()
            .all(|weight| weight.rational_ref() == Some(&one))
        {
            return false;
        }
        let Some(controls): Option<Vec<_>> = spline
            .controls()
            .map(|p| Some([p.x.rational_ref()?, p.y.rational_ref()?]))
            .collect()
        else {
            return false;
        };
        (0..2).all(|axis| {
            controls
                .windows(2)
                .all(|pair| pair[0][axis] <= pair[1][axis])
                || controls
                    .windows(2)
                    .all(|pair| pair[0][axis] >= pair[1][axis])
        })
    }

    fn uv(&self, t: [&Rational; 2], bits: u32, dec: &Decider) -> Result<UvBox, Refusal> {
        Ok(match self {
            Self::Linear { start, uv, slope } => {
                let x = t.map(|x| x - *start);
                std::array::from_fn(|i| {
                    let mut limits = x.each_ref().map(|x| &uv[i] + &(&slope[i] * x));
                    limits.sort();
                    limits
                })
            }
            Self::Native(spline) => {
                let [u, v, _] = spline.evaluate_box(t, bits, dec)?;
                [[u.lo(), u.hi()], [v.lo(), v.hi()]]
            }
            Self::Projected(_) => unreachable!(),
        })
    }

    fn slope(&self, t: [&Rational; 2], dec: &Decider) -> Result<[Ball; 2], Refusal> {
        Ok(match self {
            Self::Linear { slope, .. } => slope.each_ref().map(ball),
            Self::Native(spline) => {
                let [u, v, _] = spline.jet_box(t, BITS, dec)?.first;
                [u, v]
            }
            Self::Projected(_) => unreachable!(),
        })
    }

    fn first(&self, t: [&Rational; 2], dec: &Decider) -> Result<(UvBox, [Ball; 2]), Refusal> {
        Ok(match self {
            Self::Linear { slope, .. } => (self.uv(t, BITS, dec)?, slope.each_ref().map(ball)),
            Self::Native(spline) => {
                let jet = spline.jet_box(t, BITS, dec)?;
                let [u, v, _] = jet.value;
                let [du, dv, _] = jet.first;
                ([[u.lo(), u.hi()], [v.lo(), v.hi()]], [du, dv])
            }
            Self::Projected(_) => unreachable!(),
        })
    }
}

struct Copies<'a> {
    curve: &'a Curve,
    surface: &'a Surface,
    map: ParameterMap<'a>,
    optimized: bool,
    monotone_uv: bool,
}

fn normal_residual(vector: &[Ball; 3], normal: &[Ball; 3]) -> [Ball; 3] {
    let dot = &vector[0] * &normal[0] + &vector[1] * &normal[1] + &vector[2] * &normal[2];
    let zero = ball(&Rational::zero());
    [dot, zero.clone(), zero]
}

impl Copies<'_> {
    fn residual(&self, t: [&Rational; 2], bits: u32, dec: &Decider) -> Result<[Ball; 3], Refusal> {
        let c = position(self.curve, t, bits, dec)?;
        if let ParameterMap::Projected(plane) = &self.map {
            // For the plane's orthogonal projection the residual is the signed normal distance.
            return Ok(normal_residual(&delta(&c, &plane.origin), &plane.normal));
        }
        let uv = if self.monotone_uv
            && let ParameterMap::Native(spline) = &self.map
        {
            let first = spline.evaluate_box([t[0]; 2], bits, dec)?;
            let last = spline.evaluate_box([t[1]; 2], bits, dec)?;
            std::array::from_fn(|i| {
                [
                    first[i].lo().min(last[i].lo()),
                    first[i].hi().max(last[i].hi()),
                ]
            })
        } else {
            self.map.uv(t, bits, dec)?
        };
        Ok(delta(&c, &chart(self.surface, &uv, bits, dec)?))
    }

    fn derivative(&self, t: [&Rational; 2], dec: &Decider) -> Result<Option<[Ball; 3]>, Refusal> {
        let tangent = match self.curve {
            Curve::Line(line) => vector([&line.dir.x, &line.dir.y, &line.dir.z], dec)?,
            Curve::Circle(circle) if self.optimized => position(
                &Curve::Circle(Circle {
                    center: Point3::origin(),
                    ref_dir: circle.normal.cross(&circle.ref_dir),
                    ..circle.clone()
                }),
                t,
                BITS,
                dec,
            )?,
            Curve::BSpline(spline) => spline.jet_box(t, BITS, dec)?.first,
            _ => return Ok(None),
        };
        if let ParameterMap::Projected(plane) = &self.map {
            return Ok(Some(normal_residual(&tangent, &plane.normal)));
        }
        let (uv, [u, v]) = if self.optimized {
            self.map.first(t, dec)?
        } else {
            (self.map.uv(t, BITS, dec)?, self.map.slope(t, dec)?)
        };
        let [su, sv] = match self.surface {
            Surface::BSpline(s) => {
                s.carrier()
                    .jet_box(uv[0].each_ref(), uv[1].each_ref(), BITS, dec)?
                    .first
            }
            s => {
                check_chart_domain(s, &uv)?;
                s.derivatives(&range(uv[0].each_ref()), &range(uv[1].each_ref()), dec)?
            }
        };
        Ok(Some(std::array::from_fn(|i| {
            &tangent[i] - &(&su[i] * &u + &sv[i] * &v)
        })))
    }

    fn spline_residual_acceleration(&self, t: [&Rational; 2], dec: &Decider) -> Option<[Ball; 3]> {
        let Surface::BSpline(surface) = self.surface else {
            return None;
        };
        let surface = surface.carrier();
        // Taylor's second-order remainder holds for a residual whose slope is
        // continuous and whose second derivative is bounded on each piece.
        // Jet boxes include both sides of a knot, so an interval may cross
        // knots of multiplicity below the degree. The slope jumps at the rest.
        let smooth = |knots: &[Rational], degree: usize, [lo, hi]: [&Rational; 2]| {
            let start = knots.partition_point(|knot| knot <= lo);
            let end = knots.partition_point(|knot| knot < hi).max(start);
            knots[start..end]
                .chunk_by(|a, b| a == b)
                .all(|run| run.len() < degree)
        };
        let zero = || ball(&Rational::zero());
        let curve_second = match self.curve {
            Curve::Line(_) => [zero(), zero(), zero()],
            Curve::BSpline(curve) if smooth(curve.knots(), curve.degree(), t) => {
                curve.jet_box(t, BITS, dec).ok()?.second
            }
            _ => return None,
        };
        let (uv, [u, v], [uu, vv]) = match &self.map {
            ParameterMap::Linear { slope, .. } => (
                self.map.uv(t, BITS, dec).ok()?,
                slope.each_ref().map(ball),
                [zero(), zero()],
            ),
            ParameterMap::Native(uv) if smooth(uv.knots(), uv.degree(), t) => {
                let jet = uv.jet_box(t, BITS, dec).ok()?;
                let [u, v, _] = jet.value;
                let [du, dv, _] = jet.first;
                let [ddu, ddv, _] = jet.second;
                ([[u.lo(), u.hi()], [v.lo(), v.hi()]], [du, dv], [ddu, ddv])
            }
            _ => return None,
        };
        let [a, b] = uv.each_ref().map(|axis| axis.each_ref());
        let [ku, kv] = surface.knots();
        let [du, dv] = surface.degrees();
        if !smooth(ku, du, a) || !smooth(kv, dv, b) {
            return None;
        }
        let jet = surface.jet_box(a, b, BITS, dec).ok()?;
        let [su, sv] = jet.first;
        let [suu, suv, svv] = jet.second;
        let u2 = u.square();
        let twice_uv = &ball(&Rational::from(2)) * &(&u * &v);
        let v2 = v.square();
        Some(std::array::from_fn(|i| {
            let lift_second =
                &su[i] * &uu + &sv[i] * &vv + &suu[i] * &u2 + &suv[i] * &twice_uv + &svv[i] * &v2;
            &curve_second[i] - &lift_second
        }))
    }
}

#[cfg(test)]
fn prove_use(
    edge: &NumericalEdge,
    face: &NumericalFace,
    trim: &NumericalTrim,
    native: Option<&BSplineCurve>,
    limit_sq: &Rational,
    work: &mut Work<'_>,
    dec: &mut Decider,
) -> Result<Rational, EdgeProofFailure> {
    prove_use_on(
        edge,
        face,
        trim,
        native,
        limit_sq,
        work,
        dec,
        ProofMode::General,
    )
}

#[allow(clippy::too_many_arguments)]
fn prove_use_on(
    edge: &NumericalEdge,
    face: &NumericalFace,
    trim: &NumericalTrim,
    native: Option<&BSplineCurve>,
    limit_sq: &Rational,
    work: &mut Work<'_>,
    dec: &mut Decider,
    mode: ProofMode,
) -> Result<Rational, EdgeProofFailure> {
    let optimized = mode != ProofMode::General;
    if !matches!(
        edge.curve,
        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) | Curve::BSpline(_)
    ) {
        return Err(EdgeProofFailure::Unsupported);
    }
    let [first, last] = traversal(trim, edge);
    let mut upper = Rational::zero();
    let projection;
    let map = match face_copy(face, trim, edge, native) {
        FaceCopyRef::Linear(uv) => {
            let span = last - first;
            if span == Rational::zero() {
                return Err(EdgeProofFailure::Unsupported);
            }
            ParameterMap::Linear {
                start: first,
                uv: &uv[0],
                slope: std::array::from_fn(|i| &(&uv[1][i] - &uv[0][i]) / &span),
            }
        }
        FaceCopyRef::Native(curve) => ParameterMap::Native(curve),
        FaceCopyRef::Projected => {
            let Surface::Plane(plane) = &face.surface else {
                return Err(EdgeProofFailure::Unsupported);
            };
            // The projected trim retains two declared endpoint copies as well.
            for (t, uv) in [first, last].into_iter().zip(&trim.uv) {
                work.spend(Some(dec))?;
                let residual = position(&edge.curve, [t, t], BITS, dec)
                    .and_then(|c| {
                        let uv = uv.each_ref().map(|x| [x.clone(), x.clone()]);
                        Ok(delta(&c, &chart(&face.surface, &uv, BITS, dec)?))
                    })
                    .map_err(|_| EdgeProofFailure::Unresolved)?;
                let squared = norm_squared(&residual);
                if squared.lo() > *limit_sq {
                    return Err(EdgeProofFailure::AboveLimit);
                }
                let bound = squared.hi();
                if bound > *limit_sq {
                    return Err(EdgeProofFailure::Unresolved);
                }
                upper = upper.max(bound);
            }
            let normal = &plane.normal;
            let origin = &plane.origin;
            let components = vector([&normal.x, &normal.y, &normal.z], dec)
                .map_err(|_| EdgeProofFailure::Unresolved)?;
            let length = dec
                .enclose_at(&normal.norm_squared().sqrt(), BITS)
                .ok()
                .and_then(|b| b.recip())
                .ok_or(EdgeProofFailure::Unresolved)?;
            projection = PlaneProjection {
                origin: vector([&origin.x, &origin.y, &origin.z], dec)
                    .map_err(|_| EdgeProofFailure::Unresolved)?,
                normal: components.map(|c| &c * &length),
            };
            ParameterMap::Projected(&projection)
        }
    };
    if optimized
        && let (ParameterMap::Projected(plane), Curve::BSpline(curve)) = (&map, &edge.curve)
    {
        let mut hull = upper.clone();
        for p in curve.controls() {
            work.spend(Some(dec))?;
            let point =
                vector([&p.x, &p.y, &p.z], dec).map_err(|_| EdgeProofFailure::Unresolved)?;
            let residual = normal_residual(&delta(&point, &plane.origin), &plane.normal);
            hull = hull.max(norm_squared(&residual).hi());
        }
        if hull <= *limit_sq {
            return Ok(hull);
        }
    }
    if optimized && let (ParameterMap::Projected(plane), Curve::Circle(_)) = (&map, &edge.curve) {
        let mut values = Vec::with_capacity(3);
        for t in cardinal_angles() {
            work.spend(Some(dec))?;
            let p = position(&edge.curve, [&t.lo(), &t.hi()], BITS, dec)
                .map_err(|_| EdgeProofFailure::Unresolved)?;
            values.push(normal_residual(&delta(&p, &plane.origin), &plane.normal));
        }
        let bound = upper.clone().max(harmonic_bound(&values));
        if bound <= *limit_sq {
            return Ok(bound);
        }
    }
    let (lo, hi) = (first.min(last), first.max(last));
    if optimized && carrier_row(&edge.curve, &face.surface, &map, [lo, hi]) {
        return Ok(upper);
    }
    if optimized
        && matches!(edge.curve, Curve::Circle(_))
        && !matches!(map, ParameterMap::Projected(_))
        && let Some(bound) =
            circular_copy(&edge.curve, &face.surface, &map, [lo, hi], work, dec, mode)?
        && bound <= *limit_sq
    {
        return Ok(bound);
    }
    if optimized
        && matches!(face.surface, Surface::Cylinder(_) | Surface::Torus(_))
        && let (Curve::BSpline(curve), ParameterMap::Native(uv)) = (&edge.curve, &map)
    {
        let preferred = limit_sq / &Rational::from(10_000);
        return RoundFit::new(&face.surface, curve, uv, dec)
            .map_err(|_| EdgeProofFailure::Unresolved)?
            .prove(lo, hi, limit_sq, &preferred, work, dec);
    }
    let copies = Copies {
        curve: &edge.curve,
        surface: &face.surface,
        monotone_uv: work.charged
            && !mode.boolean()
            && matches!(edge.curve, Curve::Circle(_))
            && map.monotone_uv(),
        map,
        optimized: optimized && (!matches!(edge.curve, Curve::Circle(_)) || mode.boolean()),
    };
    let bound = match mode {
        // The tests are not monotone under halving: a cell can stay unproved
        // where its parent passes. The plain halving then decides.
        ProofMode::Sectioned => match predicted(&copies, lo, hi, limit_sq, work, dec) {
            Err(EdgeProofFailure::Unresolved) => bisect(&copies, lo, hi, limit_sq, work, dec, 0)?,
            found => found?,
        },
        _ => bisect(&copies, lo, hi, limit_sq, work, dec, 0)?,
    };
    Ok(upper.max(bound))
}

/// Whether the edge curve is its face carrier's own end row, traced at the
/// same parameter. End interpolation of the clamped v knots then makes the
/// gap exactly zero, with no enclosure.
fn carrier_row(
    curve: &Curve,
    surface: &Surface,
    map: &ParameterMap<'_>,
    [lo, hi]: [&Rational; 2],
) -> bool {
    let (Curve::BSpline(curve), Surface::BSpline(surface), ParameterMap::Native(uv)) =
        (curve, surface, map)
    else {
        return false;
    };
    // The face copy is the line u = t, v = v0 on a range that holds the use.
    let knots = uv.knots();
    if uv.degree() != 1 || uv.control_count() != 2 || knots.len() != 4 {
        return false;
    }
    let (Some(start), Some(end)) = (
        uv.control(0).rational_components(),
        uv.control(1).rational_components(),
    ) else {
        return false;
    };
    if knots[0] != knots[1]
        || knots[2] != knots[3]
        || *start[0] != knots[0]
        || *end[0] != knots[3]
        || start[1] != end[1]
        || lo < &knots[0]
        || hi > &knots[3]
        || !uv
            .weights()
            .all(|w| w.rational_ref() == Some(&Rational::one()))
    {
        return false;
    }
    let carrier = surface.carrier();
    let [du, dv] = carrier.degrees();
    let [ku, kv] = carrier.knots();
    let [nu, nv] = carrier.control_count();
    let v0 = start[1];
    let row = if kv[..=dv].iter().all(|k| k == v0) {
        0
    } else if kv[nv..].iter().all(|k| k == v0) {
        nv - 1
    } else {
        return false;
    };
    let same_point = |a: &Point3, b: &Point3| {
        a.x.same_definition(&b.x) && a.y.same_definition(&b.y) && a.z.same_definition(&b.z)
    };
    curve.degree() == du
        && curve.knots() == ku
        && curve.control_count() == nu
        && (0..nu).all(|i| {
            same_point(curve.control(i), &carrier.controls()[i * nv + row])
                && curve
                    .weight(i)
                    .same_definition(&carrier.weights()[i * nv + row])
        })
}

fn cardinal_angles() -> [Ball; 3] {
    let half_turn = Ball::pi(BITS);
    [
        ball(&Rational::zero()),
        half_turn.clone(),
        half_turn * ball(&Rational::from_ratio(1, 2).unwrap()),
    ]
}

fn harmonic_bound(values: &[[Ball; 3]]) -> Rational {
    let half = ball(&Rational::from_ratio(1, 2).unwrap());
    let unit = range([&Rational::from(-1), &Rational::one()]);
    let residual = std::array::from_fn(|i| {
        let constant = &half * &(&values[0][i] + &values[1][i]);
        let cosine = &values[0][i] - &constant;
        let sine = &values[2][i] - &constant;
        constant + &unit * &cosine + &unit * &sine
    });
    norm_squared(&residual).hi()
}

fn circular_copy(
    curve: &Curve,
    surface: &Surface,
    map: &ParameterMap<'_>,
    [lo, hi]: [&Rational; 2],
    work: &mut Work<'_>,
    dec: &mut Decider,
    mode: ProofMode,
) -> Result<Option<Rational>, EdgeProofFailure> {
    let unproved = |_| EdgeProofFailure::Unresolved;
    if !matches!(surface, Surface::Cylinder(_) | Surface::Torus(_)) {
        return Ok(None);
    }
    work.spend(Some(dec))?;
    let mid = &(lo + hi) / &Rational::from(2);
    let (uv, slope) = if mode.boolean() {
        map.first([&mid, &mid], dec).map_err(unproved)?
    } else {
        let first = map.uv([lo, lo], BITS, dec).map_err(unproved)?;
        let last = map.uv([hi, hi], BITS, dec).map_err(unproved)?;
        (
            map.uv([&mid, &mid], BITS, dec).map_err(unproved)?,
            std::array::from_fn(|i| &range(last[i].each_ref()) - &range(first[i].each_ref())),
        )
    };
    let (along, rates) = match surface {
        Surface::Cylinder(cylinder) => (
            0,
            [cylinder.radius_sq.sqrt(), catallax_numbers::Real::one()],
        ),
        Surface::Torus(torus) => (
            usize::from(slope[1].mid().abs() > slope[0].mid().abs()),
            [&torus.major + &torus.minor, torus.minor.clone()],
        ),
        _ => unreachable!(),
    };
    let other = 1 - along;
    let sign = Rational::from(if slope[along].mid() < Rational::zero() {
        -1
    } else {
        1
    });
    let level = uv.each_ref().map(|[a, b]| &(a + b) / &Rational::from(2));
    let offset = &level[along] - &(&sign * &mid);
    let fixed = &level[other];
    let mut values = Vec::with_capacity(3);
    for t in cardinal_angles() {
        work.spend(Some(dec))?;
        let u = ball(&offset) + &ball(&sign) * &t;
        let mut uv = [
            [fixed.clone(), fixed.clone()],
            [fixed.clone(), fixed.clone()],
        ];
        uv[along] = [u.lo(), u.hi()];
        let lifted = chart(surface, &uv, BITS, dec).map_err(unproved)?;
        values.push(delta(
            &position(curve, [&t.lo(), &t.hi()], BITS, dec).map_err(unproved)?,
            &lifted,
        ));
    }
    let fixed_error = ball(&harmonic_bound(&values))
        .sqrt()
        .expect("nonnegative squared gap");
    let around = dec.enclose_at(&rates[along], BITS).map_err(unproved)?;
    let across = dec.enclose_at(&rates[other], BITS).map_err(unproved)?;
    let magnitude = |x: Ball| ball(&x.lo().abs().max(x.hi().abs()));
    if mode == ProofMode::EdgeEdit {
        let error_at = |at: &Rational, actual: [Ball; 2]| {
            let du = &actual[along] - &ball(&(&offset + &(&sign * at)));
            let dv = &actual[other] - &ball(fixed);
            (&around * &magnitude(du) + &across * &magnitude(dv)).hi()
        };
        let mut error = Rational::zero();
        match map {
            ParameterMap::Linear { .. } => {
                for t in [lo, hi] {
                    let uv = map.uv([t, t], BITS, dec).map_err(unproved)?;
                    error = error.max(error_at(
                        t,
                        uv.each_ref().map(|axis| range(axis.each_ref())),
                    ));
                }
            }
            ParameterMap::Native(uv) => {
                let one = Rational::one();
                let degree = uv.degree();
                if degree == 0
                    || !uv
                        .weights()
                        .all(|weight| weight.rational_ref() == Some(&one))
                {
                    return Ok(None);
                }
                for (index, point) in uv.controls().enumerate() {
                    work.spend(Some(dec))?;
                    let at = uv.knots()[index + 1..=index + degree]
                        .iter()
                        .fold(Rational::zero(), |sum, knot| &sum + knot)
                        / Rational::from(degree as i64);
                    let (Some(u), Some(v)) = (point.x.rational_ref(), point.y.rational_ref())
                    else {
                        return Ok(None);
                    };
                    error = error.max(error_at(&at, [ball(u), ball(v)]));
                }
            }
            ParameterMap::Projected(_) => unreachable!(),
        };
        return Ok(Some((fixed_error + ball(&error)).square().hi()));
    }
    let mut knots = vec![lo, hi];
    if let ParameterMap::Native(uv) = map {
        knots.extend(uv.knots().iter().filter(|&t| lo < t && t < hi));
    }
    knots.sort_unstable();
    knots.dedup();
    let mut error = Rational::zero();
    for span in knots.windows(2) {
        work.spend(Some(dec))?;
        let [a, b] = [span[0], span[1]];
        let mid = &(a + b) / &Rational::from(2);
        let uv = map.uv([&mid, &mid], BITS, dec).map_err(unproved)?;
        let (_, slope) = map.first([a, b], dec).map_err(unproved)?;
        let dt = range([&(a - &mid), &(b - &mid)]);
        let du = &range(uv[along].each_ref()) - &ball(&(&offset + &(&sign * &mid)))
            + &dt * &(&slope[along] - &ball(&sign));
        let dv = &range(uv[other].each_ref()) - &ball(fixed) + &dt * &slope[other];
        error = error.max((&around * &magnitude(du) + &across * &magnitude(dv)).hi());
    }
    Ok(Some((fixed_error + ball(&error)).square().hi()))
}

struct RoundFit<'a> {
    curve: &'a BSplineCurve,
    uv: &'a BSplineCurve,
    centre: [Ball; 3],
    frame: [[Ball; 3]; 3],
    major: Ball,
    minor: Option<Ball>,
}

impl<'a> RoundFit<'a> {
    fn new(
        surface: &Surface,
        curve: &'a BSplineCurve,
        uv: &'a BSplineCurve,
        dec: &Decider,
    ) -> Result<Self, Refusal> {
        let unit = |v: &Vector3| {
            let length = v.norm_squared().sqrt();
            vector(
                [&(&v.x / &length), &(&v.y / &length), &(&v.z / &length)],
                dec,
            )
        };
        let (centre, axis, reference, major, minor) = match surface {
            Surface::Cylinder(c) => (&c.origin, &c.axis, &c.ref_dir, c.radius_sq.sqrt(), None),
            Surface::Torus(t) => (
                &t.center,
                &t.axis,
                &t.ref_dir,
                t.major.clone(),
                Some(&t.minor),
            ),
            _ => unreachable!(),
        };
        Ok(Self {
            curve,
            uv,
            centre: vector([&centre.x, &centre.y, &centre.z], dec)?,
            frame: [unit(reference)?, unit(&axis.cross(reference))?, unit(axis)?],
            major: dec.enclose_at(&major, BITS)?,
            minor: minor
                .map(|radius| dec.enclose_at(radius, BITS))
                .transpose()?,
        })
    }

    fn residual_jet(
        &self,
        bounds: [&Rational; 2],
        dec: &Decider,
    ) -> Result<[[Ball; 3]; 3], Refusal> {
        let xyz = self.curve.jet_box(bounds, BITS, dec)?;
        let uv = self.uv.jet_box(bounds, BITS, dec)?;
        let sin_cos = |angle: &Ball| {
            let mid = ball(&angle.mid());
            let radius = angle.rad();
            let remainder = range([&(-&radius), &radius]);
            [&mid.sin() + &remainder, &mid.cos() + &remainder]
        };
        let [sin_u, cos_u] = sin_cos(&uv.value[0]);
        let [u, v, _] = &uv.first;
        let [uu, vv, _] = &uv.second;
        let [x, y, z] = &self.frame;
        let radial: [Ball; 3] = std::array::from_fn(|i| &cos_u * &x[i] + &sin_u * &y[i]);
        let tangent: [Ball; 3] = std::array::from_fn(|i| &cos_u * &y[i] - &sin_u * &x[i]);
        let ([r, dr, ddr], axial) = if let Some(minor) = &self.minor {
            let [sin_v, cos_v] = sin_cos(&uv.value[1]);
            let r = &self.major + &(minor * &cos_v);
            let z0 = minor * &sin_v;
            let z1 = minor * &cos_v;
            let dr = -(&z0 * v);
            let ddr = -(&z1 * &v.square() + &z0 * vv);
            let z2 = &z1 * vv - &z0 * &v.square();
            ([r, dr, ddr], [z0, &z1 * v, z2])
        } else {
            let zero = ball(&Rational::zero());
            (
                [self.major.clone(), zero.clone(), zero],
                [uv.value[1].clone(), v.clone(), vv.clone()],
            )
        };
        let along = [&r * u, &ball(&Rational::from(2)) * &(&dr * u) + &r * uu];
        let r2 = &ddr - &(&r * &u.square());
        let across = [r, dr, r2];
        let lift = [
            std::array::from_fn(|i| {
                self.centre[i].clone() + &across[0] * &radial[i] + &axial[0] * &z[i]
            }),
            std::array::from_fn(|i| {
                &along[0] * &tangent[i] + &across[1] * &radial[i] + &axial[1] * &z[i]
            }),
            std::array::from_fn(|i| {
                &along[1] * &tangent[i] + &across[2] * &radial[i] + &axial[2] * &z[i]
            }),
        ];
        let curve = [xyz.value, xyz.first, xyz.second];
        Ok(std::array::from_fn(|i| delta(&curve[i], &lift[i])))
    }

    fn prove(
        &self,
        lo: &Rational,
        hi: &Rational,
        limit_sq: &Rational,
        preferred: &Rational,
        work: &mut Work<'_>,
        dec: &mut Decider,
    ) -> Result<Rational, EdgeProofFailure> {
        let mut knots = vec![lo, hi];
        knots.extend(
            self.curve
                .knots()
                .iter()
                .chain(self.uv.knots())
                .filter(|&t| lo < t && t < hi),
        );
        knots.sort_unstable();
        knots.dedup();
        let mut upper = Rational::zero();
        for span in knots.windows(2) {
            upper = upper.max(self.span([span[0], span[1]], limit_sq, preferred, work, dec, 0)?);
        }
        Ok(upper)
    }

    fn span(
        &self,
        [lo, hi]: [&Rational; 2],
        limit_sq: &Rational,
        preferred: &Rational,
        work: &mut Work<'_>,
        dec: &mut Decider,
        depth: u8,
    ) -> Result<Rational, EdgeProofFailure> {
        work.spend(Some(dec))?;
        let middle = &(lo + hi) / &Rational::from(2);
        let [position, slope, _] = self
            .residual_jet([&middle, &middle], dec)
            .map_err(|_| EdgeProofFailure::Unresolved)?;
        let sample = norm_squared(&position);
        if sample.lo() > *limit_sq {
            return Err(EdgeProofFailure::AboveLimit);
        }
        let [_, _, acceleration] = self
            .residual_jet([lo, hi], dec)
            .map_err(|_| EdgeProofFailure::Unresolved)?;
        let offset = range([&(lo - &middle), &(hi - &middle)]);
        let half_square = offset.square() * ball(&Rational::from_ratio(1, 2).unwrap());
        let box_ = std::array::from_fn(|i| {
            position[i].clone() + &offset * &slope[i] + &half_square * &acceleration[i]
        });
        let upper = norm_squared(&box_).hi();
        let tight = &sample.hi() * &Rational::from_ratio(121, 100).unwrap();
        if upper <= *limit_sq && (upper <= *preferred || upper <= tight) {
            return Ok(upper);
        }
        if depth == 32 || lo == hi {
            return (upper <= *limit_sq)
                .then_some(upper)
                .ok_or(EdgeProofFailure::Unresolved);
        }
        let left = self.span([lo, &middle], limit_sq, preferred, work, dec, depth + 1)?;
        let right = self.span([&middle, hi], limit_sq, preferred, work, dec, depth + 1)?;
        Ok(left.max(right))
    }
}

// Each accepted leaf covers a closed interval. The maximum of all accepted
// leaves bounds the whole use; no point test can accept a non-point interval.
/// The proof of [`bisect`] over `[lo, hi]`, cell by cell from left to right.
/// A cell its tests do not prove is halved and its left half tried next.
/// After a proved cell the next starts one level coarser where the cell
/// there begins at its end, so a gap of steady size skips many of the cells
/// that would only be halved. The cells are
/// the same halvings of the range and pass the same tests, so the bound holds
/// as `bisect`'s does.
fn predicted(
    copies: &Copies<'_>,
    lo: &Rational,
    hi: &Rational,
    limit_sq: &Rational,
    work: &mut Work<'_>,
    dec: &mut Decider,
) -> Result<Rational, EdgeProofFailure> {
    const DEEPEST: u8 = 32;
    let width = hi - lo;
    let unit = 1u64 << DEEPEST;
    let at = |position: u64| -> Rational {
        let share = Rational::from_ratio(position as i64, unit as i64).expect("a nonzero unit");
        lo + &(&width * &share)
    };
    let mut upper = Rational::zero();
    let mut position = 0;
    let mut depth = 0;
    while position < unit {
        let end = position + (unit >> depth);
        match cell(copies, &at(position), &at(end), limit_sq, work, dec, depth)? {
            Some(bound) => {
                upper = upper.max(bound);
                position = end;
                if depth > 0 && position % (unit >> (depth - 1)) == 0 {
                    depth -= 1;
                }
            }
            None => depth += 1,
        }
    }
    Ok(upper)
}

/// One cell's tests: its bound when one of them proves the cell, `None`
/// when it must be halved.
fn cell(
    copies: &Copies<'_>,
    lo: &Rational,
    hi: &Rational,
    limit_sq: &Rational,
    work: &mut Work<'_>,
    dec: &mut Decider,
    depth: u8,
) -> Result<Option<Rational>, EdgeProofFailure> {
    work.spend(Some(dec))?;
    if copies.optimized && dec.check_deadline().is_err() {
        return Err(EdgeProofFailure::WorkCap);
    }
    let interval_only =
        work.charged && !copies.optimized && matches!(copies.curve, Curve::Circle(_));
    let bits = if interval_only && depth < 18 {
        24
    } else if interval_only && depth < 20 {
        64
    } else {
        BITS
    };
    if let Ok(residual) = copies.residual([lo, hi], bits, dec) {
        let squared = norm_squared(&residual);
        if squared.hi() <= *limit_sq {
            return Ok(Some(squared.hi()));
        }
        if interval_only && squared.lo() > *limit_sq {
            return Err(EdgeProofFailure::AboveLimit);
        }
    }
    let mid = &(lo + hi) / &Rational::from(2);
    if !interval_only && let Ok(center) = copies.residual([&mid, &mid], BITS, dec) {
        if norm_squared(&center).lo() > *limit_sq {
            return Err(EdgeProofFailure::AboveLimit);
        }
        if copies.optimized
            && let Some(acceleration) = copies.spline_residual_acceleration([lo, hi], dec)
            && let Ok(Some(slope)) = copies.derivative([&mid, &mid], dec)
        {
            let offset = range([&(lo - &mid), &(hi - &mid)]);
            let half_square = offset.square() * ball(&Rational::from_ratio(1, 2).unwrap());
            let enclosure = std::array::from_fn(|i| {
                &center[i] + &(&offset * &slope[i]) + &half_square * &acceleration[i]
            });
            let bound = norm_squared(&enclosure).hi();
            if bound <= *limit_sq {
                return Ok(Some(bound));
            }
        }
        // The residual is continuous and piecewise smooth. Spline jet boxes
        // include both knot sides, so the mean-value enclosure holds across knots.
        if let Ok(Some(derivative)) = copies.derivative([lo, hi], dec) {
            let offset = range([&(lo - &mid), &(hi - &mid)]);
            let enclosure = std::array::from_fn(|i| &center[i] + &(&offset * &derivative[i]));
            let bound = norm_squared(&enclosure).hi();
            if bound <= *limit_sq {
                return Ok(Some(bound));
            }
        }
    }
    if depth == 32 || lo == hi {
        return Err(EdgeProofFailure::Unresolved);
    }
    Ok(None)
}

/// The largest squared gap over `[lo, hi]`, halving each cell its tests do
/// not prove.
fn bisect(
    copies: &Copies<'_>,
    lo: &Rational,
    hi: &Rational,
    limit_sq: &Rational,
    work: &mut Work<'_>,
    dec: &mut Decider,
    depth: u8,
) -> Result<Rational, EdgeProofFailure> {
    if let Some(bound) = cell(copies, lo, hi, limit_sq, work, dec, depth)? {
        return Ok(bound);
    }
    let mid = &(lo + hi) / &Rational::from(2);
    let left = bisect(copies, lo, &mid, limit_sq, work, dec, depth + 1)?;
    let right = bisect(copies, &mid, hi, limit_sq, work, dec, depth + 1)?;
    Ok(left.max(right))
}
