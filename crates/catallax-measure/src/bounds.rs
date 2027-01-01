//! Analytic extrema candidates with exact trim membership. Traced branch extrema
//! use a budgeted second-derivative enclosure, never display geometry.

use crate::{
    Accuracy, Enclosure,
    integrate::{Stop, Work},
};
use catallax_intersect::{
    CurveForm, Cyclic, TracePiece, curve_form, cyclic_order, order_on_curve, trace,
};
use catallax_numbers::{
    Answer, Answered, BudgetPolicy, Decider, Interval, MarkLog, Outcome, Rational, Real, Refusal,
};
use catallax_shapes::{Point3, PointDef, SplineSupport, Surface, Torus, TorusSheet, Vector3};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense};
use std::collections::{BTreeMap, BTreeSet};

mod cut_patch;
mod finite_spline;
mod height;
mod spline;

/// An inclusive axis-aligned box containing the exact geometry, in model coordinates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BoundingBox {
    /// Inclusive lower coordinate bounds.
    pub min: [Rational; 3],
    /// Inclusive upper coordinate bounds.
    pub max: [Rational; 3],
}

#[derive(Clone)]
struct Extrema {
    min: [Enclosure; 3],
    max: [Enclosure; 3],
}
impl Extrema {
    fn merge(&mut self, other: &Self) {
        for i in 0..3 {
            self.min[i].lo = self.min[i].lo.clone().min(other.min[i].lo.clone());
            self.min[i].hi = self.min[i].hi.clone().min(other.min[i].hi.clone());
            self.max[i].lo = self.max[i].lo.clone().max(other.max[i].lo.clone());
            self.max[i].hi = self.max[i].hi.clone().max(other.max[i].hi.clone());
        }
    }
    fn reached(&self, accuracy: &Accuracy) -> bool {
        self.min
            .iter()
            .chain(&self.max)
            .all(|v| accuracy.reached(v))
    }
    fn finish(self, accuracy: &Accuracy) -> Answer<BoundingBox> {
        let mut marks = MarkLog::new();
        accuracy.mark(&mut marks, &self.min.each_ref(), "bounding minimum");
        accuracy.mark(&mut marks, &self.max.each_ref(), "bounding maximum");
        Answer::with_marks(
            BoundingBox {
                min: self.min.map(|v| v.lo),
                max: self.max.map(|v| v.hi),
            },
            marks,
        )
    }
}
fn merge(total: &mut Option<Extrema>, values: Extrema) {
    if let Some(total) = total {
        total.merge(&values);
    } else {
        *total = Some(values);
    }
}
fn budget() -> Refusal {
    Refusal::new(
        "measure.budget-exhausted",
        "no extrema enclosure within the measurement budget",
    )
}
fn stop(error: Stop) -> Refusal {
    match error {
        Stop::Refusal(r) => r,
        _ => budget(),
    }
}

struct Budget {
    policy: BudgetPolicy,
    bits: u32,
    remaining: u64,
}
/// The precision of a coordinate, where nothing says that less will do.
const BITS: u32 = 256;

impl Budget {
    fn new(bits: u32, dec: &Decider) -> Result<Self, Refusal> {
        let policy = *dec.policy();
        let bits = policy.max_precision_bits.min(bits);
        if bits == 0 || policy.max_work == 0 {
            return Err(budget());
        }
        Ok(Self {
            policy,
            bits,
            remaining: policy.max_work,
        })
    }
    fn work<T>(
        &mut self,
        dec: &Decider,
        f: impl FnOnce(&mut Work) -> Result<T, Stop>,
    ) -> Result<T, Refusal> {
        let mut work = Work::new(&self.policy, self.bits, self.remaining, dec).map_err(stop)?;
        let result = f(&mut work);
        self.remaining = work.remaining();
        result.map_err(stop)
    }
    fn point(&mut self, point: &Point3, dec: &Decider) -> Result<Extrema, Refusal> {
        self.work(dec, |work| {
            let values = [&point.x, &point.y, &point.z]
                .map(|x| work.real(x).map(|b| Enclosure::from_ball(&b)));
            let [x, y, z] = values;
            let min = [x?, y?, z?];
            Ok(Extrema {
                max: min.clone(),
                min,
            })
        })
    }
}

struct Query<'a> {
    model: &'a Model,
    body: Option<BodyId>,
    accuracy: &'a Accuracy,
    scratch: Option<Model>,
    budget: Budget,
    edges: BTreeMap<EdgeId, Extrema>,
    spline_faces: BTreeMap<FaceId, Extrema>,
    spline_rims: Option<BTreeSet<EdgeId>>,
    twin: finite_spline::Twin,
    held: Option<Reach>,
}

/// How far a body's vertices reach.
///
/// A piece of the body that is nowhere past these vertices moves no end of the box,
/// and stands for the stretch between them. That stretch is rounded inward, so it
/// is no bound of its own: whenever a piece is taken this way, the vertices
/// themselves have to go into the box ([`Query::ends`]).
struct Reach {
    /// On each axis, between the outermost vertices, rounded inward.
    between: Extrema,
    /// Those vertices, where the body was made.
    ends: [[Point3; 2]; 3],
    /// Whether a piece was taken for the stretch between them.
    used: std::cell::Cell<bool>,
}

impl Reach {
    fn of(model: &Model, body: BodyId, twin: &finite_spline::Twin) -> Option<Self> {
        let mut found: Option<[[(f64, Point3); 2]; 3]> = None;
        for vertex in model.vertices_of_body(twin.own(body)) {
            let p = model.geom().position(model.vertex(vertex).point);
            let at = twin.placed([&p.x, &p.y, &p.z].map(Real::approx));
            if let Some(found) = &mut found {
                for (ends, x) in found.iter_mut().zip(at) {
                    if x.hi() < ends[0].0 {
                        ends[0] = (x.hi(), p.clone());
                    }
                    if x.lo() > ends[1].0 {
                        ends[1] = (x.lo(), p.clone());
                    }
                }
            } else {
                found = Some(at.map(|x| [(x.hi(), p.clone()), (x.lo(), p.clone())]));
            }
        }
        let found = found?;
        let mut between = Vec::with_capacity(3);
        for ends in &found {
            let [lo, hi] = ends.each_ref().map(|(x, _)| Rational::from_f64_exact(*x));
            between.push(Enclosure { lo: lo?, hi: hi? });
        }
        let between: [Enclosure; 3] = between.try_into().ok()?;
        if between.iter().any(|x| x.lo > x.hi) {
            return None;
        }
        Some(Self {
            between: Extrema {
                min: between.clone(),
                max: between,
            },
            ends: found.map(|ends| ends.map(|(_, p)| p)),
            used: std::cell::Cell::new(false),
        })
    }

    /// The stretch between the vertices, for a piece that is nowhere past them.
    fn stretch(&self) -> Extrema {
        self.used.set(true);
        self.between.clone()
    }

    /// Whether a point is on no side of the body past its outermost vertices.
    /// Only its differences to them are looked at, so that a point level with one
    /// counts whatever the turn is.
    fn holds(&self, twin: &finite_spline::Twin, point: &Point3) -> bool {
        self.ends.iter().enumerate().all(|(axis, ends)| {
            [1.0, -1.0].into_iter().zip(ends).all(|(side, end)| {
                let apart = [(&point.x, &end.x), (&point.y, &end.y), (&point.z, &end.z)]
                    .map(|(x, y)| (!x.same_definition(y)).then(|| x.approx() - y.approx()));
                twin.beyond(axis, apart, side)
            })
        })
    }

    /// As [`Self::holds`], for all points of a box.
    fn holds_box(&self, twin: &finite_spline::Twin, bounds: &[Interval; 3]) -> bool {
        self.ends.iter().enumerate().all(|(axis, ends)| {
            [1.0, -1.0].into_iter().zip(ends).all(|(side, end)| {
                let end = [&end.x, &end.y, &end.z].map(Real::approx);
                let apart = std::array::from_fn(|k| {
                    let (x, y) = (bounds[k], end[k]);
                    let level = x == y && x.lo().total_cmp(&x.hi()).is_eq();
                    (!level).then(|| x - y)
                });
                twin.beyond(axis, apart, side)
            })
        })
    }
}

impl<'a> Query<'a> {
    /// An enclosure for a piece of the body whose controls, as the body has them that
    /// this one was made from, lie within the reach of the body's own vertices. The
    /// piece lies in the hull of its controls, so no end of the body's box is on it,
    /// and where between them its own extrema are makes no difference. Nothing for
    /// any other piece.
    fn inside<'b>(&self, controls: impl IntoIterator<Item = &'b Point3>) -> Option<Extrema> {
        let held = self.held.as_ref()?;
        controls
            .into_iter()
            .all(|point| held.holds(&self.twin, point))
            .then(|| held.stretch())
    }

    /// The outermost vertices as the body has them, where a piece was taken for the
    /// stretch between them. Every such piece was proved to be on no side past
    /// them, so with these the box holds it, however the stretch was rounded and
    /// however sharply the turn was read.
    fn ends(&mut self, dec: &Decider) -> Result<Option<Extrema>, Refusal> {
        let Some(held) = self.held.as_ref().filter(|held| held.used.get()) else {
            return Ok(None);
        };
        let mut total = None;
        for (at, end) in held.ends.iter().flatten().enumerate() {
            // One corner is often the end on several axes.
            let same = |other: &Point3| {
                other.x.same_node(&end.x) && other.y.same_node(&end.y) && other.z.same_node(&end.z)
            };
            if held.ends.iter().flatten().take(at).any(same) {
                continue;
            }
            merge(&mut total, self.budget.point(&self.twin.point(end), dec)?);
        }
        Ok(total)
    }

    fn new(
        model: &'a Model,
        body: Option<BodyId>,
        accuracy: &'a Accuracy,
        bits: u32,
        dec: &Decider,
    ) -> Result<Self, Refusal> {
        let budget = Budget::new(bits, dec)?;
        let twin = match body {
            Some(body) => finite_spline::Twin::of(model, body, bits, dec)?,
            None => finite_spline::Twin::default(),
        };
        Ok(Self {
            model,
            body,
            accuracy,
            scratch: None,
            budget,
            edges: BTreeMap::new(),
            spline_faces: BTreeMap::new(),
            spline_rims: None,
            held: body.and_then(|body| Reach::of(model, body, &twin)),
            twin,
        })
    }
    fn face(&mut self, id: FaceId, dec: &mut Decider) -> Result<Extrema, Refusal> {
        let accuracy = self.accuracy;
        if let Some(extrema) = self.spline_faces.get(&id) {
            return Ok(extrema.clone());
        }
        if matches!(
            self.model.geom().surface(self.model.face(id).surface),
            Surface::BSpline(SplineSupport::RationalPatch(_))
        ) {
            let whole = match catallax_topology::RationalPatchFace::of_face(self.model, id, dec) {
                Err(refusal) if refusal.code == catallax_numbers::GEOMETRIC_GAP_UNPROVEN => {
                    let extrema = self.cut_patch(id, refusal, dec)?;
                    self.spline_faces.insert(id, extrema.clone());
                    return Ok(extrema);
                }
                answer => answer?,
            };
            let checked = whole.ok_or_else(|| {
                Refusal::new(
                    "measure.rational-patch-domain",
                    "rational extrema require a checked complete face",
                )
            })?;
            let scale = accuracy.relative.clone().max(accuracy.absolute.clone());
            let mut width = if scale.is_zero() {
                Rational::one().mul_pow2(-i64::from(dec.policy().max_precision_bits))
            } else {
                scale.mul_pow2(-2)
            };
            loop {
                dec.check_deadline()?;
                let ranges = checked.support().ranges(&width, dec)?;
                let min = ranges.each_ref().map(|ends| Enclosure {
                    lo: ends[0][0].clone(),
                    hi: ends[0][1].clone(),
                });
                let max = ranges.each_ref().map(|ends| Enclosure {
                    lo: ends[1][0].clone(),
                    hi: ends[1][1].clone(),
                });
                let extrema = Extrema { min, max };
                if extrema.reached(accuracy) {
                    self.spline_faces.insert(id, extrema.clone());
                    return Ok(extrema);
                }
                let needed = extrema
                    .min
                    .iter()
                    .chain(&extrema.max)
                    .filter(|value| !accuracy.reached(value))
                    .map(|value| accuracy.allowed_width(value))
                    .min()
                    .expect("unreached coordinate");
                width = width.mul_pow2(-1);
                if needed > Rational::zero() {
                    width = width.min(needed.mul_pow2(-2));
                }
            }
        }
        if let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) =
            self.model.geom().surface(self.model.face(id).surface)
            && crate::rational_patch::atlas_is_whole_face(self.model, id, atlas, dec)?
        {
            let scale = accuracy.relative.clone().max(accuracy.absolute.clone());
            let mut width = if scale.is_zero() {
                Rational::one().mul_pow2(-i64::from(dec.policy().max_precision_bits))
            } else {
                scale.mul_pow2(-2)
            };
            loop {
                dec.check_deadline()?;
                let mut extrema: Option<Extrema> = None;
                for chart in atlas.charts() {
                    let ranges = chart.patch().ranges(&width, dec)?;
                    let here = Extrema {
                        min: ranges.each_ref().map(|ends| Enclosure {
                            lo: ends[0][0].clone(),
                            hi: ends[0][1].clone(),
                        }),
                        max: ranges.each_ref().map(|ends| Enclosure {
                            lo: ends[1][0].clone(),
                            hi: ends[1][1].clone(),
                        }),
                    };
                    match &mut extrema {
                        None => extrema = Some(here),
                        Some(total) => {
                            for axis in 0..3 {
                                if here.min[axis].lo < total.min[axis].lo {
                                    total.min[axis].lo = here.min[axis].lo.clone();
                                }
                                if here.min[axis].hi < total.min[axis].hi {
                                    total.min[axis].hi = here.min[axis].hi.clone();
                                }
                                if here.max[axis].lo > total.max[axis].lo {
                                    total.max[axis].lo = here.max[axis].lo.clone();
                                }
                                if here.max[axis].hi > total.max[axis].hi {
                                    total.max[axis].hi = here.max[axis].hi.clone();
                                }
                            }
                        }
                    }
                }
                let extrema = extrema.expect("an atlas has a chart");
                if extrema.reached(accuracy) {
                    self.spline_faces.insert(id, extrema.clone());
                    return Ok(extrema);
                }
                let needed = extrema
                    .min
                    .iter()
                    .chain(&extrema.max)
                    .filter(|value| !accuracy.reached(value))
                    .map(|value| accuracy.allowed_width(value))
                    .min()
                    .expect("unreached coordinate");
                width = width.mul_pow2(-1);
                if needed > Rational::zero() {
                    width = width.min(needed.mul_pow2(-2));
                }
            }
        }
        if let Surface::BSpline(SplineSupport::RollingSaddle(saddle)) =
            self.model.geom().surface(self.model.face(id).surface)
        {
            let tolerance = if self.accuracy.absolute.is_zero() {
                self.accuracy.relative.clone()
            } else {
                self.accuracy.absolute.clone()
            };
            let width = tolerance
                .mul_pow2(-2)
                .max(Rational::from_ratio(1, 1 << 40).expect("nonzero"));
            let mut min = std::array::from_fn(|_| Enclosure::exact(Rational::zero()));
            let mut max = min.clone();
            for axis in 0..3 {
                let [low, high] = saddle.range(axis, &width, dec)?;
                let [lo, hi] = low;
                min[axis] = Enclosure { lo, hi };
                let [lo, hi] = high;
                max[axis] = Enclosure { lo, hi };
            }
            let extrema = Extrema { min, max };
            self.spline_faces.insert(id, extrema.clone());
            return Ok(extrema);
        }
        if let Surface::BSpline(SplineSupport::BezierExtrusion(wall)) = self
            .model
            .geom()
            .surface(self.model.face(self.twin.face(id)).surface)
        {
            let far: Vec<Point3> = wall
                .controls()
                .iter()
                .map(|p| p.plus(wall.direction()))
                .collect();
            if let Some(extrema) = self.inside(wall.controls().iter().chain(&far)) {
                self.spline_faces.insert(id, extrema.clone());
                return Ok(extrema);
            }
        }
        if let Some(extrema) =
            finite_spline::band(self.model, id, &self.twin, accuracy, &mut self.budget, dec)?
        {
            self.spline_faces.insert(id, extrema.clone());
            return Ok(extrema);
        }
        let spline_boundary = spline::has_spline_boundary(self.model, id);
        let bounded_cap = if spline_boundary
            && matches!(
                self.model.geom().surface(self.model.face(id).surface),
                Surface::Plane(_)
            ) {
            if self.spline_rims.is_none() {
                self.spline_rims = Some(finite_spline::rims(
                    self.model, self.body, id, &self.twin, dec,
                )?);
            }
            finite_spline::cap(
                self.model,
                id,
                self.spline_rims.as_ref().expect("prepared rim proofs"),
            )
        } else {
            false
        };
        if spline_boundary && !bounded_cap {
            for (face, extrema) in
                spline::prism_faces(self.model, self.body, id, accuracy, &mut self.budget, dec)?
            {
                self.spline_faces.insert(face, extrema);
            }
            return Ok(self.spline_faces[&id].clone());
        }
        let surface = self.model.geom().surface(self.model.face(id).surface);
        if self.model.face(id).loops.is_empty() {
            let (center, radii) = match surface {
                Surface::Sphere(s) => (
                    &s.center,
                    std::array::from_fn::<_, 3, _>(|_| s.radius.clone()),
                ),
                Surface::Torus(t) => {
                    let axis = [&t.axis.x, &t.axis.y, &t.axis.z];
                    let squared = t.axis.norm_squared();
                    (
                        &t.center,
                        std::array::from_fn(|i| {
                            &(&t.major * &(Real::from(1) - &axis[i].square() / &squared).sqrt())
                                + &t.minor
                        }),
                    )
                }
                _ => {
                    return Err(Refusal::new(
                        "measure.unbounded-face",
                        "noncompact carrier has no finite trim",
                    ));
                }
            };
            return self.budget.work(dec, |work| {
                let coordinates = [&center.x, &center.y, &center.z];
                let mut min = std::array::from_fn(|_| Enclosure::exact(Rational::zero()));
                let mut max = min.clone();
                for i in 0..3 {
                    min[i] = Enclosure::from_ball(&work.real(&(coordinates[i] - &radii[i]))?);
                    max[i] = Enclosure::from_ball(&work.real(&(coordinates[i] + &radii[i]))?);
                }
                Ok(Extrema { min, max })
            });
        }
        let mut total = None;
        let mut edges = BTreeSet::new();
        let mut bands = BTreeSet::new();
        for lp in &self.model.face(id).loops {
            match self.model.loop_(*lp) {
                Loop::Vertex(v) => merge(
                    &mut total,
                    self.budget.point(
                        &self.model.geom().position(self.model.vertex(*v).point),
                        dec,
                    )?,
                ),
                Loop::Coedges(cs) => {
                    for c in cs {
                        let edge = self.model.coedge(*c).edge;
                        // A saddle's rail lies in its band, which the body's box
                        // measures. Alone this face has no extrema for it.
                        if let Some(band) = spline::saddle_band(self.model, edge) {
                            if self.body.is_none() {
                                return Err(Refusal::new(
                                    "measure.unsupported-surface",
                                    "a fitted rail has no certified extrema on its own",
                                ));
                            }
                            bands.insert(band);
                            continue;
                        }
                        edges.insert(edge);
                    }
                }
            }
        }
        for edge in edges {
            if !self.edges.contains_key(&edge) {
                let result = self.edge(edge, accuracy, dec)?;
                self.edges.insert(edge, result);
            }
            if let Some(total) = &mut total {
                total.merge(&self.edges[&edge]);
            } else {
                total = Some(self.edges[&edge].clone());
            }
        }
        // A band stands in for its rail, and it belongs to the same body. A wall
        // that a loop bounds alone has no other edge to name its extent.
        for band in bands {
            let extrema = self.face(band, dec)?;
            merge(&mut total, extrema);
        }
        if let Surface::BSpline(SplineSupport::RollingPipe(pipe)) = surface {
            for point in pipe.axis_extrema(dec)? {
                merge(&mut total, self.budget.point(&point, dec)?);
            }
            return total
                .ok_or_else(|| Refusal::new("measure.unbounded-face", "a pipe band has no rails"));
        }
        if let Surface::BSpline(SplineSupport::RollingMitre(band)) = surface {
            for point in band.axis_extrema(dec)? {
                merge(&mut total, self.budget.point(&point, dec)?);
            }
            return total.ok_or_else(|| {
                Refusal::new(
                    "measure.unbounded-face",
                    "a rolling mitre band has no extent",
                )
            });
        }
        if let Surface::BSpline(SplineSupport::LinearFillet(band)) = surface {
            catallax_topology::LinearFilletBand::of_face(self.model, id, dec)?.ok_or_else(
                || {
                    Refusal::new(
                        "measure.unsupported-surface",
                        "missing exact variable-band domain",
                    )
                },
            )?;
            for point in band.axis_extrema(dec)? {
                merge(&mut total, self.budget.point(&point, dec)?);
            }
            return total.ok_or_else(|| {
                Refusal::new(
                    "measure.unbounded-face",
                    "a variable band has no finite boundary",
                )
            });
        }
        // A cone face bounded by one whole circle is the cap up to its apex, and
        // nothing of the boundary names that point.
        if let Surface::Cone(cone) = surface
            && let [lp] = self.model.face(id).loops.as_slice()
            && let Loop::Coedges(coedges) = self.model.loop_(*lp)
            && let [coedge] = coedges.as_slice()
            && let edge = self.model.edge(self.model.coedge(*coedge).edge)
            && edge.start.is_none()
            && matches!(
                self.model.geom().curve(edge.curve),
                catallax_shapes::Curve::Circle(_)
            )
        {
            merge(&mut total, self.budget.point(&cone.apex, dec)?);
        }
        for candidate in interior_candidates(surface, dec)? {
            let scratch = self.scratch.get_or_insert_with(|| self.model.clone());
            if catallax_boolean::face_contains(scratch, id, &candidate, dec)? {
                merge(&mut total, self.budget.point(&candidate, dec)?);
            }
        }
        total.ok_or_else(|| {
            Refusal::new(
                "measure.unbounded-face",
                "face has no finite extrema candidates",
            )
        })
    }
    /// The extrema of a patch face that its patch's four rows do not bound.
    fn cut_patch(
        &mut self,
        id: FaceId,
        refusal: Refusal,
        dec: &mut Decider,
    ) -> Result<Extrema, Refusal> {
        let Some(region) = catallax_boolean::PatchRegion::of_face(self.model, id, dec)? else {
            return Err(refusal);
        };
        let accuracy = self.accuracy;
        let mut total = None;
        for lp in &self.model.face(id).loops {
            let Loop::Coedges(coedges) = self.model.loop_(*lp) else {
                return Err(refusal);
            };
            for coedge in coedges {
                let edge = self.model.coedge(*coedge).edge;
                if !self.edges.contains_key(&edge) {
                    let spline = matches!(
                        self.model.geom().curve(self.model.edge(edge).curve),
                        catallax_shapes::Curve::BSpline(_)
                    );
                    let found = if spline {
                        finite_spline::edge(
                            self.model,
                            edge,
                            &self.twin,
                            accuracy,
                            &mut self.budget,
                            dec,
                        )?
                    } else {
                        self.edge(edge, accuracy, dec)?
                    };
                    self.edges.insert(edge, found);
                }
                merge(&mut total, self.edges[&edge].clone());
            }
        }
        let Some(boundary) = total else {
            return Err(refusal);
        };
        let bits = self.budget.bits;
        let scratch = self.scratch.get_or_insert_with(|| self.model.clone());
        cut_patch::extrema(scratch, &region, boundary, accuracy, bits, dec)
    }
    fn edge(
        &mut self,
        id: EdgeId,
        accuracy: &Accuracy,
        dec: &mut Decider,
    ) -> Result<Extrema, Refusal> {
        if self
            .spline_rims
            .as_ref()
            .is_some_and(|rims| rims.contains(&id))
        {
            if let catallax_shapes::Curve::BSpline(curve) = self
                .model
                .geom()
                .curve(self.model.edge(self.twin.edge(id)).curve)
                && let Some(extrema) = self.inside(curve.controls())
            {
                return Ok(extrema);
            }
            return finite_spline::edge(
                self.model,
                id,
                &self.twin,
                accuracy,
                &mut self.budget,
                dec,
            );
        }
        let edge = self.model.edge(id);
        let (mut from, mut to) = (
            edge.start.map(|v| self.model.vertex(v).point),
            edge.end.map(|v| self.model.vertex(v).point),
        );
        if edge.sense == Sense::Reversed {
            std::mem::swap(&mut from, &mut to);
        }
        if let Some(held) = &self.held
            && let Some(bounds) = catallax_boolean::edge_bounds(self.model, self.twin.edge(id))
            && held.holds_box(&self.twin, &bounds)
        {
            return Ok(held.stretch());
        }
        let form = curve_form(self.model.geom(), edge.curve, dec)?;
        if matches!(
            form,
            CurveForm::Branch | CurveForm::PatchSection(_) | CurveForm::PatchPair(_)
        ) {
            let traced = trace(self.model.geom(), edge.curve, from, to, dec)?;
            return traced_extrema(traced.value.pieces(), accuracy, &mut self.budget, dec);
        }
        let closed = matches!(form, CurveForm::Circle { .. } | CurveForm::Ellipse { .. });
        if !closed && (from.is_none() || to.is_none()) {
            return Err(Refusal::new(
                "measure.unbounded-face",
                "open edge lacks finite endpoints",
            ));
        }
        let mut total = None;
        for endpoint in [from, to].into_iter().flatten() {
            merge(
                &mut total,
                self.budget
                    .point(&self.model.geom().position(endpoint), dec)?,
            );
        }
        for candidate in curve_candidates(form, dec)? {
            let inside = if closed && from == to {
                true
            } else {
                let (Some(from), Some(to)) = (from, to) else {
                    return Err(Refusal::new(
                        "measure.unbounded-face",
                        "open edge lacks finite endpoints",
                    ));
                };
                let scratch = self.scratch.get_or_insert_with(|| self.model.clone());
                let point = scratch
                    .geom_mut()
                    .add_point(PointDef::Explicit(candidate.clone()));
                if closed {
                    match cyclic_order(scratch.geom(), edge.curve, [from, point, to], dec) {
                        Outcome::Proven(Cyclic::Forward) | Outcome::ProvenCoincident(_) => true,
                        Outcome::Proven(Cyclic::Backward) => false,
                        Outcome::Refused(r) => return Err(r),
                        Outcome::NotExact(n) => return Err(unsettled().keeping(n)),
                    }
                } else {
                    let first = order(scratch.geom(), edge.curve, from, point, dec)?;
                    let last = order(scratch.geom(), edge.curve, point, to, dec)?;
                    first == 0 || last == 0 || first == last
                }
            };
            if inside {
                merge(&mut total, self.budget.point(&candidate, dec)?);
            }
        }
        total.ok_or_else(|| {
            Refusal::new(
                "measure.unbounded-face",
                "edge has no finite extrema candidates",
            )
        })
    }
}
fn unsettled() -> Refusal {
    Refusal::new(
        "measure.bounds-not-separated",
        "an extrema membership predicate is not exact",
    )
}
fn order(
    geom: &catallax_shapes::GeomStore,
    curve: catallax_shapes::CurveId,
    a: catallax_shapes::PointId,
    b: catallax_shapes::PointId,
    dec: &mut Decider,
) -> Result<i8, Refusal> {
    match order_on_curve(geom, curve, a, b, dec) {
        Outcome::Proven(catallax_numbers::StrictOrder::Less) => Ok(-1),
        Outcome::Proven(catallax_numbers::StrictOrder::Greater) => Ok(1),
        Outcome::ProvenCoincident(_) => Ok(0),
        Outcome::Refused(r) => Err(r),
        Outcome::NotExact(n) => Err(unsettled().keeping(n)),
    }
}
fn nonzero(value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(_) => Ok(true),
        Outcome::ProvenCoincident(_) => Ok(false),
        Outcome::Refused(r) => Err(r),
        Outcome::NotExact(n) => Err(unsettled().keeping(n)),
    }
}
fn axis(i: usize) -> Vector3 {
    Vector3::new(
        Real::from((i == 0) as i64),
        Real::from((i == 1) as i64),
        Real::from((i == 2) as i64),
    )
}
fn unit(v: &Vector3) -> Vector3 {
    v.scaled(&(Real::from(1) / v.norm_squared().sqrt()))
}
fn pair(out: &mut Vec<Point3>, center: &Point3, offset: &Vector3) {
    out.push(center.plus(offset));
    out.push(center.plus(&offset.scaled(&Real::from(-1))));
}
fn interior_candidates(surface: &Surface, dec: &mut Decider) -> Result<Vec<Point3>, Refusal> {
    let mut points = Vec::new();
    match surface {
        Surface::Sphere(s) => {
            for i in 0..3 {
                pair(&mut points, &s.center, &axis(i).scaled(&s.radius));
            }
        }
        // Candidates off an outer sheet fail the face-membership test.
        Surface::Torus(Torus {
            center,
            axis: torus_axis,
            major,
            minor,
            ref_dir,
        })
        | Surface::TorusSheet(TorusSheet {
            center,
            axis: torus_axis,
            major,
            minor,
            ref_dir,
        }) => {
            let normal = unit(torus_axis);
            let n = [&normal.x, &normal.y, &normal.z];
            for (i, component) in n.into_iter().enumerate() {
                let perpendicular = axis(i).minus(&normal.scaled(component));
                let radial = if nonzero(&perpendicular.norm_squared(), dec)? {
                    unit(&perpendicular)
                } else {
                    unit(ref_dir)
                };
                let major = radial.scaled(major);
                let minor = axis(i).scaled(minor);
                pair(&mut points, &center.plus(&major), &minor);
                pair(
                    &mut points,
                    &center.plus(&major.scaled(&Real::from(-1))),
                    &minor,
                );
            }
        }
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::EllipticCylinder(_) => {}
        _ => {
            return Err(Refusal::new(
                "measure.unsupported-surface",
                "surface has no extrema definition",
            ));
        }
    }
    Ok(points)
}
fn curve_candidates(form: CurveForm, dec: &mut Decider) -> Result<Vec<Point3>, Refusal> {
    let mut points = Vec::new();
    match form {
        CurveForm::Line { .. } => {}
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ..
        } => {
            let n = [&normal.x, &normal.y, &normal.z];
            let norm2 = normal.norm_squared();
            for (i, component) in n.into_iter().enumerate() {
                let direction = axis(i).minus(&normal.scaled(&(component / &norm2)));
                let squared = direction.norm_squared();
                if nonzero(&squared, dec)? {
                    pair(
                        &mut points,
                        &center,
                        &direction.scaled(&(&radius_sq / &squared).sqrt()),
                    );
                }
            }
        }
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        } => {
            let first = major_dir.scaled(&(&major_sq / &major_dir.norm_squared()).sqrt());
            let second = normal.cross(&major_dir);
            let second = second.scaled(&(&minor_sq / &second.norm_squared()).sqrt());
            for (a, b) in [&first.x, &first.y, &first.z]
                .into_iter()
                .zip([&second.x, &second.y, &second.z])
            {
                let squared = &a.square() + &b.square();
                if nonzero(&squared, dec)? {
                    pair(
                        &mut points,
                        &center,
                        &first
                            .scaled(a)
                            .plus(&second.scaled(b))
                            .scaled(&(Real::from(1) / squared.sqrt())),
                    );
                }
            }
        }
        CurveForm::Parabola {
            vertex,
            normal,
            axis_dir,
            focal,
        } => {
            let first = unit(&axis_dir);
            let second = unit(&normal.cross(&axis_dir));
            for (a, b) in [&first.x, &first.y, &first.z]
                .into_iter()
                .zip([&second.x, &second.y, &second.z])
            {
                if nonzero(a, dec)? {
                    let t = &(&Real::from(-2) * &focal) * &(b / a);
                    let x = &t.square() / &(&Real::from(4) * &focal);
                    points.push(vertex.plus(&first.scaled(&x).plus(&second.scaled(&t))));
                }
            }
        }
        CurveForm::Hyperbola {
            center,
            normal,
            axis_dir,
            transverse_sq,
            conjugate_sq,
            branch,
        } => {
            let first = unit(&axis_dir);
            let second = unit(&normal.cross(&axis_dir));
            let a = &transverse_sq.sqrt()
                * &Real::from(if branch == catallax_numbers::StrictSign::Positive {
                    1
                } else {
                    -1
                });
            let b = conjugate_sq.sqrt();
            for (x, y) in [&first.x, &first.y, &first.z]
                .into_iter()
                .zip([&second.x, &second.y, &second.z])
            {
                let denominator = &a * x;
                if !nonzero(&denominator, dec)? {
                    continue;
                }
                let k = -(&(&b * y) / &denominator);
                let separation = Real::from(1) - k.square();
                match dec.sign(&separation) {
                    Outcome::Proven(catallax_numbers::StrictSign::Positive) => {
                        let scale = Real::from(1) / separation.sqrt();
                        points.push(
                            center.plus(
                                &first
                                    .scaled(&(&a * &scale))
                                    .plus(&second.scaled(&(&(&b * &k) * &scale))),
                            ),
                        );
                    }
                    Outcome::Proven(_) | Outcome::ProvenCoincident(_) => {}
                    Outcome::Refused(r) => return Err(r),
                    Outcome::NotExact(n) => return Err(unsettled().keeping(n)),
                }
            }
        }
        _ => {
            return Err(Refusal::new(
                "measure.unsupported-curve",
                "curve has no finite extrema definition",
            ));
        }
    }
    Ok(points)
}

struct Panel {
    piece: usize,
    lo: Rational,
    hi: Rational,
    extrema: Extrema,
}
fn panel(
    pieces: &[TracePiece],
    piece: usize,
    lo: Rational,
    hi: Rational,
    budget: &mut Budget,
    dec: &Decider,
) -> Result<Panel, Refusal> {
    let (a, b, range) = budget.work(dec, |work| {
        Ok((
            work.rational(&lo)?,
            work.rational(&hi)?,
            work.interval(&lo, &hi)?,
        ))
    })?;
    let a = pieces[piece].evaluate(&a, dec)?;
    let b = pieces[piece].evaluate(&b, dec)?;
    let second = pieces[piece].taylor(&range, 2, dec)?.pop().unwrap();
    let width = &hi - &lo;
    let factor = (&width * &width).mul_pow2(-2);
    let error: [Rational; 3] = second
        .each_ref()
        .map(|v| &v.lo().abs().max(v.hi().abs()) * &factor);
    let min = std::array::from_fn(|i| Enclosure {
        lo: a[i].lo().min(b[i].lo()) - error[i].clone(),
        hi: a[i].hi().min(b[i].hi()),
    });
    let max = std::array::from_fn(|i| Enclosure {
        lo: a[i].lo().max(b[i].lo()),
        hi: a[i].hi().max(b[i].hi()) + error[i].clone(),
    });
    Ok(Panel {
        piece,
        lo,
        hi,
        extrema: Extrema { min, max },
    })
}
/// How often a section's range is halved for its jets, at most.
const SHORTEST_JETS: i64 = 20;

/// The panel of a range, or those of its parts where a section's jets need a
/// shorter one.
fn push_panels(
    panels: &mut Vec<Panel>,
    pieces: &[TracePiece],
    piece: usize,
    lo: Rational,
    hi: Rational,
    budget: &mut Budget,
    dec: &Decider,
) -> Result<(), Refusal> {
    let shortest = (&hi - &lo).mul_pow2(-SHORTEST_JETS);
    let mut pending = vec![(lo, hi)];
    while let Some((lo, hi)) = pending.pop() {
        match panel(pieces, piece, lo.clone(), hi.clone(), budget, dec) {
            Err(refusal)
                if catallax_shapes::SectionTracePiece::can_subdivide_jet_refusal(&refusal)
                    && &hi - &lo > shortest =>
            {
                let mid = (&lo + &hi).mul_pow2(-1);
                pending.push((mid.clone(), hi));
                pending.push((lo, mid));
            }
            found => panels.push(found?),
        }
    }
    Ok(())
}

fn traced_extrema(
    pieces: &[TracePiece],
    accuracy: &Accuracy,
    budget: &mut Budget,
    dec: &Decider,
) -> Result<Extrema, Refusal> {
    let mut panels = Vec::new();
    for (i, piece) in pieces.iter().enumerate() {
        let (lo, hi) = piece.range();
        push_panels(&mut panels, pieces, i, lo, hi, budget, dec)?;
    }
    loop {
        dec.check_deadline()?;
        let mut total = panels[0].extrema.clone();
        for p in &panels[1..] {
            total.merge(&p.extrema);
        }
        if total.reached(accuracy) {
            return Ok(total);
        }
        let mut refined = Vec::new();
        for p in panels {
            let relevant = (0..3).any(|i| {
                (!accuracy.reached(&total.min[i]) && p.extrema.min[i].lo <= total.min[i].hi)
                    || (!accuracy.reached(&total.max[i]) && p.extrema.max[i].hi >= total.max[i].lo)
            });
            if relevant {
                let mid = (&p.lo + &p.hi).mul_pow2(-1);
                push_panels(
                    &mut refined,
                    pieces,
                    p.piece,
                    p.lo,
                    mid.clone(),
                    budget,
                    dec,
                )?;
                push_panels(&mut refined, pieces, p.piece, mid, p.hi, budget, dec)?;
            } else {
                refined.push(p);
            }
        }
        panels = refined;
    }
}

pub(crate) fn body(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Option<BoundingBox>> {
    let body = model
        .chart_expansion(body)
        .filter(|cover| cover.needs_cells())
        .map_or(body, catallax_topology::ChartExpansion::body);
    accuracy.validate();
    let faces = model.faces_of_body(body);
    if faces.is_empty() {
        return Ok(Answer::exact(None));
    }
    // A turn by an angle puts the same few roots into every coordinate.
    catallax_numbers::reuse_operation_enclosures();
    // What such a root costs grows fast with its precision. A copy is read as
    // sharply as the accuracy needs and no sharper. The box holds the body at any
    // precision, only its width depends on it.
    let mut bits = if finite_spline::turned_by_root(model, body) {
        FIRST_BITS
    } else {
        BITS
    };
    loop {
        let answer = body_at(model, body, &faces, accuracy, bits, dec);
        let sharp_enough = match &answer {
            Ok(answer) => answer.marks.is_empty(),
            Err(refusal) => refusal.code != "measure.budget-exhausted",
        };
        if sharp_enough || bits >= BITS.min(dec.policy().max_precision_bits) {
            let answer = answer?;
            return Ok(Answer::with_marks(Some(answer.value), answer.marks));
        }
        bits *= 2;
    }
}

/// The precision that a copy turned by a root is read at first.
const FIRST_BITS: u32 = 64;

fn body_at(
    model: &Model,
    body: BodyId,
    faces: &[FaceId],
    accuracy: &Accuracy,
    bits: u32,
    dec: &mut Decider,
) -> Answered<BoundingBox> {
    let mut query = Query::new(model, Some(body), accuracy, bits, dec)?;
    let mut total = None;
    for &face in faces {
        merge(&mut total, query.face(face, dec)?);
    }
    if let Some(ends) = query.ends(dec)? {
        merge(&mut total, ends);
    }
    Ok(total.expect("a body with faces").finish(accuracy))
}
pub(crate) fn face(
    model: &Model,
    face: FaceId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<BoundingBox> {
    accuracy.validate();
    let mut query = Query::new(model, None, accuracy, BITS, dec)?;
    let single = [face];
    let faces = model.face_chart_cover(face).unwrap_or(&single);
    let mut total = None;
    for face in faces {
        merge(&mut total, query.face(*face, dec)?);
    }
    Ok(total.expect("nonempty exact face cover").finish(accuracy))
}
pub(crate) use height::{edge as edge_heights, face as face_heights};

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
    fn extrema_nonzero_keeps_the_decision() {
        let value = Real::from(2).sqrt();
        let decision = undecided(&value);
        let refusal = nonzero(&value, &mut starved()).unwrap_err();
        assert_eq!(refusal.code, "measure.bounds-not-separated");
        assert_eq!(refusal.undecided(), Some(&decision));
    }
}

/// A box is a bound whatever its numbers were read to.
#[cfg(test)]
mod precision {
    use super::*;
    use catallax_numbers::StrictSign;
    use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Rotation};

    fn whole(x: i64, y: i64, z: i64) -> RVector3 {
        RVector3::new(x.into(), y.into(), z.into())
    }

    #[test]
    fn a_box_holds_a_turned_copy_at_any_precision() {
        let dec = &mut Decider::default();
        let accuracy = Accuracy::default();
        let home = Pose::from_rational(
            Rotation::identity(),
            RVector3::new(Rational::from_ratio(1, 3).unwrap(), (-7).into(), 0.into()),
        );
        let mut model = Model::new();
        let size = [
            2.into(),
            Rational::from_ratio(1, 7).unwrap(),
            Rational::from_ratio(10, 3).unwrap(),
        ];
        let block = catallax_topology::block(&mut model, size, &home).unwrap();
        let origin = RPoint3::new(0.into(), 0.into(), 0.into());
        let mirror = Isometry::reflection(&origin, &whole(1, 2, 3)).unwrap();
        let mut copies = Vec::new();
        for (axis, angle) in [
            (whole(0, 0, 1), 17),
            (whole(1, 1, 0), 23),
            (whole(3, -2, 5), 90),
            (whole(1, 0, 0), 180),
        ] {
            let turn = Isometry::around_axis(&origin, &axis, &angle.into(), dec).unwrap();
            for map in [turn.clone(), turn.then(&mirror)] {
                copies.push(catallax_topology::transformed_body(
                    &mut model,
                    block,
                    &map,
                    Clone::clone,
                ));
            }
        }
        for body in copies {
            let faces = model.faces_of_body(body);
            for bits in [1, 2, 5, 11, 24, 53, 64, 128, 256] {
                let found = body_at(&model, body, &faces, &accuracy, bits, dec)
                    .unwrap()
                    .value;
                for vertex in model.vertices_of_body(body) {
                    let p = model.geom().position(model.vertex(vertex).point);
                    for (i, x) in [&p.x, &p.y, &p.z].into_iter().enumerate() {
                        let low = x - &Real::from(found.min[i].clone());
                        let high = &Real::from(found.max[i].clone()) - x;
                        for room in [low, high] {
                            assert!(
                                matches!(
                                    dec.sign(&room),
                                    Outcome::Proven(StrictSign::Positive)
                                        | Outcome::ProvenCoincident(_)
                                ),
                                "{body:?} at {bits} bits, axis {i}"
                            );
                        }
                    }
                }
            }
        }
    }
}
