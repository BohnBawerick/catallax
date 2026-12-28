//! Bounded spline extrema and checked planar-cap boundary ownership.

use super::{Accuracy, Budget, Extrema, spline};
use catallax_numbers::{Ball, Decider, Interval, Real, Refusal};
use catallax_shapes::{Curve, Isometry, Point3, SplineSupport, Surface};
use catallax_topology::{
    BezierExtrusionWall, BodyId, EdgeId, FaceId, Loop, Model, RationalPatchFace, counterparts,
    made_from,
};
use std::collections::{BTreeMap, BTreeSet};

/// What a number of a turn is read to for hardware numbers, which keep 53 bits.
const MOTION_BITS: u32 = 64;

/// What a body that is a turned copy was made from. A turn changes no parameter
/// and no incidence, so which edges are rails and where edges end on their
/// curves are read there, from the shorter numbers.
#[derive(Default)]
pub(super) struct Twin {
    body: Option<BodyId>,
    faces: BTreeMap<FaceId, FaceId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    copies: BTreeMap<EdgeId, EdgeId>,
    /// The turn and the shift.
    map: Option<Isometry>,
    /// The same row by row, in hardware numbers that hold it.
    motion: Option<[[Interval; 4]; 3]>,
}

/// Whether a body is a copy that a turn by a root made, such as one by an angle.
pub(super) fn turned_by_root(model: &Model, body: BodyId) -> bool {
    let (source, map) = made_from(model, body);
    let t = &map.translation;
    source != body
        && (map.rational_matrix().is_none()
            || [&t.x, &t.y, &t.z]
                .iter()
                .any(|x| x.rational_ref().is_none()))
}

impl Twin {
    /// Roots are read to `bits` at most. Hardware numbers keep no more than a few
    /// of them, and any number of them holds the turn.
    pub(super) fn of(
        model: &Model,
        body: BodyId,
        bits: u32,
        dec: &Decider,
    ) -> Result<Self, Refusal> {
        let (source, map) = made_from(model, body);
        if source == body {
            return Ok(Self::default());
        }
        let (faces, copies) = counterparts(model, source, body, map.reversing());
        if faces.len() != model.faces_of_body(body).len()
            || copies.len() != model.edges_of_body(body).len()
        {
            return Ok(Self::default());
        }
        let read = |value: &Real| -> Result<Interval, Refusal> {
            Ok(match value.rational_ref() {
                Some(_) => value.approx(),
                None => dec.enclose_at(value, bits.min(MOTION_BITS))?.to_interval(),
            })
        };
        let [a, b, c] = map.matrix();
        let t = &map.translation;
        let mut motion = Vec::with_capacity(3);
        for ([x, y, z], shift) in [(a, &t.x), (b, &t.y), (c, &t.z)] {
            motion.push([read(x)?, read(y)?, read(z)?, read(shift)?]);
        }
        Ok(Self {
            motion: motion.try_into().ok(),
            map: Some(map),
            body: Some(source),
            faces: faces.into_iter().map(|(own, copy)| (copy, own)).collect(),
            edges: copies.iter().map(|(&own, &copy)| (copy, own)).collect(),
            copies,
        })
    }

    /// The body to read a boundary from.
    pub(super) fn own(&self, body: BodyId) -> BodyId {
        self.body.unwrap_or(body)
    }

    /// A point of the source as the copy has it.
    pub(super) fn point(&self, own: &Point3) -> Point3 {
        self.map
            .as_ref()
            .map_or_else(|| own.clone(), |map| map.apply_point(own))
    }

    /// Where a box of the source is on the copy. The numbers of a copy turned by
    /// an angle have only wide estimates of their own.
    pub(super) fn placed(&self, at: [Interval; 3]) -> [Interval; 3] {
        self.motion.map_or(at, |motion| {
            motion.map(|[x, y, z, shift]| x * at[0] + y * at[1] + z * at[2] + shift)
        })
    }

    /// Whether a difference of two places of the source, nothing where they are
    /// level, is on the copy not negative along an axis, or not positive for a side
    /// of -1.
    pub(super) fn beyond(&self, axis: usize, apart: [Option<Interval>; 3], side: f64) -> bool {
        let mut sum: Option<Interval> = None;
        for (k, apart) in apart.into_iter().enumerate() {
            let factor = match &self.motion {
                Some(motion) => motion[axis][k],
                None if k == axis => Interval::point(1.0).expect("finite"),
                None => continue,
            };
            let Some(apart) = apart.filter(|_| factor.lo() != 0.0 || factor.hi() != 0.0) else {
                continue;
            };
            let share = if self.motion.is_some() {
                factor * apart
            } else {
                apart
            };
            sum = Some(sum.map_or(share, |sum| sum + share));
        }
        sum.is_none_or(|sum| {
            if side > 0.0 {
                sum.lo() >= 0.0
            } else {
                sum.hi() <= 0.0
            }
        })
    }

    pub(super) fn face(&self, face: FaceId) -> FaceId {
        *self.faces.get(&face).unwrap_or(&face)
    }

    pub(super) fn edge(&self, edge: EdgeId) -> EdgeId {
        *self.edges.get(&edge).unwrap_or(&edge)
    }

    fn copy(&self, edge: EdgeId) -> EdgeId {
        *self.copies.get(&edge).unwrap_or(&edge)
    }
}

pub(super) fn edge(
    model: &Model,
    id: EdgeId,
    twin: &Twin,
    accuracy: &Accuracy,
    budget: &mut Budget,
    dec: &mut Decider,
) -> Result<Extrema, Refusal> {
    let Curve::BSpline(curve) = model.geom().curve(model.edge(id).curve) else {
        return Err(Refusal::new(
            "measure.unsupported-surface",
            "a checked Bezier rail lost its polynomial curve",
        ));
    };
    // A cut can stop the edge partway along its curve.
    let mut ends = Vec::with_capacity(2);
    let own = model.edge(twin.edge(id));
    let Curve::BSpline(source) = model.geom().curve(own.curve) else {
        unreachable!("a copy's curve is of its source's kind");
    };
    for vertex in [own.start, own.end] {
        let Some(vertex) = vertex else {
            return spline::curve_extrema(curve, curve.domain(), accuracy, budget, dec);
        };
        let point = model.geom().position(model.vertex(vertex).point);
        let at = source.parameter_on(&point, dec)?.ok_or_else(|| {
            Refusal::new(
                "measure.unsupported-surface",
                "a spline rail does not hold its own vertex",
            )
        })?;
        ends.push(match at.value().rational_ref() {
            Some(value) => Ball::from_rational(value, budget.bits),
            None => dec.enclose_budgeted_at(at.value(), budget.bits)?,
        });
    }
    ends.sort_by_key(Ball::lo);
    let [whole_lo, whole_hi] = curve.domain();
    let outer = [
        ends[0].lo().max(whole_lo.clone()),
        ends[1].hi().min(whole_hi.clone()),
    ];
    let mut extrema = spline::curve_extrema(curve, outer.each_ref(), accuracy, budget, dec)?;
    let inner = [ends[0].hi(), ends[1].lo()];
    if inner[0] > inner[1] {
        // Its ends are read too coarsely to say which part it surely holds.
        for axis in 0..3 {
            extrema.min[axis].hi = extrema.max[axis].hi.clone();
            extrema.max[axis].lo = extrema.min[axis].lo.clone();
        }
    } else if inner != outer {
        // The edge holds the inner range and lies in the outer one.
        let held = spline::curve_extrema(curve, inner.each_ref(), accuracy, budget, dec)?;
        for axis in 0..3 {
            extrema.min[axis].hi = held.min[axis].hi.clone();
            extrema.max[axis].lo = held.max[axis].lo.clone();
        }
    }
    Ok(extrema)
}

pub(super) fn band(
    model: &Model,
    face: FaceId,
    twin: &Twin,
    accuracy: &Accuracy,
    budget: &mut Budget,
    dec: &mut Decider,
) -> Result<Option<Extrema>, Refusal> {
    let Some(wall) = BezierExtrusionWall::of_face(model, twin.face(face), dec)? else {
        return Ok(None);
    };
    // Every coordinate is affine along a generator, so its minimum and maximum
    // on the wall are attained on its rails.
    let mut extrema: Option<Extrema> = None;
    for step in wall.loops().iter().flatten().filter(|step| step.along == 0) {
        let rail = edge(model, twin.copy(step.edge), twin, accuracy, budget, dec)?;
        match &mut extrema {
            Some(extrema) => extrema.merge(&rail),
            None => extrema = Some(rail),
        }
    }
    Ok(extrema)
}

pub(super) fn rims(
    model: &Model,
    body: Option<BodyId>,
    face: FaceId,
    twin: &Twin,
    dec: &mut Decider,
) -> Result<BTreeSet<EdgeId>, Refusal> {
    if twin.body.is_some() {
        let own = rims(model, twin.body, twin.face(face), &Twin::default(), dec)?;
        return Ok(own.into_iter().map(|edge| twin.copy(edge)).collect());
    }
    let faces = if let Some(body) = body {
        model.faces_of_body(body)
    } else {
        let mut faces = BTreeSet::new();
        for lp in &model.face(face).loops {
            if let Loop::Coedges(coedges) = model.loop_(*lp) {
                for c in coedges {
                    for adjacent in model.coedges_of_edge(model.coedge(*c).edge) {
                        if let Some((_, owner)) = model.owner_of_coedge(adjacent) {
                            faces.insert(owner);
                        }
                    }
                }
            }
        }
        faces.into_iter().collect()
    };
    let mut result = BTreeSet::new();
    for face in faces {
        match model.geom().surface(model.face(face).surface) {
            Surface::BSpline(SplineSupport::BezierExtrusion(_)) => {
                let wall = BezierExtrusionWall::of_face(model, face, dec)?.ok_or_else(|| {
                    Refusal::new(
                        "measure.unsupported-surface",
                        "a Bezier rim's wall is not bounded by rails and generators",
                    )
                })?;
                let rails = wall.loops().iter().flatten().filter(|step| step.along == 0);
                result.extend(rails.map(|step| step.edge));
            }
            Surface::BSpline(SplineSupport::RationalPatch(_)) => {
                let checked = match RationalPatchFace::of_face(model, face, dec) {
                    // A cut patch face measures its own edges, one by one.
                    Err(refusal) if refusal.code == catallax_numbers::GEOMETRIC_GAP_UNPROVEN => {
                        result.extend(spline_edges(model, face));
                        continue;
                    }
                    answer => answer?.ok_or_else(|| {
                        Refusal::new(
                            "measure.rational-patch-domain",
                            "a spline cap row has no checked rational face",
                        )
                    })?,
                };
                for (edge, _, _, _) in checked.rows() {
                    if matches!(
                        model.geom().curve(model.edge(edge).curve),
                        Curve::BSpline(_)
                    ) {
                        result.insert(edge);
                    }
                }
            }
            _ => {}
        }
    }
    Ok(result)
}

fn spline_edges(model: &Model, face: FaceId) -> Vec<EdgeId> {
    let mut found = Vec::new();
    for lp in &model.face(face).loops {
        if let Loop::Coedges(coedges) = model.loop_(*lp) {
            found.extend(
                coedges
                    .iter()
                    .map(|c| model.coedge(*c).edge)
                    .filter(|edge| {
                        matches!(
                            model.geom().curve(model.edge(*edge).curve),
                            Curve::BSpline(_)
                        )
                    }),
            );
        }
    }
    found
}

pub(super) fn cap(model: &Model, face: FaceId, rims: &BTreeSet<EdgeId>) -> bool {
    let mut found = false;
    for lp in &model.face(face).loops {
        if let Loop::Coedges(coedges) = model.loop_(*lp) {
            for c in coedges {
                let edge = model.coedge(*c).edge;
                if matches!(
                    model.geom().curve(model.edge(edge).curve),
                    Curve::BSpline(_)
                ) {
                    if !rims.contains(&edge) {
                        return false;
                    }
                    found = true;
                }
            }
        }
    }
    found
}
