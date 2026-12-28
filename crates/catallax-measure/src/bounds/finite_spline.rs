//! Bounded spline extrema and checked planar-cap boundary ownership.

use super::{Accuracy, Budget, Extrema, spline};
use catallax_numbers::{Ball, Decider, Refusal};
use catallax_shapes::{Curve, SplineSupport, Surface};
use catallax_topology::{
    BezierExtrusionWall, BodyId, EdgeId, FaceId, Loop, Model, RationalPatchFace,
};
use std::collections::BTreeSet;

pub(super) fn edge(
    model: &Model,
    id: EdgeId,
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
    for vertex in [model.edge(id).start, model.edge(id).end] {
        let Some(vertex) = vertex else {
            return spline::curve_extrema(curve, curve.domain(), accuracy, budget, dec);
        };
        let point = model.geom().position(model.vertex(vertex).point);
        let at = curve.parameter_on(&point, dec)?.ok_or_else(|| {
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
    if inner != outer {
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
    accuracy: &Accuracy,
    budget: &mut Budget,
    dec: &mut Decider,
) -> Result<Option<Extrema>, Refusal> {
    let Some(wall) = BezierExtrusionWall::of_face(model, face, dec)? else {
        return Ok(None);
    };
    // Every coordinate is affine along a generator, so its minimum and maximum
    // on the wall are attained on its rails.
    let mut extrema: Option<Extrema> = None;
    for step in wall.loops().iter().flatten().filter(|step| step.along == 0) {
        let rail = edge(model, step.edge, accuracy, budget, dec)?;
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
    dec: &mut Decider,
) -> Result<BTreeSet<EdgeId>, Refusal> {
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
