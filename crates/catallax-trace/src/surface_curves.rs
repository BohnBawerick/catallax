// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES.
// SPDX-License-Identifier: Apache-2.0
// Modified for Catallax: written for the B-spline surfaces and planes of
// `spline.rs` without trimming faces; statuses become `Fault`, the output
// arrays of `DoIntersection` one list of [`IntersectionCurve`]s. A surface
// drop that fails inside `IsPointOnCurve` is a typed failure (SMLib reads
// its unset outputs).
// Translated from SMLib SmSurfaceIntersector.cpp
// (SmSurfaceIntersector::DoIntersection, IsPointOnCurve, FlushCurve,
// ReverseCurveDirection, sm_FlushCrv, sm_IsPointUnique),
// SmAdvSurfaceIntersector.cpp (FindInteriorCurves) and SmBSplineCurve.cpp
// (SmBSplineCurve::CreateDegenerateCurve); rust-brep has no port.
//! The intersection curves of step 8: the 3D curve and the two parameter
//! curves of each meeting, built from the traced points as piecewise cubic
//! Bézier spans, or a degenerate curve where the surfaces touch.

use crate::Fault;
use crate::curve_global;
use crate::extent::PointType;
use crate::extent::{Extent1, Extent2, Extent3};
use crate::global_solver::{SolverOperation, SolverRefusal};
use crate::scalar::{EFF_ZERO, EFF_ZERO_SQ, PI, ZONE_TOL_3D, max, min};
use crate::solution::SolutionType;
use crate::spline::BSplineCurve;
use crate::surface_drop;
use crate::surface_eval::{evaluate_normal, evaluate_point, first_derivatives};
use crate::surface_intersector::{BoundaryPlaneTest, Intersector, IntersectorTrees, Overlap};
use crate::surface_surface::local_surface_intersect;
use crate::surface_trace::{PointKind, Tracer, TsectPoint};
use crate::vector::{Vector2, Vector3};

/// `SmTsectCurveType`, in SMLib's order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveKind {
    /// `SM_TC_UNKNOWN`.
    Unknown,
    /// `SM_TC_TOUCHING`: a single point where the surfaces touch.
    Touching,
    /// `SM_TC_CROSSING`: the normals are not parallel.
    Crossing,
    /// `SM_TC_TANGENT`: the surfaces touch along the curve.
    Tangent,
    /// `SM_TC_COINCIDENT`.
    Coincident,
    /// `SM_TC_NEAR_TANGENT`: a crossing whose normals stay within five
    /// degrees.
    NearTangent,
    /// `SM_TC_REGION_BOUNDARY`.
    RegionBoundary,
}

/// One answer of `DoIntersection`: the 3D curve, the parameter curve on
/// each surface (planar curves with zero `z`), the kind and the largest
/// distance from the traced points to the surfaces.
#[derive(Clone, Debug)]
pub struct IntersectionCurve {
    /// The 3D curve.
    pub curve: BSplineCurve,
    /// The parameter curves on the first and second surface. SMLib returns
    /// no UV curves for natural-boundary grazing answers.
    pub uv_curves: [Option<BSplineCurve>; 2],
    /// The kind of meeting.
    pub kind: CurveKind,
    /// The largest deviation.
    pub deviation: f64,
}

/// `SmBSplineCurve::CreateDegenerateCurve`: a degree-one curve over
/// `[0, 1]` with both control points at `point`.
pub(crate) fn degenerate_curve(dimension: usize, point: Vector3) -> Result<BSplineCurve, Fault> {
    BSplineCurve::create_canonical(
        dimension,
        1,
        &[point, point],
        &[2, 2],
        &[0.0, 1.0],
        None,
        None,
    )
}

fn flat(uv: Vector2) -> Vector3 {
    Vector3::new(uv.x, uv.y, 0.0)
}

fn output_span(
    intersector: &Intersector<'_>,
    first: &TsectPoint,
    last: &TsectPoint,
) -> Result<[TsectPoint; 2], SolverRefusal> {
    let mut points = [*first, *last];
    if intersector.check_output_spans {
        for endpoint in 0..2 {
            for s in 0..2 {
                let at = points[endpoint].uv[s];
                let toward = points[1 - endpoint].uv[s];
                let domain = intersector.domains[s];
                let side = |a: f64, b: f64, upper: f64| b > a || (b == a && a < upper);
                let sides = [
                    side(at.x, toward.x, domain.max.x),
                    side(at.y, toward.y, domain.max.y),
                ];
                let [_, du, dv] = first_derivatives(intersector.surfaces[s], at, sides)?;
                points[endpoint].uv_deriv[s] =
                    crate::curve_surface::drop_vector(du, dv, points[endpoint].curve_tangent)?;
            }
        }
    }
    Ok(points)
}

impl IntersectionCurve {
    /// A touching curve: degenerate curves at `point` and at the
    /// parameters `uv` on each surface.
    pub(crate) fn touching(
        point: Vector3,
        uv: [Vector2; 2],
        deviation: f64,
    ) -> Result<Self, Fault> {
        Ok(Self {
            curve: degenerate_curve(3, point)?,
            uv_curves: [
                Some(degenerate_curve(2, flat(uv[0]))?),
                Some(degenerate_curve(2, flat(uv[1]))?),
            ],
            kind: CurveKind::Touching,
            deviation,
        })
    }
}

/// `sm_FlushCrv`: the degree-three curve with the control points of the
/// spans and each distinct knot three times inside (four at the ends).
fn flush_spans(dimension: usize, points: &[Vector3], knots: &[f64]) -> Result<BSplineCurve, Fault> {
    let mut multiplicities = vec![3; knots.len()];
    multiplicities[0] = 4;
    let last = multiplicities.len() - 1;
    multiplicities[last] = 4;
    BSplineCurve::create_canonical(dimension, 3, points, &multiplicities, knots, None, None)
}

/// `sm_IsPointUnique`: no remaining start point and no end of a curve lies
/// within `tolerance` of `point`.
fn is_point_unique(
    point: Vector3,
    starts: &[TsectPoint],
    curves: &[IntersectionCurve],
    tolerance: f64,
) -> bool {
    if starts
        .iter()
        .any(|s| point.distance(s.curve_point) < tolerance)
    {
        return false;
    }
    for entry in curves {
        let natural = entry.curve.natural_interval();
        // SMLib ignores the evaluation status and keeps the point unset.
        for t in [natural.min, natural.max] {
            if let Ok(end) = entry.curve.evaluate_point(t)
                && point.distance(end) < tolerance
            {
                return false;
            }
        }
    }
    true
}

impl Intersector<'_> {
    /// `IsPointOnCurve`: `point` lies within four tolerances of a degenerate
    /// curve, within the tolerance of another, or within ten tolerances
    /// where the surfaces still meet halfway between the point and the
    /// curve. The curve at `skip` is left out. Like SMLib, a curve that
    /// fails to evaluate or drop counts as holding the point (its status
    /// becomes a true result).
    pub fn is_point_on_curve(
        &self,
        point: Vector3,
        curves: &[IntersectionCurve],
        skip: Option<usize>,
    ) -> Result<bool, SolverRefusal> {
        let tolerance = self.approx_tolerance;
        for (index, entry) in curves.iter().enumerate() {
            crate::surface_work::checkpoint(crate::surface_work::Kind::Trace, 1)?;
            if skip == Some(index) {
                continue;
            }
            let curve = &entry.curve;
            let natural = curve.natural_interval();
            if curve.is_degenerate(EFF_ZERO) {
                let Ok(start) = curve.evaluate_point(natural.min) else {
                    return Ok(true);
                };
                if start.distance(point) < tolerance * 4.0 {
                    return Ok(true);
                }
                continue;
            }
            let dropped = match curve_global::drop_point(
                curve,
                natural,
                point,
                None,
                tolerance * 10.0,
                None,
                SolverOperation::Intersect,
            ) {
                Ok(dropped) => dropped,
                Err(SolverRefusal::Failed(_)) => return Ok(true),
                Err(refusal) => return Err(refusal),
            };
            if dropped.success && dropped.distance < tolerance {
                return Ok(true);
            }
            if dropped.success && dropped.distance < tolerance * 10.0 {
                let domains = [0, 1].map(|s| self.surfaces[s].natural_domain());
                let drop = |s: usize, target: Vector3, guess: Option<Vector2>| {
                    surface_drop::drop_point(
                        self.surfaces[s],
                        domains[s],
                        target,
                        guess,
                        SolverOperation::Minimize,
                    )
                };
                let at_point = [drop(0, point, None)?, drop(1, point, None)?];
                // SMLib ignores this evaluation's status.
                let on_curve = curve.evaluate_point(dropped.parameter).unwrap_or(point);
                let at_curve = [
                    drop(0, on_curve, Some(at_point[0].uv))?,
                    drop(1, on_curve, Some(at_point[1].uv))?,
                ];
                let middle = [0, 1].map(|s| {
                    let uv = (at_point[s].uv + at_curve[s].uv) / 2.0;
                    evaluate_point(self.surfaces[s], uv).unwrap_or_default()
                });
                let gap = middle[0].distance(middle[1]);
                if gap < (at_point[0].gap + at_point[1].gap) + (at_curve[0].gap + at_curve[1].gap) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

impl Intersector<'_> {
    /// Fix WR-76: `point` is within the tolerance of one of `curves`: of
    /// the start of a degenerate curve, or of its drop onto another. These
    /// are the first two tests of [`Intersector::is_point_on_curve`] at the
    /// tolerance itself, without its acceptance at ten tolerances. A curve
    /// that fails to evaluate or drop does not hold the point here.
    pub fn is_point_near_found_curve(
        &self,
        point: Vector3,
        curves: &[IntersectionCurve],
    ) -> Result<bool, SolverRefusal> {
        let tolerance = self.approx_tolerance;
        for entry in curves {
            crate::surface_work::checkpoint(crate::surface_work::Kind::Trace, 1)?;
            let curve = &entry.curve;
            let natural = curve.natural_interval();
            if curve.is_degenerate(EFF_ZERO) {
                if let Ok(start) = curve.evaluate_point(natural.min)
                    && start.distance(point) < tolerance
                {
                    return Ok(true);
                }
                continue;
            }
            let dropped = match curve_global::drop_point(
                curve,
                natural,
                point,
                None,
                tolerance * 10.0,
                None,
                SolverOperation::Intersect,
            ) {
                Ok(dropped) => dropped,
                Err(SolverRefusal::Failed(_)) => continue,
                Err(refusal) => return Err(refusal),
            };
            if dropped.success && dropped.distance < tolerance {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

impl Tracer {
    /// `ReverseCurveDirection`: the traced points in reverse order with
    /// their tangents negated and their parameters counted from the new
    /// start.
    pub fn reverse_curve_direction(&mut self) -> Result<(), Fault> {
        if self.curve_points.is_empty() {
            return Err(Fault::Degenerate);
        }
        let old: Vec<f64> = self
            .curve_points
            .iter()
            .map(|p| p.curve_parameter)
            .collect();
        self.curve_points.reverse();
        let count = old.len();
        let mut parameter = 0.0;
        for (k, point) in self.curve_points.iter_mut().enumerate() {
            // `i` counts down from the old end, as in SMLib.
            let i = count - k;
            point.curve_tangent = -point.curve_tangent;
            point.uv_deriv = [-point.uv_deriv[0], -point.uv_deriv[1]];
            let delta = if i > 1 { old[i - 1] - old[i - 2] } else { 0.0 };
            point.curve_parameter = parameter;
            parameter += delta;
        }
        Ok(())
    }

    /// `FlushCurve`: turns the traced points into an [`IntersectionCurve`]
    /// and empties them. One point becomes a touching curve when it is a
    /// tangent point or lies away from the start points and the ends of the
    /// curves; points all within the tolerance of their neighbours give
    /// nothing. Otherwise each span is a cubic Bézier from the end points
    /// and tangents, a last span shorter than a tenth of the one before
    /// joining it.
    pub fn flush_curve(
        &mut self,
        intersector: &Intersector<'_>,
        curves: &mut Vec<IntersectionCurve>,
    ) -> Result<(), SolverRefusal> {
        let points = std::mem::take(&mut self.curve_points);
        let lone_start_on_found_curve = std::mem::take(&mut self.lone_start_on_found_curve);
        let tolerance = intersector.approx_tolerance;
        let Some(first) = points.first() else {
            return Ok(());
        };
        // Fix WR-76: a trace that stopped at its start because its first
        // span lies on a found curve leaves a point of that curve, not a
        // touch. `sm_IsPointUnique` reads only the found curves' ends.
        if points.len() == 1 && lone_start_on_found_curve {
            return Ok(());
        }
        if points.len() == 1
            && (first.kind == PointKind::TangentPoint
                || is_point_unique(first.curve_point, &self.start_points, curves, tolerance))
        {
            curves.push(IntersectionCurve::touching(
                first.curve_point,
                first.uv,
                first.position(0).distance(first.position(1)),
            )?);
            return Ok(());
        }
        let too_short = points.windows(2).all(|pair| {
            pair[0]
                .curve_point
                .closer_than(tolerance, pair[1].curve_point)
        });
        if too_short {
            return Ok(());
        }
        let mut deviation = first.deviation;
        let mut angle = first.tangent_plane_angle;
        let mut kind = if first.kind == PointKind::TangentCurve {
            CurveKind::Tangent
        } else {
            CurveKind::Crossing
        };
        let mut knots = vec![first.curve_parameter];
        let mut spatial = vec![first.curve_point];
        let mut planar = [vec![flat(first.uv[0])], vec![flat(first.uv[1])]];
        let mut i = 1;
        while i < points.len() {
            catallax_numbers::tick();
            crate::surface_work::checkpoint(crate::surface_work::Kind::Trace, 1)?;
            let previous = &points[i - 1];
            let mut current = &points[i];
            if i == points.len() - 2 {
                let last = &points[i + 1];
                let delta = current.curve_parameter - previous.curve_parameter;
                let final_delta = last.curve_parameter - current.curve_parameter;
                if final_delta / delta < 0.1 {
                    let merge = if intersector.check_output_spans {
                        let [start, mut checked] = output_span(intersector, previous, last)?;
                        intersector.test_span_accuracy(&start, &mut checked)?.0
                    } else {
                        true
                    };
                    if merge {
                        i += 1;
                        current = last;
                    }
                }
            }
            let [previous, current] = output_span(intersector, previous, current)?;
            if current.tangent_plane_angle > angle {
                angle = current.tangent_plane_angle;
            }
            if current.deviation > deviation {
                deviation = current.deviation;
            }
            knots.push(current.curve_parameter);
            let scale = current.curve_parameter - previous.curve_parameter;
            let d1 = previous.curve_tangent * scale;
            let d2 = current.curve_tangent * scale;
            spatial.push(previous.curve_point + d1 / 3.0);
            spatial.push(current.curve_point - d2 / 3.0);
            spatial.push(current.curve_point);
            for (s, curve) in planar.iter_mut().enumerate() {
                let d1 = previous.uv_deriv[s] * scale;
                let d2 = current.uv_deriv[s] * scale;
                curve.push(flat(previous.uv[s] + d1 / 3.0));
                curve.push(flat(current.uv[s] - d2 / 3.0));
                curve.push(flat(current.uv[s]));
            }
            i += 1;
        }
        let curve = flush_spans(3, &spatial, &knots)?;
        let uv_curves = [
            flush_spans(2, &planar[0], &knots)?,
            flush_spans(2, &planar[1], &knots)?,
        ];
        if angle < 5.0 * (PI / 180.0) && kind == CurveKind::Crossing && spatial.len() > 4 {
            kind = CurveKind::NearTangent;
        }
        curves.push(IntersectionCurve {
            curve,
            uv_curves: uv_curves.map(Some),
            kind,
            deviation,
        });
        Ok(())
    }
}

/// Whether a start point's tangent leaves both domains' sides along their
/// interiors (each parameter inside, or its tangent component negligible):
/// then the curve may continue behind the start as well.
fn free_both_ways(start: &TsectPoint) -> bool {
    (0..2).all(|s| {
        (start.param_types[s][0] == PointType::Inside || start.uv_deriv[s].x.abs() <= EFF_ZERO)
            && (start.param_types[s][1] == PointType::Inside
                || start.uv_deriv[s].y.abs() <= EFF_ZERO)
    })
}

/// The angle between the surface normals at a parameter pair, folded into
/// `[0, pi/2]`, in degrees.
fn normal_angle_degrees(intersector: &Intersector<'_>, uv: [Vector2; 2]) -> Result<f64, Fault> {
    let n1 = evaluate_normal(intersector.surfaces[0], uv[0], [true, true]);
    let n2 = evaluate_normal(intersector.surfaces[1], uv[1], [true, true]);
    let mut angle = n1.angle_between(n2)?;
    if angle > PI / 2.0 {
        angle = PI - angle;
    }
    Ok(angle * (180.0 / PI))
}

impl Tracer {
    /// `SmAdvSurfaceIntersector::FindInteriorCurves`: from the closest
    /// midpoints of each leaf pair, meets the surfaces with a hundredth of
    /// the tolerance and traces from each meeting at least two degrees from
    /// tangent and off the curves found so far, both ways when the curve
    /// neither closes nor starts on a side.
    ///
    /// With fix WR-79 a guess below the 5 or 2 degree tests (but at least
    /// `2 tolerance / model size` radians) is traced on probation and kept
    /// only as a closed transversal loop larger than twice the tolerance.
    /// With fix WR-74 the leaf pairs that start no curve seed the search
    /// for isolated tangential contact points.
    pub fn find_interior_curves(
        &mut self,
        intersector: &Intersector<'_>,
        trees: &IntersectorTrees,
        curves: &mut Vec<IntersectionCurve>,
    ) -> Result<(), SolverRefusal> {
        let fixes = intersector.fixes;
        // Fix WR-74: the leaf pairs that cannot start a crossing curve.
        let mut tangent_seeds: Vec<[Extent2; 2]> = Vec::new();
        // Fix WR-79: the curves traced from low-angle guesses and then
        // rejected, and those guesses, so that later low-angle guesses on
        // them are not traced again.
        let mut rejected: Vec<IntersectionCurve> = Vec::new();
        // On a transversal loop of radius r between surfaces of relative
        // curvature radius R the normals differ by about r / R. Loops above
        // the tolerance on surfaces curved at model scale stay above
        // tolerance / model size; tangent curves and points fall below it.
        let min_loop_angle = {
            let size = intersector.model_size(trees);
            if size > intersector.approx_tolerance {
                2.0 * intersector.approx_tolerance / size * (180.0 / PI)
            } else {
                180.0
            }
        };
        for guess in intersector.interior_guesses(trees)? {
            crate::surface_work::checkpoint(crate::surface_work::Kind::Trace, 1)?;
            let mut low_angle = false;
            if normal_angle_degrees(intersector, guess.uv)? < 5.0 {
                if fixes.contact_points {
                    tangent_seeds.push(guess.patches);
                }
                if fixes.tangent_curves {
                    self.tangent_curve_seeds.push(guess.uv);
                }
                if !fixes.probation_loops {
                    continue;
                }
                low_angle = true;
            }
            let met = local_surface_intersect(
                intersector.surfaces[0],
                intersector.domains[0],
                intersector.surfaces[1],
                intersector.domains[1],
                intersector.approx_tolerance / 100.0,
                guess.uv[0],
                guess.uv[1],
                None,
                None,
                false,
            );
            let met = match met {
                Ok(met) => met,
                // A probation guess SMLib never solves must not fail the
                // intersection.
                Err(SolverRefusal::Failed(_)) if low_angle => None,
                Err(refusal) => return Err(refusal),
            };
            let Some(pair) = met else {
                if fixes.contact_points {
                    tangent_seeds.push(guess.patches);
                }
                continue;
            };
            let uvs = [pair.uv, pair.other_uv];
            let surface_point = evaluate_point(intersector.surfaces[0], uvs[0])?;
            let angle = normal_angle_degrees(intersector, uvs)?;
            if angle < 2.0 {
                if fixes.contact_points {
                    tangent_seeds.push(guess.patches);
                }
                if fixes.tangent_curves {
                    self.tangent_curve_seeds.push(uvs);
                }
                if !fixes.probation_loops {
                    continue;
                }
                low_angle = true;
            }
            // Too small an angle for a loop above the tolerance.
            if low_angle && angle < min_loop_angle {
                continue;
            }
            if intersector.is_point_on_curve(surface_point, curves, None)? {
                continue;
            }
            if low_angle && intersector.is_point_on_curve(surface_point, &rejected, None)? {
                continue;
            }
            self.trace_direction = 1.0;
            let mut start = TsectPoint::default();
            match intersector.compute_point_values(
                uvs,
                &mut start,
                None,
                self.curve_points.last().map(|p| p.curve_tangent),
                None,
                self.trace_direction,
            ) {
                Ok(()) => {}
                Err(SolverRefusal::Failed(_)) => continue,
                Err(refusal) => return Err(refusal),
            }
            let input_direction = self.trace_direction;
            self.has_start_point = true;
            let traced = self
                .trace_curve(intersector, &start, curves)
                .and_then(|()| {
                    if !self.curve_is_closed
                        && !start.is_bounded()
                        && input_direction == self.trace_direction
                    {
                        self.trace_back(intersector, &start, curves)?;
                    }
                    Ok(())
                });
            let count = curves.len();
            match traced {
                Ok(()) => {
                    // A low-angle guess only yields output when it traced
                    // a closed loop that is not a point within tolerance.
                    let keep = !low_angle || self.probation_loop_is_large(intersector);
                    self.flush_curve(intersector, curves)?;
                    self.has_start_point = false;
                    let reject = low_angle
                        && (curves.len() == count
                            || !keep
                            || curves.last().is_some_and(|curve| {
                                matches!(
                                    curve.kind,
                                    CurveKind::Tangent
                                        | CurveKind::Coincident
                                        | CurveKind::Touching
                                )
                            }));
                    if reject {
                        rejected.extend(curves.drain(count..));
                        rejected.push(IntersectionCurve::touching(surface_point, uvs, 0.0)?);
                    }
                }
                // A failed probation trace is a rejected one: SMLib never
                // starts it.
                Err(SolverRefusal::Failed(_)) if low_angle => {
                    self.curve_points.clear();
                    self.lone_start_on_found_curve = false;
                    self.has_start_point = false;
                    rejected.push(IntersectionCurve::touching(surface_point, uvs, 0.0)?);
                }
                Err(refusal) => return Err(refusal),
            }
        }
        if fixes.contact_points && !intersector.self_intersection {
            crate::tangent_contacts::find_tangent_contact_points(
                intersector,
                &tangent_seeds,
                curves,
            );
        }
        Ok(())
    }

    /// Fix WR-79: the curve just traced is closed, has more than two points
    /// and the diagonal of their box exceeds twice the tolerance.
    fn probation_loop_is_large(&self, intersector: &Intersector<'_>) -> bool {
        if !self.curve_is_closed || self.curve_points.len() <= 2 {
            return false;
        }
        let first = self.curve_points[0].curve_point;
        let (mut low, mut high) = (first, first);
        for point in &self.curve_points {
            let p = point.curve_point;
            low = Vector3::new(min(low.x, p.x), min(low.y, p.y), min(low.z, p.z));
            high = Vector3::new(max(high.x, p.x), max(high.y, p.y), max(high.z, p.z));
        }
        (high - low).length() > 2.0 * intersector.approx_tolerance
    }
}

/// `SmVector3d::CCWAngleBetween` about `axis`: the angle in `[-pi, pi]`
/// from `start` to `end` projected across `axis`, zero when either
/// projection vanishes.
pub(crate) fn ccw_angle_between(axis: Vector3, start: Vector3, end: Vector3) -> Result<f64, Fault> {
    let start = axis.cross(start).cross(axis);
    if start.length_squared() < 100.0 * EFF_ZERO_SQ {
        return Ok(0.0);
    }
    let end = axis.cross(end).cross(axis);
    if end.length_squared() < 100.0 * EFF_ZERO_SQ {
        return Ok(0.0);
    }
    let angle = start.angle_between(end)?;
    Ok(if start.cross(end).dot(axis) < 0.0 {
        -angle
    } else {
        angle
    })
}

/// `SmVector3d::IsInsideSector`: whether `vector` lies in the sector swept
/// from `bound1` (with `binormal1` pointing inside) to `bound2`; vectors all
/// along one direction count as inside.
fn is_inside_sector(vector: Vector3, bound1: Vector3, binormal1: Vector3, bound2: Vector3) -> bool {
    let mut normal = bound1.cross(binormal1);
    // SMLib logs and goes on when these fail; they cannot for its callers.
    let _ = normal.unitize();
    let mut sector = ccw_angle_between(normal, bound1, bound2).unwrap_or(0.0);
    let mut this = ccw_angle_between(normal, bound1, vector).unwrap_or(0.0);
    if sector < 0.0 {
        sector += 2.0 * PI;
    }
    if this < -EFF_ZERO {
        this += 2.0 * PI;
    }
    if (this - sector).abs() >= 2.0 * PI - EFF_ZERO {
        return true;
    }
    this > -EFF_ZERO && this < sector + EFF_ZERO
}

impl Intersector<'_> {
    /// `GrazingBoxProcess`: where the meeting box is thin, looks for a pair
    /// of domain corners, one of each surface inside the meeting domains,
    /// that coincide within the tolerance. When the second surface's corner
    /// directions both point away from the first's corner sector, the
    /// surfaces only touch there: the answer is that touching curve. `None`
    /// asks for the general intersection.
    pub fn grazing_box_process(
        &self,
        overlap: &Overlap,
    ) -> Result<Option<Vec<IntersectionCurve>>, SolverRefusal> {
        let corners = [(0, 0), (0, 1), (1, 0), (1, 1)];
        for (iu1, iv1) in corners {
            let uv1 = self.domains[0].evaluate(f64::from(iu1), f64::from(iv1));
            if !overlap.domains[0].contains_point(uv1, 0.0) {
                continue;
            }
            for (iu2, iv2) in corners {
                let uv2 = self.domains[1].evaluate(f64::from(iu2), f64::from(iv2));
                if !overlap.domains[1].contains_point(uv2, 0.0) {
                    continue;
                }
                let [point1, mut du1, mut dv1] =
                    first_derivatives(self.surfaces[0], uv1, [true, true])?;
                let [point2, mut du2, mut dv2] =
                    first_derivatives(self.surfaces[1], uv2, [true, true])?;
                if iu1 == 1 {
                    du1 = -du1;
                }
                if iv1 == 1 {
                    dv1 = -dv1;
                }
                if iu2 == 1 {
                    du2 = -du2;
                }
                if iv2 == 1 {
                    dv2 = -dv2;
                }
                if point1.distance(point2) >= self.approx_tolerance {
                    continue;
                }
                if [du1, dv1, du2, dv2]
                    .iter()
                    .any(|d| d.length_squared() < EFF_ZERO)
                {
                    continue;
                }
                for d in [&mut du1, &mut dv1, &mut du2, &mut dv2] {
                    d.unitize()?;
                }
                let normal1 = du1.cross(dv1);
                if normal1.length_squared() < EFF_ZERO {
                    continue;
                }
                let binormal = normal1.cross(du1);
                let projected_du2 = normal1.cross(du2).cross(normal1);
                let projected_dv2 = normal1.cross(dv2).cross(normal1);
                if projected_du2.length_squared() < EFF_ZERO_SQ
                    && projected_dv2.length_squared() < EFF_ZERO_SQ
                {
                    return Ok(None);
                }
                let u_inside = projected_du2.length_squared() > EFF_ZERO_SQ
                    && is_inside_sector(projected_du2, du1, binormal, dv1);
                let v_inside = projected_dv2.length_squared() > EFF_ZERO_SQ
                    && is_inside_sector(projected_dv2, du1, binormal, dv1);
                if u_inside || v_inside {
                    return Ok(None);
                }
                let touching =
                    IntersectionCurve::touching(point1, [uv1, uv2], point1.distance(point2))?;
                return Ok(Some(vec![touching]));
            }
        }
        Ok(None)
    }

    /// `DoBoundaryPlaneTest`'s grazing branch. It intersects the natural
    /// side curves and keeps SMLib's absent UV curves as `None`.
    #[allow(clippy::too_many_lines)]
    pub(crate) fn boundary_plane_curves(
        &self,
        bbox: Extent3,
    ) -> Result<(BoundaryPlaneTest, Vec<IntersectionCurve>), SolverRefusal> {
        let kind = self.boundary_plane_relation(bbox)?;
        let BoundaryPlaneTest::Grazing { first, second } = kind else {
            return Ok((kind, Vec::new()));
        };
        let side = |surface: &crate::spline::BSplineSurface,
                    index: usize|
         -> Result<(BSplineCurve, [Vector2; 2]), Fault> {
            let domain = surface.natural_domain();
            let corner = if index == 0 || index == 3 {
                domain.min
            } else {
                domain.max
            };
            if index == 0 || index == 2 {
                Ok((
                    surface.iso_curve(1, corner.y)?,
                    [
                        Vector2::new(domain.min.x, corner.y),
                        Vector2::new(domain.max.x, corner.y),
                    ],
                ))
            } else {
                Ok((
                    surface.iso_curve(0, corner.x)?,
                    [
                        Vector2::new(corner.x, domain.min.y),
                        Vector2::new(corner.x, domain.max.y),
                    ],
                ))
            }
        };
        let (a, ends_a) = side(self.surfaces[0], first)?;
        let (b, ends_b) = side(self.surfaces[1], second)?;
        let side_interval = |index: usize, ends: [Vector2; 2], domain: Extent2| {
            if index == 0 || index == 2 {
                domain
                    .v_interval()
                    .contains_value(ends[0].y, 0.0)
                    .then(|| domain.u_interval())
            } else {
                domain
                    .u_interval()
                    .contains_value(ends[0].x, 0.0)
                    .then(|| domain.v_interval())
            }
        };
        let (Some(a_interval), Some(b_interval)) = (
            side_interval(first, ends_a, self.domains[0]),
            side_interval(second, ends_b, self.domains[1]),
        ) else {
            return Ok((kind, Vec::new()));
        };
        let restricted = a_interval != a.natural_interval() || b_interval != b.natural_interval();
        let uv = |index: usize, ends: [Vector2; 2], parameter: f64| {
            if index == 0 || index == 2 {
                Vector2::new(parameter, ends[0].y)
            } else {
                Vector2::new(ends[0].x, parameter)
            }
        };
        let inside = |parameters: &[f64; 10]| {
            self.domains[0].contains_point(uv(first, ends_a, parameters[0]), 0.0)
                && self.domains[1].contains_point(uv(second, ends_b, parameters[1]), 0.0)
        };
        let distance_tolerance =
            min(1e-2, self.approx_tolerance / (bbox.max - bbox.min).length()) / 100.0;
        let solutions = crate::curve_curve::global_curve_intersect(
            &a,
            a_interval,
            &b,
            b_interval,
            distance_tolerance,
            false,
        )?;
        let mut curves = Vec::new();
        for solution in solutions.as_slice() {
            if !inside(&solution.start.parameters)
                || (solution.kind == SolutionType::RangeOfValues
                    && !inside(&solution.end.parameters))
            {
                continue;
            }
            if solution.kind == SolutionType::SingleValue {
                curves.push(IntersectionCurve {
                    curve: degenerate_curve(3, a.evaluate_point(solution.start.parameters[0])?)?,
                    uv_curves: [None, None],
                    kind: CurveKind::Touching,
                    deviation: solution.start.value,
                });
                continue;
            }
            let mut first_interval =
                Extent1::new(solution.start.parameters[0], solution.end.parameters[0]);
            let mut second_interval =
                Extent1::new(solution.start.parameters[1], solution.end.parameters[1]);
            if second_interval.min > second_interval.max {
                std::mem::swap(&mut second_interval.min, &mut second_interval.max);
            }
            if first_interval.length() <= EFF_ZERO {
                continue;
            }
            // A requested-domain cut must not snap back outside that domain.
            let curve = if restricted {
                crate::curve_cache::trim(&a, first_interval.min, first_interval.max)?
            } else {
                match a.trim(first_interval, ZONE_TOL_3D) {
                    Ok(trimmed) => {
                        first_interval = trimmed.interval;
                        trimmed.curve
                    }
                    Err(crate::curve_edit::TrimRefusal::Failed(fault)) => return Err(fault.into()),
                }
            };
            let start_uv = [
                uv(first, ends_a, first_interval.min),
                uv(second, ends_b, second_interval.min),
            ];
            let end_uv = [
                uv(first, ends_a, first_interval.max),
                uv(second, ends_b, second_interval.max),
            ];
            let mut start = TsectPoint::default();
            let mut end = TsectPoint::default();
            self.compute_point_values(start_uv, &mut start, None, None, None, 1.0)?;
            self.compute_point_values(end_uv, &mut end, None, None, None, 1.0)?;
            let curve_kind =
                if start.kind == PointKind::Coincidence && end.kind == PointKind::Coincidence {
                    CurveKind::Coincident
                } else if (start.kind as u8) >= PointKind::TangentCurve as u8
                    && (end.kind as u8) >= PointKind::TangentCurve as u8
                {
                    CurveKind::Tangent
                } else {
                    CurveKind::Crossing
                };
            curves.push(IntersectionCurve {
                curve,
                uv_curves: [None, None],
                kind: curve_kind,
                deviation: max(solution.start.value, solution.end.value),
            });
        }
        Ok((kind, curves))
    }

    /// `SmSurfaceIntersector::DoIntersection` of the advanced intersector
    /// without trimming faces: the meeting curves of the two surfaces over
    /// their domains. The overlap search and the side-plane test bound the
    /// work; start points on the sides are traced first (both ways when the
    /// curve can run behind its start), then curves inside the domains, and
    /// last a touching curve lying on another curve is dropped. A surface
    /// meeting itself (the same surface twice) skips the side search, and
    /// its leaf pairs on overlapping domains are dropped. Remaining unported
    /// paths return [`SolverRefusal::NotPorted`].
    pub fn do_intersection(&self) -> Result<Vec<IntersectionCurve>, SolverRefusal> {
        self.intersection_inner()
    }

    /// Runs the same search with deterministic checkpoints in its nested
    /// searches, local solves, evaluations and trace/output loops. The callback
    /// receives the caller's absolute deadline with each reservation and returns
    /// false when the allowance or deadline is spent.
    /// Cancellation discards every partial curve, even if a ported helper
    /// catches its internal failure. Unmetered callers keep their behavior.
    pub fn do_intersection_with_work(
        &self,
        deadline: Option<std::time::Instant>,
        callback: fn(u64, Option<std::time::Instant>) -> bool,
    ) -> (
        Result<Vec<IntersectionCurve>, SolverRefusal>,
        crate::surface_work::WorkReport,
    ) {
        let scope = match crate::surface_work::Scope::enter(callback, deadline) {
            Ok(scope) => scope,
            Err(fault) => {
                return (
                    Err(fault.into()),
                    crate::surface_work::WorkReport::default(),
                );
            }
        };
        let result = self.intersection_inner();
        let report = scope.report();
        let result = if report.cancelled {
            Err(Fault::Degenerate.into())
        } else {
            result
        };
        (result, report)
    }

    fn intersection_inner(&self) -> Result<Vec<IntersectionCurve>, SolverRefusal> {
        let trees = self.trees()?;
        let Some(overlap) = self.overlap_box(&trees)? else {
            return Ok(Vec::new());
        };
        if self.grazes(&overlap)
            && let Some(curves) = self.grazing_box_process(&overlap)?
        {
            return Ok(curves);
        }
        let (boundary, side_curves) = self.boundary_plane_curves(overlap.bbox)?;
        match boundary {
            BoundaryPlaneTest::Disjoint => return Ok(Vec::new()),
            BoundaryPlaneTest::Grazing { .. } => return Ok(side_curves),
            BoundaryPlaneTest::Unknown => {}
        }
        let mut curves = Vec::new();
        let mut tracer = Tracer {
            trace_direction: 1.0,
            ..Tracer::default()
        };
        // A surface meeting itself has no boundary curves to start from.
        if !self.self_intersection {
            tracer.find_boundary_start_points(self, overlap.bbox, &mut curves)?;
        }
        while let Some(start) = tracer.start_points.pop() {
            catallax_numbers::tick();
            crate::surface_work::checkpoint(crate::surface_work::Kind::Trace, 1)?;
            tracer.trace_direction = 1.0;
            let count = curves.len();
            let input_direction = tracer.trace_direction;
            match tracer.trace_curve(self, &start, &curves) {
                Ok(()) => {
                    if !tracer.curve_is_closed
                        && input_direction == tracer.trace_direction
                        && free_both_ways(&start)
                    {
                        tracer.trace_back(self, &start, &curves)?;
                    }
                    // Fix WR-76: a traced curve that ends on a side inside
                    // a tangential contact uses up that contact's cluster
                    // of side start points.
                    if self.fixes.tangent_curves_once {
                        tracer.remove_end_tangent_clusters(self);
                    }
                    tracer.flush_curve(self, &mut curves)?;
                }
                // SMLib keeps the points of a failed trace for the next one.
                Err(SolverRefusal::Failed(_)) => {}
                Err(refusal) => return Err(refusal),
            }
            if count == curves.len() {
                tracer.through_points.push(start);
            }
        }
        tracer.find_interior_curves(self, &trees, &mut curves)?;
        // Fix WR-75: trace the tangential curves the marcher cannot follow.
        // The pass works on a copy, so a cancelled pass leaves no half
        // replaced curves.
        let mut tangent_nodes = Vec::new();
        if self.fixes.tangent_curves && !self.self_intersection {
            let seeds = std::mem::take(&mut tracer.tangent_curve_seeds);
            let mut traced = curves.clone();
            if let Ok(nodes) = crate::tangent_curves::find_tangent_curves(
                self,
                &mut tracer,
                self.smaller_size(&trees),
                &seeds,
                &mut traced,
            ) {
                curves = traced;
                tangent_nodes = nodes;
            }
        }
        let mut index = 0;
        while index < curves.len() {
            catallax_numbers::tick();
            crate::surface_work::checkpoint(crate::surface_work::Kind::Trace, 1)?;
            if curves[index].curve.is_degenerate(EFF_ZERO) {
                // SMLib ignores this evaluation's status.
                let point = curves[index].curve.evaluate_point(0.0).unwrap_or_default();
                if self.is_point_on_curve(point, &curves, Some(index))? {
                    curves.remove(index);
                    continue;
                }
            }
            index += 1;
        }
        // Fix WR-75: report the contact points where crossing branches
        // meet.
        crate::tangent_curves::add_tangent_nodes(self, &tangent_nodes, &mut curves);
        // Fix WR-77: split crossing curves at the singular points they
        // pass through.
        if self.fixes.singular_splits && !self.self_intersection {
            crate::singular_splits::split_curves_at_singular_points(
                self.surfaces,
                self.approx_tolerance,
                &mut curves,
            );
        }
        Ok(curves)
    }
}
