//! Finite queries over every retained chart, including identified rows.

use super::*;
use crate::rational_patch::exact_sign;
use crate::{Isometry, Point3, Pose, Vector3};
use catallax_numbers::{Ball, Real, Sign};

/// A carrier with an enclosure of each control and weight, in control order.
pub type EnclosedCarrier = (BSplineSurface, Vec<([Ball; 3], Ball)>);

impl RationalAtlas {
    /// Complete finite spline points across every retained chart. Containment
    /// requires the whole spline domain; partial intervals remain explicit.
    pub fn spline_hits(
        &self,
        spline: &crate::BSplineCurve,
        dec: &mut Decider,
    ) -> Result<Option<crate::SectionHits>, Refusal> {
        crate::rational_patch::spline_points(
            &self
                .charts()
                .iter()
                .map(|chart| chart.patch())
                .collect::<Vec<_>>(),
            spline,
            dec,
        )
    }

    /// World axes giving an injective projection when every chart has the
    /// same nonsingular affine coordinate pair in original source parameters.
    /// The axes preserve the source's parameter orientation for winding.
    /// Other atlases return `None`; a chart-local projection alone is not enough.
    pub fn affine_projection(&self, dec: &mut Decider) -> Result<Option<[Vector3; 2]>, Refusal> {
        let patches = self
            .charts()
            .iter()
            .map(|chart| chart.patch())
            .collect::<Vec<_>>();
        // Every chart restricts the same single-valued source in its original
        // parameters. The common nonsingular pair recovers those parameters,
        // so equal projected positions cannot select different source points.
        RationalPatch::common_affine_projection(&patches, dec)
    }

    /// Exact parameter evaluation on the union of this logical face's charts.
    pub fn point_at(&self, at: &[Real; 2], dec: &mut Decider) -> Result<Point3, Refusal> {
        for chart in self.charts() {
            let mut inside = true;
            for (value, [lo, hi]) in at.iter().zip(chart.patch().domain()) {
                if exact_sign(&(value - &Real::from_rational(lo.clone())), dec)? == Sign::Negative
                    || exact_sign(&(&Real::from_rational(hi.clone()) - value), dec)?
                        == Sign::Negative
                {
                    inside = false;
                    break;
                }
            }
            if inside {
                return chart.patch().point_at(at, dec);
            }
        }
        Err(Refusal::new(
            "shapes.rational-atlas-domain",
            "parameter is outside this logical face",
        ))
    }

    /// Natural normal only at a proved finite point. Overlapping branches with
    /// incompatible normals refuse instead of selecting an arbitrary chart.
    pub fn normal_at(&self, point: &Point3, dec: &mut Decider) -> Result<Vector3, Refusal> {
        let mut normal: Option<Vector3> = None;
        for chart in self.charts() {
            // A chart whose control box or net hull misses the point does
            // not hold it.
            if chart.patch().controls_miss(point) || chart.patch().excludes_point(point) {
                continue;
            }
            if let Some(at) = chart.patch().parameters_at(point, dec)? {
                let [u, v] = chart.patch().derivatives_at(&at, dec)?;
                let next = u.cross(&v);
                if let Some(previous) = &normal {
                    if exact_sign(&previous.cross(&next).norm_squared(), dec)? != Sign::Zero
                        || exact_sign(&previous.dot(&next), dec)? != Sign::Positive
                    {
                        return Err(unproven("the point has incompatible atlas normals"));
                    }
                } else {
                    normal = Some(next);
                }
            }
        }
        normal.ok_or_else(|| {
            Refusal::new(
                "shapes.rational-atlas-domain",
                "normal point is not on the finite atlas",
            )
        })
    }

    /// A finite atlas has no globally defined implicit side. Incidence is
    /// answered exactly; an off-carrier side requires a trimmed body solver.
    pub fn side_at(&self, point: &Point3, dec: &mut Decider) -> Result<Sign, Refusal> {
        for chart in self.charts() {
            if chart.patch().excludes_point(point) {
                continue;
            }
            if chart.patch().parameters_at(point, dec)?.is_some() {
                return Ok(Sign::Zero);
            }
        }
        Err(Refusal::new(
            "shapes.parametric-query",
            "a joined atlas needs a trimmed body side query",
        ))
    }

    /// Complete transverse line intersections, deduplicated exactly at chart
    /// seams and returned in increasing line parameter order.
    pub fn line_hits(
        &self,
        origin: &Point3,
        direction: &Vector3,
        dec: &mut Decider,
    ) -> Result<Vec<Point3>, Refusal> {
        let mut hits: Vec<Point3> = Vec::new();
        for chart in self.charts() {
            // A chart whose controls lie to one side of a plane through the
            // line, or whose net hulls the line misses, holds no hit.
            if chart.patch().controls_miss_line(origin, direction)
                || chart.patch().excludes_line(origin, direction)
            {
                continue;
            }
            for point in chart.patch().line_hits(origin, direction, dec)? {
                let mut position = hits.len();
                let mut duplicate = false;
                for (index, previous) in hits.iter().enumerate() {
                    if exact_sign(&point.minus(previous).norm_squared(), dec)? == Sign::Zero {
                        duplicate = true;
                        break;
                    }
                    if exact_sign(&point.minus(previous).dot(direction), dec)? == Sign::Negative {
                        position = index;
                        break;
                    }
                }
                if !duplicate {
                    hits.insert(position, point);
                }
            }
        }
        Ok(hits)
    }

    /// Complete conservative parameter cover. Separated chart branches refuse
    /// rather than turning a periodic seam into an arbitrary single inverse.
    pub fn parameters_of_box(
        &self,
        point: &[Ball; 3],
        dec: &Decider,
    ) -> Result<Option<[Ball; 2]>, Refusal> {
        let mut cover: Option<[Ball; 2]> = None;
        let at = point.each_ref().map(Ball::to_interval);
        for chart in self.charts() {
            // A chart whose controls miss the box holds none of its points.
            if chart.patch().controls_miss_box(&at) {
                continue;
            }
            if let Some(next) = chart.patch().parameters_of_box(point, dec)? {
                if let Some(previous) = &mut cover {
                    if (0..2).any(|axis| {
                        previous[axis].hi() < next[axis].lo()
                            || next[axis].hi() < previous[axis].lo()
                    }) {
                        return Err(unproven("the box has separated atlas parameter branches"));
                    }
                    for axis in 0..2 {
                        previous[axis] = previous[axis].hull(&next[axis]);
                    }
                } else {
                    cover = Some(next);
                }
            }
        }
        Ok(cover)
    }

    /// Exact isometric transport retains the chart/gluing proofs.
    pub fn transformed(&self, pose: &Pose) -> Self {
        self.mapped(&Isometry::from(pose))
    }

    pub(crate) fn mapped(&self, map: &Isometry) -> Self {
        self.moved(&mut crate::Mover::new(map))
    }

    /// The image under a rigid motion, with charts shared as they were.
    pub(crate) fn moved(&self, mover: &mut crate::Mover<'_>) -> Self {
        Self {
            data: Arc::new(Data {
                source: self.source().mapped(mover.map()),
                charts: self
                    .charts()
                    .iter()
                    .map(|chart| AtlasChart {
                        patch: mover.patch(&chart.patch),
                        neighbors: chart.neighbors,
                    })
                    .collect(),
                periodic: [self.periodic_u(), self.periodic_v()],
                bounds: self.data.bounds,
                whole: self.data.whole,
                revolution: std::sync::OnceLock::new(),
            }),
        }
    }

    /// Positive identity for policy-independent definition cache reuse.
    pub fn shares_definition_nodes(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.data, &other.data)
    }
    pub(crate) fn definition_address(&self) -> usize {
        crate::mover::address(&self.data)
    }

    /// Whether two atlases are the same point set by definition: the same
    /// atlas, or the same source with the same charts in the same order.
    /// Atlases of one source with other charts are other parts of it.
    pub fn same_charts(&self, other: &Self) -> bool {
        self.shares_definition_nodes(other)
            || (self.source().same_definition(other.source())
                && self.charts().len() == other.charts().len()
                && self
                    .charts()
                    .iter()
                    .zip(other.charts())
                    .all(|(a, b)| a.patch().domain() == b.patch().domain()))
    }
}

impl RationalAtlas {
    /// One piecewise Bezier carrier for an atlas whose charts cover a
    /// rectangle of source parameters, with certified enclosures of its
    /// controls. A cover that wraps round a periodic parameter is unrolled
    /// first. The grid takes every chart's cuts; each grid cell is its chart
    /// restricted exactly to that cell, and interior grid knots have full
    /// multiplicity, so on each cell the carrier is that chart. Neighbouring
    /// cells must give their shared rows the same homogeneous controls, which
    /// is proved before the row is written once. `None` when the charts'
    /// degrees differ, a grid cell has no chart, a shared row differs, or the
    /// cover is not one rectangle.
    pub fn piecewise_carrier(&self, dec: &mut Decider) -> Result<Option<EnclosedCarrier>, Refusal> {
        let charts = self.charts();
        let Some(first) = charts.first() else {
            return Ok(None);
        };
        let degrees = first.patch().carrier().degrees();
        for chart in charts {
            let carrier = chart.patch().carrier();
            if carrier.degrees() != degrees
                || carrier.control_count() != [degrees[0] + 1, degrees[1] + 1]
            {
                return Ok(None);
            }
        }
        // A cover that wraps round a periodic source parameter is unrolled:
        // charts past the seam move up one period, so the cover is one
        // rectangle in the unrolled parameter.
        let mut shifts = vec![[Rational::zero(), Rational::zero()]; charts.len()];
        for axis in 0..2 {
            if !self.has_periodic_join(axis) {
                continue;
            }
            let [start, end] = self.source().domain()[axis].map(Clone::clone);
            let mut spans: Vec<[Rational; 2]> = charts
                .iter()
                .map(|chart| chart.patch().domain()[axis].clone())
                .collect();
            spans.sort();
            spans.dedup();
            // The covered runs of the axis, merged where they touch.
            let mut runs: Vec<[Rational; 2]> = Vec::new();
            for [lo, hi] in spans {
                match runs.last_mut() {
                    Some(run) if lo <= run[1] => {
                        if hi > run[1] {
                            run[1] = hi;
                        }
                    }
                    _ => runs.push([lo, hi]),
                }
            }
            match runs.as_slice() {
                [run] if run[0] == start && run[1] == end => {}
                [low, high] if low[0] == start && high[1] == end => {
                    let period = &end - &start;
                    for (chart, shift) in charts.iter().zip(&mut shifts) {
                        if chart.patch().domain()[axis][1] <= low[1] {
                            shift[axis] = period.clone();
                        }
                    }
                }
                _ => return Ok(None),
            }
        }
        let placed = |index: usize| -> [[Rational; 2]; 2] {
            let domain = charts[index].patch().domain();
            std::array::from_fn(|axis| {
                domain[axis]
                    .each_ref()
                    .map(|bound| bound + &shifts[index][axis])
            })
        };
        let mut cuts: [Vec<Rational>; 2] = [Vec::new(), Vec::new()];
        for index in 0..charts.len() {
            let domain = placed(index);
            for (axis, cut) in cuts.iter_mut().enumerate() {
                cut.extend(domain[axis].iter().cloned());
            }
        }
        for cut in &mut cuts {
            cut.sort();
            cut.dedup();
        }
        let cells = [cuts[0].len() - 1, cuts[1].len() - 1];
        let count = [cells[0] * degrees[0] + 1, cells[1] * degrees[1] + 1];
        let mut controls = vec![None; count[0] * count[1]];
        let mut enclosed = vec![None; count[0] * count[1]];
        for i in 0..cells[0] {
            for j in 0..cells[1] {
                dec.check_deadline()?;
                let bounds = [
                    [cuts[0][i].clone(), cuts[0][i + 1].clone()],
                    [cuts[1][j].clone(), cuts[1][j + 1].clone()],
                ];
                let Some(index) = (0..charts.len()).find(|&index| {
                    let domain = placed(index);
                    (0..2).all(|axis| {
                        domain[axis][0] <= bounds[axis][0] && bounds[axis][1] <= domain[axis][1]
                    })
                }) else {
                    return Ok(None);
                };
                let chart = charts[index].patch();
                // The cell in the chart's own parameters.
                let own: [[Rational; 2]; 2] = std::array::from_fn(|axis| {
                    bounds[axis]
                        .each_ref()
                        .map(|bound| bound - &shifts[index][axis])
                });
                let piece = if chart.domain() == &own {
                    chart.clone()
                } else {
                    chart.restricted(own, dec)?
                };
                let carrier = piece.carrier();
                let balls = piece.enclosed_controls(dec)?;
                for k in 0..=degrees[0] {
                    for l in 0..=degrees[1] {
                        let source = k * (degrees[1] + 1) + l;
                        let target = (i * degrees[0] + k) * count[1] + j * degrees[1] + l;
                        let (point, weight) =
                            (&carrier.controls()[source], &carrier.weights()[source]);
                        match &controls[target] {
                            None => {
                                controls[target] = Some((point.clone(), weight.clone()));
                                enclosed[target] = Some(balls[source].clone());
                            }
                            // Neighbouring cells write their shared row once.
                            // The carrier equals each cell's chart only when
                            // both cells give that row the same homogeneous
                            // controls, weights included.
                            Some((written, written_weight)) => {
                                let pairs = [
                                    (&written.x, &point.x),
                                    (&written.y, &point.y),
                                    (&written.z, &point.z),
                                    (written_weight, weight),
                                ];
                                for (a, b) in pairs {
                                    if !a.same_definition(b)
                                        && exact_sign(&(a - b), dec)? != Sign::Zero
                                    {
                                        return Ok(None);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        let knots = std::array::from_fn(|axis| {
            let cut = &cuts[axis];
            let mut knots = Vec::new();
            for (index, value) in cut.iter().enumerate() {
                let end = index == 0 || index + 1 == cut.len();
                let times = if end {
                    degrees[axis] + 1
                } else {
                    degrees[axis]
                };
                knots.extend(std::iter::repeat_n(value.clone(), times));
            }
            knots
        });
        let mut points = Vec::with_capacity(controls.len());
        let mut weights = Vec::with_capacity(controls.len());
        for control in controls {
            let Some((point, weight)) = control else {
                return Ok(None);
            };
            points.push(point);
            weights.push(weight);
        }
        let carrier = BSplineSurface::new(degrees, knots, count, points, weights, dec)?;
        let enclosed = enclosed
            .into_iter()
            .map(|ball| ball.expect("every grid control is set"))
            .collect();
        Ok(Some((carrier, enclosed)))
    }
}
