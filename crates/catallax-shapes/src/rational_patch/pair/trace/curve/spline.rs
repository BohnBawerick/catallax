//! Sufficient path clearance against either complete retained source cover.

use super::*;
use crate::BSplineCurve;
use crate::rational_patch::{SplineParameterHits, spline_parameters};

impl PatchPairCurve {
    /// Proves that the finite path avoids a complete source cover of this
    /// component. Only its initial native parameter may be permitted to meet.
    /// False is inconclusive: contained/unsupported queries and meetings with
    /// unrelated parts of a source cover never become an empty point set.
    pub fn clears_spline_sources(
        &self,
        spline: &BSplineCurve,
        allow_initial_contact: bool,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let mut partial = None;
        let mut covers = Vec::with_capacity(2);
        for side in 0..2 {
            let mut patches = Vec::new();
            for piece in self.pieces.iter() {
                dec.charge_work(1)?;
                let arc = piece.arc();
                let (source, chart) = if side == 0 {
                    (&piece.definition.first, arc.first_chart)
                } else {
                    (&piece.definition.second, arc.second_chart)
                };
                for (_, patch) in source.query_charts(chart) {
                    dec.charge_work(1)?;
                    patches.push(patch);
                }
            }
            covers.push(patches.clone());
            let answer = match spline_parameters(&patches, spline, dec) {
                Ok(answer) => answer,
                Err(error)
                    if error.code == "shapes.rational-patch-unproven"
                        && error.detail
                            == "partial spline containment needs finite interval ownership" =>
                {
                    partial = Some(error);
                    continue;
                }
                Err(error) => return Err(error),
            };
            if let Some(SplineParameterHits::Points(parameters)) = answer {
                let mut clear = true;
                let initial = Real::from(spline.domain()[0].clone());
                for parameter in parameters {
                    dec.charge_work(1)?;
                    if !allow_initial_contact
                        || exact_sign(&(&parameter - &initial), dec)? != Sign::Zero
                    {
                        clear = false;
                        break;
                    }
                }
                if clear {
                    return Ok(true);
                }
            }
        }
        // Where neither cover's meeting settles the path of a refined curve,
        // a cover whose control boxes all lie apart from the path's in one
        // coordinate holds no point of it: positive weights keep each in its
        // control box.
        if self.is_refined() && covers.iter().any(|patches| boxes_apart(spline, patches)) {
            dec.charge_work(1)?;
            return Ok(true);
        }
        // Each piece's tube cells bound its points far more tightly than a
        // source span's controls.
        if self.tube_apart(spline, dec)? {
            return Ok(true);
        }
        if let Some(error) = partial {
            return Err(error);
        }
        Ok(false)
    }
}

impl PatchPairCurve {
    /// Whether the path's control box lies apart, in some coordinate, from
    /// every tube cell's box of every piece. False when a piece has no
    /// complete tube or a weight is not proved positive.
    fn tube_apart(&self, spline: &BSplineCurve, dec: &mut Decider) -> Result<bool, Refusal> {
        if !self.pieces.iter().all(|piece| piece.tube.is_some())
            || !spline.weights().all(|weight| weight.approx().lo() > 0.0)
        {
            return Ok(false);
        }
        let mut path: Option<[[Rational; 2]; 3]> = None;
        for point in spline.controls() {
            let at = [point.x.approx(), point.y.approx(), point.z.approx()];
            let mut next: [[Rational; 2]; 3] =
                std::array::from_fn(|_| [Rational::zero(), Rational::zero()]);
            for (axis, value) in at.iter().enumerate() {
                let (Some(lo), Some(hi)) = (
                    Rational::from_f64_exact(value.lo()),
                    Rational::from_f64_exact(value.hi()),
                ) else {
                    return Ok(false);
                };
                next[axis] = [lo, hi];
            }
            path = Some(match path {
                None => next,
                Some(known) => std::array::from_fn(|axis| {
                    [
                        known[axis][0].clone().min(next[axis][0].clone()),
                        known[axis][1].clone().max(next[axis][1].clone()),
                    ]
                }),
            });
        }
        let Some(path) = path else {
            return Ok(false);
        };
        for piece in self.pieces.iter() {
            dec.charge_work(1)?;
            let Some(boxes) = piece.tube_boxes(dec)? else {
                return Ok(false);
            };
            for found in boxes.iter() {
                if !(0..3).any(|axis| {
                    found[axis].hi() < path[axis][0] || path[axis][1] < found[axis].lo()
                }) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

impl PatchPairCurve {
    /// Proves that the straight segment from `from` to `to` in the
    /// parameters of `patch`, a chart of one of this curve's original-span
    /// sources, meets the curve at most at `from`, the parameters of the
    /// start `point`. False is inconclusive.
    ///
    /// The segment's image lies in the space box of the source over the
    /// segment's parameter box, and each piece's tube panel holds its curve
    /// points in a space box: a panel whose box misses the segment's holds no
    /// meeting. The source is proved one to one over a parameter box holding
    /// the segment and every remaining panel's cell, so a meeting there is a
    /// meeting in parameters. With `d = to - from`, the cross product
    /// `d x (c - from)` of the curve's parameters `c` vanishes at a meeting.
    /// A panel where it keeps one strict sign holds none. Along the run of
    /// panels round the start, `d x c'` keeping one strict sign makes it
    /// strictly monotone, so its only zero there is the start, where the
    /// segment meets the curve at `from` itself.
    pub fn clears_chart_segment(
        &self,
        patch: &RationalPatch,
        point: &Point3,
        from: &[Real; 2],
        to: &[Real; 2],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let holds = |source: &RetainedSource| match source {
            RetainedSource::Original(original) => original
                .atlas
                .charts()
                .iter()
                .any(|chart| chart.patch().shares_definition_nodes(patch)),
            _ => false,
        };
        // Only refined pieces carry tubes.
        if !self.pieces.iter().all(|piece| piece.tube.is_some()) {
            return Ok(false);
        }
        let Some(side) = (0..2).find(|&side| {
            self.pieces.iter().any(|piece| {
                holds(if side == 0 {
                    &piece.definition.first
                } else {
                    &piece.definition.second
                })
            })
        }) else {
            return Ok(false);
        };
        dec.charge_work(1)?;
        let bits = NARROW_BITS;
        // Refined enclosures: a cached floating one of an algebraic
        // parameter can be far too wide to place the segment.
        let (f0, f1, d0, d1) = (
            dec.enclose_at(&from[0], bits)?,
            dec.enclose_at(&from[1], bits)?,
            dec.enclose_at(&(&to[0] - &from[0]), bits)?,
            dec.enclose_at(&(&to[1] - &from[1]), bits)?,
        );
        let start = [f0, f1];
        let direction = [d0, d1];
        let segment: [Ball; 2] =
            std::array::from_fn(|axis| start[axis].hull(&(&start[axis] + &direction[axis])));
        // The segment's space box, from a piece whose span holds it.
        let mut image = None;
        for piece in self.pieces.iter() {
            if let Some(found) = piece.side_points(side, &segment, dec)? {
                image = Some(found);
                break;
            }
        }
        let Some(image) = image else {
            return Ok(false);
        };
        // Panels whose space box meets the segment's, as (piece, panel).
        let mut near = Vec::new();
        for (index, piece) in self.pieces.iter().enumerate() {
            dec.charge_work(1)?;
            let (Some(tube), Some(boxes)) = (&piece.tube, piece.side_boxes(side, dec)?) else {
                return Ok(false);
            };
            for (panel, found) in boxes.iter().enumerate() {
                if overlap(found, &image) {
                    near.push((index, panel, &tube[panel]));
                }
            }
        }
        if near.is_empty() {
            return Ok(true);
        }
        let cell_of = |panel: &TubePanel| -> [Ball; 2] {
            [&panel.cell[2 * side], &panel.cell[2 * side + 1]]
                .map(|[lo, hi]| Ball::from_rational(lo, bits).hull(&Ball::from_rational(hi, bits)))
        };
        // One to one over the segment and every near panel's cell.
        let mut region = segment.clone();
        for (_, _, panel) in &near {
            let cell = cell_of(panel);
            for axis in 0..2 {
                region[axis] = region[axis].hull(&cell[axis]);
            }
        }
        let mut injective = false;
        for piece in self.pieces.iter() {
            if piece.injective_over(side, &region, dec)? {
                injective = true;
                break;
            }
        }
        if !injective {
            return Ok(false);
        }
        let cross = |a: &[Ball; 2], b: &[Ball; 2]| &(&a[0] * &b[1]) - &(&a[1] * &b[0]);
        // Near panels whose cell meets the segment's box and on which the
        // cross product may vanish.
        let mut open = Vec::new();
        for &(index, panel_index, panel) in &near {
            let cell = cell_of(panel);
            if !overlap(&cell, &segment) {
                continue;
            }
            let offset = [&cell[0] - &start[0], &cell[1] - &start[1]];
            if cross(&direction, &offset).contains_zero() {
                open.push((index, panel_index));
            }
        }
        if open.is_empty() {
            return Ok(true);
        }
        // The run round the start on the piece that holds it.
        let Some((index, fraction, _)) = self.locate(point, dec)? else {
            return Ok(false);
        };
        let piece = &self.pieces[index];
        let Some(tube) = &piece.tube else {
            return Ok(false);
        };
        let fraction = dec.enclose_at(&fraction, bits)?;
        if fraction.lo() <= Rational::zero() || fraction.hi() >= Rational::one() {
            return Ok(false);
        }
        let meets = |panel: &TubePanel| overlap(&cell_of(panel), &segment);
        let holding: Vec<usize> = (0..tube.len())
            .filter(|&panel| {
                tube[panel].panel[0] <= fraction.hi() && fraction.lo() <= tube[panel].panel[1]
            })
            .collect();
        let (Some(&first), Some(&last)) = (holding.first(), holding.last()) else {
            return Ok(false);
        };
        if !holding.iter().all(|&panel| meets(&tube[panel])) {
            return Ok(false);
        }
        let (mut low, mut high) = (first, last);
        while low > 0 && meets(&tube[low - 1]) {
            low -= 1;
        }
        while high + 1 < tube.len() && meets(&tube[high + 1]) {
            high += 1;
        }
        if open
            .iter()
            .any(|&(other, panel)| other != index || panel < low || panel > high)
        {
            return Ok(false);
        }
        let mut sign = None;
        for panel in &tube[low..=high] {
            dec.charge_work(1)?;
            let Some(slopes) = piece.panel_slopes(panel, dec)? else {
                return Ok(false);
            };
            let rate = cross(
                &direction,
                &[slopes[2 * side].clone(), slopes[2 * side + 1].clone()],
            );
            let here = if rate.lo() > Rational::zero() {
                true
            } else if rate.hi() < Rational::zero() {
                false
            } else {
                return Ok(false);
            };
            if sign.is_some_and(|known| known != here) {
                return Ok(false);
            }
            sign = Some(here);
        }
        Ok(true)
    }
}

/// Whether two boxes of balls meet, closed.
fn overlap<const N: usize>(a: &[Ball; N], b: &[Ball; N]) -> bool {
    a.iter()
        .zip(b)
        .all(|(a, b)| a.lo() <= b.hi() && b.lo() <= a.hi())
}

/// Whether, in one coordinate, the path's control box lies strictly on one
/// side of every patch's control box. Hardware intervals enclose each exact
/// coordinate, so the test makes no decision and charges no work.
fn boxes_apart(spline: &BSplineCurve, patches: &[&RationalPatch]) -> bool {
    fn bounds<'a>(points: impl Iterator<Item = &'a Point3>) -> Option<[[f64; 2]; 3]> {
        let mut result: Option<[[f64; 2]; 3]> = None;
        for point in points {
            let at = [point.x.approx(), point.y.approx(), point.z.approx()];
            let next = result.get_or_insert_with(|| at.map(|value| [value.lo(), value.hi()]));
            for (axis, value) in at.iter().enumerate() {
                next[axis][0] = next[axis][0].min(value.lo());
                next[axis][1] = next[axis][1].max(value.hi());
            }
        }
        result
    }
    let positive = |weight: &Real| weight.approx().lo() > 0.0;
    if patches.is_empty() || !spline.weights().all(positive) {
        return false;
    }
    let Some(path) = bounds(spline.controls()) else {
        return false;
    };
    let mut boxes = Vec::with_capacity(patches.len());
    for patch in patches {
        if !patch.carrier().weights().iter().all(positive) {
            return false;
        }
        let Some(found) = bounds(patch.carrier().controls().iter()) else {
            return false;
        };
        boxes.push(found);
    }
    (0..3).any(|axis| {
        boxes.iter().all(|found| path[axis][1] < found[axis][0])
            || boxes.iter().all(|found| found[axis][1] < path[axis][0])
    })
}
