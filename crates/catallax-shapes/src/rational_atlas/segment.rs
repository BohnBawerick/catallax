//! Finite line sections. Span and chart boundaries have no solid incidence.
use super::*;
use crate::rational_patch::exact_sign;
use crate::{Point3, Vector3};
use catallax_numbers::{Real, Sign};

/// A transverse crossing of a directed segment, before physical face trimming.
#[derive(Clone, Debug)]
pub struct AtlasCrossing {
    /// Fraction along the segment, strictly between zero and one.
    pub fraction: Real,
    /// Checked against the original three line equations.
    pub point: Point3,
    /// Natural surface normal, oriented by the source parameters.
    pub normal: Vector3,
    /// Chart index and parameter pair for every incident chart, owner first.
    /// A periodic row retains both parameter copies.
    pub preimages: Vec<(usize, [Real; 2])>,
}

fn incidence(detail: &str) -> Refusal {
    Refusal::new("intersect.atlas-incidence", detail)
}

impl RationalAtlas {
    /// All crossings in traversal order. A segment endpoint on the face, a
    /// tangent, or an ambiguous sheet needs an incidence proof, not a vote.
    pub fn segment_crossings(
        &self,
        start: &Point3,
        end: &Point3,
        dec: &mut Decider,
    ) -> Result<Vec<AtlasCrossing>, Refusal> {
        let direction = end.minus(start);
        if exact_sign(&direction.norm_squared(), dec)? != Sign::Positive {
            return Err(incidence("the segment has no direction"));
        }
        let mut hits = Vec::<AtlasCrossing>::new();
        for (index, chart) in self.charts().iter().enumerate() {
            dec.charge_work(1)?;
            if outside(chart.patch(), start, end, dec)? {
                continue;
            }
            chart.patch().visit_line_roots(
                start,
                &direction,
                dec,
                |fraction, point, uv, normal, dec| {
                    let low = exact_sign(&fraction, dec)?;
                    let high = exact_sign(&(&Real::from(1) - &fraction), dec)?;
                    if [low, high].contains(&Sign::Negative) {
                        return Ok(());
                    }
                    if [low, high].contains(&Sign::Zero) {
                        return Err(incidence("a segment endpoint lies on the atlas"));
                    }
                    let mut position = hits.len();
                    for (i, hit) in hits.iter_mut().enumerate() {
                        match exact_sign(&(&fraction - &hit.fraction), dec)? {
                            Sign::Negative => {
                                position = i;
                                break;
                            }
                            Sign::Positive => continue,
                            Sign::Zero => {
                                if exact_sign(&normal.cross(&hit.normal).norm_squared(), dec)?
                                    != Sign::Zero
                                    || exact_sign(&normal.dot(&hit.normal), dec)? != Sign::Positive
                                {
                                    return Err(incidence("incompatible one-sided atlas normals"));
                                }
                                let mut duplicate = false;
                                for (owner, previous) in &hit.preimages {
                                    let mut same = true;
                                    for axis in 0..2 {
                                        let difference = &uv[axis] - &previous[axis];
                                        if exact_sign(&difference, dec)? == Sign::Zero {
                                            continue;
                                        }
                                        let [lo, hi] = self.source().domain()[axis];
                                        let period = Real::from_rational(hi - lo);
                                        if !self.has_periodic_join(axis)
                                            || exact_sign(
                                                &(&(&difference * &difference)
                                                    - &(&period * &period)),
                                                dec,
                                            )? != Sign::Zero
                                        {
                                            return Err(incidence(
                                                "one line root has distinct atlas sheets",
                                            ));
                                        }
                                        same = false;
                                    }
                                    duplicate |= same && *owner == index;
                                }
                                if !duplicate {
                                    hit.preimages.push((index, uv));
                                }
                                return Ok(());
                            }
                        }
                    }
                    hits.insert(
                        position,
                        AtlasCrossing {
                            fraction,
                            point,
                            normal,
                            preimages: vec![(index, uv)],
                        },
                    );
                    Ok(())
                },
            )?;
        }
        Ok(hits)
    }
}

// Positive homogeneous controls enclose the entire rational span. A strict
// separating coordinate on every span excludes the finite segment, even if
// its extension touches or lies along a chart.
fn outside(
    patch: &RationalPatch,
    a: &Point3,
    b: &Point3,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let axes = [(&a.x, &b.x), (&a.y, &b.y), (&a.z, &b.z)];
    'span: for (_, net) in patch.bezier_spans(dec)? {
        for (axis, (start, end)) in axes.iter().enumerate() {
            let mut side = None;
            for pole in net {
                dec.charge_work(1)?;
                let first = exact_sign(&(&pole[axis] - &(*start * &pole[3])), dec)?;
                if first == Sign::Zero
                    || side.is_some_and(|s| s != first)
                    || exact_sign(&(&pole[axis] - &(*end * &pole[3])), dec)? != first
                {
                    side = None;
                    break;
                }
                side = Some(first);
            }
            if side.is_some() {
                continue 'span;
            }
        }
        return Ok(false);
    }
    Ok(true)
}
