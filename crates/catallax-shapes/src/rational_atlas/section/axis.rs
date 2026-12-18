//! Complete univariate pieces joined through owned source parameter ends.

use super::*;
use crate::rational_patch::{axis_section, exact_sign, interior_product_rows};
use catallax_numbers::{Real, RealPoly, Sign};

struct End {
    at: [Real; 2],
    physical: bool,
}

struct Piece {
    curve: BSplineCurve,
    ends: [usize; 2],
    crossing: bool,
    inward: Option<Sign>,
    germs: usize,
    /// The chart holding the piece and its parameters at the piece's middle,
    /// where the chart's section knows them.
    middle: Option<ChartPoint>,
}

fn unavailable<T>(rows: bool, detail: &str) -> Result<Option<T>, Refusal> {
    if rows {
        Err(Refusal::new("intersect.atlas-section-row", detail))
    } else {
        Ok(None)
    }
}

fn same_at(a: &[Real; 2], b: &[Real; 2], dec: &mut Decider) -> Result<bool, Refusal> {
    for axis in 0..2 {
        if exact_sign(&(&a[axis] - &b[axis]), dec)? != Sign::Zero {
            return Ok(false);
        }
    }
    Ok(true)
}

fn endpoint(
    atlas: &RationalAtlas,
    chart: &AtlasChart,
    mut at: [Real; 2],
    ends: &mut Vec<End>,
    dec: &mut Decider,
) -> Result<usize, Refusal> {
    let mut physical = false;
    for (side, axis, end) in [
        (SplineBoundary::UMin, 0, 0),
        (SplineBoundary::UMax, 0, 1),
        (SplineBoundary::VMin, 1, 0),
        (SplineBoundary::VMax, 1, 1),
    ] {
        if chart.neighbor(side).is_none()
            && exact_sign(
                &(&at[axis] - &Real::from_rational(chart.patch().domain()[axis][end].clone())),
                dec,
            )? == Sign::Zero
        {
            physical = true;
        }
    }
    for (axis, value) in at.iter_mut().enumerate() {
        if atlas.has_periodic_join(axis)
            && exact_sign(
                &(&*value - &Real::from_rational(atlas.source().domain()[axis][1].clone())),
                dec,
            )? == Sign::Zero
        {
            *value = Real::from_rational(atlas.source().domain()[axis][0].clone());
        }
    }
    for (index, previous) in ends.iter_mut().enumerate() {
        if same_at(&previous.at, &at, dec)? {
            previous.physical |= physical;
            return Ok(index);
        }
    }
    ends.push(End { at, physical });
    Ok(ends.len() - 1)
}

// A duplicate seam row needs full homogeneous identity, not shared endpoints.
fn same_piece(
    a: &BSplineCurve,
    b: &BSplineCurve,
    forward: bool,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut a_spans = a.spans();
    let mut b_spans = b.spans();
    let Some((a_span, _)) = a_spans.next() else {
        return Ok(false);
    };
    let Some((b_span, _)) = b_spans.next() else {
        return Ok(false);
    };
    if a_spans.next().is_some() || b_spans.next().is_some() {
        return Ok(false);
    }
    let a_poly = a.span_polynomials(a_span, dec)?;
    let b_poly = b.span_polynomials(b_span, dec)?;
    let [a_lo, a_hi] = a.domain();
    let [b_lo, b_hi] = b.domain();
    let scale = (b_hi - b_lo) / (a_hi - a_lo);
    let scale = if forward { scale } else { -scale };
    let origin = if forward { b_lo } else { b_hi };
    let parameter = RealPoly::var(1, 0).scale(&Real::from_rational(scale.clone()))
        + RealPoly::constant(1, Real::from_rational(origin - &(a_lo * &scale)));
    let b_poly = b_poly.map(|poly| poly.substitute(0, &parameter));
    for axis in 0..3 {
        if !(&a_poly[axis] * &b_poly[3] - &b_poly[axis] * &a_poly[3]).is_zero(dec)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Section curves joined from chart pieces, each with whether it crosses the
/// surface and a tag of its first piece.
type Joined<T> = Vec<(BSplineCurve, bool, T)>;

/// Maximal chains of `pieces` joined at shared ends. Each curve comes with the
/// index of its first piece, which spans the curve's parameters 0 to 1.
fn components(
    pieces: &[Piece],
    ends: &[End],
    join_rows: bool,
    dec: &mut Decider,
) -> Result<Option<Joined<usize>>, Refusal> {
    let mut incident = vec![Vec::new(); ends.len()];
    for (index, piece) in pieces.iter().enumerate() {
        for (side, &end) in piece.ends.iter().enumerate() {
            incident[end].push((index, side));
        }
    }
    for (end, incident) in ends.iter().zip(&incident) {
        if incident.len() > 2 {
            return unavailable(
                join_rows,
                "a boundary-row junction has more than two finite germs",
            );
        }
        if incident.len() == 1 && !end.physical {
            return unavailable(
                join_rows,
                "a boundary-row component ends before a physical border",
            );
        }
    }
    let mut used = vec![false; pieces.len()];
    let mut result = Vec::new();
    while let Some(first) = used.iter().position(|used| !used) {
        let mut start = pieces[first].ends[0];
        let mut previous = first;
        let mut probe = pieces[first].ends[1];
        if incident[start].len() == 2 {
            let mut visited = vec![false; pieces.len()];
            visited[first] = true;
            loop {
                let Some(&(next, side)) = incident[probe]
                    .iter()
                    .find(|&&(index, _)| index != previous)
                else {
                    start = probe;
                    break;
                };
                if visited[next] {
                    break;
                }
                visited[next] = true;
                previous = next;
                probe = pieces[next].ends[1 - side];
            }
        }
        let crossing = pieces[first].crossing;
        let mut chain = Vec::new();
        let mut leading = None;
        let mut at = start;
        while let Some(&(index, side)) = incident[at].iter().find(|&&(index, _)| !used[index]) {
            leading.get_or_insert(index);
            let piece = &pieces[index];
            if piece.crossing != crossing {
                return unavailable(
                    join_rows,
                    "joined boundary-row germs disagree on crossing parity",
                );
            }
            used[index] = true;
            chain.push((piece.curve.clone(), side == 0));
            at = piece.ends[1 - side];
        }
        // Multiple one-sided higher-order germs need a two-sided contact proof.
        if chain.len() > 1 && !crossing {
            return unavailable(
                join_rows,
                "joined higher-order row germs need a two-sided contact check",
            );
        }
        let curve = if chain.len() == 1 && chain[0].1 {
            chain.pop().expect("one complete piece").0
        } else {
            BSplineCurve::joined(&chain, dec)?
        };
        if at != start {
            let [lo, hi] = curve.domain();
            let first = curve.point_at(&Real::from_rational(lo.clone()), dec)?;
            let last = curve.point_at(&Real::from_rational(hi.clone()), dec)?;
            if exact_sign(&first.minus(&last).norm_squared(), dec)? == Sign::Zero {
                return unavailable(
                    join_rows,
                    "geometric closure has no owned periodic row identification",
                );
            }
        }
        result.push((curve, crossing, leading.expect("a nonempty chain")));
    }
    Ok(Some(result))
}

pub(super) fn section(
    atlas: &RationalAtlas,
    surface: &SectionSurface,
    join_rows: bool,
    dec: &mut Decider,
) -> Result<Option<Joined<Option<ChartPoint>>>, Refusal> {
    let mut pieces: Vec<Piece> = Vec::new();
    let mut ends = Vec::new();
    for (chart_index, chart) in atlas.charts().iter().enumerate() {
        let Some(section) = axis_section(chart.patch(), surface, join_rows, dec)? else {
            return unavailable(
                join_rows,
                "a chart boundary row needs complete remainder coverage",
            );
        };
        if !section.points().is_empty() || !section.branches().is_empty() {
            return unavailable(
                join_rows,
                "a chart boundary row has additional non-rational components",
            );
        }
        let curves: Vec<_> = section.curves().collect();
        if !join_rows && !curves.is_empty() && !pieces.is_empty() {
            return Ok(None);
        }
        for (index, (curve, crossing)) in curves.into_iter().enumerate() {
            // A parameter row knows its own ends; only other curves need a
            // point inverse.
            let known = section.curve_ends().get(index).and_then(Option::as_ref);
            let mut nodes = [0; 2];
            let mut parameters = std::array::from_fn(|_| std::array::from_fn(|_| Real::zero()));
            for (side, bound) in curve.domain().into_iter().enumerate() {
                let at = if let Some(known) = known {
                    known[side].clone()
                } else {
                    let point = curve.point_at(&Real::from_rational(bound.clone()), dec)?;
                    let Some(at) = chart.patch().parameters_at(&point, dec)? else {
                        return unavailable(
                            join_rows,
                            "a boundary-row endpoint has no proved source parameter owner",
                        );
                    };
                    at
                };
                parameters[side] = at.clone();
                nodes[side] = endpoint(atlas, chart, at, &mut ends, dec)?;
                if !join_rows && !ends[nodes[side]].physical {
                    return Ok(None);
                }
            }
            let inward = if join_rows {
                section.boundary_inward_sign(&parameters, dec)?
            } else {
                None
            };
            let mut duplicate = false;
            for old in &mut pieces {
                let forward = old.ends == nodes;
                let reverse = old.ends == [nodes[1], nodes[0]];
                if (forward || reverse) && same_piece(&old.curve, curve, forward, dec)? {
                    if join_rows {
                        let (Some(first), Some(second)) = (old.inward, inward) else {
                            return unavailable(
                                join_rows,
                                "duplicate seam rows need complete inward-side signs",
                            );
                        };
                        if old.germs != 1 {
                            return unavailable(
                                join_rows,
                                "a seam row has more than two inward germs",
                            );
                        }
                        old.crossing = first != second;
                        old.germs += 1;
                    } else if old.crossing != crossing {
                        return unavailable(
                            join_rows,
                            "duplicate boundary-row copies disagree on crossing parity",
                        );
                    }
                    duplicate = true;
                    break;
                }
            }
            if !duplicate {
                let middle = section.curve_middles().get(index).cloned().flatten();
                pieces.push(Piece {
                    curve: curve.clone(),
                    ends: nodes,
                    crossing,
                    inward,
                    germs: 1,
                    middle: middle.map(|at| (chart_index, at)),
                });
            }
        }
    }
    // A curve's first piece spans its parameters 0 to 1, so that piece's
    // middle is the curve's point at 1/2.
    Ok(components(&pieces, &ends, join_rows, dec)?.map(|curves| {
        curves
            .into_iter()
            .map(|(curve, crossing, leading)| (curve, crossing, pieces[leading].middle.clone()))
            .collect()
    }))
}

/// The section of an atlas with algebraic coefficients by a plane whose cut
/// equation on every chart is a product with one factor free of roots there,
/// as for a loft between parallel stations cut by a parallel plane. Each
/// chart holds whole rows at the other factor's roots, so the section is
/// those rows joined across chart seams, with no root-defined branch points.
/// `None` when a chart's equation has another form or a row meets a chart
/// border; the cell search then keeps the case.
pub(super) fn product_section(
    atlas: &RationalAtlas,
    surface: &SectionSurface,
    apart: &[bool],
    dec: &mut Decider,
) -> Result<Option<Joined<ChartPoint>>, Refusal> {
    let mut pieces: Vec<Piece> = Vec::new();
    let mut ends = Vec::new();
    for (index, chart) in atlas.charts().iter().enumerate() {
        // A chart proved clear of the plane holds no row of the section.
        if apart[index] {
            continue;
        }
        let Some(rows) = interior_product_rows(chart.patch(), surface, dec)? else {
            return Ok(None);
        };
        for (curve, crossing, parameters) in rows {
            let middle: [Real; 2] = std::array::from_fn(|axis| {
                (&parameters[0][axis] + &parameters[1][axis]) / Real::from_i64(2)
            });
            let [first, last] = parameters;
            let nodes = [
                endpoint(atlas, chart, first, &mut ends, dec)?,
                endpoint(atlas, chart, last, &mut ends, dec)?,
            ];
            pieces.push(Piece {
                curve,
                ends: nodes,
                crossing,
                inward: None,
                germs: 1,
                middle: Some((index, middle)),
            });
        }
    }
    let Some(curves) = components(&pieces, &ends, false, dec)? else {
        return Ok(None);
    };
    let mut result = Vec::with_capacity(curves.len());
    for (curve, crossing, leading) in curves {
        let middle = pieces[leading]
            .middle
            .clone()
            .expect("a product row knows its middle");
        result.push((normal_form(curve, dec)?, crossing, middle));
    }
    Ok(Some(result))
}

/// The same curve with homogeneous controls in one quadratic tower rewritten
/// as normal forms, so points and cut equations built from it stay small.
/// A curve whose controls leave every such tower is returned unchanged.
fn normal_form(curve: BSplineCurve, dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    let homogeneous: Vec<[Real; 4]> = curve
        .controls()
        .zip(curve.weights())
        .map(|(point, weight)| {
            [
                &point.x * weight,
                &point.y * weight,
                &point.z * weight,
                weight.clone(),
            ]
        })
        .collect();
    if homogeneous
        .iter()
        .flatten()
        .all(|value| value.rational_ref().is_some())
    {
        return Ok(curve);
    }
    let flat: Vec<Real> = homogeneous.iter().flatten().cloned().collect();
    let Some(forms) = dec.quadratic_normal_forms(&flat)? else {
        return Ok(curve);
    };
    let controls = forms
        .chunks(4)
        .map(|c| [c[0].clone(), c[1].clone(), c[2].clone(), c[3].clone()])
        .collect();
    Ok(
        BSplineCurve::from_homogeneous(curve.degree(), curve.knots().to_vec(), controls, dec)?
            .with_rows(curve.rows().to_vec()),
    )
}
