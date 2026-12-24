//! Complete parameter-image hulls for native analytic and retained spline charts.

use super::*;

const LOOSE: &str = "numerical.loose-cylinder-hull";

pub(super) fn check(
    face_index: usize,
    face: &NumericalFace,
    edges: &[NumericalEdge],
    index: &Index<'_>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if matches!(face.surface, Surface::Cylinder(_)) {
        // A control outside the cell is not necessarily on the curve.
        // Narrow ambiguous hulls; absent a witness, let the ordinary sampled
        // loop check decide, just as it does for authored cylinder pcurves.
        for pieces in [1, 4, 16] {
            match catallax_numbers::refund_on_refusal(|| {
                check_hulls(face_index, face, edges, index, pieces, dec)
            }) {
                Err(error) if error.code == LOOSE => continue,
                result => return result,
            }
        }
        return Ok(());
    }
    check_hulls(face_index, face, edges, index, 1, dec)
}

fn check_hulls(
    face_index: usize,
    face: &NumericalFace,
    edges: &[NumericalEdge],
    index: &Index<'_>,
    pieces: i64,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let first = face
        .loops
        .iter()
        .flatten()
        .next()
        .ok_or_else(|| bad("trim", "a native analytic chart needs a finite boundary"))?;
    let mut bounds: [[Rational; 2]; 2] =
        std::array::from_fn(|axis| [first.uv[0][axis].clone(), first.uv[0][axis].clone()]);
    for point in face.loops.iter().flatten().flat_map(|trim| &trim.uv) {
        for axis in 0..2 {
            if point[axis] < bounds[axis][0] {
                bounds[axis][0] = point[axis].clone();
            }
            if point[axis] > bounds[axis][1] {
                bounds[axis][1] = point[axis].clone();
            }
        }
    }
    let angular_code = match face.surface {
        Surface::Cone(_) => Some("numerical.native-cone-domain-unverified"),
        Surface::Cylinder(_) => Some("numerical.native-cylinder-domain-unverified"),
        _ => None,
    };
    let period = angular_code.map(|_| Ball::pi(BITS).lo().mul_pow2(1));
    let cell = if period
        .as_ref()
        .is_some_and(|turn| &bounds[0][1] - &bounds[0][0] >= *turn)
    {
        analytic::periodic_cell(face, edges, dec)?
    } else {
        None
    };
    let cylinder = matches!(face.surface, Surface::Cylinder(_));
    let mut witnesses = bounds[0].clone();
    let mut loose = false;
    for (row, boundary) in face.loops.iter().enumerate() {
        for (use_index, trim) in boundary.iter().enumerate() {
            if cylinder && index.tag(face_index, row, use_index) != Some(&CopyTag::FittedCylinder) {
                continue;
            }
            let Some(curve) = index.get(face_index, row, use_index) else {
                continue;
            };
            let edge = edges
                .get(trim.edge)
                .ok_or_else(|| bad("trim", "native chart boundary names an unknown edge"))?;
            let [from, to] = if edge.parameters[0] < edge.parameters[1] {
                edge.parameters.each_ref()
            } else {
                [&edge.parameters[1], &edge.parameters[0]]
            };
            let mut covered = false;
            for (span, domain) in curve.spans() {
                let lo = domain[0].clone().max(from.clone());
                let hi = domain[1].clone().min(to.clone());
                if lo >= hi {
                    continue;
                }
                covered = true;
                let mut start = lo.clone();
                for piece in 1..=pieces {
                    let end = if piece == pieces {
                        hi.clone()
                    } else {
                        &lo + &((&hi - &lo)
                            * Rational::from_ratio(piece, pieces).expect("positive divisor"))
                    };
                    let controls = curve.span_bezier_controls_on(span, [&start, &end], dec)?;
                    let last = controls.len() - 1;
                    for (slot, control) in controls.into_iter().enumerate() {
                        let endpoint = slot == 0 || slot == last;
                        dec.charge_work(1)?;
                        let weight = dec.enclose_at(&control[3], BITS)?;
                        if weight.lo().sign() != Sign::Positive {
                            return Err(Refusal::new(
                                "numerical.native-domain-weight-unverified",
                                "the native parameter hull needs separated positive rational weights",
                            ));
                        }
                        if let Some(cell) = &cell {
                            let inside = cell.control_in_cell(&control, dec)?;
                            if inside != Some(true) {
                                if !cylinder || (endpoint && inside == Some(false)) {
                                    return Err(Refusal::new(
                                        angular_code.expect("paired angular cell"),
                                        format!(
                                            "face {} edge {}: native trim outside its paired fundamental cell",
                                            face.key, edge.key
                                        ),
                                    ));
                                }
                                loose = true;
                            }
                        }
                        for axis in 0..2 {
                            let value = dec
                            .enclose_at(&control[axis], BITS)?
                            .checked_div(&weight)
                            .ok_or_else(|| {
                                Refusal::new(
                                    "numerical.native-domain-weight-unverified",
                                    "the native parameter hull divisor is not separated from zero",
                                )
                            })?;
                            let (lo, hi) = (value.lo(), value.hi());
                            if cylinder && axis == 0 && endpoint {
                                if hi < witnesses[0] {
                                    witnesses[0] = hi.clone();
                                }
                                if lo > witnesses[1] {
                                    witnesses[1] = lo.clone();
                                }
                            }
                            if lo < bounds[axis][0] {
                                bounds[axis][0] = lo;
                            }
                            if hi > bounds[axis][1] {
                                bounds[axis][1] = hi;
                            }
                        }
                    }
                    start = end;
                }
            }
            if !covered {
                return Err(bad(
                    "trim",
                    "native trim has no nonempty retained span to bound",
                ));
            }
        }
    }
    if let Some(turn) = period {
        // A ruling may end at the apex; no part of a curve goes below it.
        if matches!(face.surface, Surface::Cone(_)) && bounds[1][0].sign() == Sign::Negative {
            return Err(Refusal::new(
                "numerical.native-cone-domain-unverified",
                "the complete native-curve hull must stay strictly above the cone apex",
            ));
        }
        let width = &bounds[0][1] - &bounds[0][0];
        if width >= turn && cell.is_none() {
            if cylinder && &witnesses[1] - &witnesses[0] < Ball::pi(BITS).hi().mul_pow2(1) {
                return Err(Refusal::new(
                    LOOSE,
                    "the cylinder hull does not separate one turn",
                ));
            }
            return Err(Refusal::new(
                angular_code.expect("periodic domain"),
                "the complete native-curve hull needs a regular angular chart or one paired fundamental cell",
            ));
        }
        if loose {
            return Err(Refusal::new(
                LOOSE,
                "the cylinder hull straddles the paired cell",
            ));
        }
        return Ok(());
    }
    if let Surface::BSpline(source) = &face.surface {
        let domain = source.carrier().domain();
        if (0..2)
            .any(|axis| bounds[axis][0] < *domain[axis][0] || bounds[axis][1] > *domain[axis][1])
        {
            return Err(Refusal::new(
                "numerical.native-spline-domain-unverified",
                "the complete native-curve hull leaves its retained spline carrier domain",
            ));
        }
        Ok(())
    } else {
        analytic::check_native_domain(&face.surface, &bounds)
    }
}
