//! Odd winding on the admitted face copies, never on a sampled 3D polyline.
use super::*;
use catallax_numbers::{Outcome, Real, Sign, StrictSign, ZeroProof};
use catallax_shapes::BSplineCurve;
use catallax_topology::numerical::NumericalTrim;

fn unresolved() -> Refusal {
    refuse(
        "boolean.tolerant-trim-incidence",
        "a section witness cannot be separated from a physical trim or its endpoint join",
    )
}

pub(super) fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::ProvenCoincident(zero) if zero.proof != ZeroProof::SeparationBound => {
            Ok(Sign::Zero)
        }
        Outcome::ProvenCoincident(_) => Err(unresolved()),
        Outcome::NotExact(reason) => Err(reason.into()),
        Outcome::Refused(error) => Err(error),
    }
}

// A ray to +u, counting an endpoint only on its positive-v side. This is
// invariant under reversal and works at local extrema without perturbation.
fn straight(
    [a, b]: &[[Rational; 2]; 2],
    point: &[Real; 2],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let relative = |at: &[Rational; 2]| -> [Real; 2] {
        std::array::from_fn(|i| &Real::from_rational(at[i].clone()) - &point[i])
    };
    let [x, y] = relative(a);
    let [u, v] = relative(b);
    let low = sign(&y, dec)?;
    let high = sign(&v, dec)?;
    if low == Sign::Zero && high == Sign::Zero {
        if sign(&(&x * &u), dec)? != Sign::Positive {
            return Err(unresolved());
        }
        return Ok(false);
    }
    let above = high == Sign::Positive;
    if (low == Sign::Positive) == above && low != Sign::Zero && high != Sign::Zero {
        return Ok(false);
    }
    let side = sign(&(&(&x * &v) - &(&u * &y)), dec)?;
    if side == Sign::Zero {
        return Err(unresolved());
    }
    Ok((low == Sign::Positive) != above && (side == Sign::Positive) == above)
}

// On a positive-weight Bézier arc strictly to the right, parity depends
// only on the endpoint signs. Left, above or below contributes nothing.
// Subdivide only when no separating half-plane has been established.
fn arc(
    curve: &BSplineCurve,
    span: usize,
    range: [&Rational; 2],
    point: &[Real; 2],
    depth: u8,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    dec.charge_work(1)?;
    let net = curve.span_bezier_controls_on(span, range, dec)?;
    let mut right = true;
    let mut left = true;
    let mut above = true;
    let mut below = true;
    let mut ends = [false; 2];
    for (i, pole) in net.iter().enumerate() {
        let x = sign(&(&pole[0] - &(&point[0] * &pole[3])), dec)?;
        let y = sign(&(&pole[1] - &(&point[1] * &pole[3])), dec)?;
        right &= x == Sign::Positive;
        left &= x == Sign::Negative;
        above &= y == Sign::Positive;
        below &= y == Sign::Negative;
        if i == 0 || i + 1 == net.len() {
            ends[usize::from(i != 0)] = y == Sign::Positive;
        }
    }
    if above || below || left {
        return Ok(false);
    }
    if right {
        return Ok(ends[0] != ends[1]);
    }
    if depth == 0 {
        return Err(unresolved());
    }
    let mid = (range[0] + range[1]).mul_pow2(-1);
    Ok(arc(curve, span, [range[0], &mid], point, depth - 1, dec)?
        ^ arc(curve, span, [&mid, range[1]], point, depth - 1, dec)?)
}

fn native(
    trim: &NumericalTrim,
    parameters: &[Rational; 2],
    curve: &BSplineCurve,
    point: &[Real; 2],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let [a, b] = parameters;
    let range = [a.min(b), a.max(b)];
    let mut parity = false;
    for (span, [lo, hi]) in curve.spans() {
        let piece = [lo.max(range[0]), hi.min(range[1])];
        if piece[0] >= piece[1] {
            continue;
        }
        // A native endpoint may differ from the declared junction. Do not
        // close a gap across the ray or move a vertex by an epsilon.
        if piece[0] == range[0] || piece[1] == range[1] {
            let net = curve.span_bezier_controls_on(span, piece, dec)?;
            for (end, pole) in [0, net.len() - 1].into_iter().enumerate() {
                if piece[end] != range[end] {
                    continue;
                }
                let reversed = (a > b) != (trim.sense == Sense::Reversed);
                let junction = &trim.uv[end ^ usize::from(reversed)];
                let actual = sign(&(&net[pole][1] - &(&point[1] * &net[pole][3])), dec)?;
                if actual == Sign::Zero
                    || actual
                        != sign(
                            &(&Real::from_rational(junction[1].clone()) - &point[1]),
                            dec,
                        )?
                {
                    return Err(unresolved());
                }
            }
        }
        parity ^= arc(curve, span, piece, point, 32, dec)?;
    }
    Ok(parity)
}

pub(super) struct Clip<'a> {
    edges: &'a [catallax_topology::numerical::NumericalEdge],
    face: &'a NumericalFace,
    copies: BTreeMap<(usize, usize), &'a BSplineCurve>,
}

impl<'a> Clip<'a> {
    pub(super) fn new(body: &'a NumericalBody, face: &'a NumericalFace) -> Self {
        let copies = body
            .native_trims()
            .iter()
            .filter(|binding| binding.face == face.key)
            .map(|binding| ((binding.boundary, binding.use_index), &binding.curve))
            .collect();
        Self {
            edges: &body.definition().edges,
            face,
            copies,
        }
    }

    pub(super) fn contains(&self, point: &[Real; 2], dec: &mut Decider) -> Result<bool, Refusal> {
        let mut inside = false;
        for (boundary, row) in self.face.loops.iter().enumerate() {
            for (slot, trim) in row.iter().enumerate() {
                dec.charge_work(1)?;
                let next = &row[(slot + 1) % row.len()];
                if trim.uv[1] != next.uv[0] {
                    return Err(unresolved());
                }
                inside ^= match self.copies.get(&(boundary, slot)) {
                    Some(curve) => {
                        native(trim, &self.edges[trim.edge].parameters, curve, point, dec)?
                    }
                    None => straight(&trim.uv, point, dec)?,
                };
            }
        }
        Ok(inside)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_native_arc_can_cross_the_ray_between_its_endpoints() {
        let mut dec = Decider::default();
        // x=8t(1-t), y=2t-1; replacing the arc by its chord loses the crossing.
        let curve = BSplineCurve::new(
            2,
            [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
            [(0, -1), (4, 0), (0, 1)]
                .map(|(x, y)| Point3::new(Real::from_i64(x), Real::from_i64(y), Real::zero()))
                .to_vec(),
            vec![Real::one(); 3],
            &mut dec,
        )
        .unwrap();
        let mut hit = |x| {
            arc(
                &curve,
                2,
                curve.domain(),
                &[Real::from_i64(x), Real::zero()],
                32,
                &mut dec,
            )
        };
        assert!(hit(1).unwrap());
        assert!(!hit(3).unwrap());
        assert_eq!(hit(2).unwrap_err().code, "boolean.tolerant-trim-incidence");
    }
}
