//! Gap and field bounds from a common affine projection of polynomial graphs.

use super::*;

fn quotient(a: &Rational, b: &Rational, dec: &mut Decider) -> Result<Rational, Refusal> {
    dec.reserve_exact_arithmetic(a, b, true)?;
    Ok(a / b)
}

fn scale(p: &MPoly, coefficient: Rational, dec: &mut Decider) -> Result<MPoly, Refusal> {
    product(p, &MPoly::constant(2, coefficient), dec)
}

fn sum(a: &MPoly, b: &MPoly, dec: &mut Decider) -> Result<MPoly, Refusal> {
    difference(a, &scale(b, -Rational::one(), dec)?, dec)
}

fn constant(p: &MPoly, dec: &mut Decider) -> Result<Option<Rational>, Refusal> {
    dec.charge_work(1)?;
    if p.total_degree() != Some(0) {
        return Ok(None);
    }
    Ok(Some(p.terms()[0].1.clone()))
}

fn affine(p: &MPoly, dec: &mut Decider) -> Result<Option<[Rational; 3]>, Refusal> {
    dec.charge_work(1)?;
    if p.total_degree().is_some_and(|d| d > 1) {
        return Ok(None);
    }
    let mut coefficients = std::array::from_fn(|_| Rational::zero());
    for (m, c) in p.terms() {
        dec.charge_work(1)?;
        let index = m
            .exponents()
            .iter()
            .position(|e| *e == 1)
            .map_or(0, |i| i + 1);
        coefficients[index] = c;
    }
    Ok(Some(coefficients))
}

fn unturned(
    h: &[MPoly; 4],
    rotation: &[[Rational; 3]; 3],
    dec: &mut Decider,
) -> Result<[MPoly; 3], Refusal> {
    let mut coordinates = Vec::new();
    for axis in 0..3 {
        let mut value = MPoly::zero(2);
        for row in 0..3 {
            dec.charge_work(1)?;
            value = sum(
                &value,
                &scale(&h[row], rotation[row][axis].clone(), dec)?,
                dec,
            )?;
        }
        coordinates.push(value);
    }
    // The integer quaternion rotation has R^T R = c I with c > 0.
    // This common scale cancels when recovering the second parameters.
    Ok(coordinates.try_into().expect("three projected coordinates"))
}

fn compose(p: &MPoly, map: &[MPoly; 2], dec: &mut Decider) -> Result<MPoly, Refusal> {
    let mut result = MPoly::zero(2);
    for (m, c) in p.terms() {
        dec.charge_work(1)?;
        let mut term = MPoly::constant(2, c);
        for (axis, &power) in m.exponents().iter().enumerate() {
            for _ in 0..power {
                dec.charge_work(1)?;
                term = product(&term, &map[axis], dec)?;
            }
        }
        result = sum(&result, &term, dec)?;
    }
    Ok(result)
}

fn normalize(p: &MPoly, dec: &mut Decider) -> Result<MPoly, Refusal> {
    let mut maximum = Rational::zero();
    for (_, coefficient) in p.terms() {
        dec.charge_work(1)?;
        let value = coefficient.abs();
        if net::less(&maximum, &value, dec)? {
            maximum = value;
        }
    }
    if maximum.is_zero() {
        return Ok(p.clone());
    }
    scale(p, quotient(&Rational::one(), &maximum, dec)?, dec)
}

fn fields(
    first: &SpanPolynomials,
    second: &SpanPolynomials,
    rotation: &[[Rational; 3]; 3],
    dec: &mut Decider,
) -> Result<Option<[MPoly; 2]>, Refusal> {
    for source in [first, second] {
        for p in &source.homogeneous[..3] {
            dec.charge_work(1)?;
            if p.total_degree().is_some_and(|d| d > 6) {
                return Ok(None);
            }
        }
        if source.homogeneous[..3]
            .iter()
            .all(|p| p.total_degree().is_none_or(|d| d <= 1))
        {
            return Ok(None);
        }
    }
    let Some(wa) = constant(&first.homogeneous[3], dec)? else {
        return Ok(None);
    };
    let Some(wb) = constant(&second.homogeneous[3], dec)? else {
        return Ok(None);
    };
    if wa.sign() != Sign::Positive || wb.sign() != Sign::Positive {
        return Ok(None);
    }
    let a = unturned(&first.homogeneous, rotation, dec)?;
    let b = unturned(&second.homogeneous, rotation, dec)?;
    for [x, y] in [[0, 1], [0, 2], [1, 2]] {
        if affine(&a[x], dec)?.is_none() || affine(&a[y], dec)?.is_none() {
            continue;
        }
        let (Some(bx), Some(by)) = (affine(&b[x], dec)?, affine(&b[y], dec)?) else {
            continue;
        };
        let determinant = net::sub(
            &net::mul(&bx[1], &by[2], dec)?,
            &net::mul(&bx[2], &by[1], dec)?,
            dec,
        )?;
        if determinant.is_zero() {
            continue;
        }
        let weight = quotient(&wb, &wa, dec)?;
        let rhsx = difference(
            &scale(&a[x], weight.clone(), dec)?,
            &MPoly::constant(2, bx[0].clone()),
            dec,
        )?;
        let rhsy = difference(
            &scale(&a[y], weight, dec)?,
            &MPoly::constant(2, by[0].clone()),
            dec,
        )?;
        let inverse = quotient(&Rational::one(), &determinant, dec)?;
        let map = [
            scale(
                &difference(
                    &scale(&rhsx, by[2].clone(), dec)?,
                    &scale(&rhsy, bx[2].clone(), dec)?,
                    dec,
                )?,
                inverse.clone(),
                dec,
            )?,
            scale(
                &difference(
                    &scale(&rhsy, bx[1].clone(), dec)?,
                    &scale(&rhsx, by[1].clone(), dec)?,
                    dec,
                )?,
                inverse,
                dec,
            )?,
        ];
        let normal = [
            compose(&second.normal[0], &map, dec)?,
            compose(&second.normal[1], &map, dec)?,
            compose(&second.normal[2], &map, dec)?,
        ];
        let mut result = Vec::new();
        for tangent in &first.tangents {
            let mut field = MPoly::zero(2);
            for (t, n) in tangent.iter().zip(&normal) {
                dec.charge_work(1)?;
                field = sum(&field, &product(t, n, dec)?, dec)?;
            }
            // A positive constant scale preserves the directional certificate.
            result.push(normalize(&field, dec)?);
        }
        return Ok(Some(
            result.try_into().expect("two native field components"),
        ));
    }
    Ok(None)
}

pub(super) fn prepare(
    ctx: &Context,
    spans: [usize; 2],
    dec: &mut Decider,
) -> Result<Option<[MPoly; 2]>, Refusal> {
    if ctx.lengths() != 0 {
        return Ok(None);
    }
    let first = &ctx.sides[0].spans[spans[0]];
    let second = &ctx.sides[1].spans[spans[1]];
    if first.homogeneous[3].total_degree() != Some(0)
        || second.homogeneous[3].total_degree() != Some(0)
    {
        return Ok(None);
    }
    fields(first, second, &ctx.rotation, dec)
}

/// A whole-pair exclusion when each cover uses one polynomial map, even
/// when admission split that map into several charts. An inconclusive
/// attempt leaves the cell search its original allowance.
pub(super) fn separated(sides: &[Side; 2], dec: &mut Decider) -> bool {
    if !catallax_numbers::operation_budget_active() {
        return false;
    }
    let [a, b] = sides.each_ref().map(|side| &side.spans[0]);
    if [a, b].iter().any(|span| {
        span.offset.is_some()
            || span.homogeneous[3].total_degree() != Some(0)
            || span.homogeneous[..3]
                .iter()
                .any(|p| p.total_degree().is_some_and(|degree| degree > 6))
    }) {
        return false;
    }
    if [a, b].iter().any(|span| {
        span.homogeneous[..3]
            .iter()
            .all(|p| p.total_degree().is_none_or(|degree| degree < 2))
    }) {
        return false;
    }
    catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(200_000);
        if one_map(&sides[0].spans, dec)?
            && one_map(&sides[1].spans, dec)?
            && strictly_separated(sides, dec)?
        {
            Ok(())
        } else {
            Err(Refusal::new(
                "intersect.spline-pair-gap-unproven",
                "a strict graph gap was not proved",
            ))
        }
    })
    .is_ok()
}

/// Work cap of one isolated-touch attempt.
const TOUCH_WORK: u64 = 2_000_000;

/// Whether the whole pair meets only at `parameters`, where the cell search
/// found an exact contact with parallel normals. It needs what
/// [`separated`] needs: each cover one polynomial map, a difference that
/// keeps one direction, and a common invertible affine projection of the
/// other two coordinates, so that every meeting has equal parameters. The
/// height difference `h` then has a double zero at the contact. The proof
/// shows that `h` keeps one strict sign everywhere else on the closed
/// parameter rectangle. Round the contact it expands `h = Q + R` exactly:
/// `Q` is a definite quadratic form, `Q >= m |q|^2` with
/// `m = det Q / trace Q`, and a term of total degree `d >= 3` is at most
/// `|c| r^(d - 2) |q|^2` on a box of half-width `r`. A box with
/// `sum |c| r^(d - 2) <= m / 2` holds no other zero. Bernstein signs cover
/// the rest of the rectangle. The search calls this only where it would
/// refuse, and an unproved attempt returns its charges.
pub(super) fn isolated_touch(
    sides: &[Side; 2],
    parameters: &[Rational; 4],
    dec: &mut Decider,
) -> bool {
    if !catallax_numbers::operation_budget_active()
        || parameters[0] != parameters[2]
        || parameters[1] != parameters[3]
    {
        return false;
    }
    let [a, b] = sides.each_ref().map(|side| &side.spans[0]);
    if [a, b].iter().any(|span| {
        span.offset.is_some()
            || span.homogeneous[3].total_degree() != Some(0)
            || span.homogeneous[..3]
                .iter()
                .any(|p| p.total_degree().is_some_and(|degree| degree > 6))
    }) {
        return false;
    }
    let point = [parameters[0].clone(), parameters[1].clone()];
    catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(TOUCH_WORK);
        if one_map(&sides[0].spans, dec)?
            && one_map(&sides[1].spans, dec)?
            && touch_proved(sides, &point, dec)?
        {
            Ok(())
        } else {
            Err(Refusal::new(
                "intersect.spline-pair-touch-unproven",
                "an isolated touch was not proved",
            ))
        }
    })
    .is_ok()
}

fn touch_proved(
    sides: &[Side; 2],
    point: &[Rational; 2],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let Some((height, rect)) = projected_height(sides, dec)? else {
        return Ok(false);
    };
    for axis in 0..2 {
        if net::less(&point[axis], &rect[axis][0], dec)?
            || net::less(&rect[axis][1], &point[axis], dec)?
        {
            return Ok(false);
        }
    }
    // h at the contact plus (s, t).
    let shift = [
        sum(
            &MPoly::var(2, 0),
            &MPoly::constant(2, point[0].clone()),
            dec,
        )?,
        sum(
            &MPoly::var(2, 1),
            &MPoly::constant(2, point[1].clone()),
            dec,
        )?,
    ];
    let local = compose(&height, &shift, dec)?;
    let mut quadratic = [Rational::zero(), Rational::zero(), Rational::zero()];
    let mut tail = Vec::new();
    for (monomial, coefficient) in local.terms() {
        dec.charge_work(1)?;
        let [i, j] = [monomial.exponents()[0], monomial.exponents()[1]];
        match i + j {
            0 | 1 => {
                if !coefficient.is_zero() {
                    return Ok(false);
                }
            }
            2 => quadratic[j as usize] = coefficient,
            degree => tail.push((degree, coefficient.abs())),
        }
    }
    // With the sign of s^2 taken out: A s^2 + B s t + C t^2.
    let sign = quadratic[0].sign();
    if sign == Sign::Zero {
        return Ok(false);
    }
    let [a, b, c] = quadratic.map(|q| if sign == Sign::Negative { -q } else { q });
    let four_det = net::sub(
        &net::mul(&Rational::from_i64(4), &net::mul(&a, &c, dec)?, dec)?,
        &net::mul(&b, &b, dec)?,
        dec,
    )?;
    if four_det.sign() != Sign::Positive {
        return Ok(false);
    }
    // The smaller eigenvalue of [[A, B/2], [B/2, C]] is at least
    // det / trace; take half of it for the tail.
    let trace = net::add(&a, &c, dec)?;
    let half_min = quotient(
        &four_det,
        &net::mul(&Rational::from_i64(8), &trace, dec)?,
        dec,
    )?;
    let mut radius = Rational::zero();
    for axis in 0..2 {
        for end in &rect[axis] {
            let distance = net::sub(end, &point[axis], dec)?.abs();
            if net::less(&radius, &distance, dec)? {
                radius = distance;
            }
        }
    }
    if radius.is_zero() {
        return Ok(true);
    }
    let mut bounded = false;
    for _ in 0..64 {
        let mut bound = Rational::zero();
        for (degree, coefficient) in &tail {
            let mut term = coefficient.clone();
            for _ in 2..*degree {
                term = net::mul(&term, &radius, dec)?;
            }
            bound = net::add(&bound, &term, dec)?;
        }
        if !net::less(&half_min, &bound, dec)? {
            bounded = true;
            break;
        }
        radius = radius.mul_pow2(-1);
    }
    if !bounded {
        return Ok(false);
    }
    // The rest of the rectangle, in at most four closed pieces that keep a
    // distance of at least the radius from the contact along one axis.
    let low = |axis: usize, dec: &mut Decider| net::sub(&point[axis], &radius, dec);
    let high = |axis: usize, dec: &mut Decider| net::add(&point[axis], &radius, dec);
    let (u_low, u_high) = (low(0, dec)?, high(0, dec)?);
    let (v_low, v_high) = (low(1, dec)?, high(1, dec)?);
    let column = [
        if net::less(&u_low, &rect[0][0], dec)? {
            rect[0][0].clone()
        } else {
            u_low.clone()
        },
        if net::less(&rect[0][1], &u_high, dec)? {
            rect[0][1].clone()
        } else {
            u_high.clone()
        },
    ];
    let mut pieces = Vec::new();
    if net::less(&rect[0][0], &u_low, dec)? {
        pieces.push([[rect[0][0].clone(), u_low], rect[1].clone()]);
    }
    if net::less(&u_high, &rect[0][1], dec)? {
        pieces.push([[u_high, rect[0][1].clone()], rect[1].clone()]);
    }
    if net::less(&rect[1][0], &v_low, dec)? {
        pieces.push([column.clone(), [rect[1][0].clone(), v_low]]);
    }
    if net::less(&v_high, &rect[1][1], dec)? {
        pieces.push([column, [v_high, rect[1][1].clone()]]);
    }
    let half = Rational::from_ratio(1, 2).unwrap();
    for piece in &pieces {
        let grid = net::Dense::local(&height, piece, dec)?.bernstein(dec)?;
        let axis = usize::from(grid.deg[1] > grid.deg[0]);
        if !strict_gap(&grid, sign, axis, 12, &half, dec)? {
            return Ok(false);
        }
    }
    Ok(true)
}

fn one_map(spans: &[SideSpan], dec: &mut Decider) -> Result<bool, Refusal> {
    let first = &spans[0].homogeneous;
    for span in &spans[1..] {
        dec.charge_traversal(1)?;
        if !std::ptr::eq(first, &span.homogeneous) {
            return Ok(false);
        }
    }
    Ok(true)
}

fn strictly_separated(sides: &[Side; 2], dec: &mut Decider) -> Result<bool, Refusal> {
    let Some((height, rect)) = projected_height(sides, dec)? else {
        return Ok(false);
    };
    let grid = net::Dense::local(&height, &rect, dec)?.bernstein(dec)?;
    let sign = grid.v[0].sign();
    let axis = usize::from(grid.deg[1] > grid.deg[0]);
    strict_gap(
        &grid,
        sign,
        axis,
        12,
        &Rational::from_ratio(1, 2).unwrap(),
        dec,
    )
}

/// The height difference of two polynomial graphs over a common invertible
/// affine projection, as a polynomial in the shared parameters, and the
/// closed rectangle that holds every meeting's parameters. `None` when the
/// spans are not such a pair.
/// A height difference in the shared parameters, and the rectangle that
/// holds every meeting's parameters.
type ProjectedHeight = (MPoly, [[Rational; 2]; 2]);

fn projected_height(
    sides: &[Side; 2],
    dec: &mut Decider,
) -> Result<Option<ProjectedHeight>, Refusal> {
    let [a, b] = sides.each_ref().map(|side| &side.spans[0].homogeneous);
    let wa = constant(&a[3], dec)?.expect("positive constant span weight");
    let wb = constant(&b[3], dec)?.expect("positive constant span weight");
    let scaled_difference =
        |a: &MPoly, wb: &Rational, b: &MPoly, wa: &Rational, dec: &mut Decider| {
            difference(
                &scale(a, wb.clone(), dec)?,
                &scale(b, wa.clone(), dec)?,
                dec,
            )
        };
    let delta = [
        scaled_difference(&a[0], &wb, &b[0], &wa, dec)?,
        scaled_difference(&a[1], &wb, &b[1], &wa, dec)?,
        scaled_difference(&a[2], &wb, &b[2], &wa, dec)?,
    ];
    let pivot = (0..3)
        .max_by_key(|&axis| delta[axis].total_degree())
        .expect("three axes");
    let Some((monomial, leading)) = delta[pivot].terms().pop() else {
        return Ok(None);
    };

    // If Delta = wa*wb*(A-B) is parallel to a fixed direction d, the
    // maps d_k*X_i - d_i*X_k project both spans to the same coordinates.
    // Use a coefficient vector of Delta as d; accept only an invertible
    // affine projection. Every meeting then has equal parameters.
    let project = |axis: usize, dec: &mut Decider| {
        let direction = delta[axis]
            .terms()
            .into_iter()
            .find_map(|(m, c)| (m == monomial).then_some(c))
            .unwrap_or_else(Rational::zero);
        if !scaled_difference(&delta[axis], &leading, &delta[pivot], &direction, dec)?.is_zero() {
            return Ok(None);
        }
        let projection = scaled_difference(&a[axis], &leading, &a[pivot], &direction, dec)?;
        affine(&projection, dec)
    };
    let Some(x) = project((pivot + 1) % 3, dec)? else {
        return Ok(None);
    };
    let Some(y) = project((pivot + 2) % 3, dec)? else {
        return Ok(None);
    };
    let determinant = net::sub(
        &net::mul(&x[1], &y[2], dec)?,
        &net::mul(&x[2], &y[1], dec)?,
        dec,
    )?;
    if determinant.is_zero() {
        return Ok(None);
    }

    // Equal parameters at a meeting lie in the cover's bounding rectangle.
    // Certify the whole closed rectangle, including all chart borders.
    let spans = &sides[1].spans;
    let mut rect = spans[0].root.rect.clone();
    for span in &spans[1..] {
        for (range, [lo, hi]) in rect.iter_mut().zip(&span.root.rect) {
            if net::less(lo, &range[0], dec)? {
                range[0] = lo.clone();
            }
            if net::less(&range[1], hi, dec)? {
                range[1] = hi.clone();
            }
        }
    }
    Ok(Some((delta[pivot].clone(), rect)))
}

fn strict_gap(
    grid: &net::Grid,
    sign: Sign,
    axis: usize,
    splits: u8,
    half: &Rational,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let [m, n] = grid.deg;
    dec.charge_work(grid.v.len() as u64)?;
    if sign == Sign::Zero
        || [0, n, m * (n + 1), grid.v.len() - 1]
            .iter()
            .any(|&i| grid.v[i].sign() != sign)
    {
        return Ok(false);
    }
    if grid.v.iter().all(|value| value.sign() == sign) {
        return Ok(true);
    }
    if splits == 0 {
        return Ok(false);
    }
    let [low, high] = grid.split(axis, half, dec)?;
    Ok(strict_gap(&low, sign, axis, splits - 1, half, dec)?
        && strict_gap(&high, sign, axis, splits - 1, half, dec)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn affine_correlation_keeps_near_crossings_and_never_certifies_coincidence() {
        let mut dec = Decider::default();
        let u = MPoly::var(2, 0);
        let v = MPoly::var(2, 1);
        let height = MPoly::from_terms(
            2,
            vec![
                (vec![0, 0], Rational::from_i64(2)),
                (vec![0, 1], Rational::one()),
            ],
        );
        let roof = &(&u - &(&u * &u)) * &height;
        let a = [u.clone(), roof, v, MPoly::constant(2, Rational::one())];
        let rotation = quaternion([1, 1, 0, 0]).map(|row| row.map(Rational::from_i64));
        for gap in [
            Rational::zero(),
            Rational::from_ratio(1, 1000).unwrap(),
            Rational::from_ratio(-1, 1000).unwrap(),
        ] {
            let mut b = a.clone();
            b[0] = &b[0] + &MPoly::constant(2, gap.clone());
            let first = SpanPolynomials::new(&a, &rotation, &mut dec).unwrap();
            let second = SpanPolynomials::new(&b, &rotation, &mut dec).unwrap();
            let field = fields(&first, &second, &rotation, &mut dec)
                .unwrap()
                .unwrap();
            let domain = [
                [Rational::zero(), Rational::one()],
                [Rational::zero(), Rational::one()],
            ];
            let range = net::Dense::local(&field[0], &domain, &mut dec)
                .unwrap()
                .bernstein(&mut dec)
                .unwrap()
                .range(&mut dec)
                .unwrap();
            assert_eq!(range[0].sign(), gap.sign());
            assert_eq!(range[1].sign(), gap.sign());
        }
    }
}
