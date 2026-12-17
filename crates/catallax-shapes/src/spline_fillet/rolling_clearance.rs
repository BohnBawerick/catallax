//! Joining the local graphs, separating distant arc planes and excluding
//! competing contacts on the complete finite support domains.
use super::*;
use crate::RationalAtlas;

type Box3 = [Ball; 3];
type Domain = [[Rational; 2]; 2];

fn hull<const N: usize>(a: &[Ball; N], b: &[Ball; N]) -> [Ball; N] {
    std::array::from_fn(|i| a[i].hull(&b[i]))
}

pub(super) struct Motion {
    pub(super) centre: Box3,
    pub(super) velocity: Box3,
    /// Upper bound for radius times the rate of turning of the arc plane.
    pub(super) sweep: Rational,
}

impl Motion {
    fn hull(&self, other: &Self) -> Self {
        Self {
            centre: hull(&self.centre, &other.centre),
            velocity: hull(&self.velocity, &other.velocity),
            sweep: self.sweep.clone().max(other.sweep.clone()),
        }
    }
}

struct End {
    charts: [usize; 2],
    at: Box3,
    unique: Box3,
}

pub(super) struct Cell {
    range: [Rational; 2],
    ends: [End; 2],
    motion: Motion,
    x: Box3,
}

impl Cell {
    pub(super) fn new(
        charts: [usize; 2],
        interval: [&Rational; 2],
        span: &Solution,
        ends: &[Solution],
        mut motion: Motion,
        start: &Motion,
    ) -> Self {
        let dt = ball(&Rational::zero()).hull(&ball(&(interval[1] - interval[0])));
        motion.centre = std::array::from_fn(|i| &start.centre[i] + &(&dt * &motion.velocity[i]));
        let x = std::array::from_fn(|i| &ends[0].x[i].0[0] + &(&dt * &span.x[i].0[1]));
        let ends = std::array::from_fn(|i| End {
            charts,
            at: ends[i].x.each_ref().map(|x| x.0[0].clone()),
            unique: span.x.each_ref().map(|x| x.0[0].clone()),
        });
        Self {
            range: interval.map(Clone::clone),
            motion,
            ends,
            x,
        }
    }

    pub(super) fn join(self, other: Self) -> Self {
        let [left, _] = self.ends;
        let [_, right] = other.ends;
        Self {
            range: self.range,
            ends: [left, right],
            motion: self.motion.hull(&other.motion),
            x: hull(&self.x, &other.x),
        }
    }
}

fn unresolved(detail: &str) -> Refusal {
    Refusal::new(SPLINE_FILLET_CLEARANCE, detail)
}

// At a shared station an isolated endpoint in the other span's uniqueness
// box identifies the two graphs. Only the fixed coordinate can change charts
// there; a free-coordinate transition is proved within a leaf.
fn connected(
    cells: &[Cell],
    axis: usize,
    first: &RationalAtlas,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for pair in cells.windows(2) {
        dec.charge_work(12)?;
        let a = &pair[0].ends[1];
        let b = &pair[1].ends[0];
        let shared = &pair[0].range[1];
        if *shared != pair[1].range[0]
            || a.charts[1] != b.charts[1]
            || !(0..3).all(|i| enclosed(&b.unique[i], &a.at[i]))
                && !(0..3).all(|i| enclosed(&a.unique[i], &b.at[i]))
        {
            return Err(unresolved(
                "the adjacent station isolators do not identify one root",
            ));
        }
        if a.charts[0] != b.charts[0] {
            let left = &first.charts()[a.charts[0]];
            let side = [crate::SplineBoundary::UMax, crate::SplineBoundary::VMax][axis];
            if left.neighbor(side) != Some(b.charts[0]) || left.patch().domain()[axis][1] != *shared
            {
                return Err(unresolved(
                    "the fixed station is not a common oriented support row",
                ));
            }
        }
    }
    Ok(())
}

// For s < t a point common to both arcs would satisfy
// (C(t)-C(s)).n(s) <= r |n(t)-n(s)|. Prove the opposite by integrating
// C'(u).n(s) > r |n'(u)|, where n is the unit centre tangent. The planes
// agree at joins and the strictly positive projections fix the tangent sign.
fn separated(a: &[Cell], b: &[Cell], dec: &mut Decider) -> Result<(), Refusal> {
    dec.charge_work((a.len() + b.len()) as u64 * 4 + 180)?;
    let bounds = |part: &[Cell]| {
        part.iter()
            .skip(1)
            .fold(part[0].motion.velocity.clone(), |v, cell| {
                hull(&v, &cell.motion.velocity)
            })
    };
    let tangent = bounds(a);
    let velocity = bounds(b);
    let dot = (0..3).fold(ball(&Rational::zero()), |sum, i| {
        sum + &tangent[i] * &velocity[i]
    });
    let sweep = b.iter().map(|c| &c.motion.sweep).max().unwrap();
    let speed_sq = tangent
        .iter()
        .fold(Rational::zero(), |s, t| s + magnitude(t).pow(2).unwrap());
    if dot.lo().sign() == Sign::Positive
        && dot.lo().pow(2).unwrap() > speed_sq * sweep.pow(2).unwrap()
    {
        return Ok(());
    }
    if a.len() >= b.len() && a.len() > 1 {
        let (first, last) = a.split_at(a.len() / 2);
        separated(first, b, dec)?;
        separated(last, b, dec)
    } else if b.len() > 1 {
        let (first, last) = b.split_at(b.len() / 2);
        separated(a, first, dec)?;
        separated(a, last, dec)
    } else {
        Err(unresolved(
            "nonlocal separation of the rolling sectors is unproved",
        ))
    }
}

// The Hessian argument needs a C1 scalar distance across chart boundaries.
// A G1 join alone need not preserve the parameter derivative. Check the
// quotient derivative on the whole rational row, not just its endpoints.
fn support_cover(
    atlas: &RationalAtlas,
    side: Sign,
    dec: &mut Decider,
) -> Result<Vec<Support>, Refusal> {
    let patches = atlas
        .charts()
        .iter()
        .map(|chart| Support::new(chart.patch(), side, dec))
        .collect::<Result<Vec<_>, _>>()?;
    let area = |d: &Domain| (&d[0][1] - &d[0][0]) * (&d[1][1] - &d[1][0]);
    let domain = atlas.source().domain().map(|row| row.map(Clone::clone));
    if patches
        .iter()
        .fold(Rational::zero(), |s, p| s + area(&p.domain))
        != area(&domain)
    {
        return Err(unresolved(
            "the support is not a complete parameter rectangle",
        ));
    }
    for (i, chart) in atlas.charts().iter().enumerate() {
        for (axis, border) in [crate::SplineBoundary::UMax, crate::SplineBoundary::VMax]
            .into_iter()
            .enumerate()
        {
            let value = &patches[i].domain[axis][1];
            if value == &domain[axis][1] {
                continue;
            }
            let j = chart
                .neighbor(border)
                .ok_or_else(|| unresolved("an interior support row is not joined"))?;
            let fixed = MPoly::constant(2, value.clone());
            let row = |p: &Support| {
                let h = p.exact.each_ref().map(|f| f.substitute(axis, &fixed));
                let d = p
                    .exact
                    .each_ref()
                    .map(|f| f.partial(axis).substitute(axis, &fixed));
                (h, d)
            };
            let (l, dl) = row(&patches[i]);
            let (r, dr) = row(&patches[j]);
            for c in 0..3 {
                let left = dl[c]
                    .mul_budgeted(&l[3], dec)?
                    .sub_budgeted(&l[c].mul_budgeted(&dl[3], dec)?, dec)?;
                let right = dr[c]
                    .mul_budgeted(&r[3], dec)?
                    .sub_budgeted(&r[c].mul_budgeted(&dr[3], dec)?, dec)?;
                if left.mul_budgeted(&r[3], dec)?.mul_budgeted(&r[3], dec)?
                    != right.mul_budgeted(&l[3], dec)?.mul_budgeted(&l[3], dec)?
                {
                    return Err(unresolved("the support has a non-C1 parameter transition"));
                }
            }
        }
    }
    Ok(patches)
}

fn away(
    p: &Support,
    centre: &Box3,
    radius_sq: &Rational,
    near: &Domain,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let mut stack = vec![(p.domain.clone(), 0)];
    let mut meter = Meter::default();
    while let Some((cell, depth)) = stack.pop() {
        if (0..2).all(|i| cell[i][0] >= near[i][0] && cell[i][1] <= near[i][1]) {
            continue;
        }
        let at = cell
            .each_ref()
            .map(|[a, b]| Jet::constant(ball(a).hull(&ball(b)), 0));
        let point = p.point(&at, &mut meter)?;
        let distance = (0..3).fold(ball(&Rational::zero()), |s, i| {
            s + (&point[i].0[0] - &centre[i]).pow_u32(2)
        });
        meter.balls(9, true);
        meter.charge(dec)?;
        if distance.lo() > *radius_sq {
            continue;
        }
        if depth == 16 {
            return Ok(false);
        }
        let axis = usize::from((&cell[0][1] - &cell[0][0]) < (&cell[1][1] - &cell[1][0]));
        let mid = (&cell[axis][0] + &cell[axis][1]).mul_pow2(-1);
        let mut left = cell.clone();
        let mut right = cell;
        left[axis][1] = mid.clone();
        right[axis][0] = mid;
        stack.push((left, depth + 1));
        stack.push((right, depth + 1));
    }
    Ok(true)
}

fn closest(
    cells: &[Cell],
    side: usize,
    axis: usize,
    patches: &[Support],
    radius_sq: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let first = &cells[0];
    let last = &cells[cells.len() - 1];
    let centre = cells
        .iter()
        .skip(1)
        .fold(first.motion.centre.clone(), |v, c| {
            hull(&v, &c.motion.centre)
        });
    let x = cells
        .iter()
        .skip(1)
        .fold(first.x.clone(), |v, c| hull(&v, &c.x));
    let contact = if side == 0 {
        let mut at = [
            ball(&first.range[0]).hull(&ball(&last.range[1])),
            x[0].clone(),
        ];
        at.swap(0, axis);
        at
    } else {
        [x[1].clone(), x[2].clone()]
    };
    let mut meter = Meter::default();
    'box_size: for power in [2, 3, 4] {
        let pad = Rational::one().mul_pow2(-power);
        let near = contact
            .each_ref()
            .map(|x| [x.lo() - pad.clone(), x.hi() + pad.clone()]);
        for patch in patches {
            let piece: Domain = std::array::from_fn(|i| {
                [
                    near[i][0].clone().max(patch.domain[i][0].clone()),
                    near[i][1].clone().min(patch.domain[i][1].clone()),
                ]
            });
            if piece.iter().all(|[a, b]| a < b)
                && !clearance::convex_on(patch, &centre, &piece, &mut meter, dec)?
            {
                continue 'box_size;
            }
        }
        for patch in patches {
            if !away(patch, &centre, radius_sq, &near, dec)? {
                break 'box_size;
            }
        }
        return Ok(());
    }
    if cells.len() == 1 {
        return Err(unresolved(
            "another point of a support may enter the rolling ball",
        ));
    }
    let (left, right) = cells.split_at(cells.len() / 2);
    closest(left, side, axis, patches, radius_sq, dec)?;
    closest(right, side, axis, patches, radius_sq, dec)
}

pub(super) fn check(
    cells: &[Cell],
    axis: usize,
    supports: [(&RationalAtlas, &Rational); 2],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    connected(cells, axis, supports[0].0, dec)?;
    separated(cells, cells, dec)?;
    for (side, (atlas, distance)) in supports.into_iter().enumerate() {
        let patches = support_cover(atlas, distance.sign(), dec)?;
        for group in cells.chunks(16) {
            closest(group, side, axis, &patches, &(distance * distance), dec)?;
        }
    }
    Ok(())
}
