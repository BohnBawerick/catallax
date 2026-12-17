//! Reuse the exact same restricted control hull for every nearby station.
//! Power evaluations lose cancellation far from the parameter origin; finite
//! differences of the homogeneous net enclose derivatives on the local box.
use super::*;
use crate::BSplineJet;

type Pole = [Ball; 4];

pub(super) struct Region {
    domain: Domain,
    count: [usize; 2],
    poles: Vec<Pole>,
    jet: BSplineJet,
    children: Option<Box<[Region; 2]>>,
}

fn bounds(net: &[Pole]) -> Pole {
    net[1..].iter().fold(net[0].clone(), |b, p| hull(&b, p))
}

fn differences(net: &[Pole], count: [usize; 2], domain: &Domain, axis: usize) -> Vec<Pole> {
    let mut reduced = count;
    reduced[axis] -= 1;
    if reduced[axis] == 0 {
        return vec![std::array::from_fn(|_| ball(&Rational::zero()))];
    }
    let scale =
        ball(&(Rational::from_i64(reduced[axis] as i64) / (&domain[axis][1] - &domain[axis][0])));
    let stride = [count[1], 1][axis];
    let mut result = Vec::with_capacity(reduced[0] * reduced[1]);
    for u in 0..reduced[0] {
        for v in 0..reduced[1] {
            let i = u * count[1] + v;
            result.push(std::array::from_fn(|j| {
                &(&net[i + stride][j] - &net[i][j]) * &scale
            }));
        }
    }
    result
}

impl Region {
    pub(super) fn new(patch: &RationalPatch, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut spans = patch.bezier_spans(dec)?;
        let Some((domain, net)) = spans.next() else {
            return Err(unresolved("empty support"));
        };
        if spans.next().is_some() {
            return Err(unresolved("support chart has multiple tensor spans"));
        }
        let mut poles = Vec::with_capacity(net.len());
        for p in net {
            let [x, y, z, w] = p.each_ref().map(|c| dec.enclose_budgeted_at(c, jets::BITS));
            poles.push([x?, y?, z?, w?]);
        }
        Self::build(
            domain.clone(),
            patch.carrier().degrees().map(|n| n + 1),
            poles,
            dec,
        )
    }

    fn build(
        domain: Domain,
        count: [usize; 2],
        poles: Vec<Pole>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.charge_work(poles.len() as u64 * 300)?;
        let position = bounds(&poles);
        let weight = position[3].clone();
        if weight.lo().sign() != Sign::Positive {
            return Err(unresolved("positive support denominator is unproved"));
        }
        let [du, dv] = [0, 1].map(|i| differences(&poles, count, &domain, i));
        let [u, v] = count;
        let homogeneous = [
            position,
            bounds(&du),
            bounds(&dv),
            bounds(&differences(&du, [u - 1, v], &domain, 0)),
            bounds(&differences(&du, [u - 1, v], &domain, 1)),
            bounds(&differences(&dv, [u, v - 1], &domain, 1)),
        ];
        let jet = BSplineSurface::cartesian_jet(homogeneous, weight, jets::BITS)?;
        Ok(Self {
            domain,
            count,
            poles,
            jet,
            children: None,
        })
    }

    fn split(&self, dec: &mut Decider) -> Result<Box<[Self; 2]>, Refusal> {
        let widths = self.domain.each_ref().map(|[a, b]| b - a);
        let axis = usize::from(widths[1] > widths[0]);
        let n = self.count[axis];
        let stride = [self.count[1], 1][axis];
        let mut left = self.poles.clone();
        let mut right = self.poles.clone();
        let half = ball(&Rational::one().mul_pow2(-1));
        for lane in 0..self.count[1 - axis] {
            let at = |i: usize| lane * [1, self.count[1]][axis] + i * stride;
            for j in 1..n {
                for i in (j..n).rev() {
                    left[at(i)] =
                        std::array::from_fn(|k| &(&left[at(i - 1)][k] + &left[at(i)][k]) * &half);
                }
                right[at(n - 1 - j)] = left[at(n - 1)].clone();
            }
        }
        let mut low = self.domain.clone();
        let mut high = self.domain.clone();
        let mid = (&low[axis][0] + &low[axis][1]).mul_pow2(-1);
        low[axis][1] = mid.clone();
        high[axis][0] = mid;
        Ok(Box::new([
            Self::build(low, self.count, left, dec)?,
            Self::build(high, self.count, right, dec)?,
        ]))
    }

    fn convex(&self, centre: &Box3) -> bool {
        let entry = |a: usize, b: usize| {
            (0..3).fold(ball(&Rational::zero()), |s, k| {
                let product = if a == b {
                    self.jet.first[a][k].pow_u32(2)
                } else {
                    &self.jet.first[a][k] * &self.jet.first[b][k]
                };
                s + product + &(&self.jet.value[k] - &centre[k]) * &self.jet.second[a + b][k]
            })
        };
        let a = entry(0, 0).lo();
        let b = entry(1, 1).lo();
        a.sign() == Sign::Positive
            && b.sign() == Sign::Positive
            && a * b > magnitude(&entry(0, 1)).pow(2).unwrap()
    }

    pub(super) fn prove(
        &mut self,
        centre: &Box3,
        radius_sq: &Rational,
        near: &Domain,
        depth: u8,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        dec.charge_work(12)?;
        let inside =
            (0..2).all(|i| self.domain[i][0] >= near[i][0] && self.domain[i][1] <= near[i][1]);
        let outside =
            (0..2).any(|i| self.domain[i][1] <= near[i][0] || self.domain[i][0] >= near[i][1]);
        let away = if inside {
            true
        } else {
            dec.charge_work(48)?;
            let gap = (0..3).fold(ball(&Rational::zero()), |s, k| {
                s + (&self.jet.value[k] - &centre[k]).pow_u32(2)
            });
            gap.lo() > *radius_sq
        };
        if away
            && (outside || {
                dec.charge_work(280)?;
                self.convex(centre)
            })
        {
            return Ok(true);
        }
        if depth == 20 {
            return Ok(false);
        }
        if self.children.is_none() {
            self.children = Some(self.split(dec)?);
        }
        for child in self.children.as_mut().unwrap().iter_mut() {
            if !child.prove(centre, radius_sq, near, depth + 1, dec)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}
