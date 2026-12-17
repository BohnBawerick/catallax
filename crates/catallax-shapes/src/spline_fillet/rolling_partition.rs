//! Partition a section by additional planes. No projected edge chord is used
//! as a witness. With f=0 parametrised by its positive tangent (-f_w,f_t),
//! dg/ds has the sign of det D(f,g), also at a C1 chart transition if both
//! one-sided determinants have that sign.
use super::*;

/// The sign of a clipping equation along one ordered graph cell.
#[derive(Debug)]
pub enum RollingPlaneRelation {
    /// The whole arc lies in one open halfspace (true means positive).
    Side(bool),
    /// A unique transverse meeting. `uv` encloses its station and sector;
    /// `positive_after` refers to the section traversal, not the tool edge.
    Crossing {
        /// Station and sector isolator.
        uv: Box<Domain>,
        /// Sign of the second equation on the outgoing arc.
        positive_after: bool,
    },
}

fn coeff(plane: &Plane, dec: &mut Decider) -> Result<[Ball; 4], Refusal> {
    let n = &plane.normal;
    let p = &plane.origin;
    let mut enclose = |x: &Real| dec.enclose_budgeted_at(x, jets::BITS);
    let [a, b, c] = [enclose(&n.x)?, enclose(&n.y)?, enclose(&n.z)?];
    let d = ball(&Rational::zero())
        - (&a * &enclose(&p.x)? + &b * &enclose(&p.y)? + &c * &enclose(&p.z)?);
    Ok([a, b, c, d])
}

pub(super) struct Planes {
    first: [Ball; 4],
    rest: Vec<[Ball; 4]>,
}

impl Planes {
    pub(super) fn new(plane: &Plane, clips: &[Plane], dec: &mut Decider) -> Result<Self, Refusal> {
        Ok(Self {
            first: coeff(plane, dec)?,
            rest: clips
                .iter()
                .map(|p| coeff(p, dec))
                .collect::<Result<_, _>>()?,
        })
    }
    pub(super) fn primary(&self) -> &[Ball; 4] {
        &self.first
    }
    pub(super) fn partition(
        &self,
        cell: &Cell,
        arcs: &mut [RollingPlanePiece],
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        if arcs.is_empty() || self.rest.is_empty() {
            return Ok(());
        }
        let field = |normal| Field {
            start: &cell.range[0],
            net: cell.sector.project(normal),
        };
        dec.charge_work((1 + self.rest.len() as u64) * 432)?;
        let f = field(&self.first);
        for clip in &self.rest {
            let g = field(clip);
            for piece in &mut *arcs {
                let relation = relation(&f, &g, piece, dec)?;
                piece.relations.push(relation);
            }
        }
        Ok(())
    }
}

fn range([a, b]: &Range) -> Ball {
    ball(a).hull(&ball(b))
}
fn middle([a, b]: &Range) -> Rational {
    (a + b).mul_pow2(-1)
}
fn point(uv: &[Rational; 2]) -> Domain {
    uv.each_ref().map(|x| [x.clone(), x.clone()])
}
fn intersect(r: &mut Range, b: &Ball) -> Result<(), Refusal> {
    if r[0] < b.lo() {
        r[0] = b.lo();
    }
    if r[1] > b.hi() {
        r[1] = b.hi();
    }
    if r[0] > r[1] {
        return Err(unresolved("a certified section root lost its enclosure"));
    }
    Ok(())
}
fn mix(a: &Ball, b: &Ball, t: &Rational) -> Ball {
    if t.is_zero() {
        return a.clone();
    }
    if *t == Rational::one() {
        return b.clone();
    }
    &(a * &ball(&(&Rational::one() - t))) + &(b * &ball(t))
}
fn polar(v: &Row, u: &Rational, w: &Rational) -> Ball {
    mix(&mix(&v[0], &v[1], u), &mix(&v[1], &v[2], u), w)
}
fn bounds(v: &Row, [a, b]: &Range) -> Ball {
    if a == b {
        return polar(v, a, b);
    }
    if a.is_zero() && *b == Rational::one() {
        return v[0].hull(&v[1]).hull(&v[2]);
    }
    polar(v, a, a).hull(&polar(v, a, b)).hull(&polar(v, b, b))
}
struct Field<'a> {
    start: &'a Rational,
    net: [Row; 3],
}
impl Field<'_> {
    fn rows(&self, t: &Range) -> (Ball, Row) {
        let dt = range(t) - ball(self.start);
        let row = self
            .net
            .each_ref()
            .map(|[a, b, c]| a + &(&dt * &(b + &(&dt * c))));
        (dt, row)
    }
    fn value(&self, uv: &Domain) -> Ball {
        bounds(&self.rows(&uv[0]).1, &uv[1])
    }
    fn gradient(&self, uv: &Domain) -> [Ball; 2] {
        let (dt, row) = self.rows(&uv[0]);
        let derivative = self.net.each_ref().map(|[_, b, c]| b + &(&dt * &(c + c)));
        let a = &row[1] - &row[0];
        let b = &row[2] - &row[1];
        let half = mix(&a, &b, &uv[1][0]).hull(&mix(&a, &b, &uv[1][1]));
        [bounds(&derivative, &uv[1]), &half + &half]
    }
}

// Scalar interval Newton on an already isolated border. The mean-value
// enclosure keeps every root even if the Newton image protrudes.
fn endpoint(
    f: &Field<'_>,
    g: &Field<'_>,
    root: &RollingPlaneRoot,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let k = 1 - root.fixed;
    let mut uv = [root.bracket.clone(), [root.at.clone(), root.at.clone()]];
    uv.swap(0, k);
    for _ in 0..8 {
        dec.charge_work(1900)?;
        if let Some(side) = sign(&g.value(&uv)) {
            return Ok(side);
        }
        let xy = uv.each_ref().map(middle);
        let Some(correction) = f.value(&point(&xy)).checked_div(&f.gradient(&uv)[k]) else {
            break;
        };
        intersect(&mut uv[k], &(ball(&xy[k]) - correction))?;
    }
    Err(unresolved(
        "a clipping plane meets an unresolved station or corner",
    ))
}
fn det(a: &[Ball; 2], b: &[Ball; 2]) -> Ball {
    &(&a[0] * &b[1]) - &(&a[1] * &b[0])
}
fn relation(
    f: &Field<'_>,
    g: &Field<'_>,
    piece: &RollingPlanePiece,
    dec: &mut Decider,
) -> Result<RollingPlaneRelation, Refusal> {
    dec.charge_work(512)?;
    if let Some(side) = sign(&g.value(&piece.domain)) {
        return Ok(RollingPlaneRelation::Side(side));
    }
    let mut domain = piece.domain.clone();
    let before = endpoint(f, g, &piece.ends[0], dec)?;
    let after = endpoint(f, g, &piece.ends[1], dec)?;
    for i in 0..6 {
        dec.charge_work(3200)?;
        let a = f.gradient(&domain);
        let b = g.gradient(&domain);
        let divisor = det(&a, &b);
        if i == 0 {
            let positive = sign(&divisor)
                .ok_or_else(|| unresolved("plane-pair transversality is unproved"))?;
            if before == after {
                return Ok(RollingPlaneRelation::Side(after));
            }
            if positive != after {
                return Err(unresolved("inconsistent orientation of a crossing"));
            }
        }
        let mid = domain.each_ref().map(middle);
        let p = point(&mid);
        let residual = [f.value(&p), g.value(&p)];
        let col = |j: usize| [a[j].clone(), b[j].clone()];
        let numerators = [det(&residual, &col(1)), det(&col(0), &residual)];
        for j in 0..2 {
            let step = numerators[j]
                .checked_div(&divisor)
                .ok_or_else(|| unresolved("plane-pair isolator is singular"))?;
            intersect(&mut domain[j], &(ball(&mid[j]) - step))?;
        }
    }
    Ok(RollingPlaneRelation::Crossing {
        uv: Box::new(domain),
        positive_after: after,
    })
}
