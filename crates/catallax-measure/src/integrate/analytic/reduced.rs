//! Preserve exact rational antiderivatives behind algebraic construction DAGs.

use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{Circle, Curve, Ellipse, Line, Point3, RPoint3, RVector3, Vector3};

use super::endpoints::Placed;
use super::{Analytic, ArcInputs, Node, Program};

fn value(value: &Real, dec: &mut Decider) -> Result<Option<Rational>, Refusal> {
    match value.as_rational() {
        Some(value) => Ok(Some(value)),
        // Where two curves cross at the root of a high polynomial, asking costs
        // far more than the integral does with the root left in it.
        None if value.beyond_radicals() => Ok(None),
        None => dec.rational_value(value),
    }
}

fn coordinates(values: [&Real; 3], dec: &mut Decider) -> Result<Option<[Rational; 3]>, Refusal> {
    let Some(x) = value(values[0], dec)? else {
        return Ok(None);
    };
    let Some(y) = value(values[1], dec)? else {
        return Ok(None);
    };
    let Some(z) = value(values[2], dec)? else {
        return Ok(None);
    };
    Ok(Some([x, y, z]))
}

fn point(point: &Point3, dec: &mut Decider) -> Result<Option<RPoint3>, Refusal> {
    Ok(coordinates([&point.x, &point.y, &point.z], dec)?.map(|[x, y, z]| RPoint3::new(x, y, z)))
}

fn vector(vector: &Vector3, dec: &mut Decider) -> Result<Option<RVector3>, Refusal> {
    Ok(
        coordinates([&vector.x, &vector.y, &vector.z], dec)?
            .map(|[x, y, z]| RVector3::new(x, y, z)),
    )
}

fn curve(curve: &Curve, dec: &mut Decider) -> Result<Option<Curve>, Refusal> {
    Ok(Some(match curve {
        Curve::Line(line) => {
            let Some(origin) = point(&line.origin, dec)? else {
                return Ok(None);
            };
            let Some(dir) = vector(&line.dir, dec)? else {
                return Ok(None);
            };
            Curve::Line(Line {
                origin: origin.into(),
                dir: dir.into(),
            })
        }
        Curve::Circle(circle) => {
            let Some(center) = point(&circle.center, dec)? else {
                return Ok(None);
            };
            let Some(normal) = vector(&circle.normal, dec)? else {
                return Ok(None);
            };
            let Some(ref_dir) = vector(&circle.ref_dir, dec)? else {
                return Ok(None);
            };
            let Some(radius_sq) = value(&circle.radius_sq, dec)? else {
                return Ok(None);
            };
            Curve::Circle(Circle {
                center: center.into(),
                normal: normal.into(),
                ref_dir: ref_dir.into(),
                radius_sq: radius_sq.into(),
            })
        }
        Curve::BSpline(_) => curve.clone(),
        Curve::Ellipse(ellipse) => {
            let Some(center) = point(&ellipse.center, dec)? else {
                return Ok(None);
            };
            let Some(normal) = vector(&ellipse.normal, dec)? else {
                return Ok(None);
            };
            let Some(major_dir) = vector(&ellipse.major_dir, dec)? else {
                return Ok(None);
            };
            let Some(major_sq) = value(&ellipse.major_sq, dec)? else {
                return Ok(None);
            };
            let Some(minor_sq) = value(&ellipse.minor_sq, dec)? else {
                return Ok(None);
            };
            Curve::Ellipse(Ellipse {
                center: center.into(),
                normal: normal.into(),
                major_dir: major_dir.into(),
                major_sq: major_sq.into(),
                minor_sq: minor_sq.into(),
            })
        }
        _ => return Ok(None),
    }))
}

/// What every integral along one trimmed arc needs of it: its carrier in plain
/// numbers, and its ends placed on that carrier. Proving where irrational ends
/// lie is the dear part, and it is the same for each property of the body.
#[derive(Clone)]
pub(crate) struct Reduced {
    curve: Option<Curve>,
    ends: [Point3; 2],
    /// Whether the ends are already recorded on the curve.
    held: bool,
    /// The arc between rational ends, where it has a form in plain numbers.
    rational: Option<ArcInputs>,
    plain_ends: bool,
    placed: Option<Option<Placed>>,
}

impl Reduced {
    pub(crate) fn new(
        source: &Curve,
        from: &Point3,
        to: &Point3,
        held: bool,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let ends = point(from, dec)?.zip(point(to, dec)?);
        let plain_ends = ends.is_some();
        let curve = curve(source, dec)?;
        Ok(Self {
            rational: ends
                .zip(curve.as_ref())
                .and_then(|((from, to), curve)| ArcInputs::new(curve, &from, &to)),
            plain_ends,
            curve,
            ends: [from.clone(), to.clone()],
            held,
            placed: None,
        })
    }
}

impl Program {
    pub(crate) fn analytic_reduced(
        &self,
        arc: &mut Reduced,
        dec: &mut Decider,
    ) -> Result<Option<Analytic>, Refusal> {
        let Some(curve) = &arc.curve else {
            return Ok(None);
        };
        let mut constants = vec![None; self.exact.len()];
        for node in &self.nodes {
            if let Node::Exact(i) = node
                && constants[*i].is_none()
            {
                constants[*i] = value(&self.exact[*i], dec)?;
            }
        }
        if arc.plain_ends {
            let whole = arc
                .rational
                .as_ref()
                .and_then(|arc| self.analytic_along(arc, &constants));
            // A spline cut at rational points still has inner ends.
            if whole.is_some() || !matches!(curve, Curve::BSpline(_)) {
                return Ok(whole);
            }
        }
        if arc.placed.is_none() {
            let [from, to] = &arc.ends;
            arc.placed = Some(Placed::new(curve, [from, to], arc.held, dec)?);
        }
        let placed = arc.placed.as_ref().expect("just set");
        Ok(placed
            .as_ref()
            .and_then(|placed| self.algebraic_endpoints(placed, &constants)))
    }
}
