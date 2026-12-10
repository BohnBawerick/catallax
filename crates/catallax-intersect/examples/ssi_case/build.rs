//! Catallax surfaces from a corpus case, read exactly as written and posed.

use crate::pose::Pose;
use catallax_numbers::{Decider, MPoly, Outcome, Rational, Real, Refusal, Sign, StrictOrder};
use catallax_shapes::{
    BSplineSurface, Cone, Cylinder, Plane, Point3, RationalAtlas, RationalPatch, Sphere, Surface,
    Torus, Vector3,
};
use serde_json::value::RawValue;
use std::cmp::Ordering;
use std::collections::BTreeMap;

pub type Fields<'a> = BTreeMap<String, &'a RawValue>;

pub fn compare(dec: &mut Decider, a: &Real, b: &Real) -> Result<Ordering, Refusal> {
    match dec.compare(a, b) {
        Outcome::Proven(StrictOrder::Less) => Ok(Ordering::Less),
        Outcome::Proven(StrictOrder::Greater) => Ok(Ordering::Greater),
        Outcome::ProvenCoincident(_) => Ok(Ordering::Equal),
        Outcome::NotExact(error) => Err(error.into()),
        Outcome::Refused(error) => Err(error),
    }
}

pub fn field<'a>(fields: &Fields<'a>, key: &str) -> Result<&'a str, String> {
    fields
        .get(key)
        .map(|value| value.get())
        .ok_or_else(|| format!("missing {key}"))
}

fn exact(token: &RawValue) -> Result<Rational, String> {
    Rational::parse(token.get()).map_err(|e| format!("input {}: {e:?}", token.get()))
}

pub fn scalar(spec: &Fields<'_>, key: &str) -> Result<Rational, String> {
    let token = spec.get(key).ok_or_else(|| format!("missing {key}"))?;
    exact(token)
}

fn triple(tokens: [&RawValue; 3]) -> Result<[Rational; 3], String> {
    let [x, y, z] = tokens;
    Ok([exact(x)?, exact(y)?, exact(z)?])
}

fn axis(spec: &Fields<'_>, key: &str) -> Result<[Rational; 3], String> {
    let tokens: [&RawValue; 3] =
        serde_json::from_str(field(spec, key)?).map_err(|e| format!("{key}: {e}"))?;
    triple(tokens)
}

pub enum SurfaceKind {
    Plane,
    Cylinder,
    Cone(Rational),
    Sphere,
    Torus,
    Nurbs(Nurbs),
}

pub fn surface_kind(spec: &Fields<'_>, case: &str, tangent: bool) -> Result<SurfaceKind, String> {
    let kind: &str =
        serde_json::from_str(field(spec, "type")?).map_err(|e| format!("surface type: {e}"))?;
    match kind {
        "plane" => return Ok(SurfaceKind::Plane),
        "cylinder" => return Ok(SurfaceKind::Cylinder),
        "sphere" => return Ok(SurfaceKind::Sphere),
        "torus" => return Ok(SurfaceKind::Torus),
        "nurbs" => return Ok(SurfaceKind::Nurbs(Nurbs::read(spec, case)?)),
        "cone" => {}
        other => return Err(format!("unknown surface type {other}")),
    }
    let slope = if tangent {
        let [x, _, z] = axis(spec, "xaxis")?;
        x.abs()
            .checked_div(&z.abs())
            .ok_or_else(|| "tangent cone xaxis has no vertical component".to_string())?
    } else {
        if scalar(spec, "half_angle_deg")? != Rational::from(30) {
            return Err("unsupported cone half angle".into());
        }
        Rational::parse("0.5773502691896257").expect("valid fixed cone slope")
    };
    Ok(SurfaceKind::Cone(slope))
}

fn point(p: [Rational; 3]) -> Point3 {
    let [x, y, z] = p;
    Point3::new(x.into(), y.into(), z.into())
}

fn vector(v: [Rational; 3]) -> Vector3 {
    let [x, y, z] = v;
    Vector3::new(x.into(), y.into(), z.into())
}

/// The posed frame: origin, x and the exact normal `x × y`.
pub fn frame(
    spec: &Fields<'_>,
    origin: &str,
    pose: &Pose,
) -> Result<(Point3, Vector3, Vector3), String> {
    let o = pose.point(&axis(spec, origin)?);
    let x = pose.direction(&axis(spec, "xaxis")?);
    let y = pose.direction(&axis(spec, "yaxis")?);
    let z = [
        &(&x[1] * &y[2]) - &(&x[2] * &y[1]),
        &(&x[2] * &y[0]) - &(&x[0] * &y[2]),
        &(&x[0] * &y[1]) - &(&x[1] * &y[0]),
    ];
    Ok((point(o), vector(x), vector(z)))
}

pub fn range(spec: &Fields<'_>, key: &str, pose: &Pose) -> Result<[Real; 2], String> {
    let [lo, hi]: [&RawValue; 2] =
        serde_json::from_str(field(spec, key)?).map_err(|e| format!("{key}: {e}"))?;
    Ok([
        pose.length(&exact(lo)?).into(),
        pose.length(&exact(hi)?).into(),
    ])
}

/// Why a case could not reach Catallax: bad input, or a refused surface.
pub enum BuildError {
    Input(String),
    Refused(Refusal),
}

impl From<String> for BuildError {
    fn from(e: String) -> Self {
        Self::Input(e)
    }
}

impl From<Refusal> for BuildError {
    fn from(e: Refusal) -> Self {
        Self::Refused(e)
    }
}

pub fn surface(
    spec: &Fields<'_>,
    pose: &Pose,
    kind: &SurfaceKind,
    spline_pair: bool,
    dec: &mut Decider,
) -> Result<Surface, BuildError> {
    let length =
        |key: &str| -> Result<Real, String> { Ok(pose.length(&scalar(spec, key)?).into()) };
    Ok(match kind {
        SurfaceKind::Plane => {
            let (o, x, z) = frame(spec, "origin", pose)?;
            Surface::Plane(Plane::new(o, z, x, dec)?)
        }
        SurfaceKind::Cylinder => {
            let (o, x, z) = frame(spec, "origin", pose)?;
            Surface::Cylinder(Cylinder::new(o, z, length("radius")?, x, dec)?)
        }
        SurfaceKind::Cone(slope) => {
            let (apex, x, z) = frame(spec, "apex", pose)?;
            Surface::Cone(Cone::new(apex, z, slope.clone().into(), x, dec)?)
        }
        SurfaceKind::Sphere => {
            let (c, x, z) = frame(spec, "center", pose)?;
            Surface::Sphere(Sphere::new(c, length("radius")?, z, x, dec)?)
        }
        SurfaceKind::Torus => {
            let (c, x, z) = frame(spec, "center", pose)?;
            Surface::Torus(Torus::new(c, z, length("R")?, length("r")?, x, dec)?)
        }
        SurfaceKind::Nurbs(spline) => return spline.admit(pose, spline_pair, dec),
    })
}

fn spline_closure(case: &str, name: &str) -> Option<[bool; 2]> {
    if name == "torus" || name.starts_with("torus R=") {
        return Some([true, true]);
    }
    if name == "sphere"
        || (name == "cylinder" && case != "c6n_cyl_vs_nurbscyl")
        || name.starts_with("ellipsoid a=")
    {
        return Some([true, false]);
    }
    if matches!(case, "y23_fig1a_two_loops_cross" | "y23_t2_ex5_two_loops")
        || name.starts_with("spool (closed tube)")
    {
        return Some([false, true]);
    }
    None
}

pub struct Nurbs {
    degree: [usize; 2],
    knots: [Vec<Rational>; 2],
    count: [usize; 2],
    points: Vec<[Rational; 3]>,
    weights: Vec<Rational>,
    closed: [bool; 2],
}

impl Nurbs {
    fn read(spec: &Fields<'_>, case: &str) -> Result<Self, String> {
        let label: String = spec
            .get("label")
            .map(|raw| serde_json::from_str(raw.get()).map_err(|e| format!("spline label: {e}")))
            .transpose()?
            .unwrap_or_default();
        let declared = spline_closure(case, &label);
        let degree: [usize; 2] =
            serde_json::from_str(field(spec, "degree")?).map_err(|e| format!("degree: {e}"))?;
        let count: [usize; 2] = [
            field(spec, "nu")?.parse().map_err(|e| format!("nu: {e}"))?,
            field(spec, "nv")?.parse().map_err(|e| format!("nv: {e}"))?,
        ];
        let list = |key: &str| -> Result<Vec<Rational>, String> {
            let tokens: Vec<&RawValue> =
                serde_json::from_str(field(spec, key)?).map_err(|e| format!("{key}: {e}"))?;
            tokens.into_iter().map(exact).collect()
        };
        let knots = [list("knots_u")?, list("knots_v")?];
        let weights = list("weights")?;
        let tokens: Vec<[&RawValue; 3]> =
            serde_json::from_str(field(spec, "points")?).map_err(|e| format!("points: {e}"))?;
        let points: Vec<_> = tokens.into_iter().map(triple).collect::<Result<_, _>>()?;
        if count.contains(&0)
            || count[0].checked_mul(count[1]) != Some(points.len())
            || weights.len() != points.len()
        {
            return Err("control net size does not match nu * nv".into());
        }
        let [nu, nv] = count;
        let clamped = [0, 1].map(|axis| {
            let k = &knots[axis];
            let p = degree[axis];
            let n = count[axis];
            p < n
                && k.get(..=p)
                    .is_some_and(|end| end.iter().all(|x| Some(x) == k.first()))
                && k.get(n..).is_some_and(|end| {
                    end.len() == p + 1 && end.iter().all(|x| Some(x) == k.last())
                })
        });
        for (axis, direction) in ["u", "v"].into_iter().enumerate() {
            let (rows, stride, offset) = if axis == 0 {
                (nv, 1, (nu - 1) * nv)
            } else {
                (nu, nv, nv - 1)
            };
            match declared {
                Some(closed) if closed[axis] => {
                    if !clamped[axis] {
                        return Err(format!(
                            "closed {direction} spline direction has unclamped ends"
                        ));
                    }
                    if (0..rows).any(|i| points[i * stride] != points[i * stride + offset]) {
                        return Err(format!(
                            "closed {direction} spline direction has unequal exact end rows"
                        ));
                    }
                }
                Some(_) => {}
                None => {
                    let last = (rows - 1) * stride;
                    if !clamped.iter().all(|&end| end)
                        || (points[0] == points[offset] && points[last] == points[last + offset])
                    {
                        return Err(format!(
                            "spline closure is unspecified in {direction} for {label}"
                        ));
                    }
                }
            }
        }
        let closed = declared.unwrap_or([false, false]);
        Ok(Self {
            degree,
            knots,
            count,
            points,
            weights,
            closed,
        })
    }

    /// Whether a span join at this interior knot can lose G1: its
    /// multiplicity reaches the degree. One rule for the early exit and the
    /// exact check.
    fn possible_crease(&self, axis: usize, knot: &Rational) -> bool {
        let knots = &self.knots[axis];
        knots[self.degree[axis]] < *knot
            && *knot < knots[self.count[axis]]
            && knots.iter().filter(|&k| k == knot).count() >= self.degree[axis]
    }

    fn needs_seam_check(&self) -> bool {
        self.closed.contains(&true)
            || (0..2).any(|axis| {
                let knots = &self.knots[axis];
                knots[self.degree[axis] + 1..self.count[axis]]
                    .iter()
                    .any(|knot| self.possible_crease(axis, knot))
            })
    }

    pub fn points(&self) -> &[[Rational; 3]] {
        &self.points
    }

    pub fn check_joins(&self, original: &Pose, dec: &mut Decider) -> Result<(), BuildError> {
        let carrier = self.carrier(original, dec)?;
        if !self.needs_seam_check() {
            return Ok(());
        }
        let knots = carrier.knots();
        let spans: [Vec<usize>; 2] = std::array::from_fn(|axis| {
            (self.degree[axis]..self.count[axis])
                .filter(|&i| knots[axis][i] < knots[axis][i + 1])
                .collect()
        });
        for axis in 0..2 {
            let across = 1 - axis;
            let along = &spans[axis];
            let wrap = [along[along.len() - 1], along[0]];
            for [left, right] in along
                .windows(2)
                .map(|s| [s[0], s[1]])
                .filter(|&[left, _]| self.possible_crease(axis, &knots[axis][left + 1]))
                .chain(self.closed[axis].then_some(wrap))
            {
                for &other in &spans[across] {
                    let span = |i| std::array::from_fn(|a| if a == axis { i } else { other });
                    let a = carrier.span_polynomials(span(left), dec)?;
                    let b = carrier.span_polynomials(span(right), dec)?;
                    let a = a.map(|p| p.into_rational().expect("rational spline span"));
                    let b = b.map(|p| p.into_rational().expect("rational spline span"));
                    if !g1_join(
                        [&a, &b],
                        axis,
                        [&knots[axis][left + 1], &knots[axis][right]],
                        [&knots[across][other], &knots[across][other + 1]],
                        dec,
                    )? {
                        return Err(BuildError::Input(
                            "the spline patch has a join that is not G1".into(),
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    fn carrier(&self, pose: &Pose, dec: &mut Decider) -> Result<BSplineSurface, BuildError> {
        let mut homogeneous = Vec::with_capacity(self.points.len());
        for (p, w) in self.points.iter().zip(&self.weights) {
            let posed = pose.point(p);
            let [hx, hy, hz] = posed.each_ref().map(|c| Real::from(c * w));
            homogeneous.push([hx, hy, hz, Real::from(w.clone())]);
        }
        BSplineSurface::from_homogeneous(
            self.degree,
            self.knots.clone(),
            self.count,
            homogeneous,
            dec,
        )
        .map_err(|error| match error.code {
            "shapes.bspline-data" | "shapes.bspline-weight" => BuildError::Input(error.detail),
            _ => BuildError::Refused(error),
        })
    }

    pub fn admit(&self, pose: &Pose, pair: bool, dec: &mut Decider) -> Result<Surface, BuildError> {
        let carrier = self.carrier(pose, dec)?;
        let patch_refusal = if !pair && !self.closed.contains(&true) {
            match RationalPatch::new(carrier.clone(), dec) {
                Ok(patch) => return Ok(Surface::BSpline(patch.into())),
                Err(refusal) => Some(refusal),
            }
        } else {
            None
        };
        let parts = RationalAtlas::partition(carrier, self.closed, dec)
            .map_err(|error| patch_refusal.unwrap_or(error))?;
        let [atlas] = <[RationalAtlas; 1]>::try_from(parts).map_err(|_| {
            Refusal::new(
                "shapes.rational-atlas-unproven",
                "expected one atlas after the join check",
            )
        })?;
        Ok(Surface::BSpline(atlas.into()))
    }
}

fn cross_polynomials(a: &[MPoly; 3], b: &[MPoly; 3]) -> [MPoly; 3] {
    std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        &(&a[j] * &b[k]) - &(&a[k] * &b[j])
    })
}

fn g1_join(
    [a, b]: [&[MPoly; 4]; 2],
    axis: usize,
    [end, start]: [&Rational; 2],
    [lo, hi]: [&Rational; 2],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let end = MPoly::constant(2, end.clone());
    let start = MPoly::constant(2, start.clone());
    let a_pos = a.each_ref().map(|p| p.substitute(axis, &end));
    let b_pos = b.each_ref().map(|p| p.substitute(axis, &start));
    if (0..3).any(|i| &a_pos[i] * &b_pos[3] != &b_pos[i] * &a_pos[3]) {
        return Ok(false);
    }

    let normal = |p: &[MPoly; 4], at: &MPoly| {
        let tangents: [[MPoly; 3]; 2] = std::array::from_fn(|direction| {
            let dw = p[3].partial(direction);
            std::array::from_fn(|i| {
                (&(&p[i].partial(direction) * &p[3]) - &(&p[i] * &dw)).substitute(axis, at)
            })
        });
        cross_polynomials(&tangents[0], &tangents[1])
    };
    let a = normal(a, &end);
    let b = normal(b, &start);
    if cross_polynomials(&a, &b).iter().any(|p| !p.is_zero()) {
        return Ok(false);
    }

    let dot = a
        .iter()
        .zip(&b)
        .map(|(a, b)| a * b)
        .fold(MPoly::zero(2), |sum, p| &sum + &p);
    let dot = dot
        .to_upoly(1 - axis)
        .expect("normal dot product along a join");
    if dot.eval(&(lo + hi).mul_pow2(-1)).sign() != Sign::Positive {
        return Ok(false);
    }
    let roots = match dec.real_roots(&dot) {
        Outcome::Proven(roots) => roots,
        Outcome::Refused(error) => return Err(error),
        Outcome::NotExact(error) => return Err(error.into()),
        Outcome::ProvenCoincident(_) => unreachable!("nonzero normal dot product"),
    };
    let lo = Real::from(lo.clone());
    let hi = Real::from(hi.clone());
    for root in roots {
        let root = Real::from(root.value);
        if compare(dec, &lo, &root)?.is_lt() && compare(dec, &root, &hi)?.is_lt() {
            return Ok(false);
        }
    }
    Ok(true)
}
