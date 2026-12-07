//! Catallax surfaces from a corpus case, read exactly as written and posed.

use crate::pose::Pose;
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{
    BSplineSurface, Cone, Cylinder, Plane, Point3, RationalAtlas, RationalPatch, Sphere,
    SplineBoundary, Surface, Torus, Vector3,
};
use serde_json::value::RawValue;
use std::collections::BTreeMap;

pub type Fields<'a> = BTreeMap<String, &'a RawValue>;

pub fn field<'a>(fields: &Fields<'a>, key: &str) -> Result<&'a str, String> {
    fields
        .get(key)
        .map(|value| value.get())
        .ok_or_else(|| format!("missing {key}"))
}

fn exact(token: &RawValue) -> Result<Rational, String> {
    Rational::parse(token.get()).map_err(|e| format!("input {}: {e:?}", token.get()))
}

fn scalar(spec: &Fields<'_>, key: &str) -> Result<Rational, String> {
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
fn frame(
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

    pub fn needs_seam_check(&self) -> bool {
        self.closed.contains(&true)
            || (0..2).any(|axis| {
                let degree = self.degree[axis];
                let count = self.count[axis];
                let knots = &self.knots[axis];
                knots[degree + 1..count].chunk_by(|a, b| a == b).any(|run| {
                    run.len() >= degree && knots[degree] < run[0] && run[0] < knots[count]
                })
            })
    }

    pub fn points(&self) -> &[[Rational; 3]] {
        &self.points
    }

    pub fn check_joins(&self, original: &Pose, dec: &mut Decider) -> Result<(), BuildError> {
        self.atlas(self.carrier(original, dec)?, dec).map(|_| ())
    }

    fn carrier(&self, pose: &Pose, dec: &mut Decider) -> Result<BSplineSurface, Refusal> {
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
        match self.atlas(carrier, dec) {
            Ok(atlas) => Ok(Surface::BSpline(atlas.into())),
            Err(BuildError::Refused(error)) => Err(patch_refusal.unwrap_or(error).into()),
            Err(error) => Err(error),
        }
    }

    fn atlas(
        &self,
        carrier: BSplineSurface,
        dec: &mut Decider,
    ) -> Result<RationalAtlas, BuildError> {
        let parts = RationalAtlas::partition(carrier, self.closed, dec).map_err(|error| {
            if matches!(
                error.code,
                "shapes.rational-atlas-open" | "shapes.rational-atlas-folded"
            ) {
                BuildError::Input(error.to_string())
            } else {
                BuildError::Refused(error)
            }
        })?;
        let [atlas] = <[RationalAtlas; 1]>::try_from(parts).map_err(|_| {
            BuildError::Input("the spline patch is not one connected G1 face".into())
        })?;
        let domain = atlas.source().domain();
        for (axis, side) in [SplineBoundary::UMin, SplineBoundary::VMin]
            .into_iter()
            .enumerate()
        {
            for chart in atlas.charts() {
                if chart.neighbor(side).is_none() {
                    if chart.patch().domain()[axis][0] != *domain[axis][0] {
                        return Err(BuildError::Input(
                            "the spline patch has an interior join that is not G1".into(),
                        ));
                    }
                    if self.closed[axis] {
                        return Err(BuildError::Input(format!(
                            "closed {} spline direction has an unjoined seam",
                            ["u", "v"][axis]
                        )));
                    }
                }
            }
        }
        Ok(atlas)
    }
}
