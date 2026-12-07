//! Catallax surfaces from a corpus case, read exactly as written and posed.

use crate::pose::Pose;
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{
    BSplineSurface, Cone, Cylinder, Plane, Point3, RationalAtlas, RationalPatch, Sphere, Surface,
    Torus, Vector3,
};
use serde_json::Value;

/// A file number as the decimal it was written as, so 0.1 stays 1/10.
pub fn exact(x: f64) -> Result<Rational, String> {
    if !x.is_finite() {
        return Err(format!("non-finite input {x}"));
    }
    // Display prints the shortest decimal that reads back as the same double.
    Rational::parse(&format!("{x}")).map_err(|e| format!("input {x}: {e:?}"))
}

fn scalar(spec: &Value, key: &str) -> Result<Rational, String> {
    exact(crate::patch::number(spec, key)?)
}

fn triple(spec: &Value, key: &str) -> Result<[Rational; 3], String> {
    let [x, y, z] = crate::patch::numbers::<3>(spec, key)?;
    Ok([exact(x)?, exact(y)?, exact(z)?])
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
fn frame(spec: &Value, origin: &str, pose: &Pose) -> Result<(Point3, Vector3, Vector3), String> {
    let o = pose.point(&triple(spec, origin)?);
    let x = pose.direction(&triple(spec, "xaxis")?);
    let y = pose.direction(&triple(spec, "yaxis")?);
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

pub fn surface(spec: &Value, pose: &Pose, dec: &mut Decider) -> Result<Surface, BuildError> {
    let kind = spec["type"]
        .as_str()
        .ok_or("surface without a type".to_string())?;
    let length =
        |key: &str| -> Result<Real, String> { Ok(pose.length(&scalar(spec, key)?).into()) };
    Ok(match kind {
        "plane" => {
            let (o, x, z) = frame(spec, "origin", pose)?;
            Surface::Plane(Plane::new(o, z, x, dec)?)
        }
        "cylinder" => {
            let (o, x, z) = frame(spec, "origin", pose)?;
            Surface::Cylinder(Cylinder::new(o, z, length("radius")?, x, dec)?)
        }
        "cone" => {
            let (apex, x, z) = frame(spec, "apex", pose)?;
            let degrees = crate::patch::number(spec, "half_angle_deg")?;
            let slope = exact(degrees.to_radians().tan())?;
            Surface::Cone(Cone::new(apex, z, slope.into(), x, dec)?)
        }
        "sphere" => {
            let (c, x, z) = frame(spec, "center", pose)?;
            Surface::Sphere(Sphere::new(c, length("radius")?, z, x, dec)?)
        }
        "torus" => {
            let (c, x, z) = frame(spec, "center", pose)?;
            Surface::Torus(Torus::new(c, z, length("R")?, length("r")?, x, dec)?)
        }
        "nurbs" => nurbs(spec, pose, dec)?,
        other => return Err(BuildError::Input(format!("unknown surface type {other}"))),
    })
}

fn nurbs(spec: &Value, pose: &Pose, dec: &mut Decider) -> Result<Surface, BuildError> {
    let degree = crate::patch::numbers::<2>(spec, "degree")?.map(|d| d as usize);
    let count = [
        crate::patch::number(spec, "nu")? as usize,
        crate::patch::number(spec, "nv")? as usize,
    ];
    let list = |key: &str| -> Result<Vec<Rational>, String> {
        spec[key]
            .as_array()
            .ok_or_else(|| format!("missing {key}"))?
            .iter()
            .map(|x| {
                exact(
                    x.as_f64()
                        .ok_or_else(|| format!("{key} holds a non-number"))?,
                )
            })
            .collect()
    };
    let knots = [list("knots_u")?, list("knots_v")?];
    let weights = list("weights")?;
    let points = spec["points"]
        .as_array()
        .ok_or("missing points".to_string())?;
    if points.len() != count[0] * count[1] || weights.len() != points.len() {
        return Err(BuildError::Input(
            "control net size does not match nu * nv".into(),
        ));
    }
    let mut homogeneous = Vec::with_capacity(points.len());
    for (p, w) in points.iter().zip(&weights) {
        let xyz: Vec<f64> = p
            .as_array()
            .ok_or("control point is not a list".to_string())?
            .iter()
            .filter_map(Value::as_f64)
            .collect();
        let [x, y, z] = <[f64; 3]>::try_from(xyz)
            .map_err(|_| "control point is not three numbers".to_string())?;
        let posed = pose.point(&[exact(x)?, exact(y)?, exact(z)?]);
        let [hx, hy, hz] = posed.each_ref().map(|c| Real::from(c * w));
        homogeneous.push([hx, hy, hz, Real::from(w.clone())]);
    }
    // A closed direction has its first and last control rows equal.
    let closed = [0, 1].map(|axis| {
        let [nu, nv] = count;
        let index = |i: usize, j: usize| i * nv + j;
        let rows = if axis == 0 { nv } else { nu };
        (0..rows).all(|k| {
            let (first, last) = if axis == 0 {
                (index(0, k), index(nu - 1, k))
            } else {
                (index(k, 0), index(k, nv - 1))
            };
            points[first] == points[last] && weights[first] == weights[last]
        })
    });
    let carrier = BSplineSurface::from_homogeneous(degree, knots, count, homogeneous, dec)?;
    if !closed.iter().any(|c| *c) {
        match RationalPatch::new(carrier.clone(), dec) {
            Ok(patch) => return Ok(Surface::BSpline(patch.into())),
            Err(first) => {
                return match RationalAtlas::partition(carrier, closed, dec) {
                    Ok(atlases) if atlases.len() == 1 => {
                        let atlas = atlases.into_iter().next().expect("one atlas");
                        Ok(Surface::BSpline(atlas.into()))
                    }
                    Ok(_) => Err(first.into()),
                    Err(_) => Err(first.into()),
                };
            }
        }
    }
    let atlases = RationalAtlas::partition(carrier, closed, dec)?;
    match <[RationalAtlas; 1]>::try_from(atlases) {
        Ok([atlas]) => Ok(Surface::BSpline(atlas.into())),
        Err(_) => Err(BuildError::Refused(Refusal::new(
            "runner.spline-components",
            "the spline patch is not one connected G1 face",
        ))),
    }
}
