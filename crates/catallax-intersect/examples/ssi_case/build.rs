//! Catallax surfaces from a corpus case, read exactly as written and posed.

use crate::pose::Pose;
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{
    BSplineSurface, Cone, Cylinder, Plane, Point3, RationalAtlas, RationalPatch, Sphere, Surface,
    Torus, Vector3,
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

fn axis(spec: &Fields<'_>, key: &str, tangent: bool) -> Result<[Rational; 3], String> {
    let tokens: [&RawValue; 3] =
        serde_json::from_str(field(spec, key)?).map_err(|e| format!("{key}: {e}"))?;
    if !tangent {
        return triple(tokens);
    }
    let binary = |token: &RawValue| {
        token
            .get()
            .parse::<f64>()
            .ok()
            .and_then(Rational::from_f64_exact)
            .ok_or_else(|| format!("{key} holds a non-finite number"))
    };
    let [x, y, z] = tokens;
    Ok([binary(x)?, binary(y)?, binary(z)?])
}

pub fn cone_slope(spec: &Fields<'_>, tangent: bool) -> Result<Rational, String> {
    if tangent {
        let [x, _, z] = axis(spec, "xaxis", true)?;
        return x
            .abs()
            .checked_div(&z.abs())
            .ok_or_else(|| "tangent cone xaxis has no vertical component".into());
    }
    let slope = scalar(spec, "half_angle_deg")?
        .to_f64_nearest()
        .to_radians()
        .tan();
    Rational::parse(&slope.to_string()).map_err(|e| format!("cone slope: {e:?}"))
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
    tangent: bool,
) -> Result<(Point3, Vector3, Vector3), String> {
    let o = pose.point(&axis(spec, origin, false)?);
    let x = pose.direction(&axis(spec, "xaxis", tangent)?);
    let y = pose.direction(&axis(spec, "yaxis", tangent)?);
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
    tangent: bool,
    dec: &mut Decider,
) -> Result<Surface, BuildError> {
    let kind: &str =
        serde_json::from_str(field(spec, "type")?).map_err(|e| format!("surface type: {e}"))?;
    let length =
        |key: &str| -> Result<Real, String> { Ok(pose.length(&scalar(spec, key)?).into()) };
    Ok(match kind {
        "plane" => {
            let (o, x, z) = frame(spec, "origin", pose, false)?;
            Surface::Plane(Plane::new(o, z, x, dec)?)
        }
        "cylinder" => {
            let (o, x, z) = frame(spec, "origin", pose, false)?;
            Surface::Cylinder(Cylinder::new(o, z, length("radius")?, x, dec)?)
        }
        "cone" => {
            let (apex, x, z) = frame(spec, "apex", pose, tangent)?;
            let slope = cone_slope(spec, tangent)?;
            Surface::Cone(Cone::new(apex, z, slope.into(), x, dec)?)
        }
        "sphere" => {
            let (c, x, z) = frame(spec, "center", pose, false)?;
            Surface::Sphere(Sphere::new(c, length("radius")?, z, x, dec)?)
        }
        "torus" => {
            let (c, x, z) = frame(spec, "center", pose, false)?;
            Surface::Torus(Torus::new(c, z, length("R")?, length("r")?, x, dec)?)
        }
        "nurbs" => nurbs(spec, pose, dec)?,
        other => return Err(BuildError::Input(format!("unknown surface type {other}"))),
    })
}

fn nurbs(spec: &Fields<'_>, pose: &Pose, dec: &mut Decider) -> Result<Surface, BuildError> {
    let degree =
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
        return Err(BuildError::Input(
            "control net size does not match nu * nv".into(),
        ));
    }
    let mut homogeneous = Vec::with_capacity(points.len());
    for (p, w) in points.iter().zip(&weights) {
        let posed = pose.point(p);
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
