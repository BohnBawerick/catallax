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
        other => return Err(BuildError::Input(format!("unknown surface type {other}"))),
    })
}

fn spline_closure(spec: &Fields<'_>, case: &str, name: &str) -> Result<Option<[bool; 2]>, String> {
    let flags = |key| {
        spec.get(key)
            .map(|raw| {
                serde_json::from_str::<[bool; 2]>(raw.get()).map_err(|e| format!("{key}: {e}"))
            })
            .transpose()
    };
    match (flags("periodic")?, flags("closed")?) {
        (Some(a), Some(b)) if a != b => {
            return Err("conflicting spline closure declarations".into());
        }
        (Some(closed), _) | (_, Some(closed)) => return Ok(Some(closed)),
        _ => {}
    }
    if name == "torus" || name.starts_with("torus R=") {
        return Ok(Some([true, true]));
    }
    if name == "sphere"
        || (name == "cylinder" && case != "c6n_cyl_vs_nurbscyl")
        || name.starts_with("ellipsoid a=")
    {
        return Ok(Some([true, false]));
    }
    if matches!(case, "y23_fig1a_two_loops_cross" | "y23_t2_ex5_two_loops")
        || name.starts_with("spool (closed tube)")
    {
        return Ok(Some([false, true]));
    }
    if matches!(
        name,
        "plane" | "sphere patch" | "cylinder 0-90" | "cylinder 90-180"
    ) || (name == "cylinder" && case == "c6n_cyl_vs_nurbscyl")
        || matches!(
            case,
            "y23_fig1c_boundary_triangle"
                | "y23_fig1d_two_quads"
                | "y23_fig1f_high_order_contact"
                | "y23_fig1g_three_points"
                | "y23_t2_ex1_tangent_line"
                | "y23_t2_ex2_tangential_curve"
                | "y23_t2_ex3_loop_two_curves"
                | "y23_t2_ex4_tangential_curve_saddle"
                | "y23_t2_ex6_loop_and_point"
                | "y23_t6_ex1_tangent_line"
                | "y23_t6_ex2_tangential_arc"
                | "y23_t6_ex3_two_crossing_curves"
                | "y23_t6_ex4_tangential_point"
                | "y23_t6_ex5_four_boundary_curves"
                | "y23_t6_ex6_four_boundary_curves"
        )
        || [
            "plane ",
            "plane,",
            "paraboloid ",
            "parabolic cylinder ",
            "saddle ",
            "z=",
            "z =",
            "front half of an elliptic barrel ",
        ]
        .iter()
        .any(|prefix| name.starts_with(prefix))
    {
        return Ok(Some([false, false]));
    }
    Ok(None)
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
    pub fn read(spec: &Fields<'_>, case: &str) -> Result<Option<Self>, String> {
        let kind: &str =
            serde_json::from_str(field(spec, "type")?).map_err(|e| format!("surface type: {e}"))?;
        if kind != "nurbs" {
            return Ok(None);
        }
        let label: String = spec
            .get("label")
            .map(|raw| serde_json::from_str(raw.get()).map_err(|e| format!("spline label: {e}")))
            .transpose()?
            .unwrap_or_default();
        let declared = spline_closure(spec, case, &label)?;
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
        Ok(Some(Self {
            degree,
            knots,
            count,
            points,
            weights,
            closed,
        }))
    }

    pub fn admit(self, pose: &Pose, pair: bool, dec: &mut Decider) -> Result<Surface, BuildError> {
        let Self {
            degree,
            knots,
            count,
            points,
            weights,
            closed,
        } = self;
        let mut homogeneous = Vec::with_capacity(points.len());
        for (p, w) in points.iter().zip(&weights) {
            let posed = pose.point(p);
            let [hx, hy, hz] = posed.each_ref().map(|c| Real::from(c * w));
            homogeneous.push([hx, hy, hz, Real::from(w.clone())]);
        }
        let carrier = BSplineSurface::from_homogeneous(degree, knots, count, homogeneous, dec)?;
        let patch_refusal = if !pair && !closed.contains(&true) {
            match RationalPatch::new(carrier.clone(), dec) {
                Ok(patch) => return Ok(Surface::BSpline(patch.into())),
                Err(refusal) => Some(refusal),
            }
        } else {
            None
        };
        let parts = RationalAtlas::partition(carrier, closed, dec).map_err(|error| {
            if matches!(
                error.code,
                "shapes.rational-atlas-open" | "shapes.rational-atlas-folded"
            ) {
                BuildError::Input(error.to_string())
            } else {
                BuildError::Refused(patch_refusal.clone().unwrap_or(error))
            }
        })?;
        let [atlas] = <[RationalAtlas; 1]>::try_from(parts).map_err(|_| {
            patch_refusal.map_or_else(
                || BuildError::Input("the spline patch is not one connected G1 face".into()),
                BuildError::Refused,
            )
        })?;
        let domain = atlas.source().domain();
        for (axis, side) in [SplineBoundary::UMin, SplineBoundary::VMin]
            .into_iter()
            .enumerate()
        {
            if closed[axis]
                && atlas.charts().iter().any(|chart| {
                    chart.patch().domain()[axis][0] == *domain[axis][0]
                        && chart.neighbor(side).is_none()
                })
            {
                return Err(BuildError::Input(format!(
                    "closed {} spline direction has an unjoined seam",
                    ["u", "v"][axis]
                )));
            }
        }
        Ok(Surface::BSpline(atlas.into()))
    }
}
