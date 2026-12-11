//! Scores the unproved candidates of `catallax-trace` on one case of the
//! public SSI corpus.
//!
//! This measures the ported tracer alone, the way the corpus measures
//! SMLib's. Nothing it writes is a Catallax answer: Catallax accepts a
//! traced candidate only after its own exact proofs, and
//! `examples/ssi_case` scores those answers. See
//! `tools/ssi-corpus/README.md`.
//!
//! usage: `ssi_candidates <case.json> gsi <tolerance> <out.json>`
//!
//! `CATALLAX_SSI_FIXES` is `all` (the default) for every ported fork fix,
//! `none` for the candidates of the pinned SMLib, or one of `wr74`, `wr75`,
//! `wr76`, `wr77` and `wr79` for that fix alone.

use catallax_trace::{
    extent::Extent2,
    spline::{BSplineCurve, BSplineSurface, ControlPoint},
    surface_curves::{CurveKind, IntersectionCurve},
    surface_eval::evaluate_point,
    surface_intersector::{Intersector, TraceFixes},
    vector::{Vector2, Vector3},
};
use serde_json::{Value, json};
use std::process::ExitCode;
use std::time::Instant;

/// The corpus scorer's success status.
const ANSWERED: i64 = 1000;
const FAILED: i64 = 2;
const UNSUPPORTED: i64 = 3;
/// Samples per curve.
const SAMPLES: usize = 2001;

fn numbers(value: &Value, what: &str) -> Result<Vec<f64>, String> {
    value
        .as_array()
        .ok_or_else(|| format!("{what} is not an array"))?
        .iter()
        .map(|v| {
            v.as_f64()
                .ok_or_else(|| format!("{what} holds a non-number"))
        })
        .collect()
}

fn vector(value: &Value, what: &str) -> Result<Vector3, String> {
    match numbers(value, what)?.as_slice() {
        [x, y, z] => Ok(Vector3::new(*x, *y, *z)),
        _ => Err(format!("{what} is not a 3D vector")),
    }
}

fn pair(value: &Value, what: &str) -> Result<[f64; 2], String> {
    match numbers(value, what)?.as_slice() {
        [a, b] => Ok([*a, *b]),
        _ => Err(format!("{what} is not a pair")),
    }
}

fn count(value: &Value, what: &str) -> Result<usize, String> {
    value
        .as_u64()
        .and_then(|n| usize::try_from(n).ok())
        .ok_or_else(|| format!("{what} is not a count"))
}

/// A surface the tracer takes as written: a NURBS net or a plane. The
/// other corpus kinds are analytic surfaces, which Catallax intersects in
/// closed form before any trace, so they return `None`.
fn surface(spec: &Value) -> Result<Option<(BSplineSurface, Extent2)>, String> {
    match spec["type"].as_str() {
        Some("nurbs") => {
            let degrees = [
                count(&spec["degree"][0], "degree")?,
                count(&spec["degree"][1], "degree")?,
            ];
            let counts = [count(&spec["nu"], "nu")?, count(&spec["nv"], "nv")?];
            let knots = [
                numbers(&spec["knots_u"], "knots_u")?,
                numbers(&spec["knots_v"], "knots_v")?,
            ];
            let weights = numbers(&spec["weights"], "weights")?;
            let net = spec["points"].as_array().ok_or("points is not an array")?;
            if net.len() != weights.len() {
                return Err("points and weights differ in length".into());
            }
            let mut points = Vec::with_capacity(net.len());
            for (point, weight) in net.iter().zip(&weights) {
                let p = vector(point, "control point")?;
                // Homogeneous storage, as Catallax's own proposal adapter.
                points.push(ControlPoint {
                    coordinates: [p.x * weight, p.y * weight, p.z * weight, *weight],
                });
            }
            let built = BSplineSurface::new(degrees, knots, counts, points)
                .map_err(|fault| format!("nurbs surface: {fault:?}"))?;
            let domain = match spec.get("domain") {
                // An optional trim box [u0, u1, v0, v1].
                Some(d) => match numbers(d, "domain")?.as_slice() {
                    [u0, u1, v0, v1] => {
                        Extent2::new(Vector2::new(*u0, *v0), Vector2::new(*u1, *v1))
                    }
                    _ => return Err("domain is not four numbers".into()),
                },
                None => built.natural_domain(),
            };
            Ok(Some((built, domain)))
        }
        Some("plane") => {
            let [u0, u1] = pair(&spec["u"], "u")?;
            let [v0, v1] = pair(&spec["v"], "v")?;
            let domain = Extent2::new(Vector2::new(u0, v0), Vector2::new(u1, v1));
            let built = BSplineSurface::plane(
                vector(&spec["origin"], "origin")?,
                vector(&spec["xaxis"], "xaxis")?,
                vector(&spec["yaxis"], "yaxis")?,
                Vector2::new(1.0, 1.0),
                domain,
            )
            .map_err(|fault| format!("plane: {fault:?}"))?;
            Ok(Some((built, domain)))
        }
        Some(_) => Ok(None),
        None => Err("a surface has no type".into()),
    }
}

fn kind_name(kind: CurveKind) -> &'static str {
    match kind {
        CurveKind::Unknown => "UNKNOWN",
        CurveKind::Touching => "TOUCHING",
        CurveKind::Crossing => "CROSSING",
        CurveKind::Tangent => "TANGENT",
        CurveKind::Coincident => "COINCIDENT",
        CurveKind::NearTangent => "NEAR_TANGENT",
        CurveKind::RegionBoundary => "REGION_BOUNDARY",
    }
}

fn xyz(p: Vector3) -> Value {
    json!([p.x, p.y, p.z])
}

fn samples(curve: &BSplineCurve) -> Vec<Vector3> {
    let natural = curve.natural_interval();
    (0..SAMPLES)
        .filter_map(|i| {
            let t = natural.min + (natural.max - natural.min) * (i as f64 / (SAMPLES - 1) as f64);
            curve.evaluate_point(t).ok()
        })
        .collect()
}

/// One candidate in the corpus runner's curve format: the 3D samples, and
/// each surface evaluated along its parameter curve.
fn curve_json(curve: &IntersectionCurve, surfaces: [&BSplineSurface; 2]) -> Value {
    let mut out = json!({
        "type": kind_name(curve.kind),
        "deviation": curve.deviation,
        "xyz": samples(&curve.curve).into_iter().map(xyz).collect::<Vec<_>>(),
    });
    for (s, uv_curve) in curve.uv_curves.iter().enumerate() {
        let uv = uv_curve.as_ref().map(samples).unwrap_or_default();
        let on_surface: Vec<Value> = uv
            .iter()
            .map(|p| {
                evaluate_point(surfaces[s], Vector2::new(p.x, p.y))
                    .map_or(json!([null, null, null]), xyz)
            })
            .collect();
        out[format!("uv{}", s + 1)] = uv.iter().map(|p| json!([p.x, p.y])).collect();
        out[format!("s{}_at_uv", s + 1)] = Value::Array(on_surface);
    }
    out
}

fn failure(status: i64, name: &str, detail: &str, time_ms: f64) -> Value {
    json!({
        "status": status,
        "status_name": name,
        "detail": detail,
        "time_ms": time_ms,
        "curves": [],
        "points": [],
    })
}

fn run(input: &str, tolerance: f64, fixes: TraceFixes) -> Value {
    let built = (|| -> Result<_, String> {
        let case: Value = serde_json::from_str(input).map_err(|e| e.to_string())?;
        let specs = case["surfaces"]
            .as_array()
            .filter(|s| s.len() == 2)
            .ok_or("the case does not hold two surfaces")?;
        Ok([surface(&specs[0])?, surface(&specs[1])?])
    })();
    let [(first, first_domain), (second, second_domain)] = match built {
        Err(detail) => return failure(UNSUPPORTED, "runner.input", &detail, 0.0),
        Ok([Some(a), Some(b)]) => [a, b],
        Ok(_) => {
            return failure(
                UNSUPPORTED,
                "runner.analytic-pair",
                "an analytic surface: Catallax answers it in closed form before any trace",
                0.0,
            );
        }
    };
    let start = Instant::now();
    let mut intersector = Intersector::new(&first, first_domain, &second, second_domain);
    intersector.approx_tolerance = tolerance;
    intersector.fixes = fixes;
    let result = intersector.do_intersection();
    let time_ms = start.elapsed().as_secs_f64() * 1e3;
    match result {
        Err(refusal) => failure(FAILED, "trace.failed", &format!("{refusal:?}"), time_ms),
        Ok(curves) => json!({
            "status": ANSWERED,
            "status_name": "candidates",
            "time_ms": time_ms,
            "curves": curves
                .iter()
                .map(|curve| curve_json(curve, [&first, &second]))
                .collect::<Vec<_>>(),
            "points": [],
        }),
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let tolerance = args.get(3).and_then(|t| t.parse::<f64>().ok());
    let (5, "gsi", Some(tolerance)) = (
        args.len(),
        args.get(2).map_or("", String::as_str),
        tolerance,
    ) else {
        eprintln!("usage: ssi_candidates <case.json> gsi <tolerance> <out.json>");
        return ExitCode::from(2);
    };
    let none = TraceFixes::default();
    let fixes = match std::env::var("CATALLAX_SSI_FIXES").as_deref() {
        Ok("all") | Err(_) => TraceFixes::all(),
        Ok("none") => none,
        Ok("wr74") => TraceFixes {
            contact_points: true,
            ..none
        },
        Ok("wr75") => TraceFixes {
            tangent_curves: true,
            ..none
        },
        Ok("wr76") => TraceFixes {
            tangent_curves_once: true,
            ..none
        },
        Ok("wr77") => TraceFixes {
            singular_splits: true,
            ..none
        },
        Ok("wr79") => TraceFixes {
            probation_loops: true,
            ..none
        },
        Ok(other) => {
            eprintln!("unknown CATALLAX_SSI_FIXES {other}: use all, none or one of wr74 to wr79");
            return ExitCode::from(2);
        }
    };
    let out = match std::fs::read_to_string(&args[1]) {
        Ok(input) => run(&input, tolerance, fixes),
        Err(error) => failure(UNSUPPORTED, "runner.input", &error.to_string(), 0.0),
    };
    match std::fs::write(&args[4], out.to_string()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("cannot write {}: {e}", args[4]);
            ExitCode::FAILURE
        }
    }
}
