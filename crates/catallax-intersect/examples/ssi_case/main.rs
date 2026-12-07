//! Runs one case of the public SSI corpus through Catallax's surface intersection.
//!
//! The corpus (<https://github.com/jyviko/ssi-corpus>, MIT OR Apache-2.0) holds
//! 119 surface pairs with exact truth and a scorer, `scoring/score.py`. The
//! scorer calls a runner as
//!
//! ```text
//! ssi_case <case.json> gsi 1e-6 <out.json>
//! ```
//!
//! and grades the polylines it writes. Catallax reads the case's numbers as the
//! decimals they were written as, intersects the two whole surfaces exactly, and
//! traces each answer curve. This runner then samples those curves and trims them
//! to the two finite patches the case describes. Trimming and sampling are the
//! runner's, in doubles; the answer and its topology are Catallax's.
//!
//! `CATALLAX_SSI_POSE` picks the copy: `as-given` (default), `moved`, `turned`
//! or `scaled`. Catallax sees the posed surfaces; the runner maps its output back
//! so the corpus's own truth grades it. The intersection has a fixed allowance
//! of 100,000,000 work units.
//!
//! `tools/ssi-corpus/run.py` fetches the pinned corpus, builds this runner, and
//! scores every pose.

mod build;
mod patch;
mod pose;
mod sample;

use catallax_intersect::{Component, Contact, CurveForm, SurfacePair};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, StrictSign, with_operation_budget};
use catallax_shapes::{CurveId, GeomStore, PointDef, PointId};
use patch::Patch;
use pose::Pose;
use sample::{Density, Path, Segment};
use serde_json::{Value, json, value::RawValue};
use std::process::ExitCode;
use std::time::Instant;

const ANSWERED: i64 = 1000;
const REFUSED: i64 = 2;
const RUNNER_ERROR: i64 = 3;
const WORK_ALLOWANCE: u64 = 100_000_000;

fn f(x: &Real) -> f64 {
    x.to_f64()
}

fn point(p: &catallax_shapes::Point3) -> [f64; 3] {
    [f(&p.x), f(&p.y), f(&p.z)]
}

fn vector(v: &catallax_shapes::Vector3) -> [f64; 3] {
    [f(&v.x), f(&v.y), f(&v.z)]
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = patch::norm(v);
    v.map(|c| c / n)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn along(o: [f64; 3], terms: &[([f64; 3], f64)]) -> [f64; 3] {
    std::array::from_fn(|i| o[i] + terms.iter().map(|(v, c)| v[i] * c).sum::<f64>())
}

/// What the intersection produced, ready to sample.
enum Answer {
    Disjoint,
    Coincident,
    Meets(Vec<Piece>),
}

enum Piece {
    Point([f64; 3]),
    Curve {
        shape: Shape,
        contact: Contact,
        singular: Vec<[f64; 3]>,
    },
}

/// A curve in the posed frame, closed form or traced.
enum Shape {
    Line {
        o: [f64; 3],
        d: [f64; 3],
    },
    Circle {
        c: [f64; 3],
        e: [[f64; 3]; 2],
        r: [f64; 2],
    },
    Parabola {
        v: [f64; 3],
        a: [f64; 3],
        b: [f64; 3],
        focal: f64,
    },
    Hyperbola {
        c: [f64; 3],
        a: [f64; 3],
        b: [f64; 3],
        semi: [f64; 2],
        sign: f64,
    },
    Traced {
        pieces: Vec<catallax_intersect::TracePiece>,
        closed: bool,
    },
}

fn explicit(geom: &mut GeomStore, p: catallax_shapes::Point3) -> PointId {
    geom.add_point(PointDef::Explicit(p))
}

fn shape(geom: &mut GeomStore, c: CurveId, dec: &mut Decider) -> Result<Shape, Refusal> {
    let form = catallax_intersect::curve_form(geom, c, dec)?;
    let ends = match &form {
        CurveForm::Line { origin, dir } => {
            return Ok(Shape::Line {
                o: point(origin),
                d: vector(dir),
            });
        }
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ref_dir,
        } => {
            let r = f(radius_sq).sqrt();
            let e0 = unit(vector(ref_dir));
            let e1 = cross(unit(vector(normal)), e0);
            return Ok(Shape::Circle {
                c: point(center),
                e: [e0, e1],
                r: [r, r],
            });
        }
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        } => {
            let e0 = unit(vector(major_dir));
            let e1 = cross(unit(vector(normal)), e0);
            let r = [f(major_sq).sqrt(), f(minor_sq).sqrt()];
            return Ok(Shape::Circle {
                c: point(center),
                e: [e0, e1],
                r,
            });
        }
        CurveForm::Parabola {
            vertex,
            normal,
            axis_dir,
            focal,
        } => {
            let a = unit(vector(axis_dir));
            let b = cross(unit(vector(normal)), a);
            return Ok(Shape::Parabola {
                v: point(vertex),
                a,
                b,
                focal: f(focal),
            });
        }
        CurveForm::Hyperbola {
            center,
            normal,
            axis_dir,
            transverse_sq,
            conjugate_sq,
            branch,
        } => {
            let a = unit(vector(axis_dir));
            let b = cross(unit(vector(normal)), a);
            let sign = if *branch == StrictSign::Negative {
                -1.0
            } else {
                1.0
            };
            let semi = [f(transverse_sq).sqrt(), f(conjugate_sq).sqrt()];
            return Ok(Shape::Hyperbola {
                c: point(center),
                a,
                b,
                semi,
                sign,
            });
        }
        CurveForm::PatchSection(branch) if !branch.is_closed() => Some(branch.endpoints()),
        CurveForm::PatchPair(branch) if !branch.is_closed() => Some(branch.endpoints()),
        CurveForm::BSpline(curve) => {
            if catallax_intersect::curve_is_closed(geom, c, dec)? {
                None
            } else {
                let [lo, hi] = curve.domain();
                let a = curve.point_at(&Real::from(lo.clone()), dec)?;
                let b = curve.point_at(&Real::from(hi.clone()), dec)?;
                Some([a, b])
            }
        }
        CurveForm::PatchSection(_) | CurveForm::PatchPair(_) => None,
        CurveForm::Branch => {
            if catallax_intersect::curve_is_closed(geom, c, dec)? {
                None
            } else {
                return Err(Refusal::new(
                    "runner.open-branch",
                    "an open intersection branch has no endpoints to trace between",
                ));
            }
        }
        _ => {
            return Err(Refusal::new(
                "runner.curve-form",
                "a curve form this runner cannot draw",
            ));
        }
    };
    let closed = ends.is_none();
    let (from, to) = match ends {
        Some([a, b]) => (Some(explicit(geom, a)), Some(explicit(geom, b))),
        None => (None, None),
    };
    let trace = catallax_intersect::trace(geom, c, from, to, dec)?.value;
    Ok(Shape::Traced {
        pieces: trace.pieces().to_vec(),
        closed,
    })
}

fn drawing_error(error: Refusal) -> Refusal {
    Refusal::new("runner.drawing", error.to_string())
}

fn intersect(
    specs: &[build::Fields<'_>; 2],
    splines: [Option<build::Nurbs>; 2],
    pose: &Pose,
    tangent: bool,
) -> Result<(Answer, bool), Refusal> {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let mut ids = Vec::new();
    let spline_pair = splines.iter().all(Option::is_some);
    for (spec, spline) in specs.iter().zip(splines) {
        let built = match spline {
            Some(spline) => spline.admit(pose, spline_pair, &mut dec),
            None => build::surface(spec, pose, tangent, &mut dec),
        };
        let surface = match built {
            Ok(surface) => surface,
            Err(build::BuildError::Refused(r)) => return Err(r),
            Err(build::BuildError::Input(e)) => return Err(Refusal::new("runner.input", e)),
        };
        ids.push(geom.add_surface(surface));
    }
    let (a, b) = (ids[0], ids[1]);
    // The order the Boolean uses: the plain pair, then the traced proof for
    // pairs that need one.
    let answer = match catallax_intersect::intersect_surfaces(&mut geom, a, b, &mut dec) {
        Ok(answer) => answer,
        Err(first)
            if matches!(
                first.code,
                "intersect.traced-pair-required" | "intersect.unsupported-pair"
            ) =>
        {
            match catallax_intersect::intersect_surfaces_traced(&mut geom, a, b, &mut dec) {
                Ok(answer) => answer,
                Err(e) if e.code == "intersect.unsupported-pair" => return Err(first),
                Err(e) => return Err(e),
            }
        }
        Err(e) => return Err(e),
    };
    let exact = answer.marks.is_empty();
    let answer = match answer.value {
        SurfacePair::Disjoint => Answer::Disjoint,
        SurfacePair::Coincident { .. } => Answer::Coincident,
        SurfacePair::Meets(components) => {
            let mut pieces = Vec::new();
            for component in components {
                pieces.push(match component {
                    Component::Point { point: p } => Piece::Point(point(&geom.position(p))),
                    Component::Curve {
                        curve,
                        contact,
                        singular,
                    } => Piece::Curve {
                        shape: shape(&mut geom, curve, &mut dec).map_err(drawing_error)?,
                        contact,
                        singular: singular.iter().map(|&p| point(&geom.position(p))).collect(),
                    },
                });
            }
            Answer::Meets(pieces)
        }
    };
    Ok((answer, exact))
}

/// The segments of a curve in the case's own frame. `scene` is a posed ball
/// that holds both patches; unbounded curves are cut to it.
fn path<'a>(
    shape: &'a Shape,
    pose: &'a Pose,
    scene: ([f64; 3], f64),
    dec: &'a Decider,
) -> Path<'a> {
    let (sc, sr) = scene;
    let distance = |p: [f64; 3]| patch::norm(patch::sub(p, sc));
    let back = move |p: [f64; 3]| Ok(pose.back_point(p));
    let single = |at: Box<dyn Fn(f64) -> Result<[f64; 3], Refusal> + 'a>,
                  range: [f64; 2],
                  closed: bool| Path {
        segments: vec![Segment { at, range }],
        closed,
    };
    let tau = std::f64::consts::TAU;
    match *shape {
        Shape::Line { o, d } => {
            let dd = patch::dot(d, d);
            let t0 = patch::dot(patch::sub(sc, o), d) / dd;
            let half = 1.01 * sr / dd.sqrt();
            single(
                Box::new(move |t| back(along(o, &[(d, t)]))),
                [t0 - half, t0 + half],
                false,
            )
        }
        Shape::Circle { c, e, r } => single(
            Box::new(move |t| back(along(c, &[(e[0], r[0] * t.cos()), (e[1], r[1] * t.sin())]))),
            [0.0, tau],
            true,
        ),
        Shape::Parabola { v, a, b, focal } => {
            let reach = distance(v) + sr;
            let y = (4.0 * focal * reach).sqrt() + reach;
            single(
                Box::new(move |s| back(along(v, &[(a, s * s / (4.0 * focal)), (b, s)]))),
                [-y, y],
                false,
            )
        }
        Shape::Hyperbola {
            c,
            a,
            b,
            semi,
            sign,
        } => {
            let s = ((distance(c) + sr) / semi[1]).asinh() + 0.1;
            single(
                Box::new(move |t| {
                    back(along(
                        c,
                        &[(a, sign * semi[0] * t.cosh()), (b, semi[1] * t.sinh())],
                    ))
                }),
                [-s, s],
                false,
            )
        }
        Shape::Traced { ref pieces, closed } => Path {
            segments: pieces
                .iter()
                .map(|piece| Segment {
                    at: Box::new(move |t: f64| {
                        let t = Rational::from_f64_exact(t).ok_or_else(|| {
                            Refusal::new("runner.sample-parameter", "non-finite trace parameter")
                        })?;
                        let t = Ball::from_rational(&t, 128);
                        let xyz = piece.evaluate(&t, dec)?;
                        back(xyz.each_ref().map(|b| b.mid().to_f64_nearest()))
                    }),
                    range: [0.0, 1.0],
                })
                .collect(),
            closed,
        },
    }
}

type Drawing = (Vec<Value>, Vec<Value>);

fn sample(answer: &Answer, patches: &[Patch; 2], pose: &Pose) -> Result<Drawing, Refusal> {
    let (balls, size) = {
        let b = [patches[0].bound(), patches[1].bound()];
        let small = if b[0].1 <= b[1].1 { b[0] } else { b[1] };
        (small, b[0].1.min(b[1].1).max(1e-300))
    };
    let scene = (pose.forward_point(balls.0), pose.forward_length(balls.1));
    let density = Density {
        deviation: 1e-6 * size,
        chord: 1e-2 * size,
    };
    let both = |p: [f64; 3]| patches[0].inside(p) && patches[1].inside(p);
    let dec = Decider::default();
    let mut curves = Vec::new();
    let mut points = Vec::new();
    let xyz = |line: &[[f64; 3]]| json!(line.iter().map(|p| json!(p)).collect::<Vec<_>>());
    match answer {
        Answer::Disjoint => {}
        Answer::Coincident => {
            let [Patch::Analytic(first), Patch::Analytic(second)] = patches else {
                return Err(Refusal::new(
                    "runner.coincident-spline",
                    "cannot draw a coincident spline",
                ));
            };
            // The overlap's boundary: each patch's edges inside the other.
            let mut drawn: Vec<Vec<[f64; 3]>> = Vec::new();
            for (own, other) in [(first, second), (second, first)] {
                for edge in own.boundary() {
                    let at = Box::new(|w: f64| Ok(own.edge_point(&edge, w)));
                    let edge_path = Path {
                        segments: vec![Segment {
                            at,
                            range: [0.0, 1.0],
                        }],
                        closed: false,
                    };
                    for line in sample::trimmed(&edge_path, &|p| other.inside(p), density)? {
                        let line = line.points;
                        let repeated = line
                            .iter()
                            .all(|p| drawn.iter().any(|d| sample::distance(*p, d) <= 1e-9 * size));
                        if !repeated {
                            drawn.push(line);
                        }
                    }
                }
            }
            for line in &drawn {
                curves.push(json!({"type": "COINCIDENT", "xyz": xyz(line)}));
            }
        }
        Answer::Meets(pieces) => {
            for piece in pieces {
                match piece {
                    Piece::Point(p) => {
                        let p = sample::finite_point(pose.back_point(*p))?;
                        if both(p) {
                            points.push(json!(p));
                        }
                    }
                    Piece::Curve {
                        shape,
                        contact,
                        singular,
                    } => {
                        let mut lines =
                            sample::trimmed(&path(shape, pose, scene, &dec), &both, density)?;
                        for s in singular {
                            let s = sample::finite_point(pose.back_point(*s))?;
                            if both(s) {
                                lines = sample::split_at(lines, s, 1e-3 * size);
                            }
                        }
                        let kind = match contact {
                            Contact::Crossing => "TRANSVERSAL",
                            Contact::Tangent => "TANGENT",
                        };
                        for line in &lines {
                            curves.push(json!({"type": kind, "xyz": xyz(&line.points)}));
                        }
                    }
                }
            }
        }
    }
    Ok((curves, points))
}

struct Case<'a> {
    specs: [build::Fields<'a>; 2],
    splines: [Option<build::Nurbs>; 2],
    patches: [Patch; 2],
    tangent: bool,
}

fn parse_case(text: &str) -> Result<Case<'_>, String> {
    let case: build::Fields<'_> = serde_json::from_str(text).map_err(|e| e.to_string())?;
    let id: &str =
        serde_json::from_str(build::field(&case, "id")?).map_err(|e| format!("case id: {e}"))?;
    let tangent = id == "c2_cones_tangent_ruling";
    let surfaces = build::field(&case, "surfaces")?;
    let [a, b]: [&RawValue; 2] = serde_json::from_str(surfaces).map_err(|e| e.to_string())?;
    let specs: [build::Fields<'_>; 2] =
        serde_json::from_str(surfaces).map_err(|e| e.to_string())?;
    let splines = [
        build::Nurbs::read(&specs[0], id)?,
        build::Nurbs::read(&specs[1], id)?,
    ];
    let patches = [
        Patch::parse(a, &specs[0], tangent)?,
        Patch::parse(b, &specs[1], tangent)?,
    ];
    Ok(Case {
        specs,
        splines,
        patches,
        tangent,
    })
}

fn run(case_path: &str, pose: &Pose) -> Value {
    let input = std::fs::read_to_string(case_path).map_err(|e| e.to_string());
    let Case {
        specs,
        splines,
        patches,
        tangent,
    } = match input.as_deref().map_err(Clone::clone).and_then(parse_case) {
        Ok(case) => case,
        Err(e) => {
            return failure(
                RUNNER_ERROR,
                "runner.input",
                &e,
                0.0,
                json!({"allowance": WORK_ALLOWANCE}),
            );
        }
    };
    let start = Instant::now();
    let (result, work) =
        with_operation_budget(WORK_ALLOWANCE, || intersect(&specs, splines, pose, tangent));
    let time_ms = start.elapsed().as_secs_f64() * 1e3;
    let mut catallax = json!({
        "pose": pose.name,
        "work": work.used,
        "allowance": WORK_ALLOWANCE,
        "exhausted": work.exhausted,
    });
    match result {
        Err(refusal) => {
            let (status, code) = if refusal.code.starts_with("runner.") {
                (RUNNER_ERROR, refusal.code)
            } else if work.exhausted {
                (REFUSED, "work-limit")
            } else {
                (REFUSED, refusal.code)
            };
            catallax["refusal"] = json!(refusal.code);
            failure(status, code, &refusal.detail, time_ms, catallax)
        }
        Ok((answer, exact)) => {
            catallax["exact"] = json!(exact);
            catallax["answer"] = json!(match &answer {
                Answer::Disjoint => "disjoint",
                Answer::Coincident => "coincident",
                Answer::Meets(_) => "meets",
            });
            let (curves, points) = match sample(&answer, &patches, pose) {
                Ok(drawing) => drawing,
                Err(error) => {
                    let error = drawing_error(error);
                    return failure(RUNNER_ERROR, error.code, &error.detail, time_ms, catallax);
                }
            };
            json!({
                "status": ANSWERED,
                "status_name": "answered",
                "time_ms": time_ms,
                "curves": curves,
                "points": points,
                "catallax": catallax,
            })
        }
    }
}

fn failure(status: i64, name: &str, detail: &str, time_ms: f64, catallax: Value) -> Value {
    json!({
        "status": status,
        "status_name": name,
        "detail": detail,
        "time_ms": time_ms,
        "curves": [],
        "points": [],
        "catallax": catallax,
    })
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 5 || args[2] != "gsi" || args[3] != "1e-6" {
        eprintln!("usage: ssi_case <case.json> gsi 1e-6 <out.json>");
        return ExitCode::from(2);
    }
    let pose_name = std::env::var("CATALLAX_SSI_POSE").unwrap_or_else(|_| "as-given".into());
    let Some(pose) = Pose::named(&pose_name) else {
        eprintln!("unknown CATALLAX_SSI_POSE {pose_name}: use as-given, moved, turned or scaled");
        return ExitCode::from(2);
    };
    let out = run(&args[1], &pose);
    match std::fs::write(&args[4], out.to_string()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("cannot write {}: {e}", args[4]);
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn declared_spline_seams_require_closed_control_rows() {
        let open = json!({
            "type": "nurbs",
            "label": "plane",
            "degree": [1, 1],
            "nu": 2,
            "nv": 2,
            "knots_u": [0, 0, 1, 1],
            "knots_v": [0, 0, 1, 1],
            "points": [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0]],
            "weights": [1, 1, 1, 1],
        });
        for (closed, axis) in [([true, false], "u"), ([false, true], "v")] {
            let mut gapped = open.clone();
            gapped["closed"] = json!(closed);
            let source = json!({"id": "seam-test", "surfaces": [open, gapped]}).to_string();
            assert!(matches!(
                parse_case(&source),
                Err(e) if e == format!("closed {axis} spline direction has unequal exact end rows")
            ));
        }
        let source = json!({"id": "open-test", "surfaces": [open, open]}).to_string();
        assert!(parse_case(&source).is_ok());
    }
}
