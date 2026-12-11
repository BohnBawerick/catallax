//! Runs one case of the public SSI corpus through Catallax's surface intersection.
//!
//! See `tools/ssi-corpus/README.md` for the runner contract and scoring workflow.

mod build;
mod patch;
mod pose;
mod sample;

use build::SurfaceKind;
use catallax_intersect::{Component, Contact, CurveForm, SurfacePair};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, StrictSign, with_operation_budget};
use catallax_shapes::{CurveId, GeomStore, Point3, PointDef, PointId, Vector3};
use patch::{LinearPatch, Patch, cross, unit};
use pose::Pose;
use sample::{Density, LineClip, LineDomain, Path, Segment};
use serde_json::{Value, json, value::RawValue};
use std::cell::LazyCell;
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
        singular: Vec<Point3>,
    },
}

/// A curve in the posed frame, closed form or traced.
enum Shape {
    Line { origin: Point3, direction: Vector3 },
    Curved(CurvedShape),
}

enum CurvedShape {
    Circle {
        c: [f64; 3],
        e: [[f64; 3]; 2],
        r: [f64; 2],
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
                origin: origin.clone(),
                direction: dir.clone(),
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
            return Ok(Shape::Curved(CurvedShape::Circle {
                c: point(center),
                e: [e0, e1],
                r: [r, r],
            }));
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
            return Ok(Shape::Curved(CurvedShape::Circle {
                c: point(center),
                e: [e0, e1],
                r,
            }));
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
            return Ok(Shape::Curved(CurvedShape::Hyperbola {
                c: point(center),
                a,
                b,
                semi,
                sign,
            }));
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
        CurveForm::PatchSection(_) | CurveForm::PatchPair(_) | CurveForm::Branch => None,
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
    Ok(Shape::Curved(CurvedShape::Traced {
        pieces: trace.pieces().to_vec(),
        closed,
    }))
}

fn drawing_error(error: Refusal) -> Refusal {
    Refusal::new("runner.drawing", error.to_string())
}

struct Intersection {
    kind: &'static str,
    exact: bool,
    drawing: Result<Answer, Refusal>,
}

fn intersect(
    specs: &[build::Fields<'_>; 2],
    pose: &Pose,
    kinds: &[SurfaceKind; 2],
    spline_pair: bool,
) -> Result<Intersection, Refusal> {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let mut ids = Vec::new();
    for (spec, kind) in specs.iter().zip(kinds) {
        let surface = match build::surface(spec, pose, kind, spline_pair, &mut dec) {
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
    let (kind, drawing) = match answer.value {
        SurfacePair::Disjoint => ("disjoint", Ok(Answer::Disjoint)),
        SurfacePair::Coincident { .. } => ("coincident", Ok(Answer::Coincident)),
        SurfacePair::Meets(components) => (
            "meets",
            (|| {
                let mut pieces = Vec::new();
                for component in components {
                    pieces.push(match component {
                        Component::Point { point: p } => Piece::Point(point(&geom.position(p))),
                        Component::Curve {
                            curve,
                            contact,
                            singular,
                        } => Piece::Curve {
                            shape: shape(&mut geom, curve, &mut dec)?,
                            contact,
                            singular: singular.iter().map(|&p| geom.position(p)).collect(),
                        },
                    });
                }
                Ok(Answer::Meets(pieces))
            })(),
        ),
    };
    Ok(Intersection {
        kind,
        exact,
        drawing,
    })
}

/// Curve segments in the case's own frame. `scene` is the smaller patch's
/// posed bounding ball, which bounds the needed part of an unbounded curve.
fn path<'a>(
    shape: &'a CurvedShape,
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
        CurvedShape::Circle { c, e, r } => single(
            Box::new(move |t| back(along(c, &[(e[0], r[0] * t.cos()), (e[1], r[1] * t.sin())]))),
            [0.0, tau],
            true,
        ),
        CurvedShape::Hyperbola {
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
        CurvedShape::Traced { ref pieces, closed } => Path {
            segments: pieces
                .iter()
                .map(|piece| Segment {
                    at: Box::new(move |t: f64| {
                        let t = Rational::from_f64_exact(t).expect("subdivision of [0, 1]");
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

type Drawing = (Vec<Value>, Vec<[f64; 3]>);

fn sample(
    answer: &Answer,
    patches: &[Patch; 2],
    specs: &[build::Fields<'_>; 2],
    pose: &Pose,
) -> Result<Drawing, Refusal> {
    let clip_patch = |i: usize| {
        LinearPatch::parse(&patches[i], &specs[i], pose)
            .map_err(|detail| Refusal::new("runner.clip-input", detail))
    };
    let linear = LazyCell::new(|| -> Result<_, Refusal> { Ok([clip_patch(0)?, clip_patch(1)?]) });
    let mut clip_dec = Decider::default();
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
    let both = |p: [f64; 3], linear_clipped| {
        patches[0].inside(p, linear_clipped) && patches[1].inside(p, linear_clipped)
    };
    let dec = Decider::default();
    let mut curves = Vec::new();
    let mut points = Vec::new();
    let duplicate_tol = 1e-9 * size;
    match answer {
        Answer::Disjoint => {}
        Answer::Coincident => {
            let boundary_error = || {
                Refusal::new(
                    "runner.coincident-form",
                    "coincident patch has no boundary renderer",
                )
            };
            let [Patch::Analytic(first), Patch::Analytic(second)] = patches else {
                return Err(boundary_error());
            };
            let edges = [
                first.boundary().ok_or_else(boundary_error)?,
                second.boundary().ok_or_else(boundary_error)?,
            ];
            // The overlap's boundary: each patch's edges inside the other.
            let mut drawn: Vec<Vec<[f64; 3]>> = Vec::new();
            let mut touches = Vec::new();
            for (i, (own, other)) in [(first, second), (second, first)].into_iter().enumerate() {
                for edge in &edges[i] {
                    let linear_clipped = own.edge_is_linear(edge);
                    let segment = if linear_clipped {
                        let linear = linear.as_ref().map_err(Clone::clone)?;
                        let (origin, direction) = linear[i]
                            .as_ref()
                            .expect("straight edge patch")
                            .edge_line(edge);
                        match sample::clip_line(
                            &origin,
                            &direction,
                            linear[1 - i].iter(),
                            LineDomain::Edge,
                            pose,
                            &mut clip_dec,
                        )? {
                            LineClip::Empty => continue,
                            LineClip::Point(p) => {
                                if both(p, true)
                                    && !touches
                                        .iter()
                                        .any(|&q| patch::norm(patch::sub(p, q)) <= duplicate_tol)
                                {
                                    touches.push(p);
                                }
                                continue;
                            }
                            LineClip::Segment(segment, _) => segment,
                        }
                    } else {
                        Segment {
                            at: Box::new(|w| Ok(own.edge_point(edge, w))),
                            range: [0.0, 1.0],
                        }
                    };
                    let edge_path = Path {
                        segments: vec![segment],
                        closed: false,
                    };
                    for line in
                        sample::trimmed(&edge_path, &|p| other.inside(p, linear_clipped), density)?
                    {
                        let line = line.points;
                        let repeated = line.iter().all(|p| {
                            drawn
                                .iter()
                                .any(|d| sample::distance(*p, d) <= duplicate_tol)
                        });
                        if !repeated {
                            drawn.push(line);
                        }
                    }
                }
            }
            points = touches;
            curves.extend(drawn.into_iter().map(|line| ("COINCIDENT", line)));
        }
        Answer::Meets(pieces) => {
            let mut add_point = |p, linear_clipped| {
                if both(p, linear_clipped) && !points.contains(&p) {
                    points.push(p);
                }
            };
            for piece in pieces {
                match piece {
                    Piece::Point(p) => {
                        let p = sample::finite_point(pose.back_point(*p))?;
                        add_point(p, false);
                    }
                    Piece::Curve {
                        shape,
                        contact,
                        singular,
                    } => {
                        let (path, clipped_range) = match shape {
                            Shape::Line { origin, direction } => {
                                let linear = linear.as_ref().map_err(Clone::clone)?;
                                let (segment, range) = match sample::clip_line(
                                    origin,
                                    direction,
                                    linear.iter().flatten(),
                                    LineDomain::Intersection,
                                    pose,
                                    &mut clip_dec,
                                )? {
                                    LineClip::Empty => continue,
                                    LineClip::Point(p) => {
                                        add_point(p, true);
                                        continue;
                                    }
                                    LineClip::Segment(segment, range) => (segment, range),
                                };
                                (
                                    Path {
                                        segments: vec![segment],
                                        closed: false,
                                    },
                                    Some(range),
                                )
                            }
                            Shape::Curved(shape) => (path(shape, pose, scene, &dec), None),
                        };
                        let linear_clipped = clipped_range.is_some();
                        let mut lines =
                            sample::trimmed(&path, &|p| both(p, linear_clipped), density)?;
                        for s in singular {
                            let s = if let (Shape::Line { origin, direction }, Some([lo, hi])) =
                                (shape, &clipped_range)
                            {
                                let t = s.minus(origin).dot(direction) / direction.norm_squared();
                                if build::compare(&mut clip_dec, &t, lo)?.is_lt()
                                    || build::compare(&mut clip_dec, &t, hi)?.is_gt()
                                {
                                    continue;
                                }
                                sample::case_coordinates(s, pose, &mut clip_dec)?
                                    .each_ref()
                                    .map(Rational::to_f64_nearest)
                            } else {
                                pose.back_point(point(s))
                            };
                            let s = sample::finite_point(s)?;
                            if both(s, linear_clipped) {
                                lines = sample::split_at(lines, s, 1e-3 * size);
                            }
                        }
                        let kind = match contact {
                            Contact::Crossing => "TRANSVERSAL",
                            Contact::Tangent => "TANGENT",
                        };
                        curves.extend(lines.into_iter().map(|line| (kind, line.points)));
                    }
                }
            }
        }
    }
    let coverage_tol = if matches!(answer, Answer::Coincident) {
        duplicate_tol
    } else {
        0.0
    };
    points.retain(|p| {
        !curves
            .iter()
            .any(|(_, line)| line.contains(p) || sample::distance(*p, line) <= coverage_tol)
    });
    let curves = curves
        .into_iter()
        .map(|(kind, line)| json!({"type": kind, "xyz": line}))
        .collect();
    Ok((curves, points))
}

struct Case<'a> {
    specs: [build::Fields<'a>; 2],
    patches: [Patch; 2],
    kinds: [SurfaceKind; 2],
    approximated_input: bool,
}

fn parse_case(text: &str) -> Result<Case<'_>, String> {
    let case: build::Fields<'_> = serde_json::from_str(text).map_err(|e| e.to_string())?;
    let id: &str =
        serde_json::from_str(build::field(&case, "id")?).map_err(|e| format!("case id: {e}"))?;
    let tangent = id == "c2_cones_tangent_ruling";
    let surfaces = build::field(&case, "surfaces")?;
    let [a, b]: [&RawValue; 2] = serde_json::from_str(surfaces).map_err(|e| e.to_string())?;
    let specs = [
        serde_json::from_str(a.get()).map_err(|e| e.to_string())?,
        serde_json::from_str(b.get()).map_err(|e| e.to_string())?,
    ];
    let kinds = [
        build::surface_kind(&specs[0], id, tangent)?,
        build::surface_kind(&specs[1], id, tangent)?,
    ];
    let patches = [Patch::parse(a, &kinds[0])?, Patch::parse(b, &kinds[1])?];
    let approximated_input = !tangent
        && kinds
            .iter()
            .any(|kind| matches!(kind, SurfaceKind::Cone(_)));
    Ok(Case {
        specs,
        patches,
        kinds,
        approximated_input,
    })
}

fn input_error(detail: &str) -> Value {
    failure(
        RUNNER_ERROR,
        "runner.input",
        detail,
        0.0,
        json!({"allowance": WORK_ALLOWANCE}),
    )
}

fn run(input: &str, pose: &Pose) -> Value {
    let Case {
        specs,
        patches,
        kinds,
        approximated_input,
    } = match parse_case(input) {
        Ok(case) => case,
        Err(e) => return input_error(&e),
    };
    let spline_pair = kinds
        .iter()
        .all(|kind| matches!(kind, SurfaceKind::Nurbs(_)));
    let as_given = Pose::named("as-given").expect("as-given pose");
    for kind in &kinds {
        if let SurfaceKind::Nurbs(spline) = kind
            && let Err(error) = spline.check_joins(&as_given, &mut Decider::default())
        {
            let mut catallax = json!({
                "pose": pose.name,
                "approximated_input": approximated_input,
                "allowance": WORK_ALLOWANCE,
            });
            return match error {
                build::BuildError::Input(detail) => {
                    failure(RUNNER_ERROR, "runner.input", &detail, 0.0, catallax)
                }
                build::BuildError::Refused(refusal) => {
                    catallax["refusal"] = json!(refusal.code);
                    failure(REFUSED, refusal.code, &refusal.detail, 0.0, catallax)
                }
            };
        }
    }
    let start = Instant::now();
    let (result, work) = with_operation_budget(WORK_ALLOWANCE, || {
        intersect(&specs, pose, &kinds, spline_pair)
    });
    let time_ms = start.elapsed().as_secs_f64() * 1e3;
    let mut catallax = json!({
        "pose": pose.name,
        "approximated_input": approximated_input,
        "work": work.used,
        "refunded_work": work.refunded,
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
            if status == REFUSED {
                catallax["refusal"] = json!(refusal.code);
            }
            failure(status, code, &refusal.detail, time_ms, catallax)
        }
        Ok(answer) => {
            catallax["exact"] = json!(answer.exact);
            catallax["answer"] = json!(answer.kind);
            let (curves, points) = match answer
                .drawing
                .and_then(|drawing| sample(&drawing, &patches, &specs, pose))
            {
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
    let out = match std::fs::read_to_string(&args[1]) {
        Ok(input) => run(&input, &pose),
        Err(error) => input_error(&error.to_string()),
    };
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
    fn graph_spline<const N: usize>(ys: [&str; N], heights: [&str; N]) -> String {
        let points = [0, 1]
            .into_iter()
            .flat_map(|x| {
                ys.into_iter()
                    .zip(heights)
                    .map(move |(y, z)| format!("[{x},{y},{z}]"))
            })
            .collect::<Vec<_>>()
            .join(",");
        let knots: Vec<_> = [0; N].into_iter().chain([1; N]).collect();
        let weights = vec![1; 2 * N];
        format!(
            r#"{{"type":"nurbs","degree":[1,{}],"nu":2,"nv":{N},
            "knots_u":[0,0,1,1],"knots_v":{knots:?},
            "points":[{points}],"weights":{weights:?}}}"#,
            N - 1
        )
    }

    #[test]
    fn a_positive_quartic_gap_is_disjoint_in_every_pose() {
        // z_A = 3v²; z_B = 3v² + (2v-1)^4 + 10^-17. The Bezier gap
        // controls alternate in sign, although the closed graphs never meet.
        let ys = ["0", "0.25", "0.5", "0.75", "1"];
        let a = graph_spline(ys, ["0", "0", "0.5", "1.5", "3"]);
        let b = graph_spline(
            ys,
            [
                "1.00000000000000001",
                "-0.99999999999999999",
                "1.50000000000000001",
                "0.50000000000000001",
                "4.00000000000000001",
            ],
        );
        for (a, b) in [(&a, &b), (&b, &a)] {
            let source = format!(r#"{{"id":"quartic-gap","surfaces":[{a},{b}]}}"#);
            for name in ["as-given", "moved", "turned", "scaled"] {
                let out = run(&source, &Pose::named(name).unwrap());
                assert_eq!(out["status"], ANSWERED, "{out}");
                assert_eq!(out["catallax"]["exact"], true, "{out}");
                assert_eq!(out["catallax"]["answer"], "disjoint", "{out}");
            }
        }
    }
    #[test]
    fn a_graph_gap_that_changes_sign_keeps_the_crossing() {
        let ys = ["0", "0.5", "1"];
        let a = graph_spline(ys, ["0", "0", "3"]);
        let b = graph_spline(ys, ["-1", "0", "4"]);
        let source = format!(r#"{{"id":"signed-gap","surfaces":[{a},{b}]}}"#);
        let out = run(&source, &Pose::named("as-given").unwrap());
        assert_eq!(out["status"], ANSWERED, "{out}");
        assert_eq!(out["catallax"]["exact"], true, "{out}");
        let curves = out["curves"].as_array().unwrap();
        assert_eq!(curves.len(), 1, "{out}");
        let xyz = curves[0]["xyz"].as_array().unwrap();
        for point in [[0.0, 0.5, 0.75], [1.0, 0.5, 0.75]] {
            assert!(
                [xyz.first().unwrap(), xyz.last().unwrap()]
                    .iter()
                    .any(|end| point
                        .iter()
                        .zip(end.as_array().unwrap())
                        .all(|(want, got)| (want - got.as_f64().unwrap()).abs() < 1e-9)),
                "{out}"
            );
        }
    }

    #[test]
    fn tangent_cones_use_the_written_axis_ratio() {
        for x in ["-0.3420201433256687", "0.3420201433256687"] {
            let source = format!(r#"{{"type":"cone","xaxis":[{x},0,0.9396926207859084]}}"#);
            let spec = serde_json::from_str(&source).unwrap();
            let SurfaceKind::Cone(slope) =
                build::surface_kind(&spec, "c2_cones_tangent_ruling", true).unwrap()
            else {
                panic!("expected a cone");
            };
            let expected = Rational::parse("3420201433256687/9396926207859084").unwrap();
            assert_eq!(slope, expected);
        }
    }

    #[test]
    fn distinct_clamped_corners_admit_an_unlabelled_open_spline() {
        let spline = json!({
            "type": "nurbs",
            "degree": [1, 1],
            "nu": 2,
            "nv": 2,
            "knots_u": [0, 0, 1, 1],
            "knots_v": [0, 0, 1, 1],
            "points": [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0]],
            "weights": [1, 1, 1, 1],
        });
        let plane = json!({
            "type": "plane",
            "origin": [0, 0, 1],
            "xaxis": [1, 0, 0],
            "yaxis": [0, 1, 0],
            "u": [0, 1],
            "v": [0, 1],
        });
        let source = json!({"id": "open-test", "surfaces": [spline, plane]}).to_string();
        let out = run(&source, &Pose::named("as-given").unwrap());
        assert_eq!(out["status_name"], "answered", "{out}");
        assert_eq!(out["catallax"]["answer"], "disjoint");
    }

    #[test]
    fn clipped_cone_apex_is_emitted_only_when_isolated() {
        let source = r#"{
            "id": "clipped-cone-apex",
            "surfaces": [
                {"type": "cone", "apex": [0, 0, 0], "xaxis": [1, 0, 0],
                 "yaxis": [0, 1, 0], "half_angle_deg": 30, "height": [0, 2]},
                {"type": "plane", "origin": [0, 0, 0], "xaxis": [1, 0, 0],
                 "yaxis": [0, 0, 1], "u": [-1, 1], "v": [-1, 0]}
            ]
        }"#;
        let out = run(source, &Pose::named("as-given").unwrap());
        assert_eq!(out["status"], ANSWERED, "{out}");
        assert_eq!(out["curves"], json!([]), "{out}");
        assert_eq!(out["points"], json!([[0.0, 0.0, 0.0]]), "{out}");

        let mut source: Value = serde_json::from_str(source).unwrap();
        source["surfaces"][1]["u"] = json!([0, 1]);
        source["surfaces"][1]["v"] = json!([0, 1]);
        let out = run(&source.to_string(), &Pose::named("as-given").unwrap());
        assert_eq!(out["status"], ANSWERED, "{out}");
        assert_eq!(out["points"], json!([]), "{out}");
        let curves = out["curves"].as_array().unwrap();
        assert_eq!(curves.len(), 1, "{out}");
        let xyz = curves[0]["xyz"].as_array().unwrap();
        let apex = json!([0.0, 0.0, 0.0]);
        assert!(
            xyz.first() == Some(&apex) || xyz.last() == Some(&apex),
            "{out}"
        );
    }

    #[test]
    fn unsupported_drawing_keeps_the_kernel_answer() {
        let source = r#"{
            "id": "parabola-drawing-test",
            "surfaces": [
                {"type": "cone", "apex": [0, 0, 0], "xaxis": [1, 0, 0],
                 "yaxis": [0, 1, 0], "half_angle_deg": 30, "height": [0, 4]},
                {"type": "plane", "origin": [0, 0, 1], "xaxis": [0.5773502691896257, 0, 1],
                 "yaxis": [0, 1, 0], "u": [-4, 4], "v": [-4, 4]}
            ]
        }"#;
        let out = run(source, &Pose::named("as-given").unwrap());
        assert_eq!(out["status_name"], "runner.drawing", "{out}");
        assert_eq!(out["catallax"]["answer"], "meets");
        assert_eq!(out["catallax"]["exact"], true);
        assert!(out["catallax"].get("refusal").is_none(), "{out}");
        assert_eq!(out["curves"], json!([]));
    }

    #[test]
    fn collapsed_spans_and_double_knots_report_input_errors_for_creases() {
        let creased = json!({
            "type": "nurbs",
            "degree": [1, 1],
            "nu": 4,
            "nv": 2,
            "knots_u": [0, 0, 1, 2, 3, 3],
            "knots_v": [0, 0, 1, 1],
            "points": [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0], [2, 0, 1], [2, 1, 1], [2, 0, 1], [2, 1, 1]],
            "weights": [1, 1, 1, 1, 1, 1, 1, 1],
        });
        let plane = json!({
            "type": "plane",
            "origin": [0, 0, 2],
            "xaxis": [1, 0, 0],
            "yaxis": [0, 1, 0],
            "u": [0, 2],
            "v": [0, 1],
        });
        let mut double_knot = creased.clone();
        double_knot["knots_u"] = json!([0, 0, 1, 1, 2, 2]);
        double_knot["points"] = json!([
            [0, 0, 0],
            [0, 1, 0],
            [1, 0, 0],
            [1, 1, 0],
            [1, 0, 0],
            [1, 1, 0],
            [2, 0, 1],
            [2, 1, 1],
        ]);
        for (spline, detail) in [
            (&creased, "the spline patch has a join that is not G1"),
            (&double_knot, "discontinuous internal knot"),
        ] {
            for surfaces in [[spline, spline], [&plane, spline], [spline, &plane]] {
                let source = json!({"id": "crease-test", "surfaces": surfaces}).to_string();
                for name in ["as-given", "moved", "turned", "scaled"] {
                    let out = run(&source, &Pose::named(name).unwrap());
                    assert_eq!(out["status"], RUNNER_ERROR, "{name}: {out}");
                    assert_eq!(out["status_name"], "runner.input", "{name}: {out}");
                    assert_eq!(out["detail"], detail);
                    assert!(out["catallax"].get("work").is_none(), "{name}: {out}");
                    assert!(out["catallax"].get("refusal").is_none(), "{name}: {out}");
                }
            }
        }
    }

    #[test]
    fn short_straight_overlaps_survive_trimming() {
        let plane = |yaxis, u, v| {
            json!({
                "type": "plane", "origin": [0, 0, 0], "xaxis": [1, 0, 0],
                "yaxis": yaxis, "u": u, "v": v,
            })
        };
        let crossing = [
            plane([0, 1, 0], [0.0, 1.0], [-100.0, 100.0]),
            plane([0, 0, 1], [0.999, 2.0], [-101.0, 101.0]),
        ];
        let coincidence = [
            plane([0, 1, 0], [-100.0, 100.0], [-1.0, 1.0]),
            plane([0, 1, 0], [0.999, 1.0], [-101.0, 101.0]),
        ];
        for (surfaces, count) in [(crossing, 1), (coincidence, 4)] {
            let input = json!({"id": "short-overlap", "surfaces": surfaces}).to_string();
            for name in ["as-given", "moved", "turned", "scaled"] {
                let out = run(&input, &Pose::named(name).unwrap());
                assert_eq!(out["status"], ANSWERED, "{name}: {out}");
                let curves = out["curves"].as_array().unwrap();
                assert_eq!(curves.len(), count, "{name}: {out}");
                for y in if count == 1 { &[0.0][..] } else { &[-1.0, 1.0] } {
                    assert!(
                        curves.iter().any(|curve| {
                            let xyz = curve["xyz"].as_array().unwrap();
                            let [first, last] = [&xyz[0], &xyz[xyz.len() - 1]];
                            let at = |point: &Value, x: f64| {
                                (point[0].as_f64().unwrap() - x).abs() < 1e-8
                                    && (point[1].as_f64().unwrap() - y).abs() < 1e-8
                                    && point[2].as_f64().unwrap().abs() < 1e-8
                            };
                            (at(first, 0.999) && at(last, 1.0))
                                || (at(last, 0.999) && at(first, 1.0))
                        }),
                        "{name}: missing the short edge at y={y}: {out}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_gap_between_plane_patches_produces_no_straight_curves() {
        let first = json!({
            "type": "plane", "origin": [0, 0, 0],
            "xaxis": [1, 0, 0], "yaxis": [0, 1, 0],
            "u": [0, 1], "v": [-100, 100],
        });
        for (yaxis, start, answer) in [
            ([0, 0, 1], 1.0000000015, "meets"),
            ([0, 1, 0], 1.0000000005, "coincident"),
        ] {
            let mut second = first.clone();
            second["yaxis"] = json!(yaxis);
            second["u"] = json!([start, 2]);
            second["v"] = json!([-101, 101]);
            let input = json!({"id": "line-gap", "surfaces": [first, second]}).to_string();
            for name in ["as-given", "moved", "turned", "scaled"] {
                let out = run(&input, &Pose::named(name).unwrap());
                assert_eq!(out["status"], ANSWERED, "{name}: {out}");
                assert_eq!(out["catallax"]["answer"], answer, "{name}: {out}");
                assert_eq!(out["curves"], json!([]), "{name}: {out}");
                assert_eq!(out["points"], json!([]), "{name}: {out}");
            }
        }
    }

    #[test]
    fn translated_parallel_gaps_stay_empty() {
        let first = r#"{"type":"plane","origin":[262144,0,0],"xaxis":[1,0,0],
            "yaxis":[0,1,0],"u":[1,2],"v":[0,2]}"#;
        let coincident = r#"{"type":"plane","origin":[262144,0,0],"xaxis":[1,0,0],
            "yaxis":[0,1,0],"u":[0,0.9999999995343387126922607421875],"v":[0,2]}"#;
        let crossing = r#"{"type":"plane","origin":[262144.9999999995343387126922607421875,0,0],
            "xaxis":[0,1,0],"yaxis":[0,0,1],"u":[0,2],"v":[0,2]}"#;
        for (second, answer) in [(coincident, "coincident"), (crossing, "meets")] {
            let input = format!(r#"{{"id":"parallel-gap","surfaces":[{first},{second}]}}"#);
            for name in ["as-given", "moved", "turned", "scaled"] {
                let out = run(&input, &Pose::named(name).unwrap());
                assert_eq!(out["status"], ANSWERED, "{name}: {out}");
                assert_eq!(out["catallax"]["answer"], answer, "{name}: {out}");
                assert_eq!(out["curves"], json!([]), "{name}: {out}");
                assert_eq!(out["points"], json!([]), "{name}: {out}");
            }
        }
    }

    #[test]
    fn straight_clipping_keeps_boundary_lines_and_point_contacts() {
        let first = json!({
            "type": "plane", "origin": [0, 0, 0],
            "xaxis": [1, 0, 0], "yaxis": [0, 1, 0],
            "u": [0, 2], "v": [0, 2],
        });
        let cross = |u| {
            json!({
                "type": "plane", "origin": [0, 0, 0],
                "xaxis": [0, 1, 0], "yaxis": [0, 0, 1], "u": u, "v": [-1, 1],
            })
        };
        let mut corner = first.clone();
        corner["u"] = json!([2, 3]);
        corner["v"] = json!([2, 3]);
        let mut rotated = first.clone();
        for plane in [&mut rotated, &mut corner] {
            plane["xaxis"] = json!([1, 1, 0]);
            plane["yaxis"] = json!([-1, 1, 0]);
        }
        for (first, second, contact) in [
            (&first, cross([0, 2]), None),
            (&first, cross([2, 3]), Some([0.0, 2.0, 0.0])),
            (&rotated, corner, Some([0.0, 2.0 * 2.0_f64.sqrt(), 0.0])),
        ] {
            let input = json!({"id": "boundary-contact", "surfaces": [first, second]}).to_string();
            for name in ["as-given", "moved", "turned", "scaled"] {
                let out = run(&input, &Pose::named(name).unwrap());
                let at = |p: &Value, target: [f64; 3]| {
                    target
                        .iter()
                        .enumerate()
                        .all(|(i, x)| (p[i].as_f64().unwrap() - x).abs() < 1e-10)
                };
                assert_eq!(out["status"], ANSWERED, "{name}: {out}");
                if let Some(expected) = contact {
                    let points = out["points"].as_array().unwrap();
                    assert_eq!(points.len(), 1, "{name}: {out}");
                    assert!(at(&points[0], expected), "{name}: {out}");
                    assert_eq!(out["curves"], json!([]), "{name}: {out}");
                } else {
                    let curves = out["curves"].as_array().unwrap();
                    assert_eq!(curves.len(), 1, "{name}: {out}");
                    let line = curves[0]["xyz"].as_array().unwrap();
                    for end in [[0.0, 0.0, 0.0], [0.0, 2.0, 0.0]] {
                        assert!(line.iter().any(|p| at(p, end)), "{name}: {out}");
                    }
                    assert_eq!(out["points"], json!([]), "{name}: {out}");
                }
            }
        }
    }

    #[test]
    fn exact_corner_contact_survives_rounded_coordinates() {
        let source = r#"{"id":"rounded-corner","surfaces":[
            {"type":"plane","origin":[134217728,134217728,0],"xaxis":[1,0,0],
             "yaxis":[0,1,0],"u":[0,1e-8],"v":[0,1e-8]},
            {"type":"plane","origin":[134217728,134217728,0],"xaxis":[1,0,0],
             "yaxis":[0,1,0],"u":[1e-8,1],"v":[1e-8,1]}]}"#;
        let out = run(source, &Pose::named("as-given").unwrap());
        assert_eq!(out["status"], ANSWERED, "{out}");
        assert_eq!(out["curves"], json!([]), "{out}");
        assert_eq!(
            out["points"],
            json!([[134217728.0, 134217728.0, 0.0]]),
            "{out}"
        );
    }

    #[test]
    fn near_parallel_line_starts_at_the_exact_clip_bound() {
        let source = r#"{"id":"near-parallel","surfaces":[
            {"type":"plane","origin":[0,0,0],"xaxis":[1,1,0],
             "yaxis":[-1,1,0],"u":[5e-19,1],"v":[-2,2]},
            {"type":"plane","origin":[0,0,0],"xaxis":[1,-0.999999999999999999,0],
             "yaxis":[0,0,1],"u":[-2,2],"v":[-1,1]}]}"#;
        let out = run(source, &Pose::named("as-given").unwrap());
        assert_eq!(out["status"], ANSWERED, "{out}");
        let curves = out["curves"].as_array().unwrap();
        assert_eq!(curves.len(), 1, "{out}");
        let xyz = curves[0]["xyz"].as_array().unwrap();
        let min_x = xyz
            .iter()
            .map(|p| p[0].as_f64().unwrap())
            .fold(f64::INFINITY, f64::min);
        assert!(
            (min_x - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-10,
            "{out}"
        );
    }

    #[test]
    fn exact_line_geometry_survives_cancellation() {
        let first = r#"{"type":"plane","origin":[10000000000000000,0,0],"xaxis":[1,0,0],
            "yaxis":[0,1,0],"u":[-10000000000000000,-9999999999999999],"v":[0,1]}"#;
        let corner = r#"{"type":"plane","origin":[0,0,0],"xaxis":[1,0,0],
            "yaxis":[0,1,0],"u":[1,2],"v":[1,2]}"#;
        let cross = r#"{"type":"plane","origin":[10000000000000000,0,0],"xaxis":[1,0,0],
            "yaxis":[0,0,1],"u":[-10000000000000000,-9999999999999999],"v":[-1,1]}"#;
        for name in ["as-given", "moved", "turned", "scaled"] {
            let pose = Pose::named(name).unwrap();
            let source = format!(r#"{{"id":"exact-corner","surfaces":[{first},{corner}]}}"#);
            let out = run(&source, &pose);
            assert_eq!(out["status"], ANSWERED, "{name}: {out}");
            assert_eq!(out["curves"], json!([]), "{name}: {out}");
            assert_eq!(out["points"], json!([[1.0, 1.0, 0.0]]), "{name}: {out}");

            let source = format!(r#"{{"id":"exact-segment","surfaces":[{first},{cross}]}}"#);
            let out = run(&source, &pose);
            assert_eq!(out["status"], ANSWERED, "{name}: {out}");
            assert_eq!(out["points"], json!([]), "{name}: {out}");
            let curves = out["curves"].as_array().unwrap();
            assert_eq!(curves.len(), 1, "{name}: {out}");
            let xyz = curves[0]["xyz"].as_array().unwrap();
            for endpoint in [0.0, 1.0] {
                assert!(
                    xyz.iter()
                        .any(|point| point == &json!([endpoint, 0.0, 0.0])),
                    "{name}: {out}"
                );
            }
        }
    }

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
        // The corpus declares closure through the surface's label.
        for (label, axis) in [("cylinder", "u"), ("spool (closed tube)", "v")] {
            let mut gapped = open.clone();
            gapped["label"] = json!(label);
            let source = json!({"id": "seam-test", "surfaces": [open, gapped]}).to_string();
            let out = run(&source, &Pose::named("as-given").unwrap());
            assert_eq!(out["status"], 3);
            assert_eq!(out["status_name"], "runner.input");
            assert_eq!(
                out["detail"],
                format!("closed {axis} spline direction has unequal exact end rows")
            );
        }
    }
}
