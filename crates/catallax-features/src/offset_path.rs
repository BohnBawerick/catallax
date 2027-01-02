//! Offsets of a path along a direction (RECIPE.md section 4.27).
//!
//! Every segment becomes exact rational Bezier spans: a line one span, an arc
//! one or two rational quadratic spans through a rational point of its circle,
//! a spline its own spans. Each span's offset is fitted and proved within the
//! tolerance by [`catallax_shapes::curve_offset`]. Where two spans meet, one
//! join point is proved within an eighth of the tolerance of both offsets and
//! shared. At a corner the offsets leave a gap on one side, which an arc about
//! the corner closes, and cross on the other, where both are cut at the
//! crossing.

use catallax_numbers::{Decider, Rational, Refusal, Sign};
use catallax_recipe::{ElementId, Number, PathSegment, Point3, Vector3};
use catallax_shapes::curve_offset::{self, OffsetSpan};

use crate::sweep::{Path, PathCurve};

type P = [Rational; 3];

/// What an offset path built.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OffsetChecks {
    /// Fitted cubic pieces, over every spline and arc segment.
    pub pieces: usize,
    /// Corners closed by an arc.
    pub rounded_corners: usize,
    /// Corners where both offsets were cut at their crossing.
    pub trimmed_corners: usize,
    /// The largest distance from the true offset at the binary64 check
    /// points, in millimetres. The proved bound is the tolerance.
    pub max_sample_error_mm: f64,
}

/// An offset path in recipe terms: its start and segments.
#[derive(Clone, Debug)]
pub struct OffsetPath {
    /// Where the first segment starts.
    pub start: Point3,
    /// The segments, in order.
    pub segments: Vec<PathSegment>,
    /// What was built.
    pub checks: OffsetChecks,
}

/// The tolerance of an `offset_path` step that states none: a thousandth of
/// a millimetre.
pub fn default_tolerance() -> Rational {
    Rational::from_ratio(1, 1000).expect("a thousand")
}

/// The offset of the path that `start` and `segments` define, in recipe
/// terms, along `direction` by `distance` within `tolerance` (RECIPE.md
/// section 4.27). The path is checked as a `path` step's would be.
pub fn offset_recipe_path(
    start: &Point3,
    segments: &[PathSegment],
    direction: &Vector3,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<OffsetPath, Refusal> {
    let path = Path::new(start, segments)?;
    let direction = direction.0.each_ref().map(|c| c.value().clone());
    offset_path(&path, &direction, distance, tolerance, dec)
}

fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

fn sub(a: &P, b: &P) -> P {
    std::array::from_fn(|i| &a[i] - &b[i])
}
fn add(a: &P, b: &P) -> P {
    std::array::from_fn(|i| &a[i] + &b[i])
}
fn scale(a: &P, k: &Rational) -> P {
    std::array::from_fn(|i| &a[i] * k)
}
fn dot(a: &P, b: &P) -> Rational {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}
fn cross(a: &P, b: &P) -> P {
    [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ]
}
fn f64s(a: &P) -> [f64; 3] {
    a.each_ref().map(Rational::to_f64_nearest)
}
fn point3(p: &P) -> Point3 {
    Point3(p.each_ref().map(|x| Number::new(x.clone())))
}
fn half() -> Rational {
    Rational::from_ratio(1, 2).expect("two")
}

/// The component of `v` square to `d`, scaled by `|d|^2`.
fn square_to(v: &P, d: &P) -> P {
    sub(&scale(v, &dot(d, d)), &scale(d, &dot(v, d)))
}

/// One source span: its curve, its segment, its knot interval in the
/// segment's parameter and the part of it the offset keeps.
struct Span {
    curve: OffsetSpan,
    segment: usize,
    knots: [Rational; 2],
    range: [Rational; 2],
    start: Option<P>,
    end: Option<P>,
}

/// How a source segment is offset.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Line,
    Curve,
}

/// The arc from `p` to `q` about `centre`, counterclockwise about `axis`,
/// as rational quadratic spans. The circle is parametrised through a rational
/// point `b` of it near the opposite of the arc's middle, so the arc's
/// points are rational at rational parameters.
fn arc_spans(centre: &P, axis: &P, p: &P, q: &P) -> Result<Vec<OffsetSpan>, Refusal> {
    let u = sub(p, centre);
    let v = cross(axis, &u);
    let r2 = dot(&u, &u);
    let a2 = dot(axis, axis);
    let to_q = sub(q, centre);
    // The arc's angle, for placing b only.
    let (uf, qf, af) = (f64s(&u), f64s(&to_q), f64s(axis));
    let alen = (af[0] * af[0] + af[1] * af[1] + af[2] * af[2]).sqrt();
    let c = [
        uf[1] * qf[2] - uf[2] * qf[1],
        uf[2] * qf[0] - uf[0] * qf[2],
        uf[0] * qf[1] - uf[1] * qf[0],
    ];
    let sin = (c[0] * af[0] + c[1] * af[1] + c[2] * af[2]) / alen;
    let cos = uf[0] * qf[0] + uf[1] * qf[1] + uf[2] * qf[2];
    let mut theta = sin.atan2(cos);
    if theta <= 0.0 {
        theta += std::f64::consts::TAU;
    }
    // A rational rotation by about theta / 2 + pi: quaternion (w, x axis).
    let psi = theta / 2.0 + std::f64::consts::PI;
    let w = curve_offset::round_to_grid((psi / 2.0).cos(), 30);
    let x = curve_offset::round_to_grid((psi / 2.0).sin() / alen, 30);
    let norm = &(&w * &w) + &(&(&x * &x) * &a2);
    let alpha_b = (&(&w * &w) - &(&(&x * &x) * &a2))
        .checked_div(&norm)
        .expect("nonzero quaternion");
    let beta_b = (&(&Rational::from_i64(2) * &w) * &x)
        .checked_div(&norm)
        .expect("nonzero quaternion");
    // m of a point (alpha, beta) of the ellipse alpha^2 + a2 beta^2 = 1.
    let m_of = |alpha: &Rational, beta: &Rational| -> Option<Rational> {
        let numerator = &(alpha * &beta_b) - &(beta * &alpha_b);
        let denominator = &(&(alpha * &alpha_b) + &(&(&a2 * beta) * &beta_b)) - &Rational::one();
        numerator.checked_div(&denominator)
    };
    let alpha_q = dot(&to_q, &u).checked_div(&r2).expect("nonzero radius");
    let beta_q = dot(&to_q, &v)
        .checked_div(&(&a2 * &r2))
        .expect("nonzero radius");
    let (Some(m_p), Some(m_q)) = (
        m_of(&Rational::one(), &Rational::zero()),
        m_of(&alpha_q, &beta_q),
    ) else {
        return Err(refuse(
            "offset.arc",
            "the arc's parametrisation point fell on its end",
        ));
    };
    let delta = &m_q - &m_p;
    // D(t) = D0 + m(t) D1 with m = m_p + t delta, as linear polynomials.
    let d_alpha = [
        &(-&alpha_b) - &(&(&m_p * &a2) * &beta_b),
        -&(&(&a2 * &beta_b) * &delta),
    ];
    let d_beta = [&(-&beta_b) + &(&m_p * &alpha_b), &alpha_b * &delta];
    let mul = |a: &[Rational; 2], b: &[Rational; 2]| -> [Rational; 3] {
        [
            &a[0] * &b[0],
            &(&a[0] * &b[1]) + &(&a[1] * &b[0]),
            &a[1] * &b[1],
        ]
    };
    let add3 = |a: &[Rational; 3], b: &[Rational; 3]| -> [Rational; 3] {
        std::array::from_fn(|i| &a[i] + &b[i])
    };
    let scale3 =
        |a: &[Rational; 3], k: &Rational| -> [Rational; 3] { std::array::from_fn(|i| &a[i] * k) };
    let weight = add3(
        &mul(&d_alpha, &d_alpha),
        &scale3(&mul(&d_beta, &d_beta), &a2),
    );
    // S = D . M b, linear.
    let s = [
        &(&d_alpha[0] * &alpha_b) + &(&(&a2 * &d_beta[0]) * &beta_b),
        &(&d_alpha[1] * &alpha_b) + &(&(&a2 * &d_beta[1]) * &beta_b),
    ];
    let two = Rational::from_i64(2);
    let alpha = add3(
        &scale3(&weight, &alpha_b),
        &scale3(&mul(&s, &d_alpha), &-&two),
    );
    let beta = add3(
        &scale3(&weight, &beta_b),
        &scale3(&mul(&s, &d_beta), &-&two),
    );
    // Monomial to Bernstein, degree two.
    let bern = |c: &[Rational; 3]| -> [Rational; 3] {
        [
            c[0].clone(),
            &c[0] + &(&c[1] * &half()),
            &(&c[0] + &c[1]) + &c[2],
        ]
    };
    let (wb, ab, bb) = (bern(&weight), bern(&alpha), bern(&beta));
    let controls: Vec<[Rational; 4]> = (0..3)
        .map(|i| {
            let x = add(
                &add(&scale(centre, &wb[i]), &scale(&u, &ab[i])),
                &scale(&v, &bb[i]),
            );
            [x[0].clone(), x[1].clone(), x[2].clone(), wb[i].clone()]
        })
        .collect();
    if controls[1][3].sign() == Sign::Positive {
        return Ok(vec![OffsetSpan::new(controls)?]);
    }
    // An arc of half a turn or more: its two halves each see less than a
    // right angle from b, so their middle weights are positive.
    halves(&controls)
}

/// The two halves of a rational quadratic span, by its blossom.
fn halves(controls: &[[Rational; 4]]) -> Result<Vec<OffsetSpan>, Refusal> {
    {
        let split = |cs: &[[Rational; 4]], a: Rational, b: Rational| -> Vec<[Rational; 4]> {
            let v = |u: &Rational| -> [Rational; 4] {
                let w = &Rational::one() - u;
                let mut row = cs.to_vec();
                while row.len() > 1 {
                    catallax_numbers::tick();
                    row = row
                        .windows(2)
                        .map(|p| std::array::from_fn(|k| &(&p[0][k] * &w) + &(&p[1][k] * u)))
                        .collect();
                }
                row.pop().expect("nonempty")
            };
            // The quadratic over [a, b]: its ends and the blossom f(a, b).
            let blossom = |a: &Rational, b: &Rational| -> [Rational; 4] {
                let (wa, wb) = (&Rational::one() - a, &Rational::one() - b);
                std::array::from_fn(|k| {
                    &(&(&(&wa * &wb) * &cs[0][k]) + &(&(&(&wa * b) + &(a * &wb)) * &cs[1][k]))
                        + &(&(a * b) * &cs[2][k])
                })
            };
            vec![v(&a), blossom(&a, &b), v(&b)]
        };
        let mid = half();
        let mut out = Vec::new();
        for (a, b) in [(Rational::zero(), mid.clone()), (mid, Rational::one())] {
            out.push(OffsetSpan::new(split(controls, a, b)).map_err(|_| {
                refuse(
                    "offset.arc",
                    "an arc of a turn or more has no rational quadratic halves",
                )
            })?);
        }
        Ok(out)
    }
}

/// The spans of a path, and each segment's id and kind.
type Spans = (Vec<Span>, Vec<(ElementId, Kind)>);

/// An exact circular arc as a rational quadratic spline segment, through the
/// same rational parametrisation as an arc span: a corner arc meets the
/// spline offsets beside it as one spline meets another.
fn arc_segment(
    id: ElementId,
    centre: &P,
    from: &P,
    to: &P,
    direction: &P,
) -> Result<PathSegment, Refusal> {
    let axis =
        if dot(&cross(&sub(from, centre), &sub(to, centre)), direction).sign() == Sign::Positive {
            direction.clone()
        } else {
            direction.each_ref().map(|x| -x)
        };
    let spans = arc_spans(centre, &axis, from, to)?;
    let mut controls: Vec<P> = Vec::new();
    let mut weights: Vec<Rational> = Vec::new();
    for (i, span) in spans.iter().enumerate() {
        for (j, h) in span.controls().iter().enumerate() {
            if i > 0 && j == 0 {
                continue;
            }
            controls.push(std::array::from_fn(|k| {
                h[k].checked_div(&h[3]).expect("positive weight")
            }));
            weights.push(h[3].clone());
        }
    }
    // The ends must be the corner's join points exactly.
    let last = controls.len() - 1;
    controls[0] = from.clone();
    controls[last] = to.clone();
    let mut knots = vec![Rational::zero(); 3];
    if spans.len() == 2 {
        knots.extend([half(), half()]);
    }
    knots.extend(std::iter::repeat_n(Rational::one(), 3));
    Ok(PathSegment::Spline {
        id,
        degree: 2,
        control_points: controls.iter().map(point3).collect(),
        weights: weights.into_iter().map(Number::new).collect(),
        knots: knots.into_iter().map(Number::new).collect(),
        corner_axis: None,
    })
}

/// The exact spans of every segment of the path, in order.
fn spans(path: &Path, dec: &mut Decider) -> Result<Spans, Refusal> {
    let mut out = Vec::new();
    let mut segments = Vec::new();
    for (index, (id, from, to, curve)) in path.curves().into_iter().enumerate() {
        let from: P = [from.x.clone(), from.y.clone(), from.z.clone()];
        let to: P = [to.x.clone(), to.y.clone(), to.z.clone()];
        let whole = [Rational::zero(), Rational::one()];
        let push = |out: &mut Vec<Span>, curve: OffsetSpan, knots: [Rational; 2]| {
            out.push(Span {
                curve,
                segment: index,
                knots,
                range: [Rational::zero(), Rational::one()],
                start: None,
                end: None,
            });
        };
        match curve {
            PathCurve::Line => {
                segments.push((id.clone(), Kind::Line));
                push(&mut out, OffsetSpan::line(&from, &to), whole);
            }
            PathCurve::Arc { centre, axis } => {
                segments.push((id.clone(), Kind::Curve));
                let centre: P = [centre.x.clone(), centre.y.clone(), centre.z.clone()];
                let axis: P = [axis.x.clone(), axis.y.clone(), axis.z.clone()];
                let halves = arc_spans(&centre, &axis, &from, &to)?;
                let n = halves.len() as i64;
                for (i, span) in halves.into_iter().enumerate() {
                    let i = i as i64;
                    let knots = [
                        Rational::from_ratio(i, n).expect("n > 0"),
                        Rational::from_ratio(i + 1, n).expect("n > 0"),
                    ];
                    push(&mut out, span, knots);
                }
            }
            PathCurve::Spline(segment) => {
                segments.push((id.clone(), Kind::Curve));
                let PathSegment::Spline {
                    degree,
                    control_points,
                    weights,
                    knots,
                    ..
                } = segment
                else {
                    unreachable!("a spline path curve holds a spline segment");
                };
                let curve = catallax_shapes::BSplineCurve::new(
                    *degree,
                    knots.iter().map(|k| k.value().clone()).collect(),
                    control_points
                        .iter()
                        .map(|p| {
                            catallax_shapes::RPoint3::new(
                                p.0[0].value().clone(),
                                p.0[1].value().clone(),
                                p.0[2].value().clone(),
                            )
                            .to_real()
                        })
                        .collect(),
                    weights
                        .iter()
                        .map(|w| catallax_numbers::Real::from(w.value().clone()))
                        .collect(),
                    dec,
                )?;
                let indices: Vec<(usize, [Rational; 2])> = curve
                    .spans()
                    .map(|(span, [a, b])| (span, [a.clone(), b.clone()]))
                    .collect();
                for (span, knots) in indices {
                    let homogeneous = curve.span_bezier_controls(span, dec)?;
                    let rational = |v: &catallax_numbers::Real| {
                        v.rational_ref().cloned().ok_or_else(|| {
                            refuse(
                                "offset.spline",
                                "a spline span's Bezier controls are not rational",
                            )
                        })
                    };
                    let mut controls = Vec::with_capacity(homogeneous.len());
                    for h in &homogeneous {
                        catallax_numbers::tick();
                        controls.push([
                            rational(&h[0])?,
                            rational(&h[1])?,
                            rational(&h[2])?,
                            rational(&h[3])?,
                        ]);
                    }
                    push(&mut out, OffsetSpan::new(controls)?, knots);
                }
            }
        }
    }
    Ok((out, segments))
}

/// The binary64 offset of a span and its derivative.
fn at64(span: &Span, u: f64, d: &[f64; 3], s: f64) -> ([f64; 3], [f64; 3]) {
    curve_offset::offset_at(&span.curve, u, d, s)
}

fn project(v: [f64; 3], e: &[[f64; 3]; 2]) -> [f64; 2] {
    [
        v[0] * e[0][0] + v[1] * e[0][1] + v[2] * e[0][2],
        v[0] * e[1][0] + v[1] * e[1][1] + v[2] * e[1][2],
    ]
}

/// Where the offsets of `a` near its end and of `b` near its start cross, seen
/// along `d`: the parameters on each, by Newton's method from the crossing of
/// their tangent lines.
fn crossing(a: &Span, b: &Span, d: &[f64; 3], s: f64) -> Option<(f64, f64)> {
    let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let n = d.map(|x| x / len);
    let seed = if n[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let e1 = {
        let c = [
            n[1] * seed[2] - n[2] * seed[1],
            n[2] * seed[0] - n[0] * seed[2],
            n[0] * seed[1] - n[1] * seed[0],
        ];
        let l = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        c.map(|x| x / l)
    };
    let e2 = [
        n[1] * e1[2] - n[2] * e1[1],
        n[2] * e1[0] - n[0] * e1[2],
        n[0] * e1[1] - n[1] * e1[0],
    ];
    let e = [e1, e2];
    let (mut t1, mut t2) = (1.0f64, 0.0f64);
    // Seed from the tangent lines at the two offset ends.
    {
        let (p1, v1) = at64(a, 1.0, d, s);
        let (p2, v2) = at64(b, 0.0, d, s);
        let (p1, v1, p2, v2) = (
            project(p1, &e),
            project(v1, &e),
            project(p2, &e),
            project(v2, &e),
        );
        let det = v1[0] * (-v2[1]) - v1[1] * (-v2[0]);
        if det.abs() > 0.0 {
            let r = [p2[0] - p1[0], p2[1] - p1[1]];
            let x = (r[0] * (-v2[1]) - r[1] * (-v2[0])) / det;
            let y = (v1[0] * r[1] - v1[1] * r[0]) / det;
            t1 = (1.0 + x).clamp(0.0, 1.0);
            t2 = y.clamp(0.0, 1.0);
        }
    }
    for _ in 0..80 {
        let (p1, v1) = at64(a, t1, d, s);
        let (p2, v2) = at64(b, t2, d, s);
        let (p1, v1, p2, v2) = (
            project(p1, &e),
            project(v1, &e),
            project(p2, &e),
            project(v2, &e),
        );
        let f = [p1[0] - p2[0], p1[1] - p2[1]];
        let det = v1[0] * (-v2[1]) - v1[1] * (-v2[0]);
        if det == 0.0 || !det.is_finite() {
            return None;
        }
        let dx = (f[0] * (-v2[1]) - f[1] * (-v2[0])) / det;
        let dy = (v1[0] * f[1] - v1[1] * f[0]) / det;
        t1 -= dx;
        t2 -= dy;
        if !(t1.is_finite() && t2.is_finite()) {
            return None;
        }
        if dx.abs() < 1e-15 && dy.abs() < 1e-15 {
            break;
        }
    }
    let (p1, _) = at64(a, t1, d, s);
    let (p2, _) = at64(b, t2, d, s);
    let gap = project([p1[0] - p2[0], p1[1] - p2[1], p1[2] - p2[2]], &e);
    let scale = 1.0 + p1.iter().map(|x| x.abs()).fold(0.0, f64::max);
    ((0.0..1.0).contains(&t1)
        && t1 > 0.0
        && (0.0..1.0).contains(&t2)
        && t2 > 0.0
        && gap[0].hypot(gap[1]) <= 1e-9 * scale)
        .then_some((t1, t2))
}

/// The offset of `path` along `direction` by `distance`, within `tolerance`
/// (RECIPE.md section 4.27).
pub fn offset_path(
    path: &Path,
    direction: &P,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<OffsetPath, Refusal> {
    if distance.is_zero() || direction.iter().all(Rational::is_zero) {
        return Err(refuse(
            "offset.input",
            "an offset needs a nonzero distance and direction",
        ));
    }
    if tolerance.sign() != Sign::Positive || *tolerance >= distance.abs() {
        return Err(refuse(
            "offset.tolerance",
            "the tolerance must be positive and less than the distance",
        ));
    }
    let (mut spans, segments) = spans(path, dec)?;
    if spans.is_empty() {
        return Err(refuse("offset.input", "an empty path has no offset"));
    }
    let d64 = f64s(direction);
    let s64 = distance.to_f64_nearest();
    let eta = tolerance
        .checked_div(&Rational::from_i64(8))
        .expect("eight");
    let k = curve_offset::grid_exponent(tolerance);
    for span in &spans {
        curve_offset::certify_regular(
            &span.curve,
            [&Rational::zero(), &Rational::one()],
            direction,
            distance,
            dec,
        )?;
    }
    let n = spans.len();
    let first = spans[0].curve.point(&Rational::zero());
    let last = spans[n - 1].curve.point(&Rational::one());
    let closed = first == last && n > 1;
    let proved = |span: &Span, u: &Rational, at: &P, dec: &mut Decider| -> Result<(), Refusal> {
        if curve_offset::certify_point(&span.curve, u, at, direction, distance, &eta, dec)? {
            Ok(())
        } else {
            Err(refuse(
                curve_offset::OFFSET_NOT_CERTIFIED,
                "a join of the offset was not proved within the tolerance",
            ))
        }
    };
    let mut checks = OffsetChecks::default();
    // Corner arcs to insert before a span: (centre, start, end).
    let mut arcs: Vec<Option<(P, P, P)>> = vec![None; n];
    let joins = if closed { n } else { n - 1 };
    for j in 0..joins {
        dec.check_deadline()?;
        let (ia, ib) = (j, (j + 1) % n);
        let ta = spans[ia].curve.end_tangent(true);
        let tb = spans[ib].curve.end_tangent(false);
        let (Some(ta), Some(tb)) = (ta, tb) else {
            return Err(refuse(
                curve_offset::OFFSET_ALONG_DIRECTION,
                "a path segment has no tangent at its end",
            ));
        };
        let (pa, pb) = (square_to(&ta, direction), square_to(&tb, direction));
        let turn = dot(&cross(&pa, &pb), direction);
        let along = dot(&pa, &pb);
        let corner = spans[ia].curve.point(&Rational::one());
        if turn.is_zero() {
            if along.sign() != Sign::Positive {
                return Err(refuse(
                    "offset.path-reverses",
                    "the path turns back on itself, so its offset has no join",
                ));
            }
            let (o, _) = at64(&spans[ia], 1.0, &d64, s64);
            let joint = curve_offset::round_point(o, k);
            proved(&spans[ia], &Rational::one(), &joint, dec)?;
            proved(&spans[ib], &Rational::zero(), &joint, dec)?;
            spans[ia].end = Some(joint.clone());
            spans[ib].start = Some(joint);
            continue;
        }
        if spans[ia].segment == spans[ib].segment {
            return Err(refuse(
                "offset.spline-corner",
                "a spline turns at an inner knot; split it there into two segments",
            ));
        }
        if (&turn * distance).sign() == Sign::Positive {
            // A gap: an arc about the corner, from the offset of the end of
            // one to the offset of the start of the other.
            let (o1, _) = at64(&spans[ia], 1.0, &d64, s64);
            let (o2, _) = at64(&spans[ib], 0.0, &d64, s64);
            let q64 = f64s(&corner);
            let raw = curve_offset::round_point(std::array::from_fn(|i| o1[i] - q64[i]), k);
            let start = square_to(&raw, direction);
            let dd = dot(direction, direction);
            let start = scale(&start, &dd.recip().expect("nonzero direction"));
            let n1: [f64; 3] = std::array::from_fn(|i| (o1[i] - q64[i]) / s64);
            let n2: [f64; 3] = std::array::from_fn(|i| (o2[i] - q64[i]) / s64);
            let dlen = (d64[0] * d64[0] + d64[1] * d64[1] + d64[2] * d64[2]).sqrt();
            let c = [
                n1[1] * n2[2] - n1[2] * n2[1],
                n1[2] * n2[0] - n1[0] * n2[2],
                n1[0] * n2[1] - n1[1] * n2[0],
            ];
            let phi = ((c[0] * d64[0] + c[1] * d64[1] + c[2] * d64[2]) / dlen)
                .atan2(n1[0] * n2[0] + n1[1] * n2[1] + n1[2] * n2[2]);
            let w = curve_offset::round_to_grid((phi / 2.0).cos(), 40);
            let x = curve_offset::round_to_grid((phi / 2.0).sin() / dlen, 40);
            let norm = &(&w * &w) + &(&(&x * &x) * &dd);
            let end = scale(
                &add(
                    &scale(&start, &(&(&w * &w) - &(&(&x * &x) * &dd))),
                    &scale(
                        &cross(direction, &start),
                        &(&(&Rational::from_i64(2) * &w) * &x),
                    ),
                ),
                &norm.recip().expect("nonzero quaternion"),
            );
            let (j1, j2) = (add(&corner, &start), add(&corner, &end));
            proved(&spans[ia], &Rational::one(), &j1, dec)?;
            proved(&spans[ib], &Rational::zero(), &j2, dec)?;
            spans[ia].end = Some(j1.clone());
            spans[ib].start = Some(j2.clone());
            arcs[ib] = Some((corner, j1, j2));
            checks.rounded_corners += 1;
        } else {
            // A crossing: both offsets end there.
            let Some((t1, t2)) = crossing(&spans[ia], &spans[ib], &d64, s64) else {
                return Err(refuse(
                    "offset.corner-trim",
                    "the offsets of two segments do not cross near their corner, so one is used up",
                ));
            };
            let (u1, u2) = (
                curve_offset::round_to_grid(t1, 50),
                curve_offset::round_to_grid(t2, 50),
            );
            let (o1, _) = at64(&spans[ia], u1.to_f64_nearest(), &d64, s64);
            let (o2, _) = at64(&spans[ib], u2.to_f64_nearest(), &d64, s64);
            let joint =
                curve_offset::round_point(std::array::from_fn(|i| (o1[i] + o2[i]) / 2.0), k);
            let near = |span: &Span, u: &Rational, dec: &mut Decider| -> Result<bool, Refusal> {
                curve_offset::certify_point(&span.curve, u, &joint, direction, distance, &eta, dec)
            };
            if !near(&spans[ia], &u1, dec)? || !near(&spans[ib], &u2, dec)? {
                return Err(refuse(
                    "offset.corner-trim",
                    "the offsets cross at different heights along the direction",
                ));
            }
            if u1 <= spans[ia].range[0] || u2 >= spans[ib].range[1] {
                return Err(refuse(
                    "offset.corner-trim",
                    "a segment's offset is used up between two corners",
                ));
            }
            spans[ia].range[1] = u1;
            spans[ia].end = Some(joint.clone());
            spans[ib].range[0] = u2;
            spans[ib].start = Some(joint);
            checks.trimmed_corners += 1;
        }
    }
    if !closed {
        let (o, _) = at64(&spans[0], 0.0, &d64, s64);
        let start = curve_offset::round_point(o, k);
        proved(&spans[0], &Rational::zero(), &start, dec)?;
        spans[0].start = Some(start);
        let (o, _) = at64(&spans[n - 1], 1.0, &d64, s64);
        let end = curve_offset::round_point(o, k);
        proved(&spans[n - 1], &Rational::one(), &end, dec)?;
        spans[n - 1].end = Some(end);
    }
    // Fit every span, and gather the segments.
    let mut out = Vec::new();
    let mut taken: std::collections::BTreeSet<String> = segments
        .iter()
        .map(|(id, _)| id.as_str().to_string())
        .collect();
    let mut index = 0;
    while index < n {
        catallax_numbers::tick();
        let segment = spans[index].segment;
        let (id, kind) = &segments[segment];
        if index > 0
            && let Some((centre, from, to)) = arcs[index].take()
        {
            let mut name = format!("{}-corner", id.as_str());
            while taken.contains(&name) {
                catallax_numbers::tick();
                name.push('x');
            }
            taken.insert(name.clone());
            let name = ElementId::new(name).map_err(|e| refuse("offset.input", e.to_string()))?;
            out.push(arc_segment(name, &centre, &from, &to, direction)?);
        }
        let mut members = Vec::new();
        while index < n && spans[index].segment == segment {
            catallax_numbers::tick();
            members.push(index);
            index += 1;
        }
        let start_of = |i: usize| spans[i].start.clone().expect("every span start is joined");
        let end_of = |i: usize| spans[i].end.clone().expect("every span end is joined");
        if *kind == Kind::Line {
            let i = members[0];
            let (a, b) = (start_of(i), end_of(i));
            let chord = [
                a.clone(),
                add(
                    &a,
                    &scale(&sub(&b, &a), &Rational::from_ratio(1, 3).expect("three")),
                ),
                add(
                    &a,
                    &scale(&sub(&b, &a), &Rational::from_ratio(2, 3).expect("three")),
                ),
                b.clone(),
            ];
            let piece = spans[i]
                .curve
                .restricted(&spans[i].range[0], &spans[i].range[1]);
            if !curve_offset::certify_fit(&piece, &chord, direction, distance, tolerance, dec)? {
                return Err(refuse(
                    curve_offset::OFFSET_NOT_CERTIFIED,
                    "the offset of a line was not proved within the tolerance",
                ));
            }
            out.push(PathSegment::Line {
                id: id.clone(),
                to: point3(&b),
                corner_axis: None,
            });
            continue;
        }
        let mut controls: Vec<P> = Vec::new();
        let mut knots: Vec<Rational> = Vec::new();
        let mut last = Rational::zero();
        for &i in &members {
            let span = &spans[i];
            let fitted = curve_offset::fit_span(
                &span.curve,
                [&span.range[0], &span.range[1]],
                &start_of(i),
                &end_of(i),
                direction,
                distance,
                tolerance,
                dec,
            )?;
            checks.pieces += fitted.pieces.len();
            checks.max_sample_error_mm = checks.max_sample_error_mm.max(fitted.max_sample_error_mm);
            let width = &span.knots[1] - &span.knots[0];
            // Each piece starts at its node; the last node ends the span.
            for (piece, u) in fitted.pieces.iter().zip(&fitted.nodes) {
                catallax_numbers::tick();
                if controls.is_empty() {
                    controls.push(piece[0].clone());
                }
                controls.extend(piece[1..].iter().cloned());
                knots.push(&span.knots[0] + &(u * &width));
            }
            last = &span.knots[0] + &(fitted.nodes.last().expect("nodes") * &width);
        }
        knots.push(last);
        // Clamped cubic knots on [0, 1]: inner nodes three times, the ends four.
        let (ta, tb) = (knots[0].clone(), knots[knots.len() - 1].clone());
        let width = &tb - &ta;
        let unit = |t: &Rational| (t - &ta).checked_div(&width).expect("a segment has length");
        let mut vector = vec![Rational::zero(); 4];
        for t in &knots[1..knots.len() - 1] {
            vector.extend(std::iter::repeat_n(unit(t), 3));
        }
        vector.extend(std::iter::repeat_n(Rational::one(), 4));
        out.push(PathSegment::Spline {
            id: id.clone(),
            degree: 3,
            weights: vec![Number::from(1); controls.len()],
            control_points: controls.iter().map(point3).collect(),
            knots: vector.into_iter().map(Number::new).collect(),
            corner_axis: None,
        });
    }
    // A closed path's closing corner arc comes last.
    if let Some((centre, from, to)) = arcs[0].take() {
        let mut name = format!("{}-corner", segments[0].0.as_str());
        while taken.contains(&name) {
            catallax_numbers::tick();
            name.push('x');
        }
        let name = ElementId::new(name).map_err(|e| refuse("offset.input", e.to_string()))?;
        out.push(arc_segment(name, &centre, &from, &to, direction)?);
    }
    let start = spans[0]
        .start
        .clone()
        .expect("the first span starts somewhere");
    Ok(OffsetPath {
        start: point3(&start),
        segments: out,
        checks,
    })
}
