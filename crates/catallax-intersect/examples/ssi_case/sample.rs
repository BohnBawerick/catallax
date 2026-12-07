//! Polylines from Catallax curves, trimmed to both patches.

use crate::build::compare;
use crate::patch::{LinearPatch, dot, norm, sub};
use crate::pose::Pose;
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{Point3, Vector3};

/// One parametrised stretch of a curve, in the case's own frame.
pub struct Segment<'a> {
    pub at: Box<dyn Fn(f64) -> Result<[f64; 3], Refusal> + 'a>,
    pub range: [f64; 2],
}

pub enum LineClip {
    Empty,
    Point([f64; 3]),
    Segment(Segment<'static>, [Real; 2]),
}

pub fn finite_point(p: [f64; 3]) -> Result<[f64; 3], Refusal> {
    if p.iter().all(|x| x.is_finite()) {
        Ok(p)
    } else {
        Err(Refusal::new(
            "runner.sample-coordinate",
            "non-finite sample coordinate",
        ))
    }
}

impl Segment<'_> {
    fn evaluate(&self, t: f64) -> Result<[f64; 3], Refusal> {
        finite_point((self.at)(t)?)
    }
}

pub fn case_coordinates(
    point: &Point3,
    pose: &Pose,
    dec: &mut Decider,
) -> Result<[Rational; 3], Refusal> {
    let width = Rational::one().mul_pow2(-80);
    let values = pose.back_point_exact(point);
    let mut out = [Rational::zero(), Rational::zero(), Rational::zero()];
    for (value, out) in values.iter().zip(&mut out) {
        *out = if let Some(rational) = value.rational_ref() {
            rational.clone()
        } else {
            let ball = dec.enclose(value, &width)?;
            if ball.rad().mul_pow2(1) > width {
                return Err(Refusal::new(
                    "runner.sample-coordinate",
                    "clipped point could not be enclosed at sampling precision",
                ));
            }
            ball.mid()
        };
    }
    Ok(out)
}

pub enum LineDomain {
    Edge,
    Scene([f64; 3], f64),
}

pub fn clip_line<'p>(
    origin: &Point3,
    direction: &Vector3,
    patches: impl IntoIterator<Item = &'p LinearPatch>,
    domain: LineDomain,
    pose: &Pose,
    dec: &mut Decider,
) -> Result<LineClip, Refusal> {
    let mut range = match domain {
        LineDomain::Edge => [Some(Real::zero()), Some(Real::one())],
        LineDomain::Scene(..) => [None, None],
    };
    for patch in patches {
        if !patch.clip_line(origin, direction, &mut range, dec)? {
            return Ok(LineClip::Empty);
        }
    }
    if let LineDomain::Scene(center, radius) = domain
        && range.iter().any(Option::is_none)
    {
        let roundoff =
            center.into_iter().map(f64::abs).fold(radius, f64::max) * (8.0 * f64::EPSILON);
        let finite = |value| {
            Rational::from_f64_exact(value)
                .map(Real::from)
                .ok_or_else(|| {
                    Refusal::new("runner.sample-coordinate", "non-finite line search bounds")
                })
        };
        let [x, y, z] = center.map(finite);
        let center = Point3::new(x?, y?, z?);
        let dd = direction.norm_squared();
        let middle = center.minus(origin).dot(direction) / dd.clone();
        let half = finite(1.01 * radius + roundoff)? / dd.sqrt();
        range[0].get_or_insert_with(|| &middle - &half);
        range[1].get_or_insert_with(|| &middle + &half);
    }
    let [lo, hi] = range.map(|end| end.expect("bounded drawing interval"));
    let order = compare(dec, &lo, &hi)?;
    if order.is_gt() {
        return Ok(LineClip::Empty);
    }
    let start = case_coordinates(&origin.plus(&direction.scaled(&lo)), pose, dec)?;
    if order.is_eq()
        || direction
            .norm_squared()
            .rational_ref()
            .is_some_and(Rational::is_zero)
    {
        return finite_point(start.each_ref().map(Rational::to_f64_nearest)).map(LineClip::Point);
    }
    let end = case_coordinates(&origin.plus(&direction.scaled(&hi)), pose, dec)?;
    let delta = std::array::from_fn::<_, 3, _>(|i| &end[i] - &start[i]);
    Ok(LineClip::Segment(
        Segment {
            at: Box::new(move |t| {
                let t = Rational::from_f64_exact(t).expect("subdivision of [0, 1]");
                Ok(std::array::from_fn(|i| {
                    (&start[i] + &(&delta[i] * &t)).to_f64_nearest()
                }))
            }),
            range: [0.0, 1.0],
        },
        [lo, hi],
    ))
}

/// A curve as segments in order, closed or not.
pub struct Path<'a> {
    pub segments: Vec<Segment<'a>>,
    pub closed: bool,
}

#[derive(Clone, Copy)]
struct Sample {
    segment: usize,
    t: f64,
    p: [f64; 3],
}

/// How finely to sample: chord deviation and longest chord.
#[derive(Clone, Copy)]
pub struct Density {
    pub deviation: f64,
    pub chord: f64,
}

fn refine(
    s: &Segment<'_>,
    index: usize,
    a: Sample,
    b: Sample,
    density: Density,
    depth: u32,
    out: &mut Vec<Sample>,
) -> Result<(), Refusal> {
    let t = (a.t + b.t) / 2.0;
    if depth < 18 {
        let p = s.evaluate(t)?;
        let middle = [0, 1, 2].map(|i| (a.p[i] + b.p[i]) / 2.0);
        if norm(sub(p, middle)) > density.deviation || norm(sub(b.p, a.p)) > density.chord {
            let m = Sample {
                segment: index,
                t,
                p,
            };
            refine(s, index, a, m, density, depth + 1, out)?;
            return refine(s, index, m, b, density, depth + 1, out);
        }
    }
    out.push(b);
    Ok(())
}

fn samples(path: &Path<'_>, density: Density) -> Result<Vec<Sample>, Refusal> {
    let mut out = Vec::new();
    for (index, s) in path.segments.iter().enumerate() {
        let [lo, hi] = s.range;
        let start = (0..=16)
            .map(|k| {
                let t = lo + (hi - lo) * f64::from(k) / 16.0;
                Ok(Sample {
                    segment: index,
                    t,
                    p: s.evaluate(t)?,
                })
            })
            .collect::<Result<Vec<_>, Refusal>>()?;
        out.push(start[0]);
        for w in start.windows(2) {
            refine(s, index, w[0], w[1], density, 0, &mut out)?;
        }
    }
    Ok(out)
}

/// The boundary point between an inside and an outside sample.
fn crossing(
    s: &Segment<'_>,
    inside: &dyn Fn([f64; 3]) -> bool,
    a: Sample,
    b: Sample,
) -> Result<[f64; 3], Refusal> {
    let (mut tin, mut pin, mut tout) = if inside(a.p) {
        (a.t, a.p, b.t)
    } else {
        (b.t, b.p, a.t)
    };
    for _ in 0..60 {
        let t = (tin + tout) / 2.0;
        let p = s.evaluate(t)?;
        if inside(p) {
            (tin, pin) = (t, p);
        } else {
            tout = t;
        }
    }
    Ok(pin)
}

/// A polyline, and whether it is a loop. A loop's last point equals its first.
pub struct Line {
    pub points: Vec<[f64; 3]>,
    pub closed: bool,
}

/// The parts of a path inside both patches, as polylines.
pub fn trimmed(
    path: &Path<'_>,
    inside: &dyn Fn([f64; 3]) -> bool,
    density: Density,
) -> Result<Vec<Line>, Refusal> {
    let all = samples(path, density)?;
    let mut runs: Vec<Vec<[f64; 3]>> = Vec::new();
    let mut current = Vec::new();
    let mut previous: Option<(Sample, bool)> = None;
    for s in &all {
        let here = inside(s.p);
        if let Some((p, was)) = previous
            && p.segment == s.segment
            && was != here
        {
            current.push(crossing(&path.segments[s.segment], inside, p, *s)?);
        }
        if here {
            current.push(s.p);
        } else if !current.is_empty() {
            runs.push(std::mem::take(&mut current));
        }
        previous = Some((*s, here));
    }
    let whole = !all.is_empty() && all.iter().all(|s| inside(s.p));
    if !current.is_empty() {
        runs.push(current);
    }
    let first_in = all.first().is_some_and(|s| inside(s.p));
    let last_in = all.last().is_some_and(|s| inside(s.p));
    if path.closed && runs.len() >= 2 && first_in && last_in {
        let head = runs.remove(0);
        runs.last_mut().expect("two runs").extend(head);
    }
    if path.closed && whole {
        let run = &mut runs[0];
        let first = run[0];
        if norm(sub(first, run[run.len() - 1])) > 0.0 {
            run.push(first);
        }
    }
    Ok(runs
        .into_iter()
        .map(dedup)
        .filter(|r| r.len() >= 2)
        .map(|points| Line {
            points,
            closed: path.closed && whole,
        })
        .collect())
}

fn dedup(run: Vec<[f64; 3]>) -> Vec<[f64; 3]> {
    let mut out: Vec<[f64; 3]> = Vec::with_capacity(run.len());
    for p in run {
        if out.last().is_none_or(|q| norm(sub(p, *q)) > 1e-14) {
            out.push(p);
        }
    }
    out
}

fn closest_on_segment(p: [f64; 3], a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub(b, a);
    let dd = dot(d, d);
    let t = if dd > 0.0 {
        (dot(sub(p, a), d) / dd).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(sub(p, [0, 1, 2].map(|i| a[i] + t * d[i])))
}

/// Distance from a point to a polyline.
pub fn distance(p: [f64; 3], line: &[[f64; 3]]) -> f64 {
    line.windows(2)
        .map(|w| closest_on_segment(p, w[0], w[1]))
        .fold(f64::INFINITY, f64::min)
}

/// Splits polylines at a singular point, so each branch ends there. A loop
/// through the point becomes one open line with both ends at it.
pub fn split_at(lines: Vec<Line>, s: [f64; 3], tol: f64) -> Vec<Line> {
    let mut out = Vec::new();
    for line in lines {
        let points = &line.points;
        let ends = [points[0], points[points.len() - 1]];
        if !line.closed && ends.iter().any(|e| norm(sub(*e, s)) <= tol) {
            out.push(line);
            continue;
        }
        let nearest = points
            .windows(2)
            .enumerate()
            .map(|(i, w)| (closest_on_segment(s, w[0], w[1]), i))
            .fold((f64::INFINITY, 0), |a, b| if b.0 < a.0 { b } else { a });
        if nearest.0 > tol {
            out.push(line);
            continue;
        }
        let i = nearest.1;
        if line.closed {
            let mut turned = vec![s];
            turned.extend_from_slice(&points[i + 1..points.len() - 1]);
            turned.extend_from_slice(&points[..=i]);
            turned.push(s);
            out.push(Line {
                points: dedup(turned),
                closed: false,
            });
        } else {
            let mut head = points[..=i].to_vec();
            head.push(s);
            let mut tail = vec![s];
            tail.extend_from_slice(&points[i + 1..]);
            for part in [dedup(head), dedup(tail)] {
                if part.len() >= 2 {
                    out.push(Line {
                        points: part,
                        closed: false,
                    });
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const DENSITY: Density = Density {
        deviation: 1e-6,
        chord: 1e-2,
    };

    fn unit_circle() -> Path<'static> {
        Path {
            segments: vec![Segment {
                at: Box::new(|t: f64| Ok([t.cos(), t.sin(), 0.0])),
                range: [0.0, std::f64::consts::TAU],
            }],
            closed: true,
        }
    }

    fn ends(line: &Line) -> [[f64; 3]; 2] {
        [line.points[0], line.points[line.points.len() - 1]]
    }

    #[test]
    fn a_loop_cut_by_a_patch_edge_is_one_arc_ending_on_the_edge() {
        // The kept arc runs across the loop's start, so its two runs join.
        let lines = trimmed(&unit_circle(), &|p| p[0] >= 0.5, DENSITY).unwrap();
        assert_eq!(lines.len(), 1);
        assert!(!lines[0].closed);
        for end in ends(&lines[0]) {
            assert!(
                (end[0] - 0.5).abs() < 1e-12,
                "end {end:?} is off the edge x = 0.5"
            );
        }
    }

    #[test]
    fn a_failed_sample_refuses_the_whole_polyline() {
        let path = Path {
            segments: vec![Segment {
                at: Box::new(|t| {
                    if (t - 0.03125).abs() < f64::EPSILON {
                        return Err(Refusal::new("trace.test", "evaluation failed"));
                    }
                    Ok([t, 0.0, 0.0])
                }),
                range: [0.0, 1.0],
            }],
            closed: false,
        };
        assert!(matches!(trimmed(&path, &|_| true, DENSITY), Err(e) if e.code == "trace.test"));
    }

    #[test]
    fn a_loop_through_two_singular_points_becomes_two_branches_between_them() {
        let lines = trimmed(&unit_circle(), &|_| true, DENSITY).unwrap();
        assert!(lines.len() == 1 && lines[0].closed);
        let points = [[0.0, 1.0, 0.0], [0.0, -1.0, 0.0]];
        let lines = split_at(split_at(lines, points[0], 1e-6), points[1], 1e-6);
        assert_eq!(lines.len(), 2);
        for line in &lines {
            assert!(!line.closed);
            let [a, b] = ends(line);
            let at = |p: [f64; 3], q: [f64; 3]| norm(sub(p, q)) < 1e-12;
            assert!(
                (at(a, points[0]) && at(b, points[1])) || (at(a, points[1]) && at(b, points[0])),
                "branch {a:?} to {b:?} does not run between the two singular points"
            );
        }
    }
}
