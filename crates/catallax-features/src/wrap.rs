//! Wrap a sketch onto a face of a body (RECIPE.md section 4.26).
//!
//! On a plane face the sketch moves along the face's normal, so the wrap is
//! exact: an emboss is the union with the outline extruded off the face, a
//! deboss the difference with the outline extruded into the body, and a
//! scribe imprints the outline.
//!
//! On a cylinder of radius R a sketch point at distance u across the axis
//! and w along it goes to the point at arc length u round the axis, at
//! height w. The angle u / R is in radians, so for a rational u other than
//! zero the wrapped point is not rational, and the build is numerical. Every
//! wrapped curve still lies exactly on its cylinder: its points are
//! O + w a + R ((1 - t^2) r + 2 t b) / (1 + t^2), with t the tangent of the
//! half angle. A sketch line along the axis wraps to a line and a line
//! square to it to an arc of a circle; any other curve is fitted, with t a
//! cubic of its parameter and the height a sextic over the same weight.

use crate::profile::{Arc, Profile};
use catallax_boolean::{BoolOp, boolean};
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_recipe::{Origin, OriginPattern, Role, StepId, Turn, WrapMode};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Circle, Curve, Cylinder, Line, Plane, Point3, PointDef, RPoint3,
    RVector3, RationalPatch, SplineSupport, Surface,
};
use catallax_topology::{
    BodyId, Edge, EdgeId, FaceId, Loop, Lump, Model, Sense, Shell, Vertex, VertexId,
};

type V2 = [f64; 2];
type V3 = [f64; 3];

fn refused(code: &'static str, detail: &'static str) -> Refusal {
    Refusal::new(code, detail)
}

fn f(r: &Rational) -> f64 {
    r.to_f64_nearest()
}

fn q(n: i64) -> Rational {
    Rational::from_i64(n)
}

/// The value rounded to a multiple of 2^-32.
fn round(x: f64) -> Result<Rational, Refusal> {
    let scaled = (x * 4_294_967_296.0).round();
    if !scaled.is_finite() || scaled.abs() > 9.0e18 {
        return Err(refused("wrap.fit", "a wrapped control is out of range"));
    }
    Ok(Rational::from_ratio(scaled as i64, 4_294_967_296).expect("power of two"))
}

fn dot3(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn v3(v: &RVector3) -> V3 {
    [f(&v.x), f(&v.y), f(&v.z)]
}

/// The one face of the body that the pattern names.
pub(crate) fn target(
    model: &Model,
    body: BodyId,
    pattern: &OriginPattern,
) -> Result<FaceId, Refusal> {
    let matching: Vec<_> = model
        .faces_of_body(body)
        .into_iter()
        .filter(|id| model.face_origins(*id).iter().any(|o| pattern.matches(o)))
        .collect();
    match matching.as_slice() {
        [face] => Ok(*face),
        _ => Err(refused(
            "wrap.face",
            "the wrap's face pattern must match exactly one face of the body",
        )),
    }
}

/// The exact wrap onto a plane face: the sketch moved along the face's
/// normal onto it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn planar(
    model: &mut Model,
    profile: &Profile,
    body: BodyId,
    face: FaceId,
    mode: WrapMode,
    height: Option<&Rational>,
    step: &StepId,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let definition = model.face(face).clone();
    let Surface::Plane(plane) = model.geom().surface(definition.surface).clone() else {
        unreachable!("a planar wrap's face is a plane");
    };
    let (Some(origin), Some(normal)) = (plane.origin.as_rational(), plane.normal.as_rational())
    else {
        return Err(refused(
            "wrap.face",
            "a wrap onto a plane needs a rational origin and normal",
        ));
    };
    let outward = if definition.sense == Sense::Same {
        normal
    } else {
        normal.scaled(&q(-1))
    };
    let sketch_normal = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    if !sketch_normal.cross(&outward).is_zero() {
        return Err(refused(
            "wrap.sketch-plane",
            "a wrap onto a plane needs a sketch plane parallel to it",
        ));
    }
    let base = crate::profile::rational_point(&profile.pose, &RPoint3::origin());
    let offset = outward.scaled(&(&origin.minus(&base).dot(&outward) / &outward.norm_squared()));
    let along = if sketch_normal.dot(&outward).sign() == Sign::Positive {
        q(1)
    } else {
        q(-1)
    };
    let mut moved = profile.clone();
    moved.pose.translation = catallax_shapes::Vector3::from(
        moved
            .pose
            .translation
            .as_rational()
            .ok_or_else(|| {
                refused(
                    "wrap.sketch-plane",
                    "a wrap onto a plane needs a sketch with a rational position",
                )
            })?
            .plus(&offset),
    );
    let (op, distance) = match (mode, height) {
        (WrapMode::Emboss, Some(h)) => (Some(BoolOp::Unite), &along * h),
        (WrapMode::Deboss, Some(h)) => (Some(BoolOp::Subtract), -(&along * h)),
        // A scribe imprints a prism standing on the face: where its walls
        // meet the face.
        (WrapMode::Scribe, None) => (None, along.clone()),
        _ => {
            return Err(refused(
                "wrap.height",
                "an emboss or a deboss needs a positive height, and a scribe none",
            ));
        }
    };
    let tool = crate::extrude::extrude_with_decider(model, &moved, step, &distance, None, dec)?;
    let answer = match op {
        Some(op) => boolean(model, body, tool, op, dec),
        None => catallax_boolean::imprint_body(model, body, tool, dec),
    };
    Ok(answer.map_err(|e| e.refusal)?.body)
}

/// A sketch segment in profile coordinates, in binary64.
enum Shape {
    Line(V2, V2),
    Arc {
        centre: V2,
        radius: f64,
        from: f64,
        turn: f64,
    },
    Bezier(Vec<V2>),
}

fn p2(p: &[Rational; 2]) -> V2 {
    [f(&p[0]), f(&p[1])]
}

impl Shape {
    fn of(s: &Arc) -> Self {
        if let Some(controls) = &s.bezier {
            let mut points: Vec<V2> = controls.iter().map(p2).collect();
            if points.first() != Some(&p2(&s.start)) {
                points.insert(0, p2(&s.start));
            }
            if points.last() != Some(&p2(&s.end)) {
                points.push(p2(&s.end));
            }
            Shape::Bezier(points)
        } else if let Some((c, radius_sq, turn)) = &s.circle {
            let centre = p2(c);
            let start = p2(&s.start);
            let end = p2(&s.end);
            let from = (start[1] - centre[1]).atan2(start[0] - centre[0]);
            let to = (end[1] - centre[1]).atan2(end[0] - centre[0]);
            let tau = std::f64::consts::TAU;
            let sweep = if s.full {
                tau
            } else {
                let d = if *turn == Turn::Ccw {
                    to - from
                } else {
                    from - to
                };
                let d = d.rem_euclid(tau);
                if d == 0.0 { tau } else { d }
            };
            Shape::Arc {
                centre,
                radius: f(radius_sq).sqrt(),
                from,
                turn: if *turn == Turn::Ccw { sweep } else { -sweep },
            }
        } else {
            Shape::Line(p2(&s.start), p2(&s.end))
        }
    }

    /// Point and derivative at parameter s; s may run a little past 0 and 1.
    fn at(&self, s: f64) -> (V2, V2) {
        match self {
            Shape::Line(a, b) => (
                [a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])],
                [b[0] - a[0], b[1] - a[1]],
            ),
            Shape::Arc {
                centre,
                radius,
                from,
                turn,
            } => {
                let angle = from + s * turn;
                (
                    [
                        centre[0] + radius * angle.cos(),
                        centre[1] + radius * angle.sin(),
                    ],
                    [-radius * turn * angle.sin(), radius * turn * angle.cos()],
                )
            }
            Shape::Bezier(points) => {
                let n = points.len() - 1;
                let mut work = points.clone();
                let mut derivative = [0.0; 2];
                for level in (1..=n).rev() {
                    if level == 1 {
                        derivative = [
                            n as f64 * (work[1][0] - work[0][0]),
                            n as f64 * (work[1][1] - work[0][1]),
                        ];
                    }
                    for i in 0..level {
                        work[i] = [
                            work[i][0] + s * (work[i + 1][0] - work[i][0]),
                            work[i][1] + s * (work[i + 1][1] - work[i][1]),
                        ];
                    }
                }
                (work[0], derivative)
            }
        }
    }
}

/// A segment of a profile as a point at a share of the way along it, with the
/// segment's names.
pub(crate) type Share = (
    Box<dyn Fn(f64) -> [f64; 2]>,
    Vec<catallax_recipe::ElementId>,
);

/// The loops of a profile, each with whether it bounds a hole, as the points of
/// its segments in the sketch's own plane.
pub(crate) fn outlines(profile: &Profile) -> Vec<(bool, Vec<Share>)> {
    let columns = match &profile.ellipse_frame {
        Some(e) => {
            let x = e.forward(&[Rational::one(), Rational::zero()]);
            let y = e.forward(&[Rational::zero(), Rational::one()]);
            [p2(&x), p2(&y)]
        }
        None => [[1.0, 0.0], [0.0, 1.0]],
    };
    let share = |segment: &Arc| -> Share {
        let shape = Shape::of(segment);
        let at = move |s: f64| {
            let p = shape.at(s).0;
            [0, 1].map(|k| columns[0][k] * p[0] + columns[1][k] * p[1])
        };
        (Box::new(at), segment.ids.clone())
    };
    profile
        .loops
        .iter()
        .map(|l| (l.depth % 2 == 1, l.segments.iter().map(share).collect()))
        .collect()
}

/// The exact frame of a cylinder face: origin, unit axis, unit seam
/// direction, the third axis, and the radius.
struct Frame {
    origin: RPoint3,
    axis: RVector3,
    seam: RVector3,
    third: RVector3,
    radius: Rational,
}

impl Frame {
    /// The cylinder's frame in rational unit vectors. Its axis and seam
    /// direction may have any length: an extruded circle's seam direction
    /// is as long as its radius. A seam whose length is not rational gives
    /// way to another rational unit direction square to the axis.
    fn of(cylinder: &Cylinder) -> Result<Self, Refusal> {
        let bad = || {
            refused(
                "wrap.face",
                "a wrap onto a cylinder needs a rational origin and radius, and an axis of rational direction and length",
            )
        };
        let origin = cylinder.origin.as_rational().ok_or_else(bad)?;
        let axis = unit(&cylinder.axis.as_rational().ok_or_else(bad)?).ok_or_else(bad)?;
        let radius_sq = cylinder.radius_sq.rational_ref().cloned().ok_or_else(bad)?;
        let radius = crate::extrude::sqrt(&radius_sq).ok_or_else(bad)?;
        let seam = cylinder
            .ref_dir
            .as_rational()
            .map(|r| r.minus(&axis.scaled(&r.dot(&axis))))
            .and_then(|r| unit(&r))
            .unwrap_or_else(|| square_to(&axis));
        let third = axis.cross(&seam);
        Ok(Self {
            origin,
            axis,
            seam,
            third,
            radius,
        })
    }

    /// The height of a point along the axis.
    fn height(&self, p: &RPoint3) -> Rational {
        p.minus(&self.origin).dot(&self.axis)
    }
}

/// The vector scaled to unit length, when its length is rational.
fn unit(v: &RVector3) -> Option<RVector3> {
    let length = crate::extrude::sqrt(&v.norm_squared())?;
    (!length.is_zero()).then(|| v.scaled(&(&q(1) / &length)))
}

/// A rational unit vector square to the rational unit vector a: the image
/// of a coordinate axis under the reflection that takes another coordinate
/// axis e to a, which keeps lengths and right angles.
fn square_to(a: &RVector3) -> RVector3 {
    let parts = [&a.x, &a.y, &a.z];
    let k = (0..3).min_by_key(|i| parts[*i].abs()).expect("three parts");
    let e = |i: usize| {
        let mut c = [q(0), q(0), q(0)];
        c[i] = q(1);
        RVector3::new(c[0].clone(), c[1].clone(), c[2].clone())
    };
    // u = e_k - a is not zero: a has a part larger than its smallest.
    let u = e(k).minus(a);
    let j = (k + 1) % 3;
    let uj = [&u.x, &u.y, &u.z][j].clone();
    e(j).minus(&u.scaled(&(&(&q(2) * &uj) / &u.norm_squared())))
}

/// The local frame the wrapped outline is centred in: its seam and third
/// directions turned by a rational angle, so that every half-angle tangent
/// stays finite.
struct Local {
    seam: RVector3,
    third: RVector3,
    /// The angle of the local seam from the cylinder's, in radians.
    angle: f64,
}

/// A wrapped point by the half-angle tangent t and the height w, at radius
/// rho, homogeneous: the weighted point and the weight.
fn wrapped(frame: &Frame, local: &Local, t: &Rational, w: &Rational, rho: &Rational) -> RPoint3 {
    let weight = &q(1) + &(t * t);
    let radial = local
        .seam
        .scaled(&(&q(1) - &(t * t)))
        .plus(&local.third.scaled(&(&q(2) * t)));
    frame
        .origin
        .plus(&frame.axis.scaled(w))
        .plus(&radial.scaled(&(rho / &weight)))
}

/// The radial direction at half-angle tangent t, not of unit length.
fn radial(local: &Local, t: &Rational) -> RVector3 {
    local
        .seam
        .scaled(&(&q(1) - &(t * t)))
        .plus(&local.third.scaled(&(&q(2) * t)))
}

/// A fitted wrapped curve: Bezier pieces of degree 6 in one B-spline, with
/// homogeneous coefficients that give its controls at any radius.
struct Fitted {
    knots: Vec<Rational>,
    /// The weight 1 + t^2.
    weight: Vec<Rational>,
    /// The coefficients of 1 - t^2 and 2 t, and the weighted height.
    cosine: Vec<Rational>,
    sine: Vec<Rational>,
    height: Vec<Rational>,
}

impl Fitted {
    fn controls(&self, frame: &Frame, local: &Local, rho: &Rational) -> Vec<RPoint3> {
        (0..self.weight.len())
            .map(|k| {
                let w = &self.weight[k];
                let radial = local
                    .seam
                    .scaled(&self.cosine[k])
                    .plus(&local.third.scaled(&self.sine[k]))
                    .scaled(rho);
                frame.origin.plus(
                    &radial
                        .plus(&frame.axis.scaled(&self.height[k]))
                        .scaled(&(&q(1) / w)),
                )
            })
            .collect()
    }

    fn curve(
        &self,
        frame: &Frame,
        local: &Local,
        rho: &Rational,
        dec: &mut Decider,
    ) -> Result<BSplineCurve, Refusal> {
        BSplineCurve::new(
            6,
            self.knots.clone(),
            self.controls(frame, local, rho)
                .into_iter()
                .map(Point3::from)
                .collect(),
            self.weight.iter().cloned().map(Real::from).collect(),
            dec,
        )
    }

    /// The ruled wall from radius rho to radius top: its rows run along the
    /// curve and its columns out across the radius.
    fn wall(
        &self,
        frame: &Frame,
        local: &Local,
        rho: &Rational,
        top: &Rational,
        dec: &mut Decider,
    ) -> Result<RationalPatch, Refusal> {
        let low = self.controls(frame, local, rho);
        let high = self.controls(frame, local, top);
        let mut controls = Vec::with_capacity(2 * low.len());
        let mut weights = Vec::with_capacity(2 * low.len());
        for k in 0..low.len() {
            controls.push(Point3::from(low[k].clone()));
            controls.push(Point3::from(high[k].clone()));
            weights.push(Real::from(self.weight[k].clone()));
            weights.push(Real::from(self.weight[k].clone()));
        }
        let carrier = BSplineSurface::new(
            [6, 1],
            [self.knots.clone(), vec![q(0), q(0), q(1), q(1)]],
            [low.len(), 2],
            controls,
            weights,
            dec,
        )?;
        RationalPatch::new(carrier, dec)
    }
}

fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
}

fn bernstein(n: usize, k: usize, u: f64) -> f64 {
    binomial(n, k) * u.powi(k as i32) * (1.0 - u).powi((n - k) as i32)
}

fn ratio(n: usize, d: usize) -> Rational {
    Rational::from_ratio(n as i64, d as i64).expect("nonzero")
}

/// Fits t and w along a wrapped segment. map(s) gives the true half-angle
/// tangent and height at segment parameter s. The ends take the rounded
/// corner values. The fit stops when every checked point lies within
/// target of the true wrapped point, at radius reach.
fn fit(
    map: &dyn Fn(f64) -> (f64, f64),
    ends: [(&Rational, &Rational); 2],
    reach: f64,
    target: f64,
    checks: &mut crate::general_sweep::SweepChecks,
) -> Result<Fitted, Refusal> {
    let derivative = |s: f64| {
        let h = 1e-6;
        let (a, b) = (map(s - h), map(s + h));
        ((b.0 - a.0) / (2.0 * h), (b.1 - a.1) / (2.0 * h))
    };
    let mut n = 2usize;
    loop {
        catallax_numbers::tick();
        let width = 1.0 / n as f64;
        let mut nodes = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let s = i as f64 * width;
            let (t, w) = match i {
                0 => (ends[0].0.clone(), ends[0].1.clone()),
                i if i == n => (ends[1].0.clone(), ends[1].1.clone()),
                _ => {
                    let (t, w) = map(s);
                    (round(t)?, round(w)?)
                }
            };
            let (dt, dw) = derivative(s);
            // The cubic's control offset, rounded once and shared by the
            // pieces either side.
            let offset = round(dt * width / 3.0)?;
            let tf = f(&t);
            let slope = 3.0 * f(&offset) / width;
            let weight = &q(1) + &(&t * &t);
            let dg = dw * f(&weight) + f(&w) * 2.0 * tf * slope;
            let height_offset = round(dg * width / 6.0)?;
            nodes.push((t, w, offset, weight, height_offset));
        }
        let mut knots = vec![q(0); 7];
        let (mut weight, mut cosine, mut sine, mut height) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut worst: f64 = 0.0;
        let mut positive = true;
        for i in 0..n {
            let (t0, w0, d0, _, g0) = &nodes[i];
            let (t1, w1, d1, _, g1) = &nodes[i + 1];
            let tc = [t0.clone(), t0 + d0, t1 - d1, t1.clone()];
            // 1 + t^2 and 2 t as degree-6 Bernstein coefficients.
            let mut wk = Vec::with_capacity(7);
            let mut ek = Vec::with_capacity(7);
            for k in 0..=6usize {
                let mut square = q(0);
                let mut elevated = q(0);
                for a in k.saturating_sub(3)..=k.min(3) {
                    catallax_numbers::tick();
                    let b = k - a;
                    let c = ratio(
                        (binomial(3, a) * binomial(3, b)) as usize,
                        binomial(6, k) as usize,
                    );
                    square = &square + &(&c * &(&tc[a] * &tc[b]));
                    elevated = &elevated + &(&c * &tc[a]);
                }
                wk.push(&q(1) + &square);
                ek.push(elevated);
            }
            if wk.iter().any(|w| w.sign() != Sign::Positive) {
                positive = false;
            }
            let wf: Vec<f64> = wk.iter().map(f).collect();
            let weight_at = |u: f64| (0..=6).map(|k| bernstein(6, k, u) * wf[k]).sum::<f64>();
            // The weighted height: exact at the nodes, with the rounded
            // slopes, and through the true height at the quarters.
            let gstart = w0 * &wk[0];
            let gend = w1 * &wk[6];
            let mut hk: Vec<Rational> = vec![q(0); 7];
            hk[0] = gstart.clone();
            hk[1] = &gstart + g0;
            hk[5] = &gend - g1;
            hk[6] = gend;
            let fixed: Vec<f64> = hk.iter().map(f).collect();
            let quarters = [0.25, 0.5, 0.75];
            let mut matrix = [[0.0; 3]; 3];
            let mut rhs = [0.0; 3];
            for (j, u) in quarters.iter().enumerate() {
                let s = (i as f64 + u) * width;
                let (_, w) = map(s);
                let mut known = 0.0;
                for k in [0usize, 1, 5, 6] {
                    known += bernstein(6, k, *u) * fixed[k];
                }
                rhs[j] = w * weight_at(*u) - known;
                for (c, k) in (2..=4).enumerate() {
                    catallax_numbers::tick();
                    matrix[j][c] = bernstein(6, k, *u);
                }
            }
            let solved = solve(matrix, rhs);
            for (c, value) in solved.iter().enumerate() {
                catallax_numbers::tick();
                hk[2 + c] = round(*value)?;
            }
            // The check: the fitted point against the true one.
            let tcf: Vec<f64> = tc.iter().map(f).collect();
            let hf: Vec<f64> = hk.iter().map(f).collect();
            for j in 0..=16 {
                let u = j as f64 / 16.0;
                let s = (i as f64 + u) * width;
                let t = (0..=3).map(|k| bernstein(3, k, u) * tcf[k]).sum::<f64>();
                let w = (0..=6).map(|k| bernstein(6, k, u) * hf[k]).sum::<f64>() / weight_at(u);
                let (tt, wt) = map(s);
                let angle = 2.0 * (t.atan() - tt.atan());
                let error = (reach * angle).hypot(w - wt);
                checks.checked_points += 1;
                worst = worst.max(error);
            }
            let start = if i == 0 { 0 } else { 1 };
            for k in start..=6 {
                catallax_numbers::tick();
                weight.push(wk[k].clone());
                cosine.push(&q(2) - &wk[k]);
                sine.push(&q(2) * &ek[k]);
                height.push(hk[k].clone());
            }
            if i + 1 < n {
                knots.extend(std::iter::repeat_n(ratio(i + 1, n), 6));
            }
        }
        knots.extend(std::iter::repeat_n(q(1), 7));
        if positive && worst <= target {
            checks.max_sample_error_mm = checks.max_sample_error_mm.max(worst);
            return Ok(Fitted {
                knots,
                weight,
                cosine,
                sine,
                height,
            });
        }
        if n >= 512 {
            return Err(refused(
                "wrap.fit",
                "a wrapped curve was not fitted within the tolerance",
            ));
        }
        n *= 2;
    }
}

/// Gaussian elimination with partial pivoting on a 3 by 3 system.
fn solve(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> [f64; 3] {
    for c in 0..3 {
        let p = (c..3)
            .max_by(|x, y| a[*x][c].abs().total_cmp(&a[*y][c].abs()))
            .expect("rows");
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..3 {
            let m = a[r][c] / a[c][c];
            for k in c..3 {
                catallax_numbers::tick();
                a[r][k] -= m * a[c][k];
            }
            b[r] -= m * b[c];
        }
    }
    let mut x = [0.0; 3];
    for r in (0..3).rev() {
        let mut s = b[r];
        for k in r + 1..3 {
            s -= a[r][k] * x[k];
        }
        x[r] = s / a[r][r];
    }
    x
}

/// How a wrapped piece runs between its corners.
enum Kind {
    /// Along the axis: a line.
    Axial,
    /// Square to the axis: an arc of a circle, counterclockwise about the
    /// axis when turn is 1.
    Around { turn: i64 },
    /// Any other curve, fitted.
    Fitted(Fitted),
}

struct Piece {
    ids: Vec<catallax_recipe::ElementId>,
    kind: Kind,
    /// The fitted wall, for an emboss or a deboss.
    wall: Option<RationalPatch>,
}

/// A wrapped loop: its corners by half-angle tangent and height, its pieces
/// from each corner to the next, and whether the loop runs with the wrapped
/// region on its left, seen from outside the cylinder.
struct Wrapped {
    depth: usize,
    parent: Option<usize>,
    corners: Vec<(Rational, Rational)>,
    pieces: Vec<Piece>,
    along: bool,
}

/// Everything the wrap builds before it changes the model.
struct Plan {
    frame: Frame,
    local: Local,
    /// The half-angle tangent of the second meridian the band is cut along;
    /// the first is opposite the local seam.
    cut: Rational,
    top: Option<Rational>,
    loops: Vec<Wrapped>,
    checks: crate::general_sweep::SweepChecks,
}

/// The numerical wrap onto a cylinder face, fitted within the tolerance.
#[allow(clippy::too_many_arguments)]
pub(crate) fn cylinder(
    model: &mut Model,
    profile: &Profile,
    body: BodyId,
    face: FaceId,
    mode: WrapMode,
    height: Option<&Rational>,
    step: &StepId,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(BodyId, crate::general_sweep::SweepChecks), Refusal> {
    // Each attempt halves the turning of a fitted wall, until every wall
    // has a proved one-to-one projection.
    let mut attempt = 0;
    let plan = loop {
        catallax_numbers::tick();
        match plan(
            model, profile, body, face, mode, height, tolerance, attempt, dec,
        ) {
            Err(refusal) if refusal.code == "shapes.rational-patch-unproven" && attempt < 3 => {
                attempt += 1;
            }
            other => break other?,
        }
    };
    let built = assemble(model, &plan, body, face, step, dec)?;
    Ok((built, plan.checks))
}

fn checks() -> crate::general_sweep::SweepChecks {
    crate::general_sweep::SweepChecks {
        sections: 0,
        checked_points: 0,
        max_sample_error_mm: 0.0,
        max_profile_sample_error_mm: 0.0,
        max_motion_endpoint_error_mm: None,
        proved_wall_bound_mm: None,
        rail_bounds_mm: Vec::new(),
    }
}

#[allow(clippy::too_many_arguments)]
fn plan(
    model: &Model,
    profile: &Profile,
    body: BodyId,
    face: FaceId,
    mode: WrapMode,
    height: Option<&Rational>,
    tolerance: &Rational,
    attempt: u32,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let mut checks = checks();
    let target = f(tolerance) / 4.0;
    let definition = model.face(face).clone();
    let Surface::Cylinder(cylinder) = model.geom().surface(definition.surface).clone() else {
        unreachable!("a cylinder wrap's face is a cylinder");
    };
    let frame = Frame::of(&cylinder)?;
    let outward = definition.sense == Sense::Same;
    // The face must be a whole band: two circles round the axis.
    let band = || {
        refused(
            "wrap.face-shape",
            "a wrap onto a cylinder needs a whole band of it, bounded by two circles round its axis",
        )
    };
    let mut levels = Vec::new();
    for l in &definition.loops {
        let Loop::Coedges(coedges) = model.loop_(*l) else {
            return Err(band());
        };
        let [coedge] = coedges.as_slice() else {
            return Err(band());
        };
        let edge = model.edge(model.coedge(*coedge).edge);
        let Curve::Circle(circle) = model.geom().curve(edge.curve) else {
            return Err(band());
        };
        let (Some(centre), Some(normal)) =
            (circle.center.as_rational(), circle.normal.as_rational())
        else {
            return Err(band());
        };
        if !normal.cross(&frame.axis).is_zero()
            || !centre.minus(&frame.origin).cross(&frame.axis).is_zero()
        {
            return Err(band());
        }
        levels.push(frame.height(&centre));
    }
    levels.sort();
    let [low, high] = levels.as_slice() else {
        return Err(band());
    };
    let top = match (mode, height) {
        (WrapMode::Scribe, None) => None,
        (WrapMode::Emboss, Some(h)) if outward => Some(&frame.radius + h),
        (WrapMode::Emboss, Some(h)) => Some(&frame.radius - h),
        (WrapMode::Deboss, Some(h)) if outward => Some(&frame.radius - h),
        (WrapMode::Deboss, Some(h)) => Some(&frame.radius + h),
        _ => {
            return Err(refused(
                "wrap.height",
                "an emboss or a deboss needs a positive height, and a scribe none",
            ));
        }
    };
    if top.as_ref().is_some_and(|t| t.sign() != Sign::Positive) {
        return Err(refused(
            "wrap.height",
            "the wrap reaches the cylinder's axis",
        ));
    }
    let reach = f(&frame.radius).max(top.as_ref().map_or(0.0, f));
    // The sketch plane is parallel to the axis. The line of it nearest the
    // axis wraps to angle zero, and arc length runs along axis x m, with m
    // the direction from the axis to the plane.
    let normal = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    if !normal.dot(&frame.axis).is_zero() {
        return Err(refused(
            "wrap.sketch-plane",
            "a wrap onto a cylinder needs a sketch plane parallel to its axis",
        ));
    }
    let base = crate::profile::rational_point(&profile.pose, &RPoint3::origin());
    let side = base.minus(&frame.origin).dot(&normal);
    let m = {
        let n = v3(&normal);
        let length = dot3(n, n).sqrt();
        let s = if side.sign() == Sign::Negative {
            -1.0
        } else {
            1.0
        };
        [s * n[0] / length, s * n[1] / length, s * n[2] / length]
    };
    let axis = v3(&frame.axis);
    let across = cross3(axis, m);
    let zero = dot3(m, v3(&frame.third)).atan2(dot3(m, v3(&frame.seam)));
    // Profile coordinates to world, in binary64.
    let columns = match &profile.ellipse_frame {
        Some(e) => {
            let x = e.forward(&[Rational::one(), Rational::zero()]);
            let y = e.forward(&[Rational::zero(), Rational::one()]);
            [p2(&x), p2(&y)]
        }
        None => [[1.0, 0.0], [0.0, 1.0]],
    };
    let ex = crate::profile::rational_point(
        &profile.pose,
        &RPoint3::new(Rational::one(), Rational::zero(), Rational::zero()),
    )
    .minus(&base);
    let ey = crate::profile::rational_point(
        &profile.pose,
        &RPoint3::new(Rational::zero(), Rational::one(), Rational::zero()),
    )
    .minus(&base);
    let (o, ax, ay) = (v3(&base.minus(&frame.origin)), v3(&ex), v3(&ey));
    let radius = f(&frame.radius);
    // Arc length across the axis and height along it of a profile point.
    let developed = move |p: V2| -> V2 {
        let s = [
            columns[0][0] * p[0] + columns[1][0] * p[1],
            columns[0][1] * p[0] + columns[1][1] * p[1],
        ];
        let world: V3 = std::array::from_fn(|c| o[c] + ax[c] * s[0] + ay[c] * s[1]);
        [dot3(world, across), dot3(world, axis)]
    };
    let shapes: Vec<Vec<Shape>> = profile
        .loops
        .iter()
        .map(|l| l.segments.iter().map(Shape::of).collect())
        .collect();
    // The angles the outline spans, and a local frame at their middle,
    // turned by a rational angle from the cylinder's.
    let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
    for shape in shapes.iter().flatten() {
        for i in 0..=64 {
            let u = developed(shape.at(i as f64 / 64.0).0)[0];
            least = least.min(u);
            most = most.max(u);
        }
    }
    let pi = std::f64::consts::PI;
    let tau = std::f64::consts::TAU;
    if (most - least) / radius >= tau {
        return Err(refused(
            "wrap.overlap",
            "the wrapped outline goes all the way round the cylinder and overlaps itself",
        ));
    }
    let middle = (zero + (least + most) / (2.0 * radius) + pi).rem_euclid(tau) - pi;
    let flip = middle.abs() > std::f64::consts::FRAC_PI_2;
    let (seam, third, rest, turned) = if flip {
        (
            frame.seam.scaled(&q(-1)),
            frame.third.scaled(&q(-1)),
            middle - middle.signum() * pi,
            middle.signum() * pi,
        )
    } else {
        (frame.seam.clone(), frame.third.clone(), middle, 0.0)
    };
    let t0 = round((rest / 2.0).tan())?;
    let w0 = &q(1) + &(&t0 * &t0);
    let (c0, s0) = (&(&q(1) - &(&t0 * &t0)) / &w0, &(&q(2) * &t0) / &w0);
    let local = Local {
        seam: seam.scaled(&c0).plus(&third.scaled(&s0)),
        third: third.scaled(&c0).minus(&seam.scaled(&s0)),
        angle: turned + 2.0 * f(&t0).atan(),
    };
    let local_angle = local.angle;
    // The band is cut along two meridians clear of the outline: opposite
    // the local seam, and halfway from the outline to there.
    let half = (most - least) / (2.0 * radius);
    if pi - half < 2e-3 {
        return Err(refused(
            "wrap.overlap",
            "the wrapped outline leaves no room round the cylinder to cut its face",
        ));
    }
    let cut = round(((half + pi) / 4.0).tan())?;
    // The half-angle tangent and the height of a developed point.
    let wrap = move |d: V2| -> (f64, f64) {
        let psi = (zero + d[0] / radius - local_angle + pi).rem_euclid(tau) - pi;
        ((psi / 2.0).tan(), d[1])
    };
    let mut loops = Vec::with_capacity(profile.loops.len());
    for (li, boundary) in profile.loops.iter().enumerate() {
        if boundary.depth > 1 {
            return Err(refused(
                "wrap.unsupported-outline",
                "a wrapped outline nests its loops at most one deep",
            ));
        }
        // Which way round the loop runs on the developed plane.
        let mut area = 0.0;
        for shape in &shapes[li] {
            for i in 0..32 {
                let a = developed(shape.at(i as f64 / 32.0).0);
                let b = developed(shape.at((i + 1) as f64 / 32.0).0);
                area += a[0] * b[1] - b[0] * a[1];
            }
        }
        let along = (area > 0.0) == (boundary.depth % 2 == 0);
        // Pieces, each with the parameter range of its segment.
        let mut spans: Vec<(usize, f64, f64, Option<Kind>)> = Vec::new();
        for (si, segment) in boundary.segments.iter().enumerate() {
            let shape = &shapes[li][si];
            if segment.circle.is_none() && segment.bezier.is_none() {
                let a = profile.world(&segment.start, &RVector3::zero());
                let b = profile.world(&segment.end, &RVector3::zero());
                let d = b.minus(&a);
                if d.cross(&frame.axis).is_zero() {
                    spans.push((si, 0.0, 1.0, Some(Kind::Axial)));
                    continue;
                }
                if d.dot(&frame.axis).is_zero() {
                    let forward = developed(shape.at(1.0).0)[0] > developed(shape.at(0.0).0)[0];
                    spans.push((
                        si,
                        0.0,
                        1.0,
                        Some(Kind::Around {
                            turn: if forward { 1 } else { -1 },
                        }),
                    ));
                    continue;
                }
            }
            // How far the wall turns: on the developed plane and round the
            // axis.
            let mut turning = 0.0;
            let mut previous: Option<f64> = None;
            for i in 0..=64 {
                let s = i as f64 / 64.0;
                let (p, d) = shape.at(s);
                let e = 1e-6;
                let a = developed([p[0] - e * d[0], p[1] - e * d[1]]);
                let b = developed([p[0] + e * d[0], p[1] + e * d[1]]);
                let direction = (b[1] - a[1]).atan2(b[0] - a[0]);
                if let Some(before) = previous {
                    let step = (direction - before + pi).rem_euclid(tau) - pi;
                    turning += step.abs();
                }
                previous = Some(direction);
            }
            let mut sweep = 0.0;
            for i in 0..64 {
                let a = developed(shape.at(i as f64 / 64.0).0)[0];
                let b = developed(shape.at((i + 1) as f64 / 64.0).0)[0];
                sweep += (b - a).abs() / radius;
            }
            let quarter = std::f64::consts::FRAC_PI_4 / f64::from(1u32 << attempt);
            let parts =
                ((turning + sweep) / quarter)
                    .ceil()
                    .max(if segment.full { 2.0 } else { 1.0 }) as usize;
            for p in 0..parts {
                catallax_numbers::tick();
                spans.push((
                    si,
                    p as f64 / parts as f64,
                    (p + 1) as f64 / parts as f64,
                    None,
                ));
            }
        }
        let n = spans.len();
        // Corners, rounded once.
        let mut corners = Vec::with_capacity(n);
        for (si, from, _, _) in &spans {
            let (t, w) = wrap(developed(shapes[li][*si].at(*from).0));
            let corner = (round(t)?, round(w)?);
            let error = (reach * 2.0 * (t.atan() - f(&corner.0).atan())).hypot(w - f(&corner.1));
            checks.max_sample_error_mm = checks.max_sample_error_mm.max(error);
            corners.push(corner);
        }
        // A line along the axis keeps its angle, and one square to the
        // axis its height.
        for _ in 0..2 {
            for k in 0..n {
                catallax_numbers::tick();
                let next = (k + 1) % n;
                match spans[k].3 {
                    Some(Kind::Axial) => corners[next].0 = corners[k].0.clone(),
                    Some(Kind::Around { .. }) => corners[next].1 = corners[k].1.clone(),
                    _ => {}
                }
            }
        }
        for k in 0..n {
            let next = (k + 1) % n;
            let held = match spans[k].3 {
                Some(Kind::Axial) => corners[next].0 == corners[k].0,
                Some(Kind::Around { .. }) => corners[next].1 == corners[k].1,
                _ => true,
            };
            if !held {
                return Err(refused(
                    "wrap.precision",
                    "the wrapped corners of lines along and across the axis disagree",
                ));
            }
        }
        let mut pieces = Vec::with_capacity(n);
        for (k, (si, from, to, kind)) in spans.into_iter().enumerate() {
            let next = (k + 1) % n;
            let kind = match kind {
                Some(kind) => kind,
                None => {
                    let shape = &shapes[li][si];
                    let map = |s: f64| wrap(developed(shape.at(from + s * (to - from)).0));
                    Kind::Fitted(fit(
                        &map,
                        [
                            (&corners[k].0, &corners[k].1),
                            (&corners[next].0, &corners[next].1),
                        ],
                        reach,
                        target,
                        &mut checks,
                    )?)
                }
            };
            let wall = match (&kind, &top) {
                (Kind::Fitted(fitted), Some(top)) => {
                    Some(fitted.wall(&frame, &local, &frame.radius, top, dec)?)
                }
                _ => None,
            };
            pieces.push(Piece {
                ids: boundary.segments[si].ids.clone(),
                kind,
                wall,
            });
        }
        checks.sections += n;
        loops.push(Wrapped {
            depth: boundary.depth,
            parent: boundary.parent,
            corners,
            pieces,
            along,
        });
    }
    // The wrapped region stays inside the face, and an emboss or a deboss
    // meets no other face of the body.
    let mut heights: Vec<Rational> = Vec::new();
    for l in &loops {
        heights.extend(l.corners.iter().map(|c| c.1.clone()));
        for piece in &l.pieces {
            if let Kind::Fitted(fitted) = &piece.kind {
                heights.extend(fitted.height.iter().zip(&fitted.weight).map(|(h, w)| h / w));
            }
        }
    }
    let lowest = heights.iter().min().expect("corners").clone();
    let highest = heights.iter().max().expect("corners").clone();
    if lowest <= *low || highest >= *high {
        return Err(refused(
            "wrap.outside-face",
            "the wrapped outline leaves the face",
        ));
    }
    if let Some(top) = &top {
        let (inner, outer) = if top > &frame.radius {
            (frame.radius.clone(), top.clone())
        } else {
            (top.clone(), frame.radius.clone())
        };
        let unproven = || {
            refused(
                "wrap.clearance-unproven",
                "a raised or sunk wrap is checked only against coaxial cylinders and planes square to or along the axis",
            )
        };
        for other in model.faces_of_body(body) {
            if other == face {
                continue;
            }
            match model.geom().surface(model.face(other).surface) {
                Surface::Cylinder(c) => {
                    let (Some(origin), Some(direction), Some(radius_sq)) = (
                        c.origin.as_rational(),
                        c.axis.as_rational(),
                        c.radius_sq.rational_ref(),
                    ) else {
                        return Err(unproven());
                    };
                    let coaxial = direction.cross(&frame.axis).is_zero()
                        && origin.minus(&frame.origin).cross(&frame.axis).is_zero();
                    if !coaxial
                        || (radius_sq >= &(&inner * &inner) && radius_sq <= &(&outer * &outer))
                    {
                        return Err(unproven());
                    }
                }
                Surface::Plane(p) => {
                    let (Some(origin), Some(normal)) =
                        (p.origin.as_rational(), p.normal.as_rational())
                    else {
                        return Err(unproven());
                    };
                    if normal.cross(&frame.axis).is_zero() {
                        // Square to the axis: clear above or below the region.
                        let level = frame.height(&origin);
                        if level >= lowest && level <= highest {
                            return Err(unproven());
                        }
                    } else if normal.dot(&frame.axis).is_zero() {
                        // Along the axis: clear when farther from it than the
                        // outer radius.
                        let reach = origin.minus(&frame.origin).dot(&normal);
                        if &reach * &reach <= &(&outer * &outer) * &normal.norm_squared() {
                            return Err(unproven());
                        }
                    } else {
                        return Err(unproven());
                    }
                }
                _ => return Err(unproven()),
            }
        }
    }
    Ok(Plan {
        frame,
        local,
        cut,
        top,
        loops,
        checks,
    })
}

fn vertex(model: &mut Model, p: &RPoint3) -> VertexId {
    let point = model
        .geom_mut()
        .add_point(PointDef::Explicit(p.clone().into()));
    model.add_vertex(Vertex {
        point,
        tolerance: None,
    })
}

fn edge(model: &mut Model, curve: Curve, ends: [VertexId; 2]) -> EdgeId {
    let curve = model.geom_mut().add_curve(curve);
    model.add_edge(Edge {
        curve,
        sense: Sense::Same,
        start: Some(ends[0]),
        end: Some(ends[1]),
        tolerance: None,
    })
}

fn flip(sense: Sense) -> Sense {
    crate::extrude::reverse(sense)
}

/// The loop's edges in order with the wrapped region on the left, seen
/// from outside the cylinder, or the other way round.
fn path(edges: &[EdgeId], along: bool, forward: bool) -> Vec<(EdgeId, Sense)> {
    let mut out: Vec<_> = if along {
        edges.iter().map(|e| (*e, Sense::Same)).collect()
    } else {
        edges.iter().rev().map(|e| (*e, Sense::Reversed)).collect()
    };
    if !forward {
        out = out.into_iter().rev().map(|(e, s)| (e, flip(s))).collect();
    }
    out
}

fn assemble(
    model: &mut Model,
    plan: &Plan,
    body: BodyId,
    face: FaceId,
    step: &StepId,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let Plan {
        frame,
        local,
        cut,
        top,
        loops,
        ..
    } = plan;
    let definition = model.face(face).clone();
    let kept: Vec<Origin> = model.face_origins(face).to_vec();
    let outward = definition.sense == Sense::Same;
    let rising = top.as_ref().is_some_and(|t| t > &frame.radius);
    // Faces on the face's own cylinder run against the wrapped region seen
    // from outside the cylinder; the region and its cap run with it. A bore
    // looks at the cylinder from inside.
    let base_forward = !outward;
    let origin = |role: Role| Origin {
        step: step.clone(),
        role,
    };
    let curve =
        |l: &Wrapped, k: usize, rho: &Rational, dec: &mut Decider| -> Result<Curve, Refusal> {
            let next = (k + 1) % l.pieces.len();
            let (t, w) = &l.corners[k];
            Ok(match &l.pieces[k].kind {
                Kind::Axial => {
                    let a = wrapped(frame, local, t, w, rho);
                    let b = wrapped(frame, local, &l.corners[next].0, &l.corners[next].1, rho);
                    Curve::Line(Line {
                        origin: a.clone().into(),
                        dir: b.minus(&a).into(),
                    })
                }
                Kind::Around { turn } => Curve::Circle(Circle {
                    center: frame.origin.plus(&frame.axis.scaled(w)).into(),
                    normal: frame.axis.scaled(&q(*turn)).into(),
                    radius_sq: Real::from(rho * rho),
                    ref_dir: local.seam.clone().into(),
                }),
                Kind::Fitted(fitted) => Curve::BSpline(fitted.curve(frame, local, rho, dec)?),
            })
        };
    let mut bottoms = Vec::with_capacity(loops.len());
    let mut tops = Vec::with_capacity(loops.len());
    let mut walls = Vec::new();
    for l in loops {
        let n = l.pieces.len();
        let corner =
            |rho: &Rational, k: usize| wrapped(frame, local, &l.corners[k].0, &l.corners[k].1, rho);
        let low: Vec<VertexId> = (0..n)
            .map(|k| vertex(model, &corner(&frame.radius, k)))
            .collect();
        let mut bottom = Vec::with_capacity(n);
        for k in 0..n {
            let c = curve(l, k, &frame.radius, dec)?;
            bottom.push(edge(model, c, [low[k], low[(k + 1) % n]]));
        }
        if let Some(top) = top {
            let high: Vec<VertexId> = (0..n).map(|k| vertex(model, &corner(top, k))).collect();
            let mut upper = Vec::with_capacity(n);
            for k in 0..n {
                let c = curve(l, k, top, dec)?;
                upper.push(edge(model, c, [high[k], high[(k + 1) % n]]));
            }
            let seams: Vec<EdgeId> = (0..n)
                .map(|k| {
                    let (a, b) = (corner(&frame.radius, k), corner(top, k));
                    edge(
                        model,
                        Curve::Line(Line {
                            origin: a.clone().into(),
                            dir: b.minus(&a).into(),
                        }),
                        [low[k], high[k]],
                    )
                })
                .collect();
            let sign = if outward == rising { q(1) } else { q(-1) };
            for k in 0..n {
                let next = (k + 1) % n;
                let d = if l.along {
                    Sense::Same
                } else {
                    Sense::Reversed
                };
                let (first, last) = if l.along { (k, next) } else { (next, k) };
                let mut walk = vec![
                    (bottom[k], d),
                    (seams[last], Sense::Same),
                    (upper[k], flip(d)),
                    (seams[first], Sense::Reversed),
                ];
                if !outward {
                    walk = walk.into_iter().rev().map(|(e, s)| (e, flip(s))).collect();
                }
                let piece = &l.pieces[k];
                let travel = if l.along { q(1) } else { q(-1) };
                let (surface, sense) = match &piece.kind {
                    Kind::Axial => {
                        let a = corner(&frame.radius, k);
                        let b = corner(&frame.radius, next);
                        let out = radial(local, &l.corners[k].0);
                        let normal = b.minus(&a).scaled(&travel).cross(&out).scaled(&sign);
                        (
                            Surface::Plane(Plane {
                                origin: a.into(),
                                normal: normal.into(),
                                ref_dir: out.into(),
                            }),
                            Sense::Same,
                        )
                    }
                    Kind::Around { turn } => {
                        let normal = frame.axis.scaled(&(&(&q(-*turn) * &travel) * &sign));
                        (
                            Surface::Plane(Plane {
                                origin: frame
                                    .origin
                                    .plus(&frame.axis.scaled(&l.corners[k].1))
                                    .into(),
                                normal: normal.into(),
                                ref_dir: local.seam.clone().into(),
                            }),
                            Sense::Same,
                        )
                    }
                    Kind::Fitted(_) => (
                        Surface::BSpline(SplineSupport::RationalPatch(
                            piece.wall.clone().expect("a fitted wall"),
                        )),
                        if outward == l.along {
                            Sense::Same
                        } else {
                            Sense::Reversed
                        },
                    ),
                };
                let origins = piece
                    .ids
                    .iter()
                    .map(|id| {
                        origin(Role::Side {
                            segment: id.clone(),
                            path: None,
                        })
                    })
                    .collect();
                walls.push(crate::extrude::face(
                    model,
                    surface,
                    sense,
                    vec![walk],
                    None,
                    origins,
                ));
            }
            tops.push(upper);
        }
        bottoms.push(bottom);
    }
    // The band is cut in two along meridians clear of the outline, so that
    // each piece spans less than a turn, and its rings are split there.
    let mut rings = Vec::new();
    for l in &definition.loops {
        let Loop::Coedges(coedges) = model.loop_(*l).clone() else {
            unreachable!("checked by the plan");
        };
        let use_ = model.coedge(coedges[0]).clone();
        let ring = model.edge(use_.edge).clone();
        let Curve::Circle(circle) = model.geom().curve(ring.curve).clone() else {
            unreachable!("checked by the plan");
        };
        if ring.start.is_some() || ring.end.is_some() {
            return Err(refused(
                "wrap.face-shape",
                "a wrap onto a cylinder needs a whole band of it, bounded by two circles round its axis",
            ));
        }
        let centre = circle.center.as_rational().expect("checked by the plan");
        let normal = circle.normal.as_rational().expect("checked by the plan");
        let level = frame.height(&centre);
        // Whether the ring runs counterclockwise about the axis.
        let rising =
            (normal.dot(&frame.axis).sign() == Sign::Positive) == (ring.sense == Sense::Same);
        rings.push((level, use_, ring, rising));
    }
    rings.sort_by(|a, b| a.0.cmp(&b.0));
    let opposite = |level: &Rational| {
        frame
            .origin
            .plus(&frame.axis.scaled(level))
            .plus(&local.seam.scaled(&-&frame.radius))
    };
    let mut split: Vec<(EdgeId, [EdgeId; 2], [VertexId; 2])> = Vec::new();
    let mut pieces_of = Vec::new();
    for (level, use_, ring, rising) in &rings {
        let at_pi = vertex(model, &opposite(level));
        let at_cut = vertex(model, &wrapped(frame, local, cut, level, &frame.radius));
        let arc = |model: &mut Model, ends: [VertexId; 2]| {
            model.add_edge(Edge {
                curve: ring.curve,
                sense: ring.sense,
                start: Some(ends[0]),
                end: Some(ends[1]),
                tolerance: None,
            })
        };
        // The arc through the outline's side, and the other one.
        let (near, far) = if *rising {
            (arc(model, [at_pi, at_cut]), arc(model, [at_cut, at_pi]))
        } else {
            (arc(model, [at_cut, at_pi]), arc(model, [at_pi, at_cut]))
        };
        split.push((use_.edge, [near, far], [at_pi, at_cut]));
        pieces_of.push((near, far, use_.sense, at_pi, at_cut, level.clone()));
    }
    let [low, high] = pieces_of.as_slice() else {
        unreachable!("checked by the plan");
    };
    let meridian = |model: &mut Model, a: VertexId, b: VertexId, pa: RPoint3, pb: RPoint3| {
        edge(
            model,
            Curve::Line(Line {
                origin: pa.clone().into(),
                dir: pb.minus(&pa).into(),
            }),
            [a, b],
        )
    };
    let up_pi = meridian(model, low.3, high.3, opposite(&low.5), opposite(&high.5));
    let up_cut = meridian(
        model,
        low.4,
        high.4,
        wrapped(frame, local, cut, &low.5, &frame.radius),
        wrapped(frame, local, cut, &high.5, &frame.radius),
    );
    let coedge_end = |model: &Model, e: EdgeId, s: Sense| {
        let e = model.edge(e);
        if s == Sense::Same { e.end } else { e.start }.expect("an arc has ends")
    };
    let side = |model: &Model, near: bool| -> Result<Vec<(EdgeId, Sense)>, Refusal> {
        let (lo, hi) = if near {
            (low.0, high.0)
        } else {
            (low.1, high.1)
        };
        let end = coedge_end(model, lo, low.2);
        let (up, down) = if end == low.4 {
            (up_cut, up_pi)
        } else {
            (up_pi, up_cut)
        };
        let top_start = {
            let e = model.edge(hi);
            if high.2 == Sense::Same {
                e.start
            } else {
                e.end
            }
        };
        if top_start != model.edge(up).end {
            return Err(refused(
                "wrap.face-shape",
                "the band's rings do not run opposite ways round it",
            ));
        }
        Ok(vec![
            (lo, low.2),
            (up, Sense::Same),
            (hi, high.2),
            (down, Sense::Reversed),
        ])
    };
    let mut paths = vec![side(model, true)?];
    let mut faces = Vec::new();
    for (i, l) in loops.iter().enumerate() {
        if l.depth == 0 {
            paths.push(path(&bottoms[i], l.along, base_forward));
        } else {
            // An island of the face inside a hole of the region.
            faces.push(crate::extrude::face_on(
                model,
                definition.surface,
                definition.sense,
                vec![path(&bottoms[i], l.along, base_forward)],
                None,
                kept.clone(),
            ));
        }
    }
    let far_paths = vec![side(model, false)?];
    let wrapped_face = crate::extrude::face_on(
        model,
        definition.surface,
        definition.sense,
        paths,
        None,
        kept.clone(),
    );
    let far_face = crate::extrude::face_on(
        model,
        definition.surface,
        definition.sense,
        far_paths,
        None,
        kept.clone(),
    );
    faces.insert(0, far_face);
    faces.insert(0, wrapped_face);
    for (i, l) in loops.iter().enumerate() {
        if l.depth != 0 {
            continue;
        }
        let holes: Vec<usize> = (0..loops.len())
            .filter(|h| loops[*h].parent == Some(i))
            .collect();
        match top {
            Some(top) => {
                let mut caps = vec![path(&tops[i], l.along, !base_forward)];
                caps.extend(
                    holes
                        .iter()
                        .map(|h| path(&tops[*h], loops[*h].along, !base_forward)),
                );
                faces.push(crate::extrude::face(
                    model,
                    Surface::Cylinder(Cylinder {
                        origin: frame.origin.clone().into(),
                        axis: frame.axis.clone().into(),
                        radius_sq: Real::from(top * top),
                        ref_dir: frame.seam.clone().into(),
                    }),
                    definition.sense,
                    caps,
                    None,
                    vec![origin(Role::End)],
                ));
            }
            None => {
                let mut region = vec![path(&bottoms[i], l.along, !base_forward)];
                region.extend(
                    holes
                        .iter()
                        .map(|h| path(&bottoms[*h], loops[*h].along, !base_forward)),
                );
                let mut origins = kept.clone();
                origins.push(origin(Role::Start));
                faces.push(crate::extrude::face_on(
                    model,
                    definition.surface,
                    definition.sense,
                    region,
                    None,
                    origins,
                ));
            }
        }
    }
    faces.extend(walls);
    // The other faces on the rings take their two arcs instead.
    let mut replaced = std::collections::BTreeMap::new();
    for other in model.faces_of_body(body) {
        if other == face {
            continue;
        }
        let old = model.face(other).clone();
        let mut touched = false;
        let mut paths = Vec::new();
        for l in &old.loops {
            let Loop::Coedges(coedges) = model.loop_(*l).clone() else {
                paths.clear();
                touched = false;
                break;
            };
            let mut path = Vec::new();
            for c in coedges {
                catallax_numbers::tick();
                let use_ = model.coedge(c).clone();
                match split.iter().find(|(ring, _, _)| *ring == use_.edge) {
                    Some((_, [near, far], _)) => {
                        touched = true;
                        if use_.sense == Sense::Same {
                            path.extend([(*near, Sense::Same), (*far, Sense::Same)]);
                        } else {
                            path.extend([(*far, Sense::Reversed), (*near, Sense::Reversed)]);
                        }
                    }
                    None => path.push((use_.edge, use_.sense)),
                }
            }
            paths.push(path);
        }
        if touched {
            let origins = model.face_origins(other).to_vec();
            let rebuilt =
                crate::extrude::face_on(model, old.surface, old.sense, paths, None, origins);
            replaced.insert(other, rebuilt);
        }
    }
    let source = model.body(body).clone();
    let mut lumps = Vec::with_capacity(source.lumps.len());
    for lump in &source.lumps {
        let mut shells = Vec::new();
        for shell in &model.lump(*lump).shells.clone() {
            let mut list = Vec::new();
            for f in &model.shell(*shell).faces.clone() {
                catallax_numbers::tick();
                if *f == face {
                    list.extend(faces.iter().copied());
                } else {
                    list.push(replaced.get(f).copied().unwrap_or(*f));
                }
            }
            shells.push(model.add_shell(Shell { faces: list }));
        }
        lumps.push(model.add_lump(Lump { shells }));
    }
    Ok(model.add_body(catallax_topology::Body { lumps, ..source }))
}
