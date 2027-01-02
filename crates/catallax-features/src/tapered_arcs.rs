//! Tapered prisms of lines and circular arcs, built face by face.
//!
//! Each line wall drafts to a plane and each arc wall to a cone, both from
//! [`DraftDefinition::support`]. The top outline moves each line into the
//! material by the depth times the angle's tangent and changes each arc's
//! radius by the same amount. Neighbours that meet tangentially share a
//! straight generator; neighbours at a sharp corner meet on their supports'
//! intersection curve.

use crate::{Profile, chamfer::root, draft::DraftDefinition, profile::Arc};
use catallax_numbers::{Decider, MarkLog, Rational, Real, Refusal, Sign};
use catallax_recipe::{Origin, Role, StepId, Turn};
use catallax_shapes::{
    Circle, Curve, Cylinder, IntersectionCurve, Line, Plane, Point3, PointDef, RVector3, Surface,
    SurfaceId,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Edge, EdgeId, Lump, Model, Sense, Shell, Vertex, VertexId,
};

type P = [Rational; 2];
type X = [Real; 2];
/// A loop's segments and, unless it is one full circle, its moved corners.
type Outline<'a> = (&'a [Arc], Option<Vec<(X, bool)>>);

fn refused(detail: &'static str) -> Refusal {
    Refusal::new("draft.unsupported-arrangement", detail)
}

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    crate::draft::sign(value, dec)
}

fn real(p: &P) -> X {
    [Real::from(p[0].clone()), Real::from(p[1].clone())]
}

fn sub(a: &P, b: &P) -> P {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

fn cross(a: &P, b: &P) -> Rational {
    &a[0] * &b[1] - &a[1] * &b[0]
}

fn dot(a: &P, b: &P) -> Rational {
    &a[0] * &b[0] + &a[1] * &b[1]
}

fn xadd(a: &X, b: &X) -> X {
    [&a[0] + &b[0], &a[1] + &b[1]]
}

fn xsub(a: &X, b: &X) -> X {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

fn xscale(a: &X, c: &Real) -> X {
    [&a[0] * c, &a[1] * c]
}

fn xdot(a: &X, b: &X) -> Real {
    &(&a[0] * &b[0]) + &(&a[1] * &b[1])
}

fn xcross(a: &X, b: &X) -> Real {
    &(&a[0] * &b[1]) - &(&a[1] * &b[0])
}

/// The direction of travel along a segment at its point `p`.
fn travel(s: &Arc, p: &P) -> P {
    match &s.circle {
        None => sub(&s.end, &s.start),
        Some((c, _, turn)) => {
            let r = sub(p, c);
            if *turn == Turn::Ccw {
                [-r[1].clone(), r[0].clone()]
            } else {
                [r[1].clone(), -r[0].clone()]
            }
        }
    }
}

/// The unit normal at `p` pointing into the material, which lies left of travel.
fn inward(s: &Arc, p: &P) -> X {
    match &s.circle {
        None => {
            let d = sub(&s.end, &s.start);
            let length = root(&Real::from(dot(&d, &d)));
            [
                &Real::from(-d[1].clone()) / &length,
                &Real::from(d[0].clone()) / &length,
            ]
        }
        Some((c, radius_sq, turn)) => {
            let radius = root(&Real::from(radius_sq.clone()));
            let v = if *turn == Turn::Ccw {
                sub(c, p)
            } else {
                sub(p, c)
            };
            [
                &Real::from(v[0].clone()) / &radius,
                &Real::from(v[1].clone()) / &radius,
            ]
        }
    }
}

/// A segment's support curve after the walls have moved `delta` into the material.
enum Moved {
    Line { origin: X, dir: P },
    Circle { centre: P, radius: Real },
}

fn moved(s: &Arc, delta: &Real) -> Moved {
    match &s.circle {
        None => Moved::Line {
            origin: xadd(&real(&s.start), &xscale(&inward(s, &s.start), delta)),
            dir: sub(&s.end, &s.start),
        },
        Some((c, radius_sq, turn)) => {
            let radius = root(&Real::from(radius_sq.clone()));
            Moved::Circle {
                centre: c.clone(),
                radius: if *turn == Turn::Ccw {
                    &radius - delta
                } else {
                    &radius + delta
                },
            }
        }
    }
}

/// Where a moved line meets a moved circle, nearest the line parameter `near`
/// that the unmoved corner has.
fn line_circle(
    origin: &X,
    dir: &P,
    centre: &P,
    radius: &Real,
    near: Rational,
    dec: &mut Decider,
) -> Result<X, Refusal> {
    let d = real(dir);
    let w = xsub(origin, &real(centre));
    let a = xdot(&d, &d);
    let b = xdot(&d, &w);
    let c = &xdot(&w, &w) - &radius.square();
    let discriminant = &b.square() - &(&a * &c);
    if sign(&discriminant, dec)? != Sign::Positive {
        return Err(refused("a tapered line leaves the arc it meets"));
    }
    let middle = &(-&b) / &a;
    let half = &discriminant.sqrt() / &a;
    let parameter = match sign(&(&middle - &Real::from(near)), dec)? {
        Sign::Positive => &middle - &half,
        Sign::Negative => &middle + &half,
        Sign::Zero => {
            return Err(refused(
                "a tapered corner is equally near both crossings of its line and arc",
            ));
        }
    };
    Ok(xadd(origin, &xscale(&d, &parameter)))
}

/// Where two moved circles meet, on the side of their centre line that the
/// unmoved corner `p` lies on.
fn circle_circle(
    first: (&P, &Real),
    second: (&P, &Real),
    p: &P,
    dec: &mut Decider,
) -> Result<X, Refusal> {
    let e = sub(second.0, first.0);
    let distance_sq = dot(&e, &e);
    let side = cross(&e, &sub(p, first.0)).sign();
    if distance_sq.is_zero() || side == Sign::Zero {
        return Err(refused(
            "tapered arcs on one centre line meet only tangentially",
        ));
    }
    let span = Real::from(distance_sq.clone());
    let along = &(&(&span + &first.1.square()) - &second.1.square())
        / &Real::from(&distance_sq * &Rational::from_i64(2));
    let across_sq = &(&first.1.square() / &span) - &along.square();
    if sign(&across_sq, dec)? != Sign::Positive {
        return Err(refused("tapered arcs part before their corner"));
    }
    let across = if side == Sign::Positive {
        across_sq.sqrt()
    } else {
        -&across_sq.sqrt()
    };
    let e = real(&e);
    let normal = [-&e[1], e[0].clone()];
    Ok(xadd(
        &xadd(&real(first.0), &xscale(&e, &along)),
        &xscale(&normal, &across),
    ))
}

/// The top corner between two segments, and whether the corner is sharp.
fn corner(
    incoming: &Arc,
    outgoing: &Arc,
    delta: &Real,
    dec: &mut Decider,
) -> Result<(X, bool), Refusal> {
    let p = &outgoing.start;
    let before = travel(incoming, p);
    let after = travel(outgoing, p);
    if cross(&before, &after).is_zero() {
        if dot(&before, &after).sign() != Sign::Positive {
            return Err(refused(
                "an outline that turns back on itself has no tapered corner",
            ));
        }
        return Ok((xadd(&real(p), &xscale(&inward(outgoing, p), delta)), false));
    }
    let point = match (moved(incoming, delta), moved(outgoing, delta)) {
        (Moved::Line { origin: a, dir: d }, Moved::Line { origin: b, dir: e }) => {
            let s = &xcross(&xsub(&b, &a), &real(&e)) / &Real::from(cross(&d, &e));
            xadd(&a, &xscale(&real(&d), &s))
        }
        (Moved::Line { origin, dir }, Moved::Circle { centre, radius }) => {
            line_circle(&origin, &dir, &centre, &radius, Rational::one(), dec)?
        }
        (Moved::Circle { centre, radius }, Moved::Line { origin, dir }) => {
            line_circle(&origin, &dir, &centre, &radius, Rational::zero(), dec)?
        }
        (
            Moved::Circle {
                centre: a,
                radius: r,
            },
            Moved::Circle {
                centre: b,
                radius: s,
            },
        ) => circle_circle((&a, &r), (&b, &s), p, dec)?,
    };
    Ok((point, true))
}

/// The top outline of one loop: each corner and whether it is sharp.
fn corners(segments: &[Arc], delta: &Real, dec: &mut Decider) -> Result<Vec<(X, bool)>, Refusal> {
    let n = segments.len();
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        out.push(corner(
            &segments[(k + n - 1) % n],
            &segments[k],
            delta,
            dec,
        )?);
    }
    for (k, s) in segments.iter().enumerate() {
        match moved(s, delta) {
            Moved::Line { dir, .. } => {
                let span = xsub(&out[(k + 1) % n].0, &out[k].0);
                if sign(&xdot(&span, &real(&dir)), dec)? != Sign::Positive {
                    return Err(refused("the taper closes a straight wall of the outline"));
                }
            }
            Moved::Circle { radius, .. } => {
                if sign(&radius, dec)? != Sign::Positive {
                    return Err(refused("the taper closes an arc of the outline"));
                }
            }
        }
    }
    Ok(out)
}

/// A binary64 picture of one top segment, for the clearance check.
#[derive(Clone, Copy)]
enum Piece {
    Segment([f64; 2], [f64; 2]),
    Arc {
        centre: [f64; 2],
        radius: f64,
        from: f64,
        span: f64,
    },
}

const TAU: f64 = std::f64::consts::TAU;

fn angle_of(v: [f64; 2]) -> f64 {
    v[1].atan2(v[0])
}

fn within(piece_from: f64, span: f64, angle: f64) -> bool {
    let mut t = if span >= 0.0 {
        angle - piece_from
    } else {
        piece_from - angle
    };
    t = t.rem_euclid(TAU);
    t <= span.abs()
}

fn point_segment(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let length = d[0] * d[0] + d[1] * d[1];
    let t = (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / length).clamp(0.0, 1.0);
    let q = [a[0] + t * d[0], a[1] + t * d[1]];
    (p[0] - q[0]).hypot(p[1] - q[1])
}

fn arc_end(centre: [f64; 2], radius: f64, angle: f64) -> [f64; 2] {
    [
        centre[0] + radius * angle.cos(),
        centre[1] + radius * angle.sin(),
    ]
}

fn ends(piece: Piece) -> [[f64; 2]; 2] {
    match piece {
        Piece::Segment(a, b) => [a, b],
        Piece::Arc {
            centre,
            radius,
            from,
            span,
        } => [
            arc_end(centre, radius, from),
            arc_end(centre, radius, from + span),
        ],
    }
}

fn point_piece(p: [f64; 2], piece: Piece) -> f64 {
    match piece {
        Piece::Segment(a, b) => point_segment(p, a, b),
        Piece::Arc {
            centre,
            radius,
            from,
            span,
        } => {
            let v = [p[0] - centre[0], p[1] - centre[1]];
            let reach = v[0].hypot(v[1]);
            if reach > 0.0 && within(from, span, angle_of(v)) {
                (reach - radius).abs()
            } else {
                let [a, b] = ends(piece);
                (p[0] - a[0])
                    .hypot(p[1] - a[1])
                    .min((p[0] - b[0]).hypot(p[1] - b[1]))
            }
        }
    }
}

/// Points where the two pieces' carriers meet or come closest, kept when
/// they lie on both pieces.
fn crossings(first: Piece, second: Piece) -> Vec<[f64; 2]> {
    let on = |p: [f64; 2], piece: Piece| {
        point_piece(p, piece) <= 1e-12 * (1.0 + p[0].abs() + p[1].abs())
    };
    let mut candidates = Vec::new();
    match (first, second) {
        (Piece::Segment(a, b), Piece::Segment(c, d)) => {
            let r = [b[0] - a[0], b[1] - a[1]];
            let s = [d[0] - c[0], d[1] - c[1]];
            let denominator = r[0] * s[1] - r[1] * s[0];
            if denominator != 0.0 {
                let t = ((c[0] - a[0]) * s[1] - (c[1] - a[1]) * s[0]) / denominator;
                candidates.push([a[0] + t * r[0], a[1] + t * r[1]]);
            }
        }
        (Piece::Segment(a, b), Piece::Arc { centre, radius, .. })
        | (Piece::Arc { centre, radius, .. }, Piece::Segment(a, b)) => {
            let d = [b[0] - a[0], b[1] - a[1]];
            let w = [a[0] - centre[0], a[1] - centre[1]];
            let qa = d[0] * d[0] + d[1] * d[1];
            let qb = d[0] * w[0] + d[1] * w[1];
            let foot = -qb / qa;
            candidates.push([a[0] + foot * d[0], a[1] + foot * d[1]]);
            let qc = w[0] * w[0] + w[1] * w[1] - radius * radius;
            let discriminant = qb * qb - qa * qc;
            if discriminant >= 0.0 {
                for root in [-1.0, 1.0] {
                    let t = (-qb + root * discriminant.sqrt()) / qa;
                    candidates.push([a[0] + t * d[0], a[1] + t * d[1]]);
                }
            }
        }
        (
            Piece::Arc {
                centre: c1,
                radius: r1,
                ..
            },
            Piece::Arc {
                centre: c2,
                radius: r2,
                ..
            },
        ) => {
            let e = [c2[0] - c1[0], c2[1] - c1[1]];
            let distance = e[0].hypot(e[1]);
            if distance > 0.0 {
                let u = [e[0] / distance, e[1] / distance];
                for sign in [-1.0, 1.0] {
                    candidates.push([c1[0] + sign * r1 * u[0], c1[1] + sign * r1 * u[1]]);
                    candidates.push([c2[0] + sign * r2 * u[0], c2[1] + sign * r2 * u[1]]);
                }
                let along = (distance * distance + r1 * r1 - r2 * r2) / (2.0 * distance);
                let across = r1 * r1 - along * along;
                if across >= 0.0 {
                    for sign in [-1.0, 1.0] {
                        let h = sign * across.sqrt();
                        candidates.push([
                            c1[0] + along * u[0] - h * u[1],
                            c1[1] + along * u[1] + h * u[0],
                        ]);
                    }
                }
            }
        }
    }
    candidates
        .into_iter()
        .filter(|p| on(*p, first) || on(*p, second))
        .collect()
}

/// A lower bound, up to binary64 rounding, on the distance between two pieces.
fn clearance(first: Piece, second: Piece) -> f64 {
    let mut least = f64::INFINITY;
    for p in ends(first) {
        least = least.min(point_piece(p, second));
    }
    for p in ends(second) {
        least = least.min(point_piece(p, first));
    }
    for p in crossings(first, second) {
        least = least.min(point_piece(p, first) + point_piece(p, second));
    }
    least
}

fn approx(value: &Real) -> f64 {
    value.approx().mid()
}

fn pieces(segments: &[Arc], top: &[(X, bool)], delta: &Real) -> Vec<Piece> {
    let n = segments.len();
    segments
        .iter()
        .enumerate()
        .map(|(k, s)| {
            let a = top[k].0.each_ref().map(approx);
            let b = top[(k + 1) % n].0.each_ref().map(approx);
            match moved(s, delta) {
                Moved::Line { .. } => Piece::Segment(a, b),
                Moved::Circle { centre, radius } => {
                    let centre = centre.each_ref().map(Rational::to_f64_nearest);
                    let from = angle_of([a[0] - centre[0], a[1] - centre[1]]);
                    let to = angle_of([b[0] - centre[0], b[1] - centre[1]]);
                    let ccw = matches!(&s.circle, Some((_, _, Turn::Ccw)));
                    let span = if ccw {
                        (to - from).rem_euclid(TAU)
                    } else {
                        -(from - to).rem_euclid(TAU)
                    };
                    Piece::Arc {
                        centre,
                        radius: approx(&radius),
                        from,
                        span,
                    }
                }
            }
        })
        .collect()
}

fn full_piece(s: &Arc, delta: &Real) -> Piece {
    let Moved::Circle { centre, radius } = moved(s, delta) else {
        unreachable!("a full segment is a circle")
    };
    Piece::Arc {
        centre: centre.each_ref().map(Rational::to_f64_nearest),
        radius: approx(&radius),
        from: 0.0,
        span: TAU,
    }
}

/// Checks in binary64, with a wide margin, that no two non-neighbouring
/// pieces of the moved outline touch, and that no arc turned through its
/// centre or wrapped round.
fn check_clearance(loops: &[Outline<'_>], delta: &Real, scale: f64) -> Result<(), Refusal> {
    let margin = 1e-9 * scale;
    let mut all: Vec<(usize, usize, usize, Piece)> = Vec::new();
    for (l, (segments, top)) in loops.iter().enumerate() {
        match top {
            None => all.push((l, 0, 1, full_piece(&segments[0], delta))),
            Some(top) => {
                let n = segments.len();
                for (k, piece) in pieces(segments, top, delta).into_iter().enumerate() {
                    if let Piece::Arc { span, .. } = piece
                        && (span.abs() <= margin || span.abs() >= TAU - 1e-9)
                    {
                        return Err(refused("the taper turns an arc of the outline round"));
                    }
                    all.push((l, k, n, piece));
                }
            }
        }
    }
    for (i, &(l1, k1, n1, p1)) in all.iter().enumerate() {
        for &(l2, k2, _, p2) in &all[i + 1..] {
            if l1 == l2 && (k2 == k1 + 1 || (k1 == 0 && k2 + 1 == n1)) {
                continue;
            }
            if l1 == l2 && k1 == k2 {
                continue;
            }
            if clearance(p1, p2) <= margin {
                return Err(refused("the tapered outline meets itself"));
            }
        }
    }
    Ok(())
}

fn vertical(profile: &Profile, s: &Arc, vector: &RVector3, positive: bool) -> (Surface, bool) {
    let zero = RVector3::zero();
    let normal = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    match &s.circle {
        Some((c, radius_sq, turn)) => (
            Surface::Cylinder(Cylinder {
                origin: profile.world(c, &zero).into(),
                axis: normal.into(),
                radius_sq: radius_sq.clone().into(),
                ref_dir: profile.pose.apply_vector(
                    &RVector3::new(&s.start[0] - &c[0], &s.start[1] - &c[1], Rational::zero())
                        .to_real(),
                ),
            }),
            *turn == Turn::Ccw,
        ),
        None => {
            let tangent = profile
                .world(&s.end, &zero)
                .minus(&profile.world(&s.start, &zero));
            let outward = tangent
                .cross(vector)
                .scaled(&Rational::from_i64(if positive { 1 } else { -1 }));
            (
                Surface::Plane(Plane {
                    origin: profile.world(&s.start, &zero).into(),
                    normal: outward.into(),
                    ref_dir: vector.clone().into(),
                }),
                true,
            )
        }
    }
}

fn vertex(model: &mut Model, point: Point3) -> VertexId {
    let point = model.geom_mut().add_point(PointDef::Explicit(point));
    model.add_vertex(Vertex {
        point,
        tolerance: None,
    })
}

fn edge(model: &mut Model, curve: Curve, sense: Sense, ends: Option<[VertexId; 2]>) -> EdgeId {
    let curve = model.geom_mut().add_curve(curve);
    model.add_edge(Edge {
        curve,
        sense,
        start: ends.map(|e| e[0]),
        end: ends.map(|e| e[1]),
        tolerance: None,
    })
}

/// Builds the tapered prism, or `None` for outlines with ellipses or
/// Bezier curves.
pub(super) fn build(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    distance: &Rational,
    definition: &DraftDefinition,
    dec: &mut Decider,
) -> Result<Option<BodyId>, Refusal> {
    if profile.ellipse_frame.is_some() || profile.has_bezier() || profile.is_empty() {
        return Ok(None);
    }
    let normal = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    let vector = normal.scaled(distance);
    let lift = vector.to_real();
    let positive = distance.sign() == Sign::Positive;
    let forward = if positive {
        Sense::Same
    } else {
        Sense::Reversed
    };
    let backward = if positive {
        Sense::Reversed
    } else {
        Sense::Same
    };
    let slope = crate::draft::reduced(&definition.sine / &definition.cosine, dec)?;
    let delta = &Real::from(distance.abs()) * &slope;
    let zero = RVector3::zero();
    let scale = 1.0 + crate::evaluate::profile_radius(profile).to_f64_nearest();
    let top_point = |q: &X| {
        profile
            .pose
            .apply_point(&Point3::new(q[0].clone(), q[1].clone(), Real::from_i64(0)))
            .plus(&lift)
    };
    let mut lumps = Vec::new();
    for (outer, boundary) in profile
        .loops
        .iter()
        .enumerate()
        .filter(|(_, b)| b.depth % 2 == 0)
    {
        let indices: Vec<_> = std::iter::once(outer)
            .chain(profile.loops.iter().enumerate().filter_map(|(i, b)| {
                (b.parent == Some(outer) && b.depth == boundary.depth + 1).then_some(i)
            }))
            .collect();
        let mut tops = Vec::with_capacity(indices.len());
        for &index in &indices {
            let segments = &profile.loops[index].segments;
            tops.push(if segments[0].full {
                if sign(
                    &match moved(&segments[0], &delta) {
                        Moved::Circle { radius, .. } => radius,
                        Moved::Line { .. } => unreachable!("a full segment is a circle"),
                    },
                    dec,
                )? != Sign::Positive
                {
                    return Err(refused("the taper closes a circle of the outline"));
                }
                None
            } else {
                Some(corners(segments, &delta, dec)?)
            });
        }
        let loops: Vec<_> = indices
            .iter()
            .zip(&tops)
            .map(|(&index, top)| (profile.loops[index].segments.as_slice(), top.clone()))
            .collect();
        check_clearance(&loops, &delta, scale)?;
        let mut bottom_paths = Vec::new();
        let mut top_paths = Vec::new();
        let mut sides = Vec::new();
        for (&index, top) in indices.iter().zip(tops) {
            let segments = &profile.loops[index].segments;
            let n = segments.len();
            let mut walls = Vec::with_capacity(n);
            for s in segments {
                catallax_numbers::tick();
                let (surface, same_sense) = vertical(profile, s, &vector, positive);
                let support = definition.support(&surface, same_sense, dec)?;
                let sense = if support.same_sense {
                    Sense::Same
                } else {
                    Sense::Reversed
                };
                let id = model.geom_mut().add_surface(support.surface);
                walls.push((id, sense));
            }
            let (vertices, seams) = match &top {
                None => (Vec::new(), Vec::new()),
                Some(top) => {
                    let mut vertices = Vec::with_capacity(n);
                    let mut seams = Vec::with_capacity(n);
                    for (k, s) in segments.iter().enumerate() {
                        catallax_numbers::tick();
                        let low: Point3 = profile.world(&s.start, &zero).into();
                        let high = top_point(&top[k].0);
                        let pair = [vertex(model, low.clone()), vertex(model, high.clone())];
                        let incoming = &segments[(k + n - 1) % n];
                        let curve = if top[k].1 && (incoming.circle.is_some() || s.circle.is_some())
                        {
                            seam(
                                model,
                                [walls[(k + n - 1) % n].0, walls[k].0],
                                pair[0],
                                &lift,
                                dec,
                            )?
                        } else {
                            (
                                Curve::Line(Line {
                                    origin: low.clone(),
                                    dir: high.minus(&low),
                                }),
                                Sense::Same,
                            )
                        };
                        seams.push(edge(model, curve.0, curve.1, Some(pair)));
                        vertices.push(pair);
                    }
                    (vertices, seams)
                }
            };
            let mut start_path = Vec::new();
            let mut end_path = Vec::new();
            for (k, s) in segments.iter().enumerate() {
                catallax_numbers::tick();
                let mut layers = Vec::with_capacity(2);
                for layer in 0..2 {
                    let ends =
                        (!s.full).then(|| [vertices[k][layer], vertices[(k + 1) % n][layer]]);
                    let sense = if matches!(&s.circle, Some((_, _, Turn::Cw))) {
                        Sense::Reversed
                    } else {
                        Sense::Same
                    };
                    let curve = match (&s.circle, layer) {
                        (Some((c, radius_sq, _)), _) => {
                            let radius_sq = if layer == 0 {
                                Real::from(radius_sq.clone())
                            } else {
                                let Moved::Circle { radius, .. } = moved(s, &delta) else {
                                    unreachable!("an arc moves to a circle")
                                };
                                radius.square()
                            };
                            let offset = if layer == 0 { &zero } else { &vector };
                            Curve::Circle(Circle {
                                center: profile.world(c, offset).into(),
                                normal: normal.clone().into(),
                                radius_sq,
                                ref_dir: profile.pose.apply_vector(
                                    &RVector3::new(
                                        &s.start[0] - &c[0],
                                        &s.start[1] - &c[1],
                                        Rational::zero(),
                                    )
                                    .to_real(),
                                ),
                            })
                        }
                        (None, 0) => Curve::Line(Line {
                            origin: profile.world(&s.start, &zero).into(),
                            dir: profile
                                .world(&s.end, &zero)
                                .minus(&profile.world(&s.start, &zero))
                                .into(),
                        }),
                        (None, _) => {
                            let top = top.as_ref().expect("a line has corners");
                            let from = top_point(&top[k].0);
                            let to = top_point(&top[(k + 1) % n].0);
                            Curve::Line(Line {
                                dir: to.minus(&from),
                                origin: from,
                            })
                        }
                    };
                    layers.push(edge(model, curve, sense, ends));
                }
                start_path.push((layers[0], backward));
                end_path.push((layers[1], forward));
                let path = vec![(layers[0], Sense::Same)];
                let paths = if s.full {
                    vec![path, vec![(layers[1], Sense::Reversed)]]
                } else {
                    let mut path = path;
                    path.extend([
                        (seams[(k + 1) % n], Sense::Same),
                        (layers[1], Sense::Reversed),
                        (seams[k], Sense::Reversed),
                    ]);
                    vec![path]
                };
                let paths = if positive {
                    paths
                } else {
                    paths
                        .into_iter()
                        .map(|p| {
                            p.into_iter()
                                .rev()
                                .map(|(e, s)| (e, crate::extrude::reverse(s)))
                                .collect()
                        })
                        .collect()
                };
                let origins = s
                    .ids
                    .iter()
                    .map(|segment| Origin {
                        step: step.clone(),
                        role: Role::Side {
                            segment: segment.clone(),
                            path: None,
                        },
                    })
                    .collect();
                sides.push(crate::extrude::face_on(
                    model, walls[k].0, walls[k].1, paths, None, origins,
                ));
            }
            if positive {
                start_path.reverse();
            } else {
                end_path.reverse();
            }
            bottom_paths.push(start_path);
            top_paths.push(end_path);
        }
        let reference = profile.pose.apply_vector(
            &RVector3::new(Rational::one(), Rational::zero(), Rational::zero()).to_real(),
        );
        let origin = profile
            .pose
            .apply_point(&catallax_shapes::RPoint3::origin().to_real());
        let cap = |role: Role| {
            vec![Origin {
                step: step.clone(),
                role,
            }]
        };
        let start = crate::extrude::face(
            model,
            Surface::Plane(Plane {
                origin: origin.clone(),
                normal: normal.clone().into(),
                ref_dir: reference.clone(),
            }),
            backward,
            bottom_paths,
            None,
            cap(Role::Start),
        );
        let end = crate::extrude::face(
            model,
            Surface::Plane(Plane {
                origin: origin.plus(&lift),
                normal: normal.clone().into(),
                ref_dir: reference,
            }),
            forward,
            top_paths,
            None,
            cap(Role::End),
        );
        let mut faces = vec![start, end];
        faces.extend(sides);
        let shell = model.add_shell(Shell { faces });
        lumps.push(model.add_lump(Lump {
            shells: vec![shell],
        }));
    }
    Ok(Some(model.add_body(Body {
        kind: if lumps.is_empty() {
            BodyKind::Empty
        } else {
            BodyKind::Solid
        },
        lumps,
        wires: Vec::new(),
        marks: MarkLog::new(),
    })))
}

/// The seam of two walls that meet at a sharp corner, oriented from the
/// bottom vertex towards the top.
fn seam(
    model: &mut Model,
    surfaces: [SurfaceId; 2],
    bottom: VertexId,
    lift: &catallax_shapes::Vector3,
    dec: &mut Decider,
) -> Result<(Curve, Sense), Refusal> {
    let witness = model.vertex(bottom).point;
    let position = model.geom().position(witness);
    let normals = [
        model
            .geom()
            .surface(surfaces[0])
            .normal_at(&position, dec)?,
        model
            .geom()
            .surface(surfaces[1])
            .normal_at(&position, dec)?,
    ];
    let rise = normals[0].cross(&normals[1]).dot(lift);
    let sense = match sign(&rise, dec)? {
        Sign::Positive => Sense::Same,
        Sign::Negative => Sense::Reversed,
        Sign::Zero => return Err(refused("a sharp tapered corner runs flat")),
    };
    Ok((
        Curve::Intersection(IntersectionCurve { surfaces, witness }),
        sense,
    ))
}
