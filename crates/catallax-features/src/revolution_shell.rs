//! Fitted shells of solids of revolution with spline meridians (RECIPE.md
//! section 7.15).
//!
//! The nearest point of a full turn about an axis to a point lies in the
//! point's own half plane through the axis. So the material of a solid of
//! revolution farther than `t` from its kept faces is the turn of the
//! meridian region farther than `t` from the kept meridian spans, and the
//! cavity of a shell is that region cut by the plane of the opened faces.
//! The axis is no boundary: the region ends there, where the cavity has its
//! own pole.
//!
//! The cavity's meridian is the inward offset of the kept spans, trimmed
//! where it meets its neighbours, the axis and the opened plane. A planar
//! span offsets exactly. A curved span's offset is the certified offset net
//! of the span extruded across its plane, proved free of folds and read at
//! one level. Each fitted span lies within the net's bound, plus the move
//! that puts its ends on the corners, of the exact offset of its source at
//! the same parameters. The finished meridian chain is proved simple when
//! the body is assembled ([`crate::revolution_body::laid_out`]).

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational, Refusal, Sign};
use catallax_recipe::{FaceRef, Origin, StepId};
use catallax_shapes::spline_tools::RationalSplineSurface;
use catallax_shapes::{Curve, SplineRevolution, SplineSupport, Surface};
use catallax_topology::numerical::surface::{certified_offset, certify_offset_regularity};
use catallax_topology::{BodyId, FaceId, Loop, Model, Sense};

use super::spline_prism::{
    Corner, Offset, P2, corner, cross2, dot2, inner, root_upper, rpoint, rvector, spline_at, sub2,
};
use crate::revolution_body::Piece;

fn bad(detail: impl Into<String>) -> Refusal {
    Refusal::new("distance.unsupported-envelope", detail)
}

/// A fitted shell of a solid of revolution, ready to assemble: the meridian
/// chain with the material on its left, the origins of each face and, for
/// each cavity face, the bound of its offset.
pub(crate) struct Fitted {
    pub pieces: Vec<Piece>,
    pub origins: BTreeMap<String, Vec<Origin>>,
    pub bounds: BTreeMap<String, Rational>,
}

/// The axis frame of the revolved faces: a point, the unit axis and the
/// unit radial direction of the meridians' half plane.
struct Frame {
    origin: [Rational; 3],
    axis: [Rational; 3],
    radial: [Rational; 3],
}

fn dot3(a: &[Rational; 3], b: &[Rational; 3]) -> Rational {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}

impl Frame {
    fn local(&self, p: &[Rational; 3]) -> P2 {
        let d: [Rational; 3] = std::array::from_fn(|i| &p[i] - &self.origin[i]);
        [dot3(&d, &self.radial), dot3(&d, &self.axis)]
    }
}

/// One face of the solid as a span of its meridian, in (radius, height),
/// run with the material on its left.
struct Span {
    face: FaceId,
    degree: usize,
    knots: Vec<Rational>,
    controls: Vec<P2>,
    planar: bool,
}

impl Span {
    fn start(&self) -> &P2 {
        &self.controls[0]
    }
    fn end(&self) -> &P2 {
        self.controls.last().expect("controls")
    }
    fn start_tangent(&self) -> P2 {
        sub2(&self.controls[1], &self.controls[0])
    }
    fn end_tangent(&self) -> P2 {
        let n = self.controls.len();
        sub2(&self.controls[n - 1], &self.controls[n - 2])
    }
}

type Meridian = (usize, Vec<Rational>, Vec<P2>);

fn reversed(degree: usize, knots: &[Rational], controls: &[P2]) -> Meridian {
    let sum = &knots[0] + &knots[knots.len() - 1];
    (
        degree,
        knots.iter().rev().map(|k| &sum - k).collect(),
        controls.iter().rev().cloned().collect(),
    )
}

fn unit_knots() -> Vec<Rational> {
    vec![
        Rational::zero(),
        Rational::zero(),
        Rational::one(),
        Rational::one(),
    ]
}

/// The radii of the full circles that bound a planar face, read from its
/// loops; none where a loop is not one such circle about the axis.
fn rings(model: &Model, face: FaceId, frame: &Frame) -> Result<Option<Vec<Rational>>, Refusal> {
    let mut radii = Vec::new();
    for lp in &model.face(face).loops {
        let Loop::Coedges(uses) = model.loop_(*lp) else {
            return Ok(None);
        };
        let [only] = uses.as_slice() else {
            return Ok(None);
        };
        let edge = model.edge(model.coedge(*only).edge);
        let Curve::Circle(circle) = model.geom().curve(edge.curve) else {
            return Ok(None);
        };
        if !frame.local(&rpoint(&circle.center)?)[0].is_zero() {
            return Ok(None);
        }
        let Some(radius_sq) = circle.radius_sq.as_rational() else {
            return Ok(None);
        };
        let Some(radius) = crate::extrude::sqrt(&radius_sq) else {
            return Ok(None);
        };
        radii.push(radius);
    }
    Ok(Some(radii))
}

/// The meridian chain of a solid of revolution, from a pole on the axis to
/// another, or `None` where the body is not one this builder reads: every
/// face a revolved spline span or a disk or annulus across the axis, all
/// about one axis.
fn chain(model: &Model, body: BodyId) -> Result<Option<(Frame, Vec<Span>)>, Refusal> {
    let faces = model.faces_of_body(body);
    let Some(frame) =
        faces.iter().find_map(
            |face| match model.geom().surface(model.face(*face).surface) {
                Surface::BSpline(SplineSupport::SplineRevolution(span)) => Some(span.frame()),
                _ => None,
            },
        )
    else {
        return Ok(None);
    };
    let frame = Frame {
        origin: rpoint(frame.0)?,
        axis: rvector(frame.1)?,
        radial: rvector(frame.2)?,
    };
    let mut spans = Vec::with_capacity(faces.len());
    for face in &faces {
        let stored = model.face(*face);
        match model.geom().surface(stored.surface) {
            Surface::BSpline(SplineSupport::SplineRevolution(span)) => {
                let (o, a, r) = span.frame();
                if rpoint(o)? != frame.origin
                    || rvector(a)? != frame.axis
                    || rvector(r)? != frame.radial
                {
                    return Ok(None);
                }
                let (degree, knots, controls) = span.meridian();
                // The carrier's normal is the left normal of its meridian,
                // so the material is on the left where the face reverses it.
                let (degree, knots, controls) = if stored.sense == Sense::Reversed {
                    (degree, knots.to_vec(), controls)
                } else {
                    reversed(degree, knots, &controls)
                };
                spans.push(Span {
                    face: *face,
                    degree,
                    knots,
                    controls,
                    planar: false,
                });
            }
            Surface::Plane(plane) => {
                let normal = rvector(&plane.normal)?;
                let a = &frame.axis;
                let cross = [
                    &(&normal[1] * &a[2]) - &(&normal[2] * &a[1]),
                    &(&normal[2] * &a[0]) - &(&normal[0] * &a[2]),
                    &(&normal[0] * &a[1]) - &(&normal[1] * &a[0]),
                ];
                if !cross.iter().all(Rational::is_zero) {
                    return Ok(None);
                }
                let height = frame.local(&rpoint(&plane.origin)?)[1].clone();
                let Some(mut radii) = rings(model, *face, &frame)? else {
                    return Ok(None);
                };
                radii.sort();
                let (inner_radius, outer_radius) = match radii.as_slice() {
                    [outer] => (Rational::zero(), outer.clone()),
                    [inner, outer] => (inner.clone(), outer.clone()),
                    _ => return Ok(None),
                };
                // The material is on the left: below a face whose outward
                // normal runs along the axis, so that face runs inwards.
                let along = dot3(&normal, a).sign() == Sign::Positive;
                let (from, to) = if along == (stored.sense == Sense::Same) {
                    (outer_radius, inner_radius)
                } else {
                    (inner_radius, outer_radius)
                };
                spans.push(Span {
                    face: *face,
                    degree: 1,
                    knots: unit_knots(),
                    controls: vec![[from, height.clone()], [to, height]],
                    planar: true,
                });
            }
            _ => return Ok(None),
        }
    }
    // Link the spans head to tail from the pole that starts the chain.
    let Some(first) = spans.iter().position(|s| s.start()[0].is_zero()) else {
        return Ok(None);
    };
    let mut ordered = vec![spans.swap_remove(first)];
    while !spans.is_empty() {
        catallax_numbers::tick();
        let end = ordered.last().expect("one span").end().clone();
        let Some(next) = spans.iter().position(|s| *s.start() == end) else {
            return Ok(None);
        };
        ordered.push(spans.swap_remove(next));
    }
    if !ordered.last().expect("one span").end()[0].is_zero() {
        return Ok(None);
    }
    Ok(Some((frame, ordered)))
}

/// The span extruded one unit across its plane: (radius, height, w).
fn extruded(
    (degree, knots, controls): (usize, &[Rational], &[P2]),
    dec: &mut Decider,
) -> Result<RationalSplineSurface, Refusal> {
    let (zero, one) = (Rational::zero(), Rational::one());
    let count = controls.len();
    let net = controls
        .iter()
        .flat_map(|p| [zero.clone(), one.clone()].map(|w| [p[0].clone(), p[1].clone(), w]))
        .collect();
    RationalSplineSurface::new(
        [degree, 1],
        [knots.to_vec(), unit_knots()],
        [count, 2],
        net,
        vec![one; count * 2],
        dec,
    )
}

/// The first row of a net extruded across the meridian plane.
fn first_row(net: &RationalSplineSurface) -> Vec<P2> {
    let [count, rows] = net.control_count();
    (0..count)
        .map(|i| {
            let p = &net.controls()[i * rows];
            [p[0].clone(), p[1].clone()]
        })
        .collect()
}

/// The certified inward offset of a curved span. The span extruded across
/// its plane has the right normal of the meridian, so the inward offset, to
/// the left, is at `-t`.
fn curve_offset(
    span: &Span,
    t: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(Offset, Rational), Refusal> {
    let source = extruded((span.degree, &span.knots, &span.controls), dec)?;
    let distance = &Rational::zero() - t;
    certify_offset_regularity(&source, &distance, dec)?;
    let fit = certified_offset(&source, distance, tolerance, dec)?;
    let net = fit.net().clone().into_clamped(dec)?;
    if net.weights().iter().any(|w| *w != Rational::one()) {
        return Err(bad("the fitted offset of a polynomial span has weights"));
    }
    let degree = net.degrees()[0];
    let knots = net.knots()[0].to_vec();
    let controls = first_row(&net);
    // The fitted point halfway along must lie to the left of the span.
    let middle =
        &(&knots[0] + &knots[knots.len() - 1]) * &Rational::from_ratio(1, 2).expect("nonzero");
    let on_span = spline_at(span.degree, &span.knots, &span.controls, &middle);
    let fitted = spline_at(degree, &knots, &controls, &middle);
    let derived: Vec<P2> = span
        .controls
        .windows(2)
        .map(|w| sub2(&w[1], &w[0]))
        .collect();
    let tangent = spline_at(
        span.degree - 1,
        &span.knots[1..span.knots.len() - 1],
        &derived,
        &middle,
    );
    if cross2(&tangent, &sub2(&fitted, &on_span)).sign() != Sign::Positive {
        return Err(bad(
            "the fitted offset of a meridian span is not inside the solid",
        ));
    }
    Ok((
        Offset::Curve {
            degree,
            knots,
            controls,
        },
        fit.error_upper_mm().clone(),
    ))
}

/// The exact offset of a planar span: the parallel line at `t` on its left.
fn line_offset(span: &Span, t: &Rational) -> Offset {
    let normal = if span.end_tangent()[0].sign() == Sign::Positive {
        [Rational::zero(), Rational::one()]
    } else {
        [Rational::zero(), -Rational::one()]
    };
    let level = &dot2(&normal, span.start()) + t;
    Offset::Line { normal, level }
}

/// A fitted offset cut to `range` exactly, with its ends moved onto the
/// corners, and its bound grown by the larger move.
fn cut(
    (degree, knots, controls): (usize, &[Rational], &[P2]),
    range: [&Rational; 2],
    ends: [&P2; 2],
    bound: &Rational,
    dec: &mut Decider,
) -> Result<(Meridian, Rational), Refusal> {
    let (zero, one) = (Rational::zero(), Rational::one());
    let full = extruded((degree, knots, controls), dec)?;
    let cut = full.extracted([range, [&zero, &one]], dec)?;
    let mut controls = first_row(&cut);
    let count = controls.len();
    let mut moved = Rational::zero();
    for (index, end) in [(0, ends[0]), (count - 1, ends[1])] {
        let shift = sub2(end, &controls[index]);
        moved = moved.max(dot2(&shift, &shift));
        controls[index] = end.clone();
    }
    // Moving an end control by d moves the curve by at most d, as its basis
    // function never exceeds one.
    let bound = bound + &root_upper(&moved, dec)?;
    Ok(((degree, cut.knots()[0].to_vec(), controls), bound))
}

fn revolution(
    frame: &Frame,
    (degree, knots, controls): Meridian,
    dec: &mut Decider,
) -> Result<SplineRevolution, Refusal> {
    let [ox, oy, oz] = frame.origin.clone();
    let [ax, ay, az] = frame.axis.clone();
    let [rx, ry, rz] = frame.radial.clone();
    SplineRevolution::new(
        degree,
        knots,
        controls,
        catallax_shapes::RPoint3::new(ox, oy, oz),
        catallax_shapes::RVector3::new(ax, ay, az),
        catallax_shapes::RVector3::new(rx, ry, rz),
        dec,
    )
}

/// Builds the fitted shell of a solid of revolution opened at one end.
/// `None` leaves the request to the exact verdict: the body is not such a
/// solid. The kept spans run on from a pole of the meridian; the opened faces
/// are disks or annuli in one plane, at its other end.
pub(crate) fn fitted(
    model: &Model,
    body: BodyId,
    open: &[FaceRef],
    step: &StepId,
    thickness: &Rational,
    target_mm: &Rational,
    dec: &mut Decider,
) -> Result<Option<Fitted>, Refusal> {
    if thickness.sign() != Sign::Positive {
        return Ok(None);
    }
    let Some((frame, spans)) = chain(model, body)? else {
        return Ok(None);
    };
    let faces = model.faces_of_body(body);
    let opened = super::spline_caps::select(model, &faces, open)?;
    if opened.is_empty() {
        return Err(bad(
            "a closed shell of a solid of revolution leaves a void, which this construction does not build",
        ));
    }
    let count = spans
        .iter()
        .take_while(|s| !opened.contains(&s.face))
        .count();
    let rest = &spans[count..];
    if count == 0
        || rest.iter().any(|s| !opened.contains(&s.face) || !s.planar)
        || rest.iter().any(|s| s.start()[1] != rest[0].start()[1])
    {
        return Err(bad(
            "a fitted shell of a solid of revolution opens disks or annuli in one plane at the end of its meridian",
        ));
    }
    let open_height = rest[0].start()[1].clone();
    let kept = &spans[..count];
    // The fits take nine tenths of the target; the corners use the rest.
    let tolerance = target_mm * &Rational::from_ratio(9, 10).expect("nonzero");
    let mut offsets = Vec::with_capacity(kept.len());
    for span in kept {
        offsets.push(if span.planar {
            (line_offset(span, thickness), Rational::zero())
        } else {
            curve_offset(span, thickness, &tolerance, dec)?
        });
    }
    // The corners: on the axis, between neighbours, and on the opened plane.
    let axis = Offset::Line {
        normal: [Rational::one(), Rational::zero()],
        level: Rational::zero(),
    };
    let lid = Offset::Line {
        normal: [Rational::zero(), -Rational::one()],
        level: &Rational::zero() - &open_height,
    };
    let mut corners: Vec<Corner> = Vec::with_capacity(kept.len() + 1);
    corners.push(corner(
        &axis,
        &offsets[0].0,
        kept[0].start(),
        true,
        thickness,
        dec,
    )?);
    for k in 1..kept.len() {
        let (before, after) = (&kept[k - 1], &kept[k]);
        let turn = cross2(&before.end_tangent(), &after.start_tangent());
        let ahead = dot2(&before.end_tangent(), &after.start_tangent()).sign() == Sign::Positive;
        let convex = match turn.sign() {
            Sign::Positive => true,
            Sign::Zero if ahead => false,
            _ => {
                return Err(bad(
                    "a reflex corner of the meridian needs a rolling arc in the cavity",
                ));
            }
        };
        corners.push(corner(
            &offsets[k - 1].0,
            &offsets[k].0,
            after.start(),
            convex,
            thickness,
            dec,
        )?);
    }
    let last = kept.last().expect("a kept span");
    corners.push(corner(
        &offsets[count - 1].0,
        &lid,
        last.end(),
        true,
        thickness,
        dec,
    )?);
    if !corners[0].point[0].is_zero() || corners[count].point[1] != open_height {
        return Err(bad(
            "the cavity's ends are off the axis or the opened plane",
        ));
    }
    let mut cavity = Vec::with_capacity(count);
    for (k, (offset, bound)) in offsets.iter().enumerate() {
        let (start, end) = (&corners[k], &corners[k + 1]);
        cavity.push(match offset {
            Offset::Line { .. } => {
                let run = sub2(&end.point, &start.point);
                if dot2(&run, &kept[k].end_tangent()).sign() != Sign::Positive {
                    return Err(bad("a span's offset vanishes from the cavity"));
                }
                (
                    (
                        1,
                        unit_knots(),
                        vec![start.point.clone(), end.point.clone()],
                    ),
                    bound.clone(),
                )
            }
            Offset::Curve {
                degree,
                knots,
                controls,
            } => {
                let from = start.after.as_ref().unwrap_or(&knots[0]);
                let to = end.before.as_ref().unwrap_or(&knots[knots.len() - 1]);
                if from >= to {
                    return Err(bad("a span's offset vanishes from the cavity"));
                }
                cut(
                    (*degree, knots, controls),
                    [from, to],
                    [&start.point, &end.point],
                    bound,
                    dec,
                )?
            }
        });
    }
    let largest = cavity
        .iter()
        .map(|(_, bound)| bound.clone())
        .max()
        .unwrap_or_else(Rational::zero);
    if largest > *target_mm {
        return Err(bad(format!(
            "the fitted cavity is within {} mm of the exact offset, over the {} mm target",
            largest.to_f64_nearest(),
            target_mm.to_f64_nearest()
        )));
    }
    // The chain of the shell: the kept spans, the rim in the opened plane,
    // then the cavity back down to its pole, the material on the left.
    let mut pieces = Vec::new();
    let mut origins = BTreeMap::new();
    let mut bounds = BTreeMap::new();
    for span in kept {
        let key = format!("{:?}", span.face);
        let meridian = (span.degree, span.knots.clone(), span.controls.clone());
        pieces.push(Piece {
            surface: revolution(&frame, meridian, dec)?,
            key: key.clone(),
        });
        origins.insert(key, model.face_origins(span.face).to_vec());
    }
    let rim_from = last.end().clone();
    let rim_to = corners[count].point.clone();
    if rim_to[0] >= rim_from[0] {
        return Err(bad("the cavity reaches the opened plane outside the solid"));
    }
    let rim = "rim".to_string();
    pieces.push(Piece {
        surface: revolution(&frame, (1, unit_knots(), vec![rim_from, rim_to]), dec)?,
        key: rim.clone(),
    });
    origins.insert(rim, model.face_origins(rest[0].face).to_vec());
    for (span, ((degree, knots, controls), bound)) in kept.iter().zip(cavity).rev() {
        let key = format!("inner:{:?}", span.face);
        pieces.push(Piece {
            surface: revolution(&frame, reversed(degree, &knots, &controls), dec)?,
            key: key.clone(),
        });
        origins.insert(key.clone(), inner(step, model.face_origins(span.face)));
        bounds.insert(key, bound);
    }
    Ok(Some(Fitted {
        pieces,
        origins,
        bounds,
    }))
}
