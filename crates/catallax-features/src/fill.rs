//! Fills of closed boundaries with exact rational Coons patches.
//!
//! A boundary of four curves fills with one bilinearly blended Coons patch.
//! Any other count splits each curve at its parameter middle and fills one
//! four-sided patch round each original corner; the patches meet at the mean
//! of the split points. Every boundary curve is a rational Bezier curve with
//! rational controls and weights, so each patch is an exact rational patch
//! whose boundary rows are the curves themselves.

use catallax_numbers::{Decider, MarkLog, Rational, Refusal, Sign};
use catallax_recipe::{ElementId, Origin, OriginPattern, PathSegment, Role, StepId};
use catallax_shapes::{
    BSplineSurface, Circle, Curve, Line, Point3, PointDef, RPoint3, RVector3, RationalPatch,
    SplineSupport, Surface,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Edge, EdgeId, Loop, Lump, Model, Sense, Shell, Vertex, VertexId,
};

/// Homogeneous coordinates: the weighted point and the weight.
type H = [Rational; 4];

fn refused(detail: &'static str) -> Refusal {
    Refusal::new("fill.unsupported-boundary", detail)
}

fn q(n: i64) -> Rational {
    Rational::from_i64(n)
}

fn homogeneous(p: &RPoint3, w: &Rational) -> H {
    [&p.x * w, &p.y * w, &p.z * w, w.clone()]
}

fn lerp(a: &H, b: &H, t: &Rational) -> H {
    let s = &q(1) - t;
    std::array::from_fn(|k| &(&a[k] * &s) + &(&b[k] * t))
}

fn add(a: &H, b: &H) -> H {
    std::array::from_fn(|k| &a[k] + &b[k])
}

fn sub(a: &H, b: &H) -> H {
    std::array::from_fn(|k| &a[k] - &b[k])
}

fn scale(a: &H, c: &Rational) -> H {
    std::array::from_fn(|k| &a[k] * c)
}

fn point(h: &H) -> RPoint3 {
    RPoint3::new(&h[0] / &h[3], &h[1] / &h[3], &h[2] / &h[3])
}

/// A rational Bezier curve by its homogeneous controls.
#[derive(Clone, Debug)]
struct Bezier(Vec<H>);

impl Bezier {
    fn degree(&self) -> usize {
        self.0.len() - 1
    }

    fn line(a: &RPoint3, b: &RPoint3) -> Self {
        Self(vec![homogeneous(a, &q(1)), homogeneous(b, &q(1))])
    }

    /// The arc from `a` to `b` about `centre`, counterclockwise about `axis`,
    /// shorter than a half turn. Its middle control is where the end tangents
    /// meet, and the weights 1, 1 and 2 / (1 + cos t) keep every control
    /// rational.
    fn arc(a: &RPoint3, b: &RPoint3, centre: &RPoint3, axis: &RVector3) -> Result<Self, Refusal> {
        let (u, v) = (a.minus(centre), b.minus(centre));
        let radius_sq = u.norm_squared();
        if radius_sq.is_zero()
            || v.norm_squared() != radius_sq
            || !u.dot(axis).is_zero()
            || !v.dot(axis).is_zero()
        {
            return Err(refused(
                "a fill arc needs equal radii in a plane square to its axis",
            ));
        }
        if u.cross(&v).dot(axis).sign() != Sign::Positive {
            return Err(refused(
                "a fill arc must turn less than half a circle; split it in the path",
            ));
        }
        let cosine = u.dot(&v) / radius_sq;
        let opening = q(1) + cosine;
        let middle = centre.plus(&u.plus(&v).scaled(&(q(1) / opening.clone())));
        Ok(Self(vec![
            homogeneous(a, &q(1)),
            homogeneous(&middle, &q(1)),
            homogeneous(b, &(q(2) / opening)),
        ]))
    }

    fn reversed(&self) -> Self {
        Self(self.0.iter().rev().cloned().collect())
    }

    fn scaled(&self, c: &Rational) -> Self {
        Self(self.0.iter().map(|h| scale(h, c)).collect())
    }

    /// The same curve after the parameter change that multiplies the i-th
    /// control by `rho^i`.
    fn reweighted(&self, rho: &Rational) -> Self {
        let mut factor = q(1);
        let mut out = Vec::with_capacity(self.0.len());
        for h in &self.0 {
            out.push(scale(h, &factor));
            factor = &factor * rho;
        }
        Self(out)
    }

    /// The two halves at parameter one half.
    fn split(&self) -> (Self, Self) {
        let half = Rational::from_ratio(1, 2).expect("one half");
        let mut rows = vec![self.0.clone()];
        while rows.last().expect("a row").len() > 1 {
            catallax_numbers::tick();
            let last = rows.last().expect("a row");
            let next = last.windows(2).map(|w| lerp(&w[0], &w[1], &half)).collect();
            rows.push(next);
        }
        let first = rows.iter().map(|r| r[0].clone()).collect();
        let second = rows.iter().rev().map(|r| r[r.len() - 1].clone()).collect();
        (Self(first), Self(second))
    }

    fn elevated(&self, degree: usize) -> Self {
        let mut controls = self.0.clone();
        while controls.len() - 1 < degree {
            catallax_numbers::tick();
            let n = controls.len() as i64;
            let mut next = Vec::with_capacity(controls.len() + 1);
            next.push(controls[0].clone());
            for i in 1..controls.len() {
                let t = Rational::from_ratio(i as i64, n).expect("positive count");
                next.push(lerp(&controls[i], &controls[i - 1], &t));
            }
            next.push(controls.last().expect("a control").clone());
            controls = next;
        }
        Self(controls)
    }

    fn start_weight(&self) -> &Rational {
        &self.0[0][3]
    }

    fn end_weight(&self) -> &Rational {
        &self.0[self.0.len() - 1][3]
    }
}

/// The Coons patch of four curves: `bottom` from corner 00 to 10, `top` from
/// 01 to 11, `left` from 00 to 01 and `right` from 10 to 11.
fn coons(
    bottom: &Bezier,
    top: &Bezier,
    left: &Bezier,
    right: &Bezier,
    dec: &mut Decider,
) -> Result<RationalPatch, Refusal> {
    // Walk the loop and give each curve one scale so that neighbours share
    // their corner's homogeneous coordinates. A line's parameter change
    // closes the loop.
    let mut walk = [
        bottom.clone(),
        right.clone(),
        top.reversed(),
        left.reversed(),
    ];
    let Some(line) = walk.iter().position(|c| c.degree() == 1) else {
        return Err(refused(
            "four arcs without a line need a weight change this fill does not make",
        ));
    };
    let mut ratio = q(1);
    for k in 0..4 {
        ratio = &ratio * &(walk[k].end_weight() / walk[(k + 1) % 4].start_weight());
    }
    walk[line] = walk[line].reweighted(&(q(1) / ratio));
    let mut factor = q(1);
    for k in 0..4 {
        walk[k] = walk[k].scaled(&factor);
        if k < 3 {
            factor = walk[k].end_weight() / walk[k + 1].start_weight();
        }
    }
    let [bottom, right, top, left] = walk;
    let (top, left) = (top.reversed(), left.reversed());
    let p = bottom.degree().max(top.degree());
    let r = left.degree().max(right.degree());
    let (bottom, top) = (bottom.elevated(p), top.elevated(p));
    let (left, right) = (left.elevated(r), right.elevated(r));
    let corners = [&bottom.0[0], &bottom.0[p], &top.0[0], &top.0[p]];
    let mut controls = Vec::with_capacity((p + 1) * (r + 1));
    let mut weights = Vec::with_capacity((p + 1) * (r + 1));
    for i in 0..=p {
        let s = Rational::from_ratio(i as i64, p as i64).expect("positive degree");
        for j in 0..=r {
            let t = Rational::from_ratio(j as i64, r as i64).expect("positive degree");
            let ruled_v = lerp(&bottom.0[i], &top.0[i], &t);
            let ruled_u = lerp(&left.0[j], &right.0[j], &s);
            let corner = lerp(
                &lerp(corners[0], corners[1], &s),
                &lerp(corners[2], corners[3], &s),
                &t,
            );
            let h = sub(&add(&ruled_v, &ruled_u), &corner);
            if h[3].sign() != Sign::Positive {
                return Err(refused("the fill's blended weights are not all positive"));
            }
            let x = point(&h);
            controls.push(Point3::new(x.x.into(), x.y.into(), x.z.into()));
            weights.push(h[3].clone().into());
        }
    }
    let knots = |d: usize| {
        let mut k = vec![q(0); d + 1];
        k.extend(vec![q(1); d + 1]);
        k
    };
    let carrier = BSplineSurface::new(
        [p, r],
        [knots(p), knots(r)],
        [p + 1, r + 1],
        controls,
        weights,
        dec,
    )?;
    RationalPatch::new(carrier, dec)
}

/// One boundary curve with its exact edge curve.
struct Piece {
    curve: Bezier,
    edge: Curve,
    sense: Sense,
}

fn line_piece(a: &RPoint3, b: &RPoint3) -> Piece {
    Piece {
        curve: Bezier::line(a, b),
        edge: Curve::Line(Line {
            origin: a.clone().into(),
            dir: b.minus(a).into(),
        }),
        sense: Sense::Same,
    }
}

fn arc_piece(
    a: &RPoint3,
    b: &RPoint3,
    centre: &RPoint3,
    axis: &RVector3,
) -> Result<Piece, Refusal> {
    Ok(Piece {
        curve: Bezier::arc(a, b, centre, axis)?,
        edge: Curve::Circle(Circle {
            center: centre.clone().into(),
            normal: axis.clone().into(),
            radius_sq: a.minus(centre).norm_squared().into(),
            ref_dir: a.minus(centre).into(),
        }),
        sense: Sense::Same,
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

fn edge(model: &mut Model, curve: Curve, sense: Sense, ends: [VertexId; 2]) -> EdgeId {
    let curve = model.geom_mut().add_curve(curve);
    model.add_edge(Edge {
        curve,
        sense,
        start: Some(ends[0]),
        end: Some(ends[1]),
        tolerance: None,
    })
}

/// A rational bound on the distance of every control from the origin.
fn reach(patch: &RationalPatch) -> Rational {
    patch
        .carrier()
        .controls()
        .iter()
        .filter_map(|p| p.as_rational())
        .map(|p| p.x.abs() + p.y.abs() + p.z.abs())
        .max()
        .unwrap_or_else(|| q(0))
}

fn face(
    model: &mut Model,
    patch: RationalPatch,
    path: Vec<(EdgeId, Sense)>,
    origins: Vec<Origin>,
) -> catallax_topology::FaceId {
    crate::extrude::face(
        model,
        Surface::BSpline(SplineSupport::RationalPatch(patch)),
        Sense::Same,
        vec![path],
        None,
        origins,
    )
}

fn rational_point(p: &catallax_recipe::Point3) -> RPoint3 {
    RPoint3::new(
        p.0[0].value().clone(),
        p.0[1].value().clone(),
        p.0[2].value().clone(),
    )
}

fn rational_vector(v: &catallax_recipe::Vector3) -> RVector3 {
    RVector3::new(
        v.0[0].value().clone(),
        v.0[1].value().clone(),
        v.0[2].value().clone(),
    )
}

/// The sheet filling a closed path of lines and arcs.
pub(crate) fn boundary(
    model: &mut Model,
    start: &catallax_recipe::Point3,
    segments: &[PathSegment],
    step: &StepId,
    dec: &mut Decider,
) -> Result<(BodyId, Rational), Refusal> {
    let mut from = rational_point(start);
    let mut pieces = Vec::with_capacity(segments.len());
    let mut ids: Vec<ElementId> = Vec::with_capacity(segments.len());
    let mut corners = Vec::with_capacity(segments.len());
    for segment in segments {
        let (piece, to) = match segment {
            PathSegment::Line { id, to, .. } => {
                let to = rational_point(to);
                if to == from {
                    return Err(refused("a fill line needs distinct ends"));
                }
                ids.push(id.clone());
                (line_piece(&from, &to), to)
            }
            PathSegment::Arc {
                id,
                centre,
                to,
                axis,
                ..
            } => {
                let to = rational_point(to);
                ids.push(id.clone());
                (
                    arc_piece(&from, &to, &rational_point(centre), &rational_vector(axis))?,
                    to,
                )
            }
            _ => return Err(refused("a fill boundary is made of lines and arcs")),
        };
        corners.push(from);
        pieces.push(piece);
        from = to;
    }
    let n = pieces.len();
    let origin = |id: &ElementId| Origin {
        step: step.clone(),
        role: Role::Fill {
            segment: Some(id.clone()),
        },
    };
    let corner_vertices: Vec<_> = corners.iter().map(|p| vertex(model, p)).collect();
    let mut faces = Vec::new();
    let mut radius = q(0);
    if n == 4 {
        let mut path = Vec::with_capacity(4);
        for (k, piece) in pieces.iter().enumerate() {
            let e = edge(
                model,
                piece.edge.clone(),
                piece.sense,
                [corner_vertices[k], corner_vertices[(k + 1) % 4]],
            );
            path.push((e, Sense::Same));
        }
        let patch = coons(
            &pieces[0].curve,
            &pieces[2].curve.reversed(),
            &pieces[3].curve.reversed(),
            &pieces[1].curve,
            dec,
        )?;
        radius = reach(&patch);
        faces.push(face(model, patch, path, vec![origin(&ids[0])]));
    } else {
        let halves: Vec<_> = pieces.iter().map(|p| p.curve.split()).collect();
        let middles: Vec<RPoint3> = halves
            .iter()
            .map(|(first, _)| point(&first.0[first.0.len() - 1]))
            .collect();
        let mut sum = RVector3::zero();
        for m in &middles {
            sum = sum.plus(&m.minus(&RPoint3::origin()));
        }
        let centre =
            RPoint3::origin().plus(&sum.scaled(&Rational::from_ratio(1, n as i64).expect("count")));
        let centre_vertex = vertex(model, &centre);
        let middle_vertices: Vec<_> = middles.iter().map(|p| vertex(model, p)).collect();
        let mut first_edges = Vec::with_capacity(n);
        let mut second_edges = Vec::with_capacity(n);
        let mut spokes = Vec::with_capacity(n);
        for k in 0..n {
            first_edges.push(edge(
                model,
                pieces[k].edge.clone(),
                pieces[k].sense,
                [corner_vertices[k], middle_vertices[k]],
            ));
            second_edges.push(edge(
                model,
                pieces[k].edge.clone(),
                pieces[k].sense,
                [middle_vertices[k], corner_vertices[(k + 1) % n]],
            ));
            spokes.push(edge(
                model,
                Curve::Line(Line {
                    origin: middles[k].clone().into(),
                    dir: centre.minus(&middles[k]).into(),
                }),
                Sense::Same,
                [middle_vertices[k], centre_vertex],
            ));
        }
        for k in 0..n {
            let before = (k + n - 1) % n;
            let patch = coons(
                &halves[k].0,
                &Bezier::line(&middles[before], &centre),
                &halves[before].1.reversed(),
                &Bezier::line(&middles[k], &centre),
                dec,
            )?;
            radius = radius.max(reach(&patch));
            let path = vec![
                (first_edges[k], Sense::Same),
                (spokes[k], Sense::Same),
                (spokes[before], Sense::Reversed),
                (second_edges[before], Sense::Same),
            ];
            faces.push(face(model, patch, path, vec![origin(&ids[k])]));
        }
    }
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    Ok((
        model.add_body(Body {
            kind: BodyKind::Surface,
            lumps: vec![lump],
            wires: Vec::new(),
            marks: MarkLog::new(),
        }),
        radius,
    ))
}

/// The body with the matching face left out and filled again from its edges.
pub(crate) fn face_of(
    model: &mut Model,
    body: BodyId,
    pattern: &OriginPattern,
    step: &StepId,
    dec: &mut Decider,
) -> Result<(BodyId, Rational), Refusal> {
    let matching: Vec<_> = model
        .faces_of_body(body)
        .into_iter()
        .filter(|id| model.face_origins(*id).iter().any(|o| pattern.matches(o)))
        .collect();
    let [old] = matching.as_slice() else {
        return Err(Refusal::new(
            "fill.face",
            "the fill's face pattern must match exactly one face of the body",
        ));
    };
    let old = *old;
    let definition = model.face(old).clone();
    let [loop_id] = definition.loops.as_slice() else {
        return Err(refused(
            "a face left out and filled needs one boundary loop",
        ));
    };
    let Loop::Coedges(coedges) = model.loop_(*loop_id).clone() else {
        return Err(refused("a face left out and filled needs edges"));
    };
    if coedges.len() != 4 {
        return Err(refused("a face left out and filled needs four edges"));
    }
    let mut curves = Vec::with_capacity(4);
    let mut path = Vec::with_capacity(4);
    for coedge in &coedges {
        let use_ = model.coedge(*coedge).clone();
        let e = model.edge(use_.edge).clone();
        let (Some(a), Some(b)) = (e.start, e.end) else {
            return Err(refused(
                "a face left out and filled needs edges with two ends",
            ));
        };
        let at = |v: VertexId| {
            model
                .geom()
                .position(model.vertex(v).point)
                .as_rational()
                .ok_or_else(|| refused("a face left out and filled needs rational corners"))
        };
        let (from, to) = if use_.sense == Sense::Same {
            (at(a)?, at(b)?)
        } else {
            (at(b)?, at(a)?)
        };
        let curve = match model.geom().curve(e.curve) {
            Curve::Line(_) => Bezier::line(&from, &to),
            Curve::Circle(circle) => {
                let (Some(centre), Some(normal)) =
                    (circle.center.as_rational(), circle.normal.as_rational())
                else {
                    return Err(refused("a face left out and filled needs rational arcs"));
                };
                let forward = (e.sense == Sense::Same) == (use_.sense == Sense::Same);
                let axis = if forward {
                    normal
                } else {
                    normal.scaled(&q(-1))
                };
                Bezier::arc(&from, &to, &centre, &axis)?
            }
            _ => {
                return Err(refused(
                    "a face left out and filled is bounded by lines and arcs",
                ));
            }
        };
        curves.push(curve);
        path.push((use_.edge, use_.sense));
    }
    let patch = coons(
        &curves[0],
        &curves[2].reversed(),
        &curves[3].reversed(),
        &curves[1],
        dec,
    )?;
    let radius = reach(&patch);
    let filled = face(
        model,
        patch,
        path,
        vec![Origin {
            step: step.clone(),
            role: Role::Fill { segment: None },
        }],
    );
    let source = model.body(body).clone();
    let mut lumps = Vec::with_capacity(source.lumps.len());
    for lump in &source.lumps {
        let mut shells = Vec::new();
        for shell in &model.lump(*lump).shells.clone() {
            let faces = model
                .shell(*shell)
                .faces
                .iter()
                .map(|f| if *f == old { filled } else { *f })
                .collect();
            shells.push(model.add_shell(Shell { faces }));
        }
        lumps.push(model.add_lump(Lump { shells }));
    }
    Ok((model.add_body(Body { lumps, ..source }), radius))
}
