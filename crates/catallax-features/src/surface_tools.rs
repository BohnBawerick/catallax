//! The curves of a path as tools of imprint and split (RECIPE.md sections
//! 4.23 and 4.24): a wire lying on a body, or the sheet the curves sweep
//! along a direction.
//!
//! The sheet's normal is the path's tangent crossed with the direction. A
//! line sweeps a plane, an arc a circular cylinder when the direction is its
//! axis and an elliptic cylinder when it is oblique, and a spline sweeps one
//! exact ruled rational chart per Bezier span. The sheet runs far enough both
//! ways along the direction to pass every point of the body it cuts, so its
//! far edges never meet that body.

use std::collections::BTreeSet;

use catallax_numbers::{Decider, MarkLog, Rational, Real, Refusal, Sign};
use catallax_recipe::{FaceRef, Origin, PathSegment};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Circle, Curve, Cylinder, EllipticCylinder, Line, Plane, PointDef,
    RPoint3, RVector3, RationalAtlas, SplineBoundary, SplineSupport, Surface,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, EdgeId, FaceId, Lump, Model, Sense, Shell, Vertex,
    VertexId, Wire,
};

use crate::sweep::{Path, PathCurve};

/// One piece of a path between two of its vertices.
enum Piece {
    Line,
    /// An arc about `centre`, boxed to keep the pieces small.
    Arc {
        centre: Box<RPoint3>,
        axis: Box<RVector3>,
    },
    /// One Bezier span of a spline: its Euclidean controls and weights.
    Span {
        controls: Vec<RPoint3>,
        weights: Vec<Rational>,
    },
    /// A whole spline segment, for a wire.
    Spline(BSplineCurve),
}

struct Run {
    from: RPoint3,
    to: RPoint3,
    piece: Piece,
}

fn rpoint(p: &catallax_recipe::Point3) -> RPoint3 {
    RPoint3::new(
        p.0[0].value().clone(),
        p.0[1].value().clone(),
        p.0[2].value().clone(),
    )
}

fn spline_curve(segment: &PathSegment, dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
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
    BSplineCurve::new(
        *degree,
        knots.iter().map(|k| k.value().clone()).collect(),
        control_points.iter().map(|p| rpoint(p).to_real()).collect(),
        weights
            .iter()
            .map(|w| Real::from(w.value().clone()))
            .collect(),
        dec,
    )
}

fn rational(value: &Real) -> Result<Rational, Refusal> {
    value.rational_ref().cloned().ok_or_else(|| {
        Refusal::new(
            "features.sheet-spline",
            "a spline span's Bezier controls are not rational",
        )
    })
}

/// The path as pieces between vertices: each spline segment whole for a
/// wire, or as its Bezier spans for a sheet.
fn runs(path: &Path, spans: bool, dec: &mut Decider) -> Result<Vec<Run>, Refusal> {
    let mut runs = Vec::new();
    for (_, from, to, curve) in path.curves() {
        match curve {
            PathCurve::Line => runs.push(Run {
                from: from.clone(),
                to: to.clone(),
                piece: Piece::Line,
            }),
            PathCurve::Arc { centre, axis } => runs.push(Run {
                from: from.clone(),
                to: to.clone(),
                piece: Piece::Arc {
                    centre: Box::new(centre.clone()),
                    axis: Box::new(axis.clone()),
                },
            }),
            PathCurve::Spline(segment) => {
                let curve = spline_curve(segment, dec)?;
                if !spans {
                    runs.push(Run {
                        from: from.clone(),
                        to: to.clone(),
                        piece: Piece::Spline(curve),
                    });
                    continue;
                }
                let indices: Vec<usize> = curve.spans().map(|(span, _)| span).collect();
                for span in indices {
                    let homogeneous = curve.span_bezier_controls(span, dec)?;
                    let mut controls = Vec::with_capacity(homogeneous.len());
                    let mut weights = Vec::with_capacity(homogeneous.len());
                    for p in &homogeneous {
                        catallax_numbers::tick();
                        let w = rational(&p[3])?;
                        controls.push(RPoint3::new(
                            &rational(&p[0])? / &w,
                            &rational(&p[1])? / &w,
                            &rational(&p[2])? / &w,
                        ));
                        weights.push(w);
                    }
                    runs.push(Run {
                        from: controls[0].clone(),
                        to: controls[controls.len() - 1].clone(),
                        piece: Piece::Span { controls, weights },
                    });
                }
            }
        }
    }
    Ok(runs)
}

fn vertex(model: &mut Model, point: &RPoint3) -> VertexId {
    let point = model
        .geom_mut()
        .add_point(PointDef::Explicit(point.to_real()));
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

/// The run's curve moved by `offset`.
fn rail(run: &Run, offset: &RVector3) -> Curve {
    match &run.piece {
        Piece::Line => Curve::Line(Line {
            origin: run.from.plus(offset).to_real(),
            dir: run.to.minus(&run.from).into(),
        }),
        Piece::Arc { centre, axis } => {
            let radius = run.from.minus(centre);
            Curve::Circle(Circle {
                center: centre.plus(offset).to_real(),
                normal: RVector3::clone(axis).into(),
                radius_sq: radius.norm_squared().into(),
                ref_dir: radius.into(),
            })
        }
        Piece::Spline(curve) => Curve::BSpline(curve.clone()),
        Piece::Span { .. } => unreachable!("a span's rails come from its band"),
    }
}

/// A wire body of the path's curves, in path order, to imprint where they
/// lie on a body. An empty path gives the empty body, which imprints
/// nothing.
pub(crate) fn path_wire(
    model: &mut Model,
    path: &Path,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let runs = runs(path, false, dec)?;
    let Some(first) = runs.first() else {
        return Ok(catallax_topology::empty(model));
    };
    let start = vertex(model, &first.from);
    let mut previous = start;
    let mut coedges = Vec::with_capacity(runs.len());
    for (index, run) in runs.iter().enumerate() {
        let end = if index + 1 == runs.len() && run.to == first.from {
            start
        } else {
            vertex(model, &run.to)
        };
        let edge = edge(model, rail(run, &RVector3::zero()), [previous, end]);
        coedges.push(model.add_coedge(Coedge {
            edge,
            sense: Sense::Same,
        }));
        previous = end;
    }
    Ok(model.add_body(Body {
        kind: BodyKind::Wire,
        lumps: Vec::new(),
        wires: vec![Wire { coedges }],
        marks: MarkLog::new(),
    }))
}

fn l1(point: &RPoint3) -> Rational {
    point.x.abs() + point.y.abs() + point.z.abs()
}

fn sheet_refusal(code: &'static str, detail: &str) -> Refusal {
    Refusal::new(code, detail)
}

/// The sheet the path's curves sweep along `direction`, both ways, far
/// enough that every point of the sheet's far edges lies more than `reach`
/// from the origin. Every face carries `origins`. An empty path sweeps no
/// sheet.
///
/// Refuses `features.zero-direction` for a zero direction,
/// `features.sheet-along-direction` for a line along the direction,
/// `features.sheet-arc-in-plane` for an arc whose plane holds the
/// direction, and `features.sheet-spline` for a spline span whose ruled
/// patch along the direction does not embed.
pub(crate) fn swept_sheet(
    model: &mut Model,
    path: &Path,
    direction: &RVector3,
    reach: &Rational,
    origins: &[Origin],
    dec: &mut Decider,
) -> Result<Option<BodyId>, Refusal> {
    if direction.is_zero() {
        return Err(sheet_refusal(
            "features.zero-direction",
            "a sheet's direction must not be zero",
        ));
    }
    let runs = runs(path, true, dec)?;
    if runs.is_empty() {
        return Ok(None);
    }
    // Every path point lies within `bound` of the origin: convex hulls of
    // spans, and an arc within its radius of its centre.
    let mut bound = Rational::zero();
    for run in &runs {
        let here = match &run.piece {
            Piece::Line => l1(&run.from).max(l1(&run.to)),
            Piece::Arc { centre, .. } => {
                l1(centre) + l1(&RPoint3::origin().plus(&run.from.minus(centre)))
            }
            Piece::Span { controls, .. } => {
                controls.iter().map(l1).max().expect("a span has controls")
            }
            Piece::Spline(_) => unreachable!("a sheet reads spans"),
        };
        bound = bound.max(here);
    }
    // |p + t d| >= |t| |d|_inf - |p| > reach once |t| |d|_inf > reach + bound.
    let largest = direction
        .x
        .abs()
        .max(direction.y.abs())
        .max(direction.z.abs());
    let length = &(&(reach.abs() + bound) / &largest) + &Rational::one();
    let low = direction.scaled(&-length.clone());
    let span = direction.scaled(&(&length + &length));
    let high = low.plus(&span);
    let closed = runs.len() > 1 && runs[runs.len() - 1].to == runs[0].from;
    let joints = runs.len() + usize::from(!closed);
    let mut corners = Vec::with_capacity(joints);
    let mut verticals = Vec::with_capacity(joints);
    for index in 0..joints {
        let point = if index == 0 {
            &runs[0].from
        } else {
            &runs[index - 1].to
        };
        let ends = [
            vertex(model, &point.plus(&low)),
            vertex(model, &point.plus(&high)),
        ];
        verticals.push(edge(
            model,
            Curve::Line(Line {
                origin: point.plus(&low).to_real(),
                dir: span.clone().into(),
            }),
            ends,
        ));
        corners.push(ends);
    }
    let mut faces = Vec::with_capacity(runs.len());
    for (index, run) in runs.iter().enumerate() {
        dec.charge_work(1)?;
        let next = (index + 1) % joints;
        let (surface, sense, rails) = match &run.piece {
            Piece::Line => {
                let normal = run.to.minus(&run.from).cross(direction);
                if normal.is_zero() {
                    return Err(sheet_refusal(
                        "features.sheet-along-direction",
                        "a line of the path runs along the direction, so it sweeps no sheet",
                    ));
                }
                (
                    Surface::Plane(Plane {
                        origin: run.from.to_real(),
                        normal: normal.into(),
                        ref_dir: direction.clone().into(),
                    }),
                    Sense::Same,
                    [rail(run, &low), rail(run, &high)],
                )
            }
            Piece::Arc { centre, axis } => {
                let height = axis.dot(direction);
                if height.is_zero() {
                    return Err(sheet_refusal(
                        "features.sheet-arc-in-plane",
                        "an arc whose plane holds the direction sweeps no sheet",
                    ));
                }
                let radius = run.from.minus(centre);
                let radius_sq = radius.norm_squared();
                let across = axis.cross(direction);
                let surface = if across.is_zero() {
                    Surface::Cylinder(Cylinder {
                        origin: centre.to_real(),
                        axis: RVector3::clone(axis).into(),
                        radius_sq: radius_sq.into(),
                        ref_dir: radius.into(),
                    })
                } else {
                    // The section normal to the direction is an ellipse whose
                    // minor semi-axis is the radius times the cosine of the
                    // angle between the axis and the direction.
                    let minor = &(&radius_sq * &(&height * &height))
                        / &(&axis.norm_squared() * &direction.norm_squared());
                    Surface::EllipticCylinder(EllipticCylinder {
                        origin: centre.to_real(),
                        axis: direction.clone().into(),
                        major_dir: across.into(),
                        major_sq: radius_sq.into(),
                        minor_sq: minor.into(),
                    })
                };
                // The tangent crossed with the direction points away from
                // the axis when the direction follows the arc's axis.
                let sense = if height.sign() == Sign::Positive {
                    Sense::Same
                } else {
                    Sense::Reversed
                };
                (surface, sense, [rail(run, &low), rail(run, &high)])
            }
            Piece::Span { controls, weights } => {
                // The ruled patch C(u) + v d over one Bezier span, with the
                // span's own controls and weights at both ends of the ruling.
                let degree = controls.len() - 1;
                let mut net = Vec::with_capacity(2 * controls.len());
                let mut net_weights = Vec::with_capacity(2 * controls.len());
                for (point, weight) in controls.iter().zip(weights) {
                    for offset in [&low, &high] {
                        net.push(point.plus(offset).to_real());
                        net_weights.push(Real::from(weight.clone()));
                    }
                }
                let bezier: Vec<Rational> = std::iter::repeat_n(Rational::zero(), degree + 1)
                    .chain(std::iter::repeat_n(Rational::one(), degree + 1))
                    .collect();
                let ruling = vec![
                    Rational::zero(),
                    Rational::zero(),
                    Rational::one(),
                    Rational::one(),
                ];
                let carrier = BSplineSurface::new(
                    [degree, 1],
                    [bezier, ruling],
                    [degree + 1, 2],
                    net,
                    net_weights,
                    dec,
                )?;
                // One Bezier span is smooth, so it is one atlas of one chart;
                // trimmed pieces of an atlas face keep exact chart membership.
                let atlas = match RationalAtlas::partition(carrier, [false, false], dec) {
                    Ok(atlases) if atlases.len() == 1 => {
                        atlases.into_iter().next().expect("one atlas")
                    }
                    Ok(_) => {
                        return Err(sheet_refusal(
                            "features.sheet-spline",
                            "a spline span sweeps more than one smooth chart",
                        ));
                    }
                    Err(refusal) => {
                        return Err(sheet_refusal(
                            "features.sheet-spline",
                            &format!(
                                "a spline span sweeps no embedded patch along the direction: {}",
                                refusal.detail
                            ),
                        ));
                    }
                };
                let chart = atlas.charts()[0].patch();
                let rails = [
                    Curve::BSpline(chart.boundary(SplineBoundary::VMin)),
                    Curve::BSpline(chart.boundary(SplineBoundary::VMax)),
                ];
                (
                    Surface::BSpline(SplineSupport::RationalAtlas(atlas)),
                    Sense::Same,
                    rails,
                )
            }
            Piece::Spline(_) => unreachable!("a sheet reads spans"),
        };
        let [lower, upper] = rails;
        let lower = edge(model, lower, [corners[index][0], corners[next][0]]);
        let upper = edge(model, upper, [corners[index][1], corners[next][1]]);
        let boundary = vec![
            (lower, Sense::Same),
            (verticals[next], Sense::Same),
            (upper, Sense::Reversed),
            (verticals[index], Sense::Reversed),
        ];
        faces.push(crate::extrude::face(
            model,
            surface,
            sense,
            vec![boundary],
            None,
            origins.to_vec(),
        ));
    }
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    Ok(Some(model.add_body(Body {
        kind: BodyKind::Surface,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    })))
}

/// A sheet body of one face on an exact spline surface, bounded by the
/// surface's four boundary rows: a split or imprint tool the recipe's swept
/// sheets do not cover, such as a doubly curved one. The surface must be one
/// smooth chart, so a surface with interior knots where it is not smooth
/// refuses `features.sheet-spline`, as does one whose chart does not embed.
pub fn spline_sheet(
    model: &mut Model,
    carrier: BSplineSurface,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let atlas = match RationalAtlas::partition(carrier, [false, false], dec) {
        Ok(atlases) if atlases.len() == 1 && atlases[0].charts().len() == 1 => {
            atlases.into_iter().next().expect("one atlas")
        }
        Ok(_) => {
            return Err(sheet_refusal(
                "features.sheet-spline",
                "a sheet surface must be one smooth chart",
            ));
        }
        Err(refusal) => {
            return Err(sheet_refusal(
                "features.sheet-spline",
                &format!("the sheet surface does not embed: {}", refusal.detail),
            ));
        }
    };
    let chart = atlas.charts()[0].patch();
    let rows = [
        SplineBoundary::VMin,
        SplineBoundary::UMax,
        SplineBoundary::VMax,
        SplineBoundary::UMin,
    ]
    .map(|row| chart.boundary(row));
    // A clamped row passes through its end control points.
    let corner = |curve: &BSplineCurve, last: bool| {
        let point = if last {
            curve.controls().last()
        } else {
            curve.controls().next()
        };
        point.expect("a row has control points").clone()
    };
    // The corners at (u, v) = (0, 0), (1, 0), (1, 1) and (0, 1).
    let corners = [
        corner(&rows[0], false),
        corner(&rows[0], true),
        corner(&rows[1], true),
        corner(&rows[2], false),
    ]
    .map(|point| {
        let point = model.geom_mut().add_point(PointDef::Explicit(point));
        model.add_vertex(Vertex {
            point,
            tolerance: None,
        })
    });
    let [low, right, high, left] = rows;
    let low = edge(model, Curve::BSpline(low), [corners[0], corners[1]]);
    let right = edge(model, Curve::BSpline(right), [corners[1], corners[2]]);
    let high = edge(model, Curve::BSpline(high), [corners[3], corners[2]]);
    let left = edge(model, Curve::BSpline(left), [corners[0], corners[3]]);
    let face = crate::extrude::face(
        model,
        Surface::BSpline(SplineSupport::RationalAtlas(atlas)),
        Sense::Same,
        vec![vec![
            (low, Sense::Same),
            (right, Sense::Same),
            (high, Sense::Reversed),
            (left, Sense::Reversed),
        ]],
        None,
        Vec::new(),
    );
    let shell = model.add_shell(Shell { faces: vec![face] });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    Ok(model.add_body(Body {
        kind: BodyKind::Surface,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    }))
}

fn face_edges(model: &Model, face: FaceId) -> BTreeSet<EdgeId> {
    let mut edges = BTreeSet::new();
    for &lp in &model.face(face).loops {
        if let catallax_topology::Loop::Coedges(coedges) = model.loop_(lp) {
            edges.extend(coedges.iter().map(|&coedge| model.coedge(coedge).edge));
        }
    }
    edges
}

/// The faces of `body` each reference names: every face whose origins it
/// matches and that touches the faces it names, or with `near`, the one
/// closest to that point.
pub(crate) fn chosen_faces(
    model: &mut Model,
    body: BodyId,
    references: &[FaceRef],
    dec: &mut Decider,
) -> Result<Vec<FaceId>, Refusal> {
    let mut chosen = BTreeSet::new();
    for reference in references {
        if reference.near.is_some() {
            chosen.insert(crate::end_condition::face::select(
                model, body, reference, dec,
            )?);
            continue;
        }
        let faces = model.faces_of_body(body);
        let edges: Vec<BTreeSet<EdgeId>> =
            faces.iter().map(|&face| face_edges(model, face)).collect();
        let before = chosen.len();
        for (i, &face) in faces.iter().enumerate() {
            let touching = reference.touching.iter().all(|pattern| {
                faces.iter().enumerate().any(|(j, &other)| {
                    j != i
                        && !edges[i].is_disjoint(&edges[j])
                        && model
                            .face_origins(other)
                            .iter()
                            .any(|origin| pattern.matches(origin))
                })
            });
            if touching && reference.matches_origins(model.face_origins(face)) {
                chosen.insert(face);
            }
        }
        if chosen.len() == before {
            return Err(Refusal::new(
                "recipe.missing-reference",
                "a face reference matches no face of the target",
            ));
        }
    }
    Ok(chosen.into_iter().collect())
}

/// RECIPE.md section 4.24: the part of `target` on the `keep` side of the
/// sheet the path sweeps along `direction`; `radius` bounds the target's
/// distance from the origin. Faces on the sheet carry `cut`. Every piece
/// must lie on one side of the sheet: a piece the sheet misses, or one it
/// bounds from both sides, refuses with `features.split-side`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn split_by_path(
    model: &mut Model,
    target: BodyId,
    radius: &Rational,
    path: &Path,
    direction: &RVector3,
    keep: catallax_recipe::SplitSide,
    cut: Origin,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let Some(sheet) = swept_sheet(model, path, direction, radius, &[cut], dec)? else {
        return Err(Refusal::new(
            "features.split-side",
            "an empty path sweeps no sheet, so no side of it is defined",
        ));
    };
    let split =
        catallax_boolean::split_by_sheet(model, target, sheet, dec).map_err(|e| e.refusal)?;
    let wanted = match keep {
        catallax_recipe::SplitSide::Above => catallax_boolean::SheetSide::Front,
        catallax_recipe::SplitSide::Below => catallax_boolean::SheetSide::Back,
    };
    let mut lumps = Vec::new();
    for piece in &split.pieces {
        match piece.side {
            side if side == wanted => lumps.extend(model.body(piece.body).lumps.iter().copied()),
            catallax_boolean::SheetSide::Front | catallax_boolean::SheetSide::Back => {}
            catallax_boolean::SheetSide::Both | catallax_boolean::SheetSide::Neither => {
                return Err(Refusal::new(
                    "features.split-side",
                    "a piece of the target lies on both sides of the sheet or on neither",
                ));
            }
        }
    }
    Ok(model.add_body(Body {
        kind: if lumps.is_empty() {
            BodyKind::Empty
        } else {
            BodyKind::Solid
        },
        lumps,
        wires: Vec::new(),
        marks: split.marks,
    }))
}
