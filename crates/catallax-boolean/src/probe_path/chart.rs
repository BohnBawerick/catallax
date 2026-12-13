//! Interior witnesses of a rational patch face from a section arc on it: a
//! straight step in the patch's own parameters to a rational point, kept
//! clear of the boundary by certified parameter boxes of the section arcs.

use super::bezier::{Straight, ends_search, swept};
use crate::geometry::natural_ends;
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, StrictSign};
use catallax_shapes::{
    Curve, CurveId, Point3, RationalPatch, SplineBoundary, SplineSupport, Surface, SurfaceId,
    Vector3,
};
use catallax_topology::{CoedgeId, EdgeId, Model};

/// What a step from a section arc found.
pub(crate) enum ChartProbe {
    /// The exact probe must decide.
    Declined,
    /// The chart rejected this step. The exact probe takes another path and
    /// is asked next, at the same step.
    Blocked,
    /// A rational point of the patch strictly left of the source arc.
    Found(Point3),
}

fn dyadic(value: &Rational, digits: i64) -> Rational {
    Rational::from_integer(value.mul_pow2(digits).floor()).mul_pow2(-digits)
}

fn on_patch(branch: &catallax_shapes::PatchSectionBranch, patch: &RationalPatch) -> bool {
    matches!(branch.charts(), [chart] if chart.shares_definition_nodes(patch))
}

/// Put eligible starts first and return their count. Every remaining start
/// goes straight to the exact probe, including on faces with a chart start.
pub(crate) fn order_starts(
    model: &Model,
    (surface_id, surface): (SurfaceId, &Surface),
    coedges: &mut [CoedgeId],
    barriers: &[EdgeId],
    dec: &Decider,
) -> usize {
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) = surface else {
        return 0;
    };
    if dec.policy().max_precision_bits == 0 {
        return 0;
    }
    let source = |coedge: &CoedgeId| {
        let curve = model.edge(model.coedge(*coedge).edge).curve;
        matches!(model.geom().curve(curve), Curve::PatchSection(branch)
            if on_patch(branch, patch) && branch.spans_are_rational())
    };
    let count = coedges.iter().filter(|coedge| source(coedge)).count();
    if count == 0 {
        return 0;
    }
    // The endpoint must lie strictly inside the patch on one of the grids
    // used by `probe`. Every coarser grid is a subset of the finest one.
    let digits = i64::from(dec.policy().max_precision_bits.clamp(8, 128) / 4 * 4);
    let spacing = Rational::one().mul_pow2(-digits);
    if patch
        .domain()
        .iter()
        .any(|[lo, hi]| &(&dyadic(lo, digits) + &spacing) >= hi)
    {
        return 0;
    }
    let carrier = patch.carrier();
    if !barriers.iter().all(|&edge| {
        let curve = model.edge(edge).curve;
        match model.geom().curve(curve) {
            Curve::BSpline(row) => {
                [
                    SplineBoundary::UMin,
                    SplineBoundary::UMax,
                    SplineBoundary::VMin,
                    SplineBoundary::VMax,
                ]
                .into_iter()
                .any(|side| row.is_boundary_of(carrier, side))
                    || crate::curve_pair::PatchWalls::is_row(model, surface_id, curve)
            }
            Curve::PatchSection(branch) => on_patch(branch, patch),
            _ => false,
        }
    }) {
        return 0;
    }
    if count != coedges.len() {
        coedges.sort_by_key(|coedge| !source(coedge));
    }
    count
}

/// A rational point of the patch reached from `p` on the source arc by a
/// straight path in the patch's parameters that leaves the arc to its left
/// and meets no barrier after its start.
pub(crate) fn probe(
    model: &Model,
    surface: &Surface,
    (p, source): (&Point3, CurveId),
    left: &Vector3,
    step: &Real,
    barriers: &[EdgeId],
    dec: &mut Decider,
) -> Result<ChartProbe, Refusal> {
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) = surface else {
        return Ok(ChartProbe::Declined);
    };
    let source_curve = model.geom().curve(source);
    let Curve::PatchSection(branch) = source_curve else {
        return Ok(ChartProbe::Declined);
    };
    if !on_patch(branch, patch) {
        return Ok(ChartProbe::Declined);
    }
    let carrier = patch.carrier();
    let bits = dec.policy().max_precision_bits.min(128);
    let Some((_, at)) = branch.parameters_of(p, dec)? else {
        return Ok(ChartProbe::Declined);
    };
    let at = [
        dec.enclose_budgeted_at(&at[0], bits)?,
        dec.enclose_budgeted_at(&at[1], bits)?,
    ];
    // One knot rectangle holds the start, and the end with it.
    let knots = carrier.knots();
    let mut spans = carrier.span_indices().filter(|span| {
        (0..2).all(|axis| {
            at[axis].lo() >= knots[axis][span[axis]] && at[axis].hi() <= knots[axis][span[axis] + 1]
        })
    });
    let (Some(span), None) = (spans.next(), spans.next()) else {
        return Ok(ChartProbe::Declined);
    };
    let homogeneous = carrier.span_polynomials(span, dec)?;
    if homogeneous
        .iter()
        .any(|coordinate| coordinate.rational().is_none())
    {
        return Ok(ChartProbe::Declined);
    }
    // The patch's two parameter derivatives at the start.
    let weight = homogeneous[3].eval_ball(&at, dec)?;
    let mut derivatives: [Vec<Ball>; 2] = [Vec::new(), Vec::new()];
    for (axis, derivative) in derivatives.iter_mut().enumerate() {
        let weight_slope = homogeneous[3].partial(axis).eval_ball(&at, dec)?;
        for coordinate in &homogeneous[..3] {
            let value = coordinate.eval_ball(&at, dec)?;
            let slope = coordinate.partial(axis).eval_ball(&at, dec)?;
            let Some(quotient) =
                (&(&slope * &weight) - &(&value * &weight_slope)).checked_div(&(&weight * &weight))
            else {
                return Ok(ChartProbe::Declined);
            };
            derivative.push(quotient);
        }
    }
    let left = [
        dec.enclose_budgeted_at(&left.x, bits)?,
        dec.enclose_budgeted_at(&left.y, bits)?,
        dec.enclose_budgeted_at(&left.z, bits)?,
    ];
    let dot = |a: &[Ball], b: &[Ball]| &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2]);
    let [du, dv] = &derivatives;
    let (a, b, c) = (dot(du, du), dot(du, dv), dot(dv, dv));
    let (u, v) = (dot(du, &left), dot(dv, &left));
    let determinant = &(&a * &c) - &(&b * &b);
    let step = dec.enclose_budgeted_at(step, bits)?;
    let (Some(first), Some(second)) = (
        (&(&(&c * &u) - &(&b * &v)) * &step).checked_div(&determinant),
        (&(&(&a * &v) - &(&b * &u)) * &step).checked_div(&determinant),
    ) else {
        return Ok(ChartProbe::Declined);
    };
    // The end is a dyadic point near the step's own, fine against the step.
    let moves = [first.mid(), second.mid()];
    let reach = moves[0].abs().max(moves[1].abs());
    if reach.is_zero() {
        return Ok(ChartProbe::Declined);
    }
    // The grid follows the step however small the parameter domain is. A
    // grid finer than the start's own enclosure would mean nothing.
    let mut digits = 8_i64;
    while Rational::one().mul_pow2(-digits) > reach.mul_pow2(-6) {
        digits += 4;
        if digits > i64::from(bits) {
            return Ok(ChartProbe::Declined);
        }
    }
    let target = std::array::from_fn(|axis| at[axis].mid() + moves[axis].clone());
    let to = target.each_ref().map(|value| dyadic(value, digits));
    let domain = patch.domain();
    let leaves_rectangle = |end: &[Rational; 2]| {
        (0..2).any(|axis| {
            end[axis] <= domain[axis][0]
                || end[axis] >= domain[axis][1]
                || end[axis] < knots[axis][span[axis]]
                || end[axis] > knots[axis][span[axis] + 1]
        })
    };
    if leaves_rectangle(&to) {
        return Ok(if leaves_rectangle(&target) {
            ChartProbe::Blocked
        } else {
            ChartProbe::Declined
        });
    }
    let along: [Ball; 2] =
        std::array::from_fn(|axis| &Ball::from_rational(&to[axis], bits) - &at[axis]);
    // The path leaves the arc to its left.
    let velocity: Vec<Ball> = (0..3)
        .map(|axis| &(&du[axis] * &along[0]) + &(&dv[axis] * &along[1]))
        .collect();
    match dot(&velocity, &left).sign() {
        Some(StrictSign::Positive) => {}
        Some(StrictSign::Negative) => return Ok(ChartProbe::Blocked),
        None => return Ok(ChartProbe::Declined),
    }
    let path = Straight {
        origin: at,
        across: [-&along[1], along[0].clone()],
        along,
    };
    // `order_starts` checked every barrier. A step inside the rectangle
    // cannot meet its rows; visit the section arcs in the current probe order.
    for &edge in barriers {
        let curve = model.edge(edge).curve;
        if !matches!(model.geom().curve(curve), Curve::PatchSection(_)) {
            continue;
        }
        let on_source = curve == source || model.geom().curve(curve).same_definition(source_curve);
        let (from, to) = natural_ends(model, edge);
        let traced = catallax_intersect::trace(model.geom(), curve, from, to, dec)?;
        if !traced.marks.is_empty() {
            return Ok(ChartProbe::Declined);
        }
        let clear = swept(
            traced.value.pieces(),
            &path,
            bits,
            |piece, dec| {
                if on_source {
                    piece.section_parameter_of(p, dec)
                } else {
                    Ok(None)
                }
            },
            |piece, t, order, dec| match piece.section_parameters(t, order, dec) {
                Ok(jets) => Ok(jets),
                Err(refusal) if ends_search(&refusal) => Err(refusal),
                Err(_) => Ok(None),
            },
            dec,
        )?;
        match clear {
            Some(false) => {}
            Some(true) => return Ok(ChartProbe::Blocked),
            None => return Ok(ChartProbe::Declined),
        }
    }
    // The patch keeps the end with its parameters, so that placing it on the
    // face afterwards solves nothing.
    Ok(ChartProbe::Found(patch.point_kept(span, &to, dec)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{BSplineSurface, Line, Plane, PointDef, RationalAtlas, SectionSurface};
    use catallax_topology::{Coedge, Edge, Sense, Vertex};

    #[test]
    fn exact_only_boundaries_keep_the_original_probe_start() {
        let mut dec = Decider::default();
        let half = Real::from_rational(Rational::one().mul_pow2(-1));
        let quarter = Real::from_rational(Rational::one().mul_pow2(-2));
        let carrier = |heights: [Real; 4], hi: Rational, dec: &mut Decider| {
            let knots = vec![Rational::zero(), Rational::zero(), hi.clone(), hi];
            let controls = [(0, 0), (0, 1), (1, 0), (1, 1)]
                .into_iter()
                .zip(heights)
                .map(|((x, y), z)| Point3::new(Real::from_i64(x), Real::from_i64(y), z))
                .collect();
            BSplineSurface::new(
                [1, 1],
                [knots.clone(), knots],
                [2, 2],
                controls,
                vec![Real::one(); 4],
                dec,
            )
            .unwrap()
        };
        let saddle = |hi, dec: &mut Decider| {
            carrier(
                [Real::zero(), Real::zero(), Real::zero(), Real::one()],
                hi,
                dec,
            )
        };
        let clip = SectionSurface::Plane(Plane {
            origin: Point3::new(Real::zero(), Real::zero(), quarter.clone()),
            normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
            ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
        });
        let atlases =
            RationalAtlas::partition(saddle(Rational::one(), &mut dec), [false, false], &mut dec)
                .unwrap();
        let cut = atlases[0].sections(&clip, &mut dec).unwrap();
        let arc = &cut.branches()[0];
        let patch = &arc.charts()[0];
        let tiny = RationalAtlas::partition(
            saddle(Rational::one().mul_pow2(-150), &mut dec),
            [false, false],
            &mut dec,
        )
        .unwrap();
        let tiny_cut = tiny[0].sections(&clip, &mut dec).unwrap();
        let tiny_arc = &tiny_cut.branches()[0];
        let flat = RationalPatch::new(
            carrier([(); 4].map(|_| quarter.clone()), Rational::one(), &mut dec),
            &mut dec,
        )
        .unwrap();
        // (u, sqrt(2) v, (u + u²)(v + v²)). Its z section exists, but
        // the algebraic y coefficient rules out the span's rational evaluator.
        let knots = [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec();
        let linear = [Real::zero(), half.clone(), Real::one()];
        let quadratic = [Real::zero(), half.clone(), Real::from_i64(2)];
        let stretch = Real::from_i64(2).sqrt();
        let mut controls = Vec::new();
        for u in 0..3 {
            for v in 0..3 {
                controls.push(Point3::new(
                    linear[u].clone(),
                    &stretch * &linear[v],
                    &quadratic[u] * &quadratic[v],
                ));
            }
        }
        let algebraic = BSplineSurface::new(
            [2, 2],
            [knots.clone(), knots],
            [3, 3],
            controls,
            vec![Real::one(); 9],
            &mut dec,
        )
        .unwrap();
        let atlases = RationalAtlas::partition(algebraic, [false, false], &mut dec).unwrap();
        let algebraic_cut = atlases[0].sections(&clip, &mut dec).unwrap();
        let algebraic_arc = &algebraic_cut.branches()[0];
        // Same z section on [0,2] × [0,1], with a wide XY footprint so
        // both spans admit one chart. Only the last y control row is shifted.
        let u_knots = [0, 0, 0, 1, 2, 2, 2].map(Rational::from_i64).to_vec();
        let v_knots = [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec();
        let mut controls = Vec::new();
        for (row, (x2, q2)) in [(0, 0), (1, 1), (3, 7), (4, 12)].into_iter().enumerate() {
            let x = Real::from_i64(64 * x2);
            let q = &Real::from_i64(q2) * &half;
            for (y, z) in linear.iter().zip(&quadratic) {
                let y = y * &Real::from_i64(128);
                let y = if row == 3 { &y + &stretch } else { y };
                controls.push(Point3::new(x.clone(), y, &q * z));
            }
        }
        let spline = BSplineSurface::new(
            [2, 2],
            [u_knots, v_knots],
            [4, 3],
            controls,
            vec![Real::one(); 12],
            &mut dec,
        )
        .unwrap();
        let mixed = RationalPatch::new(spline, &mut dec).unwrap();
        let mixed_cut = mixed.sections(&clip, &mut dec).unwrap();
        let [mixed_arc] = mixed_cut.branches() else {
            panic!("expected one section across both spans")
        };
        assert!(
            mixed_arc
                .display_cells()
                .any(|(_, _, bounds, _)| bounds[0][1] <= Rational::one())
        );
        let (_, _, _, clipped) = mixed_arc
            .display_cells()
            .find(|(_, _, bounds, _)| bounds[0][0] >= Rational::one())
            .unwrap();
        let clipped = clipped
            .each_ref()
            .map(|uv| mixed.point_at(uv, &mut dec).unwrap());
        let mut model = Model::new();
        let edge = |model: &mut Model, curve: Curve, ends: [Point3; 2]| {
            let curve = model.geom_mut().add_curve(curve);
            let [a, b] = ends.map(|p| {
                let point = model.geom_mut().add_point(PointDef::Explicit(p));
                model.add_vertex(Vertex {
                    point,
                    tolerance: None,
                })
            });
            let edge = model.add_edge(Edge {
                curve,
                start: Some(a),
                end: Some(b),
                sense: Sense::Same,
                tolerance: None,
            });
            model.add_coedge(Coedge {
                edge,
                sense: Sense::Same,
            })
        };
        let ends = [
            Point3::new(half.clone(), Real::zero(), Real::zero()),
            Point3::new(half.clone(), Real::one(), half),
        ];
        let line = Line {
            origin: ends[0].clone(),
            dir: ends[1].minus(&ends[0]),
        };
        let interior_trim = edge(&mut model, Curve::Line(line), ends);
        for (support, branch, ends, preferred) in [
            (patch, arc, arc.endpoints(), true),
            (&flat, arc, arc.endpoints(), false),
            (&tiny_arc.charts()[0], tiny_arc, tiny_arc.endpoints(), false),
            (&mixed, mixed_arc, clipped, false),
            (
                &algebraic_arc.charts()[0],
                algebraic_arc,
                algebraic_arc.endpoints(),
                false,
            ),
        ] {
            let section = edge(&mut model, Curve::PatchSection(branch.clone()), ends);
            let surface = Surface::BSpline(SplineSupport::RationalPatch(support.clone()));
            let id = model.geom_mut().add_surface(surface.clone());
            let row = edge(
                &mut model,
                Curve::BSpline(support.boundary(SplineBoundary::VMin)),
                support.domain()[0].each_ref().map(|u| {
                    support
                        .point_at(
                            &[
                                Real::from(u.clone()),
                                Real::from(support.domain()[1][0].clone()),
                            ],
                            &mut dec,
                        )
                        .unwrap()
                }),
            );
            let original = [row, section];
            let boundary = original.map(|c| model.coedge(c).edge);
            let mut starts = original;
            assert_eq!(
                order_starts(&model, (id, &surface), &mut starts, &boundary, &dec),
                usize::from(preferred)
            );
            assert_eq!(starts, if preferred { [section, row] } else { original });
            if preferred {
                let mut starts = original;
                let barriers = [boundary[0], boundary[1], model.coedge(interior_trim).edge];
                assert_eq!(
                    order_starts(&model, (id, &surface), &mut starts, &barriers, &dec),
                    0
                );
                assert_eq!(starts, original);
            }
        }
    }
}
