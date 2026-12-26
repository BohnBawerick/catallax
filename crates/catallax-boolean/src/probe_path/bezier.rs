//! Complete planar paths in arrangements containing retained finite sections.

use crate::curve_pair::{Meetings, meetings};
use crate::geometry::{natural_ends, on_arc, oriented};
use catallax_intersect::{is_bezier_extrusion_section, on_curve, same_curve, tangent_at};
use catallax_numbers::{
    Ball, Decider, Outcome, Rational, Real, Refusal, Sign, StrictSign, ZeroProof,
};
use catallax_shapes::{Curve, CurveId, Line, Point3, PointId, Surface, SurfaceId, Vector3};
use catallax_topology::{EdgeId, Model, Sense};

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(p) if p.proof != ZeroProof::SeparationBound => Ok(Sign::Zero),
        Outcome::ProvenCoincident(_) => Err(Refusal::new(
            "numbers.geometric-gap-unproven",
            "a finite planar probe needs exact incidence",
        )),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

/// The most trace boxes one barrier arc may take.
const BARRIER_BOXES: usize = 256;

/// A straight path in enclosures: its start, its step, and a direction
/// across it. The start is left out of the path and the end kept.
pub(super) struct Straight<const N: usize> {
    pub(super) origin: [Ball; N],
    pub(super) along: [Ball; N],
    pub(super) across: [Ball; N],
}

fn dot<const N: usize>(a: &[Ball; N], b: &[Ball; N]) -> Ball {
    let mut sum = &a[0] * &b[0];
    for axis in 1..N {
        sum = &sum + &(&a[axis] * &b[axis]);
    }
    sum
}

impl<const N: usize> Straight<N> {
    fn offset(&self, at: &[Ball; N]) -> [Ball; N] {
        std::array::from_fn(|axis| &at[axis] - &self.origin[axis])
    }
    /// Which side of the path's line a box lies on, when it is one side.
    fn side(&self, at: &[Ball; N]) -> Option<StrictSign> {
        dot(&self.offset(at), &self.across).sign()
    }
    /// Whether a box lies strictly before the path's start or after its
    /// end, and whether strictly within it.
    fn station(&self, at: &[Ball; N]) -> (bool, bool) {
        match dot(&self.offset(at), &self.along).checked_div(&dot(&self.along, &self.along)) {
            Some(station) => (
                station.hi() < Rational::zero() || station.lo() > Rational::one(),
                station.lo() > Rational::zero() && station.hi() < Rational::one(),
            ),
            None => (false, false),
        }
    }
}

/// What certified boxes prove about one barrier arc and a straight path:
/// `Some(false)` when the arc never meets the path, `Some(true)` when it
/// crosses it, `None` when the boxes settle neither. No equation of the
/// barrier is solved.
///
/// `jets` gives a piece's Taylor coefficients over a parameter range, in the
/// path's coordinates, or `None` where it cannot enclose them. `own` gives
/// the parameter of the path's start on a piece of its own branch, which is
/// outside `[0, 1]` where the start lies past a clipped end. The start
/// counts as the piece's own only where its enclosure lies inside `[0, 1]`.
///
/// An arc is clear of the path where its box lies strictly to one side of
/// the path's line, or strictly before its start or after its end. Where the
/// arc's derivative keeps one strict sign across the line, the arc meets the
/// line at most once: at the path's start when it holds it, at a crossing
/// when its ends lie on opposite sides, and nowhere otherwise.
pub(super) fn swept<P, const N: usize>(
    pieces: &[P],
    path: &Straight<N>,
    bits: u32,
    mut own: impl FnMut(&P, &mut Decider) -> Result<Option<Real>, Refusal>,
    jets: impl Fn(&P, &Ball, usize, &Decider) -> Result<Option<Vec<[Ball; N]>>, Refusal>,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let range = |lo: &Rational, hi: &Rational| {
        Ball::from_rational(lo, bits).hull(&Ball::from_rational(hi, bits))
    };
    let one_way = |piece: &P, t: &Ball, dec: &Decider| {
        jets(piece, t, 1, dec)
            .map(|jets| jets.is_some_and(|jets| dot(&jets[1], &path.across).sign().is_some()))
    };
    let mut boxes = BARRIER_BOXES;
    for piece in pieces {
        let mut pending = Vec::new();
        let own = match own(piece, dec)? {
            Some(at) => {
                let at = dec.enclose_budgeted_at(&at, bits)?;
                if at.hi() < Rational::zero() || at.lo() > Rational::one() {
                    // The start lies on the branch past this piece's end.
                    None
                } else if at.lo() >= Rational::zero() && at.hi() <= Rational::one() {
                    Some(at)
                } else {
                    // The start is on this piece or just past its end, and
                    // the enclosure cannot say which. Only a start proved on
                    // the piece accounts for the arc meeting the line there.
                    return Ok(None);
                }
            }
            None => None,
        };
        if let Some(at) = own {
            // The start's own stretch of the arc: one way across the line
            // and zero at the start, so the start is all it shares.
            let mut stretch = None;
            for shrink in 2..=16_i64 {
                dec.check_deadline()?;
                let width = Rational::one().mul_pow2(-shrink);
                let lo = (at.lo() - width.clone()).max(Rational::zero());
                let hi = (at.hi() + width).min(Rational::one());
                if one_way(piece, &range(&lo, &hi), dec)? {
                    stretch = Some((lo, hi));
                    break;
                }
            }
            let Some((lo, hi)) = stretch else {
                return Ok(None);
            };
            if hi < Rational::one() {
                pending.push((hi, Rational::one()));
            }
            if lo > Rational::zero() {
                pending.push((Rational::zero(), lo));
            }
        } else {
            pending.push((Rational::zero(), Rational::one()));
        }
        while let Some((lo, hi)) = pending.pop() {
            dec.check_deadline()?;
            if boxes == 0 {
                return Ok(None);
            }
            boxes -= 1;
            let t = range(&lo, &hi);
            let Some(at) = jets(piece, &t, 0, dec)? else {
                return Ok(None);
            };
            if path.side(&at[0]).is_some() {
                continue;
            }
            let (outside, within) = path.station(&at[0]);
            if outside {
                continue;
            }
            if let Some(slopes) = jets(piece, &t, 1, dec)? {
                // The value at the middle plus the derivative over the range
                // times the distance is a tighter box than the range's own.
                let middle = (&lo + &hi).mul_pow2(-1);
                let radius = (&hi - &lo).mul_pow2(-1);
                if let Some(centre) = jets(piece, &Ball::from_rational(&middle, bits), 0, dec)? {
                    let slanted: [Ball; N] = std::array::from_fn(|axis| {
                        catallax_shapes::SectionTracePiece::about_middle(
                            &centre[0][axis],
                            &slopes[1][axis],
                            &radius,
                            bits,
                        )
                    });
                    if path.side(&slanted).is_some() || path.station(&slanted).0 {
                        continue;
                    }
                }
                if dot(&slopes[1], &path.across).sign().is_some() {
                    let end = |at: &Rational, dec: &Decider| {
                        jets(piece, &Ball::from_rational(at, bits), 0, dec)
                            .map(|jets| jets.and_then(|jets| path.side(&jets[0])))
                    };
                    match (end(&lo, dec)?, end(&hi, dec)?) {
                        (Some(first), Some(last)) if first == last => continue,
                        (Some(_), Some(_)) if within => return Ok(Some(true)),
                        _ => {}
                    }
                }
            }
            if &hi - &lo < Rational::one().mul_pow2(-24) {
                return Ok(None);
            }
            let middle = (&lo + &hi).mul_pow2(-1);
            pending.push((middle.clone(), hi));
            pending.push((lo, middle));
        }
    }
    Ok(Some(false))
}

/// A refusal that ends a search, as against one that only says a piece
/// cannot enclose what was asked over so wide a range.
pub(crate) fn ends_search(refusal: &Refusal) -> bool {
    matches!(
        refusal.code,
        "numbers.deadline"
            | "numbers.operation-budget"
            | "numbers.attempt-cap"
            | "numbers.budget-exhausted"
            | "numbers.precision-limit"
    )
}

/// [`swept`] for a section barrier on a plane face, in space coordinates.
fn enclosed(
    model: &Model,
    normal: &Vector3,
    p: &Point3,
    delta: &Vector3,
    edge_id: EdgeId,
    on_source: bool,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let bits = dec.policy().max_precision_bits.min(128);
    if bits == 0 {
        return Ok(None);
    }
    let (from, to) = natural_ends(model, edge_id);
    let traced = catallax_intersect::trace(model.geom(), model.edge(edge_id).curve, from, to, dec)?;
    if !traced.marks.is_empty() {
        return Ok(None);
    }
    let across = normal.cross(delta);
    let mut balls = |v: [&Real; 3]| -> Result<[Ball; 3], Refusal> {
        Ok([
            dec.enclose_budgeted_at(v[0], bits)?,
            dec.enclose_budgeted_at(v[1], bits)?,
            dec.enclose_budgeted_at(v[2], bits)?,
        ])
    };
    let path = Straight {
        origin: balls([&p.x, &p.y, &p.z])?,
        along: balls([&delta.x, &delta.y, &delta.z])?,
        across: balls([&across.x, &across.y, &across.z])?,
    };
    swept(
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
        |piece, t, order, dec| {
            let jets = if order == 0 {
                piece.evaluate(t, dec).map(|at| vec![at])
            } else {
                piece.taylor(t, order, dec)
            };
            match jets {
                Ok(jets) => Ok(Some(jets)),
                Err(refusal) if ends_search(&refusal) => Err(refusal),
                Err(_) => Ok(None),
            }
        },
        dec,
    )
}

fn same_point(a: &Point3, b: &Point3) -> bool {
    a.x.same_definition(&b.x) && a.y.same_definition(&b.y) && a.z.same_definition(&b.z)
}

/// Whether a vector was built as the cross product of two others, either of
/// them turned round or not. Then it is square to both, and nothing is left to
/// decide. A false result is inconclusive.
fn is_cross(value: &Vector3, a: &Vector3, b: &Vector3) -> bool {
    let turns = |v: &Vector3| [Sense::Same, Sense::Reversed].map(|sense| oriented(v, sense));
    turns(a).iter().any(|a| {
        turns(b).iter().any(|b| {
            let cross = a.cross(b);
            value.x.same_definition(&cross.x)
                && value.y.same_definition(&cross.y)
                && value.z.same_definition(&cross.z)
        })
    })
}

pub(super) fn adjacent(
    model: &Model,
    surface: SurfaceId,
    source: (PointId, &Point3, CurveId),
    q: &Point3,
    left: &Vector3,
    barriers: &mut [EdgeId],
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let Surface::Plane(plane) = model.geom().surface(surface) else {
        return Ok(None);
    };
    let mut polynomial = matches!(
        model.geom().curve(source.2),
        Curve::PatchSection(_) | Curve::BSpline(_)
    ) || is_bezier_extrusion_section(model.geom(), source.2, dec)?;
    if !polynomial {
        for edge in barriers.iter() {
            if matches!(
                model.geom().curve(model.edge(*edge).curve),
                Curve::PatchSection(_) | Curve::BSpline(_)
            ) || is_bezier_extrusion_section(model.geom(), model.edge(*edge).curve, dec)?
            {
                polynomial = true;
                break;
            }
        }
    }
    if !polynomial {
        return Ok(None);
    }
    let before_separation = dec.stats().coincident_separation;
    let (source_id, p, source_curve) = source;
    let start = model.geom().position(source_id);
    if !same_point(&start, p) && sign(&start.minus(p).norm_squared(), dec)? != Sign::Zero {
        return Err(Refusal::new(
            "boolean.bezier-probe-source",
            "the source point differs from its retained arc probe",
        ));
    }
    match on_curve(model.geom(), source_curve, source_id, dec) {
        Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => {}
        Outcome::Refused(error) => return Err(error),
        Outcome::NotExact(error) => return Err(Refusal::from(error)),
        _ => {
            return Err(Refusal::new(
                "boolean.bezier-probe-source",
                "the source point is not proved on its curve",
            ));
        }
    }
    let tangent = tangent_at(model.geom(), source_curve, source_id, dec)?[1].clone();
    if sign(&left.norm_squared(), dec)? != Sign::Positive
        || !is_cross(left, &plane.normal, &tangent)
            && (sign(&left.dot(&tangent), dec)? != Sign::Zero
                || sign(&left.dot(&plane.normal), dec)? != Sign::Zero)
    {
        return Ok(Some(false));
    }
    if sign(&p.minus(&plane.origin).dot(&plane.normal), dec)? != Sign::Zero
        || sign(&q.minus(&plane.origin).dot(&plane.normal), dec)? != Sign::Zero
    {
        return Ok(Some(false));
    }
    let delta = q.minus(p);
    let squared = delta.norm_squared();
    if sign(&squared, dec)? != Sign::Positive || sign(&left.dot(&delta), dec)? != Sign::Positive {
        return Ok(Some(false));
    }
    // A positive left derivative chooses the source arc's local left cell.
    // Complete finite barrier meetings then certify the whole remaining path.
    let mut fork = model.clone();
    let path = fork
        .geom_mut()
        .add_curve(Curve::Line(Line::new(p.clone(), delta.clone(), dec)?));
    let mut blocked_index = None;
    for (index, &edge_id) in barriers.iter().enumerate() {
        let edge = fork.edge(edge_id).clone();
        let (from, to) = natural_ends(&fork, edge_id);
        // A section barrier is settled by its trace boxes where they can
        // settle it. Its complete meeting with the path's line is a pair of
        // equations in the patch's parameters, at algebraic coefficients.
        let barrier = fork.geom().curve(edge.curve);
        if matches!(barrier, Curve::PatchSection(_)) {
            // The barrier lies in the hull of its patch's controls. A path
            // whose own box is clear of that hull never meets it. These are
            // hardware intervals and cost no work.
            if let Some(hull) = crate::carrier_bounds::enclosure(fork.geom(), edge.curve)
                && [(&p.x, &q.x), (&p.y, &q.y), (&p.z, &q.z)]
                    .into_iter()
                    .zip(&hull)
                    .any(|((from, to), hull)| {
                        let path = crate::carrier_bounds::segment_axis(from, to);
                        path.hi() < hull.lo() || hull.hi() < path.lo()
                    })
            {
                continue;
            }
            let on_source = edge.curve == source_curve
                || barrier.same_definition(fork.geom().curve(source_curve));
            match enclosed(&fork, &plane.normal, p, &delta, edge_id, on_source, dec) {
                Ok(Some(false)) => continue,
                Ok(Some(true)) => {
                    blocked_index = Some(index);
                    break;
                }
                Err(refusal) if ends_search(&refusal) => return Err(refusal),
                Ok(None) | Err(_) => {}
            }
        }
        // A barrier of rational arcs is settled by their control nets where
        // they can settle it: clear of the path, or on the source's own curve
        // crossed once at the start. These are hardware intervals and cost no
        // work.
        let own =
            edge.curve == source_curve || barrier.same_definition(fork.geom().curve(source_curve));
        let ends = match (from, to) {
            (Some(from), Some(to)) if from != to => {
                Some([from, to].map(|end| fork.geom().position(end)))
            }
            _ => None,
        };
        let ends = ends.as_ref().map(<[Point3; 2]>::each_ref);
        if crate::carrier_bounds::clears_path(barrier, p, q, &plane.normal, ends, own) {
            continue;
        }
        let station = |point: &Point3| point.minus(p).dot(&delta) / squared.clone();
        let blocked = match meetings(&mut fork, path, edge.curve, dec)? {
            Meetings::Coincident | Meetings::Covered(_) => {
                let (Some(from), Some(to)) = (from, to) else {
                    return Ok(Some(false));
                };
                let from = station(&fork.geom().position(from));
                let to = station(&fork.geom().position(to));
                let before =
                    sign(&from, dec)? == Sign::Negative && sign(&to, dec)? == Sign::Negative;
                let after = sign(&(&from - &Real::one()), dec)? == Sign::Positive
                    && sign(&(&to - &Real::one()), dec)? == Sign::Positive;
                !before && !after
            }
            Meetings::Points(points) => {
                let mut blocked = false;
                for point in points {
                    if !on_arc(
                        &fork,
                        edge.curve,
                        from,
                        to,
                        point,
                        dec,
                        "boolean.imprint-ambiguous",
                    )? {
                        continue;
                    }
                    let parameter = station(&fork.geom().position(point));
                    match sign(&parameter, dec)? {
                        Sign::Negative => {}
                        Sign::Positive => {
                            if sign(&(&parameter - &Real::one()), dec)? != Sign::Positive {
                                blocked = true;
                                break;
                            }
                        }
                        Sign::Zero => {
                            if edge.curve != source_curve
                                && !matches!(same_curve(fork.geom(),edge.curve,source_curve,dec),Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound)
                            {
                                blocked = true;
                                break;
                            }
                        }
                    }
                }
                blocked
            }
        };
        if blocked {
            blocked_index = Some(index);
            break;
        }
    }
    if let Some(index) = blocked_index {
        barriers.swap(0, index);
        return Ok(Some(false));
    }
    if dec.stats().coincident_separation != before_separation {
        return Err(Refusal::new(
            "numbers.geometric-gap-unproven",
            "a finite planar probe used an unresolved separation allowance",
        ));
    }
    Ok(Some(true))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_intersect::{Component, SurfacePair, intersect_surfaces};
    use catallax_numbers::Rational;
    use catallax_shapes::{BezierExtrusion, Plane, PointDef, RPoint3, RVector3};
    use catallax_topology::{Edge, Sense, Vertex};

    fn p(x: i64, y: i64, z: i64) -> Point3 {
        RPoint3::new(x.into(), y.into(), z.into()).to_real()
    }
    fn v(x: i64, y: i64, z: i64) -> Vector3 {
        RVector3::new(x.into(), y.into(), z.into()).to_real()
    }
    fn edge(model: &mut Model, curve: CurveId, a: Point3, b: Point3) -> EdgeId {
        let vertices = [a, b].map(|point| {
            let point = model.geom_mut().add_point(PointDef::Explicit(point));
            model.add_vertex(Vertex {
                point,
                tolerance: None,
            })
        });
        model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: Some(vertices[0]),
            end: Some(vertices[1]),
            tolerance: None,
        })
    }
    fn line(model: &mut Model, a: Point3, b: Point3) -> EdgeId {
        let curve = model.geom_mut().add_curve(Curve::Line(
            Line::new(a.clone(), b.minus(&a), &mut Decider::default()).unwrap(),
        ));
        edge(model, curve, a, b)
    }
    fn fixture() -> (Model, SurfaceId, PointId, CurveId, Vec<EdgeId>) {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let wall = BezierExtrusion::new(
            vec![(0, 0), (0, 4), (4, 4), (4, 0)]
                .into_iter()
                .map(|(x, y)| RPoint3::new(x.into(), y.into(), 0.into()))
                .collect(),
            RVector3::new(0.into(), 0.into(), 2.into()),
            &mut dec,
        )
        .unwrap();
        let wall = model.geom_mut().add_surface(Surface::BSpline(wall.into()));
        let plane = model.geom_mut().add_surface(Surface::Plane(
            Plane::new(p(0, 0, 1), v(0, 0, 1), v(1, 0, 0), &mut dec).unwrap(),
        ));
        let SurfacePair::Meets(parts) = intersect_surfaces(model.geom_mut(), plane, wall, &mut dec)
            .unwrap()
            .value
        else {
            panic!("section expected")
        };
        let Component::Curve { curve, .. } = parts[0] else {
            panic!("curve expected")
        };
        let curved = edge(&mut model, curve, p(0, 0, 1), p(4, 0, 1));
        let base = line(&mut model, p(0, 0, 1), p(4, 0, 1));
        let source = model.geom_mut().add_point(PointDef::Explicit(p(2, 3, 1)));
        (model, plane, source, curve, vec![curved, base])
    }

    #[test]
    fn finite_bezier_ray_meetings_publish_only_forward_hits() {
        let (mut model, _, _, curve, _) = fixture();
        let mut dec = Decider::default();
        for (origin, direction, expected) in [
            (2, 1, &[4][..]),
            (2, -1, &[0][..]),
            (4, 1, &[4][..]),
            (5, 1, &[][..]),
        ] {
            let ray = model.geom_mut().add_curve(Curve::Ray(
                catallax_shapes::Ray::new(p(origin, 0, 1), v(direction, 0, 0), &mut dec).unwrap(),
            ));
            for (a, b) in [(curve, ray), (ray, curve)] {
                let before = model.geom().point_count();
                let Meetings::Points(points) = meetings(&mut model, a, b, &mut dec).unwrap() else {
                    panic!("expected isolated meetings");
                };
                assert_eq!(points.len(), expected.len());
                for (point, &x) in points.into_iter().zip(expected) {
                    assert_eq!(
                        model.geom().position(point).as_rational(),
                        Some(RPoint3::new(x.into(), 0.into(), 1.into()))
                    );
                }
                assert_eq!(model.geom().point_count(), before + expected.len());
            }
        }
    }

    #[test]
    fn collinear_bezier_section_rays_clip_the_finite_interval() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let wall = BezierExtrusion::new(
            [0, 2, 4]
                .map(|x| RPoint3::new(x.into(), 0.into(), 0.into()))
                .into(),
            RVector3::new(0.into(), 0.into(), 2.into()),
            &mut dec,
        )
        .unwrap();
        let wall = model.geom_mut().add_surface(Surface::BSpline(wall.into()));
        let plane = model.geom_mut().add_surface(Surface::Plane(
            Plane::new(p(0, 0, 1), v(0, 0, 1), v(1, 0, 0), &mut dec).unwrap(),
        ));
        let SurfacePair::Meets(parts) = intersect_surfaces(model.geom_mut(), plane, wall, &mut dec)
            .unwrap()
            .value
        else {
            panic!("expected a finite section");
        };
        let Component::Curve { curve, .. } = parts[0] else {
            panic!("expected a curve");
        };
        for (direction, end, past) in [(1, 4, 5), (-1, 0, -1)] {
            for (x, count) in [(end, 1), (past, 0), (2, 0)] {
                let ray = model.geom_mut().add_curve(Curve::Ray(
                    catallax_shapes::Ray::new(p(x, 0, 1), v(direction, 0, 0), &mut dec).unwrap(),
                ));
                for (a, b) in [(curve, ray), (ray, curve)] {
                    let before = model.geom().point_count();
                    let answer = meetings(&mut model, a, b, &mut dec);
                    if x == 2 {
                        assert_eq!(answer.err().unwrap().code, "intersect.bezier-line-overlap");
                    } else {
                        let Meetings::Points(points) = answer.unwrap() else {
                            panic!("expected isolated meetings");
                        };
                        assert_eq!(points.len(), count);
                        for point in points {
                            assert_eq!(
                                model.geom().position(point).as_rational(),
                                Some(RPoint3::new(end.into(), 0.into(), 1.into()))
                            );
                        }
                    }
                    assert_eq!(model.geom().point_count(), before + count);
                }
            }
        }
    }

    #[test]
    fn complete_paths_stop_at_the_baseline_and_added_arrangement_barriers() {
        let (mut model, plane, source, curve, mut barriers) = fixture();
        let position = model.geom().position(source);
        let left = v(0, -1, 0);
        for (target, clear) in [
            (p(2, 1, 1), true),
            (p(2, 0, 1), false),
            (p(2, -1, 1), false),
            (p(2, 4, 1), false),
        ] {
            assert_eq!(
                adjacent(
                    &model,
                    plane,
                    (source, &position, curve),
                    &target,
                    &left,
                    &mut barriers,
                    &mut Decider::default()
                )
                .unwrap(),
                Some(clear)
            );
        }
        barriers.push(line(&mut model, p(1, 2, 1), p(3, 2, 1)));
        assert_eq!(
            adjacent(
                &model,
                plane,
                (source, &position, curve),
                &p(2, 1, 1),
                &left,
                &mut barriers,
                &mut Decider::default()
            )
            .unwrap(),
            Some(false)
        );
        let above = Point3::new(
            2.into(),
            Rational::from_ratio(5, 2).unwrap().into(),
            1.into(),
        );
        assert_eq!(
            adjacent(
                &model,
                plane,
                (source, &position, curve),
                &above,
                &left,
                &mut barriers,
                &mut Decider::default()
            )
            .unwrap(),
            Some(true)
        );
    }
    #[test]
    fn collinear_barriers_are_clipped_to_their_physical_segments() {
        let (mut model, plane, source, curve, mut barriers) = fixture();
        let position = model.geom().position(source);
        barriers.push(line(&mut model, p(2, 10, 1), p(2, 11, 1)));
        assert_eq!(
            adjacent(
                &model,
                plane,
                (source, &position, curve),
                &p(2, 1, 1),
                &v(0, -1, 0),
                &mut barriers,
                &mut Decider::default()
            )
            .unwrap(),
            Some(true)
        );
        barriers.push(line(&mut model, p(2, 1, 1), p(2, 2, 1)));
        assert_eq!(
            adjacent(
                &model,
                plane,
                (source, &position, curve),
                &p(2, 1, 1),
                &v(0, -1, 0),
                &mut barriers,
                &mut Decider::default()
            )
            .unwrap(),
            Some(false)
        );
    }
    #[test]
    fn a_curve_meeting_outside_its_physical_trim_does_not_block_the_path() {
        let (mut model, plane, _, curve, mut barriers) = fixture();
        let end = Point3::new(
            Rational::from_ratio(5, 8).unwrap().into(),
            Rational::from_ratio(9, 4).unwrap().into(),
            1.into(),
        );
        barriers[0] = edge(&mut model, curve, p(0, 0, 1), end);
        let source_curve = model.edge(barriers[1]).curve;
        let position = p(2, 0, 1);
        let source = model
            .geom_mut()
            .add_point(PointDef::Explicit(position.clone()));
        assert_eq!(
            adjacent(
                &model,
                plane,
                (source, &position, source_curve),
                &p(2, 4, 1),
                &v(0, 1, 0),
                &mut barriers,
                &mut Decider::default()
            )
            .unwrap(),
            Some(true)
        );
    }

    #[test]
    fn native_planar_boundary_certifies_the_path_without_an_implicit_curve_equation() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let plane = model.geom_mut().add_surface(Surface::Plane(
            Plane::new(p(0, 0, 0), v(0, 0, 1), v(1, 0, 0), &mut dec).unwrap(),
        ));
        let curve = model.geom_mut().add_curve(Curve::BSpline(
            catallax_shapes::BSplineCurve::new(
                2,
                vec![0, 0, 0, 1, 1, 1]
                    .into_iter()
                    .map(Rational::from_i64)
                    .collect(),
                vec![p(0, 0, 0), p(2, 4, 0), p(4, 0, 0)],
                vec![Real::one(); 3],
                &mut dec,
            )
            .unwrap(),
        ));
        let roof = edge(&mut model, curve, p(0, 0, 0), p(4, 0, 0));
        let floor = line(&mut model, p(0, 0, 0), p(4, 0, 0));
        let source = model.geom_mut().add_point(PointDef::Explicit(p(2, 2, 0)));
        let position = model.geom().position(source);
        let mut barriers = vec![roof, floor];
        for (target, clear) in [
            (p(2, 1, 0), true),
            (p(2, 0, 0), false),
            (p(2, -1, 0), false),
            (p(2, 3, 0), false),
        ] {
            assert_eq!(
                adjacent(
                    &model,
                    plane,
                    (source, &position, curve),
                    &target,
                    &v(0, -1, 0),
                    &mut barriers,
                    &mut dec
                )
                .unwrap(),
                Some(clear)
            );
        }
    }
    /// A steep parabola `y = K (x - d/4)^2` cut at `x = 0`, with the probe
    /// starting on the far arc at `x = d`. Its inward path meets the kept arc
    /// `x <= 0` at `x = -d/2`. The start's parameter on that arc is `1 + d`,
    /// which an enclosure at this precision cannot tell from the arc's end,
    /// while the arc runs one way across the path's line all along its last
    /// stretch. The start is not proved on the arc, so nothing excuses the
    /// stretch and the boxes must not call the path clear.
    #[test]
    fn a_start_past_a_clipped_end_does_not_excuse_the_end_stretch() {
        let bits = 128;
        let pow = |exponent: i64| Rational::one().mul_pow2(exponent);
        let ball = |value: &Rational| Ball::from_rational(value, bits);
        let (d, k) = (pow(-135), pow(145));
        let turn = d.mul_pow2(-2);
        let slope = Rational::from_ratio(1, 1536).unwrap();
        let length = pow(-130);
        let start_height = &k * &(Rational::from_i64(9) * (&d * &d)).mul_pow2(-4);
        let path = Straight {
            origin: [ball(&d), ball(&start_height)],
            along: [ball(&-length.clone()), ball(&(&length * &slope))],
            across: [ball(&slope), ball(&Rational::one())],
        };
        let own = Real::from(Rational::one() + d.clone());
        let jets = |_: &(), t: &Ball, order: usize, _: &Decider| {
            let x = t - &ball(&Rational::one());
            let u = &x - &ball(&turn);
            let y = &ball(&k) * &(&u * &u);
            let mut jets = vec![[x, y]];
            if order > 0 {
                jets.push([ball(&Rational::one()), &ball(&k.mul_pow2(1)) * &u]);
            }
            Ok(Some(jets))
        };
        let clear = swept(
            &[()],
            &path,
            bits,
            |_, _| Ok(Some(own.clone())),
            jets,
            &mut Decider::default(),
        )
        .unwrap();
        assert_ne!(clear, Some(false));
    }
}
