//! Where a point of a rational patch lies in a face cut from it, read in the
//! patch's own parameters.
//!
//! The parameters chart the patch one to one, so the face is a region of the
//! parameter rectangle. A line of constant first parameter runs from the point
//! to the rectangle's border. The face lies on the left of each boundary use,
//! so the first boundary the line crosses tells the side the point is on, and
//! where it crosses none, the border it reaches does.
//!
//! A point with algebraic parameters is first moved to a rational point beside
//! it, inside a box that no boundary curve enters. Every root solved is then
//! one of a rational polynomial in one unknown.

use crate::geometry::{natural_ends, on_arc};
use crate::region::Location;
use catallax_numbers::{Ball, Decider, FactKind, Rational, Real, Refusal, Sign};
use catallax_shapes::{
    BezierExtrusion, Curve, GeomKey, PatchSectionBranch, Plane, Point3, PointDef, PointId,
    RationalPatch, SectionSurface, SplineBoundary, SplineSupport, Surface, SurfaceId,
};
use catallax_topology::{BodyId, Coedge, EdgeId, FaceId, Loop, Model, Sense};

const CODE: &str = "boolean.classify-ambiguous";

/// The first and the largest precision of the box round a point.
const BOX_BITS: [u32; 2] = [48, 768];

/// Where in the box the line runs, in fractions that no halving gives.
const PLACES: [[i64; 2]; 6] = [[3, 7], [5, 7], [2, 7], [5, 11], [8, 11], [3, 13]];

/// One use of a boundary edge, as the chart sees it.
struct Use {
    edge: EdgeId,
    /// Whether the use runs along the curve's own direction.
    forward: bool,
    kind: Kind,
}

enum Kind {
    /// The edge lies on a side of the parameter rectangle.
    Side {
        side: SplineBoundary,
        ends: [Real; 2],
    },
    /// Another surface's section, with its certified cells.
    Section(PatchSectionBranch),
    /// Any other curve inside the patch, with a surface that cuts it out.
    Cut(SectionSurface),
}

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    crate::geometry::sign(value, dec, CODE)
}

/// Surfaces other than `surface` that a curve lies on: those recorded, and
/// those of the faces beside its edge.
fn cutters(model: &Model, edge: EdgeId, surface: SurfaceId) -> Vec<SurfaceId> {
    let curve = GeomKey::Curve(model.edge(edge).curve);
    let mut found: Vec<SurfaceId> = model
        .geom()
        .facts()
        .facts_about(curve)
        .into_iter()
        .filter_map(|fact| match (fact.kind, fact.a, fact.b) {
            (FactKind::Incident, a, GeomKey::Surface(s)) if a == curve => Some(s),
            _ => None,
        })
        .chain(
            model
                .coedges_of_edge(edge)
                .into_iter()
                .filter_map(|coedge| model.owner_of_coedge(coedge))
                .map(|(_, face)| model.face(face).surface),
        )
        .filter(|s| *s != surface)
        .collect();
    found.sort_unstable();
    found.dedup();
    found
}

/// Where an edge that a plane cuts across a patch runs in its parameters.
pub enum EdgeOnPatch {
    /// One arc of the plane's section, with its ends in the section's own order
    /// and whether the edge's curve runs along that order.
    Section {
        /// The section.
        branch: Box<PatchSectionBranch>,
        /// The arc's ends.
        ends: [Point3; 2],
        /// Whether the edge's curve runs from the first end to the second.
        along: bool,
    },
    /// A line of constant parameter.
    Row {
        /// The parameter that is constant: 0 for the first, 1 for the second.
        axis: usize,
        /// Its value.
        at: Real,
    },
}

/// The parameter that an edge of a wall's patch keeps constant: 0 along the
/// wall, 1 square to it. `None` for any other edge, and for a patch that is no
/// wall.
fn row_of(
    model: &Model,
    patch: &RationalPatch,
    edge: EdgeId,
    dec: &mut Decider,
) -> Result<Option<usize>, Refusal> {
    let curve = model.geom().curve(model.edge(edge).curve);
    if !matches!(curve, Curve::Line(_) | Curve::BSpline(_)) {
        return Ok(None);
    }
    let Some(wall) = BezierExtrusion::of_patch(patch, dec)? else {
        return Ok(None);
    };
    Ok(wall
        .own_side(curve, dec)?
        .map(|side| usize::from(!matches!(side, Curve::Line(_)))))
}

/// A plane that cuts a wall's patch in the edge alone, where the edge runs along
/// the wall: the plane through it square to the wall's chord, along which the
/// profile only advances.
fn plane_along(
    model: &Model,
    patch: &RationalPatch,
    edge: EdgeId,
    dec: &mut Decider,
) -> Result<Option<SectionSurface>, Refusal> {
    if row_of(model, patch, edge, dec)? != Some(0) {
        return Ok(None);
    }
    let (Some(wall), (Some(from), _)) = (
        BezierExtrusion::of_patch(patch, dec)?,
        natural_ends(model, edge),
    ) else {
        return Ok(None);
    };
    Ok(Some(SectionSurface::Plane(Plane {
        origin: model.geom().position(from),
        normal: wall.chord().clone(),
        ref_dir: wall.direction().clone(),
    })))
}

/// Where an edge between a plane and a patch runs in the patch's parameters.
/// `None` where no plane beside the edge cuts the patch in one arc through both
/// its ends.
pub fn edge_on_patch(
    model: &Model,
    surface: SurfaceId,
    patch: &RationalPatch,
    edge: EdgeId,
    dec: &mut Decider,
) -> Result<Option<EdgeOnPatch>, Refusal> {
    let (Some(from), Some(to)) = natural_ends(model, edge) else {
        return Ok(None);
    };
    let ends = [from, to].map(|point| model.geom().position(point));
    // An edge along a wall, or square to it, needs no surface beside it. The
    // face beside may be another wall.
    if let Some(axis) = row_of(model, patch, edge, dec)? {
        return Ok(patch
            .parameters_at(&ends[0], dec)?
            .map(|at| EdgeOnPatch::Row {
                axis,
                at: at[axis].clone(),
            }));
    }
    for cutter in cutters(model, edge, surface) {
        let cutter = model.geom().surface(cutter);
        if !matches!(cutter, Surface::Plane(_)) {
            continue;
        }
        let Some(cutter) = SectionSurface::of(cutter) else {
            continue;
        };
        // A cut that one parameter does not enter is a set of lines on which
        // the other is constant. The edge is connected, so it is on one.
        if let Some(axis) = patch.cut_along_rows(&cutter, dec)? {
            return Ok(patch
                .parameters_at(&ends[0], dec)?
                .map(|at| EdgeOnPatch::Row {
                    axis,
                    at: at[axis].clone(),
                }));
        }
        for branch in patch.section_arcs(&cutter, dec)? {
            if branch.is_closed()
                || !branch.contains(&ends[0], dec)?
                || !branch.contains(&ends[1], dec)?
            {
                continue;
            }
            return Ok(branch
                .ordered(ends, dec)?
                .map(|(ends, along)| EdgeOnPatch::Section {
                    branch: Box::new(branch),
                    ends,
                    along,
                }));
        }
    }
    Ok(None)
}

fn side_of(
    model: &Model,
    patch: &RationalPatch,
    edge: EdgeId,
    dec: &mut Decider,
) -> Result<Option<(SplineBoundary, [Real; 2])>, Refusal> {
    let curve = model.geom().curve(model.edge(edge).curve);
    if matches!(
        curve,
        Curve::Ray(_) | Curve::Intersection(_) | Curve::PatchSection(_) | Curve::PatchPair(_)
    ) {
        return Ok(None);
    }
    for side in [
        SplineBoundary::UMin,
        SplineBoundary::UMax,
        SplineBoundary::VMin,
        SplineBoundary::VMax,
    ] {
        if patch.boundary_orientation(side, curve, dec)?.is_none() {
            continue;
        }
        let along = usize::from(matches!(side, SplineBoundary::UMin | SplineBoundary::UMax));
        let (Some(a), Some(b)) = (model.edge(edge).start, model.edge(edge).end) else {
            return Ok(None);
        };
        let mut ends = Vec::with_capacity(2);
        for vertex in [a, b] {
            let position = model.geom().position(model.vertex(vertex).point);
            let Some(at) = patch.parameters_at(&position, dec)? else {
                return Ok(None);
            };
            ends.push(at[along].clone());
        }
        let [a, b] = [ends.remove(0), ends.remove(0)];
        return Ok(Some((
            side,
            if sign(&(&b - &a), dec)? == Sign::Negative {
                [b, a]
            } else {
                [a, b]
            },
        )));
    }
    Ok(None)
}

/// The face's boundary uses, or `None` where one has no form the chart reads.
fn uses(
    model: &Model,
    face: FaceId,
    patch: &RationalPatch,
    dec: &mut Decider,
) -> Result<Option<Vec<Use>>, Refusal> {
    let surface = model.face(face).surface;
    let mut found = Vec::new();
    for lp in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*lp) else {
            return Ok(None);
        };
        for coedge in coedges {
            let Coedge { edge, sense } = *model.coedge(*coedge);
            let kind =
                if let Curve::PatchSection(branch) = model.geom().curve(model.edge(edge).curve) {
                    if !matches!(branch.charts(), [chart] if chart.shares_definition_nodes(patch)) {
                        return Ok(None);
                    }
                    Kind::Section(branch.clone())
                } else if let Some((side, ends)) = side_of(model, patch, edge, dec)? {
                    Kind::Side { side, ends }
                } else {
                    let beside = cutters(model, edge, surface)
                        .into_iter()
                        .find_map(|s| SectionSurface::of(model.geom().surface(s)));
                    let cutter = match beside {
                        Some(cutter) => Some(cutter),
                        None => plane_along(model, patch, edge, dec)?,
                    };
                    let Some(cutter) = cutter else {
                        return Ok(None);
                    };
                    Kind::Cut(cutter)
                };
            found.push(Use {
                edge,
                forward: sense == model.edge(edge).sense,
                kind,
            });
        }
    }
    Ok(Some(found))
}

/// Whether no boundary curve enters a box of the parameters.
fn is_clear(
    patch: &RationalPatch,
    uses: &[Use],
    sides: &[[Rational; 2]; 2],
    bits: u32,
    dec: &Decider,
) -> Result<bool, Refusal> {
    let balls = sides
        .each_ref()
        .map(|[lo, hi]| Ball::from_rational(lo, bits).hull(&Ball::from_rational(hi, bits)));
    if sides.iter().any(|[lo, hi]| lo >= hi) {
        return Ok(false);
    }
    for boundary in uses {
        let misses = match &boundary.kind {
            Kind::Side { .. } => true,
            Kind::Section(branch) => branch.misses_parameters(&balls, dec)?,
            Kind::Cut(cutter) => patch.misses_cut(cutter, &balls, dec)?,
        };
        if !misses {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The side of the face that a box clear of the boundary is on.
fn side_near(
    model: &mut Model,
    face: FaceId,
    patch: &RationalPatch,
    uses: &[Use],
    sides: &[[Rational; 2]; 2],
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    for [numerator, denominator] in PLACES {
        let share = Rational::from_ratio(numerator, denominator).expect("fixed denominator");
        let place = sides.each_ref().map(|[lo, hi]| lo + &(&(hi - lo) * &share));
        if let Some(found) = side_at(model, face, patch, uses, &place, dec)? {
            return Ok(Some(found));
        }
    }
    Ok(None)
}

/// A box round the parameters, inside the rectangle, that no boundary enters.
fn clear_box(
    patch: &RationalPatch,
    uses: &[Use],
    at: &[Real; 2],
    dec: &mut Decider,
) -> Result<Option<[[Rational; 2]; 2]>, Refusal> {
    let largest = BOX_BITS[1].min(dec.policy().max_precision_bits);
    let mut bits = BOX_BITS[0].min(largest);
    while bits > 0 {
        dec.check_deadline()?;
        // Round a rational parameter too, so that the line has room to move.
        let margin = Rational::one().mul_pow2(-i64::from(bits / 2));
        let mut sides: [[Rational; 2]; 2] = patch.domain().clone();
        for axis in 0..2 {
            let ball = dec.enclose_budgeted_at(&at[axis], bits)?;
            let [lo, hi] = &mut sides[axis];
            *lo = lo.clone().max(&ball.lo() - &margin);
            *hi = hi.clone().min(&ball.hi() + &margin);
        }
        if is_clear(patch, uses, &sides, bits, dec)? {
            return Ok(Some(sides));
        }
        if bits == largest {
            break;
        }
        bits = bits.saturating_mul(2).min(largest);
    }
    Ok(None)
}

/// Whether a use that crosses the line runs towards the larger first
/// parameter, for a curve with no certified cells.
fn rises(
    model: &Model,
    patch: &RationalPatch,
    curve: catallax_shapes::CurveId,
    point: PointId,
    at: &[Real; 2],
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let [_, along] = catallax_intersect::tangent_at(model.geom(), curve, point, dec)?;
    let [u, v] = patch.derivatives_at(at, dec)?;
    // Along = Pu du + Pv dv, so du has the sign of Along . (Pv x (Pu x Pv)).
    let side = along.dot(&v.cross(&u.cross(&v)));
    Ok(match sign(&side, dec)? {
        Sign::Positive => Some(true),
        Sign::Negative => Some(false),
        Sign::Zero => None,
    })
}

/// The side of the face that the rational point `at` is on, or `None` where
/// its line meets the boundary at an end or a tangent.
fn side_at(
    model: &mut Model,
    face: FaceId,
    patch: &RationalPatch,
    uses: &[Use],
    [u, v]: &[Rational; 2],
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    let height = Real::from_rational(v.clone());
    let mut nearest: Option<(Real, bool)> = None;
    for boundary in uses {
        let curve = model.edge(boundary.edge).curve;
        let crossings: Vec<(Real, Point3, Option<bool>)> = match &boundary.kind {
            Kind::Side { .. } => continue,
            Kind::Section(branch) => {
                let Some(found) = branch.row_crossings(u, dec)? else {
                    return Ok(None);
                };
                found
                    .into_iter()
                    .map(|c| (c.at, c.point, Some(c.rising)))
                    .collect()
            }
            Kind::Cut(cutter) => {
                let Some(found) = patch.row_cuts(cutter, u, dec)? else {
                    return Ok(None);
                };
                found.into_iter().map(|(at, p)| (at, p, None)).collect()
            }
        };
        for (at, position, rising) in crossings {
            if sign(&(&at - &height), dec)? != Sign::Positive {
                continue;
            }
            if let Some((best, _)) = &nearest {
                match sign(&(best - &at), dec)? {
                    Sign::Negative => continue,
                    Sign::Zero | Sign::Positive => {}
                }
            }
            let point = model.geom_mut().add_point(PointDef::Explicit(position));
            let (a, b) = natural_ends(model, boundary.edge);
            if (a.is_some() || rising.is_none()) && !on_arc(model, curve, a, b, point, dec, CODE)? {
                continue;
            }
            for end in [a, b].into_iter().flatten() {
                if crate::geometry::same_point(model, end, point, dec, CODE)? {
                    return Ok(None);
                }
            }
            let rising = match rising {
                Some(rising) => rising,
                None => {
                    let place = [Real::from_rational(u.clone()), at.clone()];
                    let Some(rising) = rises(model, patch, curve, point, &place, dec)? else {
                        return Ok(None);
                    };
                    rising
                }
            };
            nearest = Some((at, rising == boundary.forward));
        }
    }
    let inside = if let Some((_, rising)) = nearest {
        // A use running towards larger u has the larger v on its left, where
        // the face's outward side is the patch's own.
        rising != (model.face(face).sense == Sense::Same)
    } else {
        let place = Real::from_rational(u.clone());
        let mut covered = false;
        for boundary in uses {
            let Kind::Side {
                side: SplineBoundary::VMax,
                ends: [lo, hi],
            } = &boundary.kind
            else {
                continue;
            };
            let (low, high) = (sign(&(&place - lo), dec)?, sign(&(hi - &place), dec)?);
            if low == Sign::Zero || high == Sign::Zero {
                return Ok(None);
            }
            covered |= low == Sign::Positive && high == Sign::Positive;
        }
        covered
    };
    Ok(Some(if inside {
        Location::Inside
    } else {
        Location::Outside
    }))
}

/// Whether a face is a patch that lines, splines and sections cut on one chart:
/// the faces whose size and place are read in the patch's parameters.
fn is_cut(model: &Model, face: FaceId) -> bool {
    let definition = model.face(face);
    if !matches!(
        model.geom().surface(definition.surface),
        Surface::BSpline(SplineSupport::RationalPatch(_))
    ) {
        return false;
    }
    let mut cut = definition.loops.len() != 1;
    for lp in &definition.loops {
        let Loop::Coedges(coedges) = model.loop_(*lp) else {
            return false;
        };
        cut |= coedges.len() != 4;
        for coedge in coedges {
            match model
                .geom()
                .curve(model.edge(model.coedge(*coedge).edge).curve)
            {
                Curve::PatchSection(branch) if branch.charts().len() == 1 => cut = true,
                Curve::Line(_) | Curve::BSpline(_) => {}
                _ => return false,
            }
        }
    }
    cut
}

/// Whether a body has a face cut from a rational patch.
pub fn has_cut_patch(model: &Model, body: BodyId) -> bool {
    model
        .faces_of_body(body)
        .into_iter()
        .any(|face| is_cut(model, face))
}

/// Why the edges of a cut patch face do not bound a region of its parameters.
/// `None` for a face that they do bound, and for any other face.
pub(crate) fn unread(
    model: &Model,
    face: FaceId,
    dec: &mut Decider,
) -> Result<Option<&'static str>, Refusal> {
    if !is_cut(model, face) {
        return Ok(None);
    }
    Ok(match PatchRegion::of_face(model, face, dec)? {
        Some(_) => None,
        None => Some("an edge has no place in its surface's parameters"),
    })
}

/// A face cut from a rational patch, as a region of the patch's parameters.
pub struct PatchRegion {
    face: FaceId,
    patch: RationalPatch,
    uses: Vec<Use>,
}

impl PatchRegion {
    /// The region of `face`. `None` where the face is on another surface, or a
    /// boundary curve has no form that the parameters read.
    pub fn of_face(
        model: &Model,
        face: FaceId,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let Surface::BSpline(SplineSupport::RationalPatch(patch)) =
            model.geom().surface(model.face(face).surface)
        else {
            return Ok(None);
        };
        Ok(uses(model, face, patch, dec)?.map(|uses| Self {
            face,
            patch: patch.clone(),
            uses,
        }))
    }

    /// The face's patch.
    pub fn patch(&self) -> &RationalPatch {
        &self.patch
    }

    /// Whether a box of the parameters lies in the face, or outside it. `None`
    /// while a boundary curve may enter the box.
    pub fn holds_box(
        &self,
        model: &mut Model,
        sides: &[[Rational; 2]; 2],
        dec: &mut Decider,
    ) -> Result<Option<bool>, Refusal> {
        if !is_clear(&self.patch, &self.uses, sides, BOX_BITS[0], dec)? {
            return Ok(None);
        }
        Ok(
            side_near(model, self.face, &self.patch, &self.uses, sides, dec)?
                .map(|found| found == Location::Inside),
        )
    }
}

/// Where `point` is in a face trimmed from a rational patch. `None` where the
/// face is on another surface, or its boundary or the point has no answer here.
pub(crate) fn locate(
    model: &mut Model,
    face: FaceId,
    point: PointId,
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) =
        model.geom().surface(model.face(face).surface)
    else {
        return Ok(None);
    };
    let patch = patch.clone();
    // Only a face that some section bounds. Others keep the paths they had.
    let cut = model.face(face).loops.iter().any(|lp| {
        matches!(model.loop_(*lp), Loop::Coedges(coedges) if coedges.iter().any(|c| {
            let curve = model.edge(model.coedge(*c).edge).curve;
            matches!(model.geom().curve(curve), Curve::PatchSection(_))
        }))
    });
    if !cut {
        return Ok(None);
    }
    let position = model.geom().position(point);
    let Some(at) = patch.parameters_at(&position, dec)? else {
        return Ok(Some(Location::Outside));
    };
    if crate::region::on_face_edge(model, face, point, &position, dec)? {
        return Ok(Some(Location::Boundary));
    }
    let Some(uses) = uses(model, face, &patch, dec)? else {
        return Ok(None);
    };
    let Some(sides) = clear_box(&patch, &uses, &at, dec)? else {
        return Ok(None);
    };
    side_near(model, face, &patch, &uses, &sides, dec)
}
