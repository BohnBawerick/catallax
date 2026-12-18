//! Meetings of a section carrier with another patch of its own embedded wall.
//!
//! A builder that proves a wall of rational patches or atlases embedded
//! records each shared row as lying on its patches, under
//! [`catallax_topology::EMBEDDED_PATCH_ROWS`]. Two patches of such a wall
//! meet only along the rows and corners they share, so a carrier on one of
//! them meets the other only there. No general curve against patch solver
//! is needed, and none is claimed.

use super::*;
use catallax_numbers::FactOrigin;
use catallax_shapes::SurfaceId;
use catallax_topology::{EMBEDDED_PATCH_ROWS, FaceId, Loop, VertexId};
use std::collections::BTreeMap;
use std::sync::Arc;

/// What the recorded rows say: each wall patch's wall and its rows.
#[derive(Default)]
struct Recorded {
    wall: BTreeMap<SurfaceId, usize>,
    rows: BTreeMap<SurfaceId, Vec<CurveId>>,
}

/// The rational patch faces of one section pass by support, and the walls
/// their supports belong to.
#[derive(Clone, Default)]
pub(crate) struct PatchWalls {
    faces: Arc<BTreeMap<SurfaceId, FaceId>>,
    recorded: Option<Arc<Recorded>>,
}

fn same_point(a: &Point3, b: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(sign(
        &a.minus(b).norm_squared(),
        dec,
        "boolean.patch-section-meetings",
    )? == Sign::Zero)
}

/// The row and the patch of a fact that a builder recorded for an embedded
/// wall: the row is incident to the patch, at the row itself. `None` for any
/// other fact.
fn recorded_row(fact: &catallax_numbers::Fact<GeomKey>) -> Option<(CurveId, SurfaceId)> {
    match (fact.a, fact.b) {
        (GeomKey::Curve(row), GeomKey::Surface(patch))
            if fact.kind == FactKind::Incident
                && fact.at == Some(fact.a)
                && fact.origin == FactOrigin::Construction(EMBEDDED_PATCH_ROWS) =>
        {
            Some((row, patch))
        }
        _ => None,
    }
}

impl PatchWalls {
    /// Whether a builder recorded rows of an embedded wall on `surface`.
    pub(crate) fn records(model: &Model, surface: SurfaceId) -> bool {
        model
            .geom()
            .facts()
            .facts_about(GeomKey::Surface(surface))
            .into_iter()
            .any(|fact| recorded_row(fact).is_some_and(|(_, patch)| patch == surface))
    }

    /// Whether a builder recorded `curve` as a row of the embedded wall
    /// patch `surface`: one of the four sides of its parameter rectangle.
    pub(crate) fn is_row(model: &Model, surface: SurfaceId, curve: CurveId) -> bool {
        model
            .geom()
            .facts()
            .facts_about(GeomKey::Curve(curve))
            .into_iter()
            .any(|fact| recorded_row(fact) == Some((curve, surface)))
    }

    /// Whether a builder recorded `curve` as a row of some embedded wall
    /// patch.
    pub(crate) fn is_recorded_row(model: &Model, curve: CurveId) -> bool {
        model
            .geom()
            .facts()
            .facts_about(GeomKey::Curve(curve))
            .into_iter()
            .any(|fact| recorded_row(fact).is_some_and(|(row, _)| row == curve))
    }

    /// The rows a builder recorded on each embedded wall patch.
    pub(crate) fn recorded_rows(model: &Model) -> BTreeMap<SurfaceId, Vec<CurveId>> {
        let mut rows: BTreeMap<SurfaceId, Vec<CurveId>> = BTreeMap::new();
        for fact in model.geom().facts().iter() {
            if let Some((row, patch)) = recorded_row(fact) {
                rows.entry(patch).or_default().push(row);
            }
        }
        rows
    }

    /// Whether `face` is still bounded by exactly the four recorded rows of
    /// its patch, each once.
    pub(crate) fn whole(model: &Model, face: FaceId, rows: &[CurveId]) -> bool {
        let [loop_id] = model.face(face).loops.as_slice() else {
            return false;
        };
        let Loop::Coedges(coedges) = model.loop_(*loop_id) else {
            return false;
        };
        let mut seen = Vec::with_capacity(4);
        for coedge in coedges {
            let curve = model.edge(model.coedge(*coedge).edge).curve;
            if !rows.contains(&curve) || seen.contains(&curve) {
                return false;
            }
            seen.push(curve);
        }
        seen.len() == 4
    }

    pub(crate) fn new<'a>(model: &Model, faces: impl IntoIterator<Item = &'a FaceId>) -> Self {
        let faces = faces
            .into_iter()
            .filter(|face| {
                matches!(
                    model.geom().surface(model.face(**face).surface),
                    Surface::BSpline(
                        SplineSupport::RationalPatch(_) | SplineSupport::RationalAtlas(_)
                    )
                )
            })
            .map(|face| (model.face(*face).surface, *face))
            .collect();
        Self {
            faces: Arc::new(faces),
            recorded: None,
        }
    }

    fn recorded(&mut self, model: &Model) -> Arc<Recorded> {
        if let Some(recorded) = &self.recorded {
            return recorded.clone();
        }
        let mut result = Recorded::default();
        let mut wall_of_row: BTreeMap<CurveId, usize> = BTreeMap::new();
        let mut members: Vec<Vec<SurfaceId>> = Vec::new();
        for fact in model.geom().facts().iter() {
            let Some((row, patch)) = recorded_row(fact) else {
                continue;
            };
            result.rows.entry(patch).or_default().push(row);
            let wall = match (
                wall_of_row.get(&row).copied(),
                result.wall.get(&patch).copied(),
            ) {
                (Some(a), Some(b)) if a == b => a,
                (Some(a), Some(b)) => {
                    // Two walls joined by this row become one.
                    let moved = std::mem::take(&mut members[b]);
                    for patch in &moved {
                        result.wall.insert(*patch, a);
                    }
                    for wall in wall_of_row.values_mut() {
                        if *wall == b {
                            *wall = a;
                        }
                    }
                    members[a].extend(moved);
                    a
                }
                (Some(wall), None) | (None, Some(wall)) => wall,
                (None, None) => {
                    members.push(Vec::new());
                    members.len() - 1
                }
            };
            wall_of_row.insert(row, wall);
            if result.wall.insert(patch, wall).is_none() {
                members[wall].push(patch);
            }
        }
        let recorded = Arc::new(result);
        self.recorded = Some(recorded.clone());
        recorded
    }

    /// The corners of a face that is still the whole patch its builder made:
    /// one loop of exactly the recorded rows.
    fn corners(
        &self,
        model: &Model,
        surface: SurfaceId,
        rows: &[CurveId],
    ) -> Option<Vec<VertexId>> {
        let face = model.face(*self.faces.get(&surface)?);
        let [loop_id] = face.loops.as_slice() else {
            return None;
        };
        let Loop::Coedges(coedges) = model.loop_(*loop_id) else {
            return None;
        };
        if coedges.len() != rows.len() {
            return None;
        }
        let mut corners = Vec::with_capacity(coedges.len());
        for coedge in coedges {
            let edge = model.edge(model.coedge(*coedge).edge);
            if !rows.contains(&edge.curve) {
                return None;
            }
            for vertex in [edge.start, edge.end].into_iter().flatten() {
                if !corners.contains(&vertex) {
                    corners.push(vertex);
                }
            }
        }
        Some(corners)
    }

    /// The complete meeting of `curve` with `surface` when the curve lies on
    /// another whole patch of the wall `surface` belongs to. `None` when the
    /// wall says nothing about this pair.
    pub(crate) fn meetings(
        &mut self,
        model: &mut Model,
        curve: CurveId,
        surface: SurfaceId,
        dec: &mut Decider,
    ) -> Result<Option<FiniteSurfacePoints>, Refusal> {
        if !self.faces.contains_key(&surface) {
            return Ok(None);
        }
        let recorded = self.recorded(model);
        let (Some(&wall), Some(target_rows)) =
            (recorded.wall.get(&surface), recorded.rows.get(&surface))
        else {
            return Ok(None);
        };
        let Some(target_corners) = self.corners(model, surface, target_rows) else {
            return Ok(None);
        };
        let carrier = model.geom().curve(curve).clone();
        // The carrier's own patches in this wall.
        let mut sources = Vec::new();
        for (&other, &other_wall) in &recorded.wall {
            if other_wall != wall || other == surface {
                continue;
            }
            dec.charge_work(1)?;
            let on = match &carrier {
                Curve::PatchSection(branch) => match model.geom().surface(other) {
                    Surface::BSpline(SplineSupport::RationalPatch(patch)) => branch
                        .charts()
                        .iter()
                        .any(|chart| chart.shares_definition_nodes(patch)),
                    Surface::BSpline(SplineSupport::RationalAtlas(atlas)) => {
                        branch.charts().iter().any(|chart| {
                            atlas
                                .charts()
                                .iter()
                                .any(|own| chart.shares_definition_nodes(own.patch()))
                        })
                    }
                    _ => false,
                },
                Curve::BSpline(_) => model.geom().facts().holds(
                    FactKind::Incident,
                    GeomKey::Curve(curve),
                    GeomKey::Surface(other),
                ),
                _ => false,
            };
            if on {
                sources.push(other);
            }
        }
        if sources.is_empty() {
            return Ok(None);
        }
        // The analytic surface that cut the carrier out of its patch.
        let cutter = match &carrier {
            Curve::PatchSection(branch) => Some(branch.surface().surface()),
            _ => model
                .geom()
                .facts()
                .facts_about(GeomKey::Curve(curve))
                .into_iter()
                .filter_map(|fact| match (fact.kind, fact.a, fact.b) {
                    (FactKind::Incident, GeomKey::Curve(c), GeomKey::Surface(s)) if c == curve => {
                        SectionSurface::of(model.geom().surface(s)).map(|s| s.surface())
                    }
                    _ => None,
                })
                .next(),
        };
        let Some(cutter) = cutter else {
            return Ok(None);
        };
        let cutter = model.geom_mut().add_surface(cutter);
        let Some(equation) = model.geom().implicit(cutter).cloned() else {
            return Ok(None);
        };
        // A spline carrier is a parameter row of its patch: it reaches the
        // patch's border only at its two ends.
        let ends = match &carrier {
            Curve::BSpline(spline) => {
                let [lo, hi] = spline.domain();
                Some([
                    spline.point_at(&Real::from_rational(lo.clone()), dec)?,
                    spline.point_at(&Real::from_rational(hi.clone()), dec)?,
                ])
            }
            _ => None,
        };
        let mut candidates: Vec<Point3> = Vec::new();
        for source in sources {
            let Some(source_rows) = recorded.rows.get(&source) else {
                return Ok(None);
            };
            let Some(source_corners) = self.corners(model, source, source_rows) else {
                return Ok(None);
            };
            for row in source_rows.iter().filter(|row| target_rows.contains(row)) {
                dec.charge_work(1)?;
                let Curve::BSpline(spline) = model.geom().curve(*row) else {
                    return Ok(None);
                };
                match spline::hits(spline, &equation, dec)? {
                    Some(points) => candidates.extend(points),
                    None => {
                        // The shared row lies in the cutter. Two rows of one
                        // patch with the same ends are one row.
                        let [lo, hi] = spline.domain();
                        let row_ends = [
                            spline.point_at(&Real::from_rational(lo.clone()), dec)?,
                            spline.point_at(&Real::from_rational(hi.clone()), dec)?,
                        ];
                        if let Some(ends) = &ends
                            && ((same_point(&ends[0], &row_ends[0], dec)?
                                && same_point(&ends[1], &row_ends[1], dec)?)
                                || (same_point(&ends[0], &row_ends[1], dec)?
                                    && same_point(&ends[1], &row_ends[0], dec)?))
                        {
                            return Ok(Some(FiniteSurfacePoints::Contained));
                        }
                        if ends.is_none() {
                            // A branch beside a row of its own cutter needs
                            // a component proof this rule does not hold.
                            return Ok(None);
                        }
                        candidates.extend(row_ends);
                    }
                }
            }
            for vertex in source_corners
                .iter()
                .filter(|vertex| target_corners.contains(vertex))
            {
                dec.charge_work(1)?;
                let position = model.geom().position(model.vertex(*vertex).point);
                let at = [position.x.clone(), position.y.clone(), position.z.clone()];
                if sign(
                    &equation.eval_real(&at),
                    dec,
                    "boolean.patch-section-meetings",
                )? == Sign::Zero
                {
                    candidates.push(position);
                }
            }
        }
        let mut points: Vec<Point3> = Vec::new();
        for position in candidates {
            let on = match (&carrier, &ends) {
                (Curve::PatchSection(branch), _) => branch.contains(&position, dec)?,
                (_, Some(ends)) => {
                    same_point(&ends[0], &position, dec)? || same_point(&ends[1], &position, dec)?
                }
                _ => false,
            };
            if !on {
                continue;
            }
            let mut known = false;
            for point in &points {
                known |= same_point(point, &position, dec)?;
            }
            if !known {
                points.push(position);
            }
        }
        Ok(Some(FiniteSurfacePoints::Points(points)))
    }
}
