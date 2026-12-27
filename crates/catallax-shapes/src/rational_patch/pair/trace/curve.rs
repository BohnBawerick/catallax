//! Point queries on a component retained by the complete cell-pair search.

use super::*;

mod equivalence;
mod germ;
mod plane;
mod spline;
mod trace;

type Location = (usize, Real, [Real; 4]);

/// One complete regular component with both source covers and its exact graph
/// pieces. Only a successful complete patch-pair meeting can construct it.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct PatchPairCurve {
    pieces: Arc<[PairTracePiece]>,
}

impl PatchPairIntersection {
    /// Retain a component for exact point queries and subsequent tracing.
    pub fn curve_branch(
        &self,
        branch: usize,
        dec: &mut Decider,
    ) -> Result<PatchPairCurve, Refusal> {
        Ok(PatchPairCurve {
            pieces: self.trace_branch_inner(branch, (true, false), dec)?.into(),
        })
    }

    /// As [`Self::curve_branch`], on whole source spans too wide for one
    /// contraction: each piece is refined once into a parameter tube, its
    /// queries search boxes round its points, and its roots carry both
    /// sources' parameters.
    pub fn refined_curve_branch(
        &self,
        branch: usize,
        dec: &mut Decider,
    ) -> Result<PatchPairCurve, Refusal> {
        Ok(PatchPairCurve {
            pieces: self.trace_branch_inner(branch, (true, true), dec)?.into(),
        })
    }
}

impl PatchPairCurve {
    pub(crate) fn same_definition(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.pieces, &other.pieces)
    }

    /// The image under a rigid motion, in the same traversal order.
    ///
    /// Where both sources move together, the equations of their meeting in
    /// the four source parameters only turn into independent combinations of
    /// each other, with the same roots. The certified arcs, the graph
    /// coordinate and the parameter tubes therefore hold unchanged, and only
    /// what lies in space is remade. A reflection reverses the first normal
    /// cross the second, so the pieces then run against it.
    pub(crate) fn moved(&self, mover: &mut crate::Mover<'_>) -> Self {
        let mut known: Vec<(Arc<Definition>, Arc<Definition>)> = Vec::new();
        let pieces = self
            .pieces
            .iter()
            .map(|piece| {
                let found = known
                    .iter()
                    .find(|(source, _)| Arc::ptr_eq(source, &piece.definition));
                let definition = if let Some((_, moved)) = found {
                    moved.clone()
                } else {
                    let source = &piece.definition;
                    let moved = Arc::new(Definition {
                        first: source.first.moved(mover),
                        second: source.second.moved(mover),
                        branch: source.branch.clone(),
                        reconstruct: source.reconstruct,
                    });
                    known.push((source.clone(), moved.clone()));
                    moved
                };
                PairTracePiece {
                    definition,
                    side_boxes: Arc::default(),
                    ..piece.clone()
                }
            })
            .collect();
        Self { pieces }
    }

    /// The natural normal of the source whose atlas is `atlas` at a point of
    /// this refined curve, from the source span at the point's own
    /// parameters, which the curve placed when it made the point. `None` for
    /// an unrefined curve, a surface that is neither source, or a point the
    /// curve does not hold.
    pub fn source_normal(
        &self,
        atlas: &RationalAtlas,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<Option<crate::Vector3>, Refusal> {
        if !self.is_refined() {
            return Ok(None);
        }
        let holds = |source: &RetainedSource| matches!(source, RetainedSource::Original(original) if original.atlas.shares_definition_nodes(atlas));
        let piece = &self.pieces[0];
        let side = if holds(&piece.definition.first) {
            0
        } else if holds(&piece.definition.second) {
            1
        } else {
            return Ok(None);
        };
        let Some((index, _, at)) = self.locate(point, dec)? else {
            return Ok(None);
        };
        let span = self.pieces[index].side_span(side);
        let [u, v] = span.derivatives(&[at[2 * side].clone(), at[2 * side + 1].clone()]);
        Ok(Some(u.cross(&v)))
    }

    /// Whether the curve was refined on whole source spans; see
    /// [`PatchPairIntersection::refined_curve_branch`].
    pub fn is_refined(&self) -> bool {
        self.pieces.iter().all(|piece| piece.refined)
    }

    /// The atlas of original spans this curve was traced on whose source is
    /// `carrier`, when one of its sources is. Probes on a face of that
    /// carrier run on these charts, so the curve's clearance can work in
    /// their parameters.
    pub fn source_atlas_of(&self, carrier: &crate::BSplineSurface) -> Option<RationalAtlas> {
        self.pieces.iter().find_map(|piece| {
            [&piece.definition.first, &piece.definition.second]
                .into_iter()
                .find_map(|source| match source {
                    RetainedSource::Original(original)
                        if original.atlas.source().same_definition(carrier) =>
                    {
                        Some(original.atlas.clone())
                    }
                    _ => None,
                })
        })
    }

    /// Exact graph pieces in traversal order: the first normal cross the
    /// second, or against it on the image of a reflection.
    pub fn pieces(&self) -> &[PairTracePiece] {
        &self.pieces
    }

    /// Whether the pieces run against the first normal cross the second, as on
    /// the image of a reflection. Read from enclosures, for a display.
    pub fn runs_against_normals(&self) -> bool {
        let piece = &self.pieces[0];
        piece.arc().ends.iter().any(|end| {
            let heading = heading(piece, end.parameters());
            (heading.slope * heading.directional).approx().lo() > 0.0
        })
    }

    /// Whether the complete endpoint graph is a cycle.
    pub fn is_closed(&self) -> bool {
        self.pieces[0].definition.branch.closed
    }

    /// The two retained carriers in natural pair-normal order, without a
    /// geometric query. Their parameters are those used by the graph pieces.
    pub fn carriers(&self) -> [&BSplineSurface; 2] {
        let piece = &self.pieces[0];
        [&piece.definition.first, &piece.definition.second].map(|source| match source {
            RetainedSource::Patch(patch) => patch.carrier(),
            RetainedSource::Atlas(atlas) => atlas.source(),
            RetainedSource::Original(original) => original.atlas.source(),
        })
    }

    /// Parameter pairs at the retained component's first witness.
    pub fn first_parameters(&self) -> &[Real; 4] {
        self.pieces[0].endpoint_parameters(0)
    }

    /// Endpoints of an open component, or its seam point twice when closed.
    pub fn endpoints(&self) -> [Point3; 2] {
        [
            endpoint(&self.pieces[0], 0),
            endpoint(self.pieces.last().expect("a certified branch has arcs"), 1),
        ]
    }

    /// Exact join witnesses in retained traversal order.
    pub fn witnesses(&self) -> impl Iterator<Item = Point3> + '_ {
        self.pieces.iter().map(|piece| endpoint(piece, 0))
    }

    /// Whether the point belongs to this finite connected component.
    pub fn contains(&self, point: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(self.locate(point, dec)?.is_some())
    }

    /// Open-component traversal order. Positive means `a` precedes `b`.
    pub fn compare(&self, a: &Point3, b: &Point3, dec: &mut Decider) -> Result<Sign, Refusal> {
        if self.is_closed() {
            return Err(failure("linear order requires an open pair component"));
        }
        let (i, a, _) = self
            .locate(a, dec)?
            .ok_or_else(|| failure("order point is outside the pair component"))?;
        let (j, b, _) = self
            .locate(b, dec)?
            .ok_or_else(|| failure("order point is outside the pair component"))?;
        match i.cmp(&j) {
            std::cmp::Ordering::Less => Ok(Sign::Positive),
            std::cmp::Ordering::Greater => Ok(Sign::Negative),
            std::cmp::Ordering::Equal => exact_sign(&(b - a), dec),
        }
    }

    /// Positive means `a,b,c` follow the closed component's traversal.
    pub fn cyclic_sign(&self, points: &[Point3; 3], dec: &mut Decider) -> Result<Sign, Refusal> {
        if !self.is_closed() {
            return Err(failure("cyclic order requires a closed pair component"));
        }
        let mut at = std::array::from_fn::<_, 3, _>(|_| Real::zero());
        for (point, position) in points.iter().zip(&mut at) {
            let (index, fraction, _) = self
                .locate(point, dec)?
                .ok_or_else(|| failure("cyclic-order point is outside the pair component"))?;
            *position = Real::from_i64(index as i64) + fraction;
        }
        exact_sign(
            &(&(&at[1] - &at[0]) * &(&(&at[2] - &at[0]) * &(&at[2] - &at[1]))),
            dec,
        )
    }

    /// Arriving and leaving tangents, retaining both sides of a chart join.
    pub fn tangents(&self, point: &Point3, dec: &mut Decider) -> Result<[Vector3; 2], Refusal> {
        let mut arriving = None;
        let mut leaving = None;
        for piece in self.pieces.iter() {
            for end in 0..2 {
                if same_point(&endpoint(piece, end), point, dec)? {
                    let tangent = tangent(piece, piece.arc().ends[end].parameters(), dec)?;
                    if end == 0 {
                        leaving = Some(tangent);
                    } else {
                        arriving = Some(tangent);
                    }
                }
            }
        }
        match (arriving, leaving) {
            (Some(a), Some(b)) => Ok([a, b]),
            (Some(t), None) | (None, Some(t)) => Ok([t.clone(), t]),
            (None, None) => {
                let (index, _, at) = self
                    .locate(point, dec)?
                    .ok_or_else(|| failure("tangent point is outside the pair component"))?;
                let value = tangent(&self.pieces[index], &at, dec)?;
                Ok([value.clone(), value])
            }
        }
    }

    fn locate(&self, point: &Point3, dec: &mut Decider) -> Result<Option<Location>, Refusal> {
        for (index, piece) in self.pieces.iter().enumerate() {
            for end in 0..2 {
                if same_point(&endpoint(piece, end), point, dec)? {
                    return Ok(Some((
                        index,
                        Real::from_i64(end as i64),
                        piece.arc().ends[end].parameters().clone(),
                    )));
                }
            }
        }
        let mut preimages = BTreeMap::new();
        for (index, piece) in self.pieces.iter().enumerate() {
            let arc = piece.arc();
            let charts = likely_charts(
                piece,
                piece
                    .definition
                    .first
                    .query_charts(arc.first_chart)
                    .collect(),
                point,
                dec,
            )?;
            for (first_chart, first_patch) in charts {
                let Some(first) =
                    preimage(&mut preimages, (0, first_chart), first_patch, point, dec)?
                else {
                    continue;
                };
                if !contains(&arc.first_cell, &first, dec)? {
                    continue;
                }
                let seconds = likely_charts(
                    piece,
                    piece
                        .definition
                        .second
                        .query_charts(arc.second_chart)
                        .collect(),
                    point,
                    dec,
                )?;
                for (second_chart, second_patch) in seconds {
                    let Some(second) =
                        preimage(&mut preimages, (1, second_chart), second_patch, point, dec)?
                    else {
                        continue;
                    };
                    if !contains(&arc.second_cell, &second, dec)? {
                        continue;
                    }
                    let at = [
                        first[0].clone(),
                        first[1].clone(),
                        second[0].clone(),
                        second[1].clone(),
                    ];
                    let values = graph_values(&at);
                    let constant = piece.parameter.eval_real(&values);
                    let slope = piece.parameter.partial(4).eval_real(&values);
                    if exact_sign(&slope, dec)? == Sign::Zero {
                        return Err(failure(
                            "the retained graph parameter lost its nonzero slope",
                        ));
                    }
                    let fraction = -constant / slope;
                    if exact_sign(&fraction, dec)? == Sign::Negative
                        || exact_sign(&(&Real::one() - &fraction), dec)? == Sign::Negative
                    {
                        return Err(failure(
                            "a meeting in the certified cell is outside its graph arc",
                        ));
                    }
                    return Ok(Some((index, fraction, at)));
                }
            }
        }
        Ok(None)
    }
}

fn endpoint(piece: &PairTracePiece, end: usize) -> Point3 {
    let at = piece.arc().ends[end].parameters();
    piece.first().point(&[at[0].clone(), at[1].clone()])
}

fn same_point(a: &Point3, b: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
    dec.check_deadline()?;
    // Every caller supplies a defined, certified retained endpoint as `a`.
    if crate::intent::same_point(a, b) {
        return Ok(true);
    }
    Ok(exact_sign(&a.minus(b).norm_squared(), dec)? == Sign::Zero)
}

/// Where a piece runs at one of its places: along `across`, the first normal
/// cross the second, times `-slope / directional`.
struct Heading {
    across: Vector3,
    directional: Real,
    slope: Real,
}

fn tangent(piece: &PairTracePiece, at: &[Real; 4], dec: &mut Decider) -> Result<Vector3, Refusal> {
    let heading = heading(piece, at);
    if exact_sign(&heading.directional, dec)? == Sign::Zero {
        return Err(failure(
            "the regular pair tangent lost its strict graph coordinate",
        ));
    }
    Ok(heading
        .across
        .scaled(&(-heading.slope / heading.directional)))
}

fn heading(piece: &PairTracePiece, at: &[Real; 4]) -> Heading {
    let arc = piece.arc();
    let [a, b] = piece.first().derivatives(&[at[0].clone(), at[1].clone()]);
    let [c, d] = piece
        .definition
        .second
        .span(arc.second_chart, arc.second_span)
        .derivatives(&[at[2].clone(), at[3].clone()]);
    let first_normal = a.cross(&b);
    let second_normal = c.cross(&d);
    let velocity = [
        -b.dot(&second_normal),
        a.dot(&second_normal),
        first_normal.dot(&d),
        -first_normal.dot(&c),
    ];
    let values = graph_values(at);
    let mut directional = Real::zero();
    for (column, speed) in velocity.iter().enumerate() {
        directional = directional + &piece.parameter_jacobian[column].eval_real(&values) * speed;
    }
    let slope = piece.parameter.partial(4).eval_real(&values);
    Heading {
        across: first_normal.cross(&second_normal),
        directional,
        slope,
    }
}

type Preimages = BTreeMap<(usize, usize), Option<[Real; 2]>>;

/// The charts to try for a point's preimage, in order. A whole source span
/// has many charts and a solve on one that misses the point is costly: there,
/// charts that already hold the point's parameters come first, and a chart
/// whose control box misses the point, which its positive weights keep it
/// inside, is left out. A chart's piece keeps its charts as they are.
fn likely_charts<'a>(
    piece: &PairTracePiece,
    charts: Vec<(usize, &'a RationalPatch)>,
    point: &Point3,
    dec: &mut Decider,
) -> Result<Vec<(usize, &'a RationalPatch)>, Refusal> {
    if !piece.refined {
        return Ok(charts);
    }
    let mut placed = Vec::new();
    let mut rest = Vec::new();
    for (chart, patch) in charts {
        if patch.data.placed.get(point, dec)?.is_some() {
            placed.push((chart, patch));
            continue;
        }
        let misses = patch.controls_miss(point);
        if !misses {
            rest.push((chart, patch));
        }
    }
    placed.extend(rest);
    Ok(placed)
}

fn preimage(
    cache: &mut Preimages,
    key: (usize, usize),
    patch: &RationalPatch,
    point: &Point3,
    dec: &mut Decider,
) -> Result<Option<[Real; 2]>, Refusal> {
    let at = match cache.entry(key) {
        std::collections::btree_map::Entry::Vacant(entry) => {
            entry.insert(patch.parameters_at(point, dec)?)
        }
        std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
    };
    Ok(at.clone())
}

fn graph_values(at: &[Real; 4]) -> [Real; 5] {
    [
        at[0].clone(),
        at[1].clone(),
        at[2].clone(),
        at[3].clone(),
        Real::zero(),
    ]
}
