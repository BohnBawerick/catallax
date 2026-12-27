//! Exact joined rational charts. Numerical chart cuts are not model edges.

use std::{
    collections::{BTreeMap, VecDeque},
    sync::Arc,
};

use catallax_numbers::{Decider, Rational, Refusal};

mod query;
mod revolution;
mod section;
mod segment;
mod separation;
use crate::rational_patch::{
    BallBounds, Directions, MAX_PROOF_CELLS, PolynomialBounds, cell_directions,
};
use crate::{BSplineSurface, RationalPatch, RollingEnvelope, SplineBoundary};
pub use query::EnclosedCarrier;
pub use revolution::RevolutionChart;
pub use section::AtlasSection;
pub use segment::AtlasCrossing;

type Domain = [[Rational; 2]; 2];

/// One certified chart and its exact G1 identifications within a logical face.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct AtlasChart {
    patch: RationalPatch,
    neighbors: [Option<usize>; 4],
}

impl AtlasChart {
    /// The unchanged exact finite chart, including its embedding certificate.
    pub fn patch(&self) -> &RationalPatch {
        &self.patch
    }

    /// A joined chart on this side, or a physical face boundary.
    pub fn neighbor(&self, side: SplineBoundary) -> Option<usize> {
        self.neighbors[side_index(side)]
    }
}

#[derive(Debug, catallax_numbers::Transfer)]
struct Data {
    source: BSplineSurface,
    charts: Vec<AtlasChart>,
    periodic: [bool; 2],
    bounds: Bounds,
    /// Whether the charts cover the source's whole domain. An older record
    /// does not say, and a reader then looks.
    #[transfer(since = 6)]
    whole: bool,
    /// The source's revolution chart, when it has one.
    #[transfer(skip)]
    revolution: std::sync::OnceLock<Option<RevolutionChart>>,
}

#[derive(Clone, Copy, Debug, catallax_numbers::Transfer)]
enum Bounds {
    General,
    Polynomial,
    Graph,
    Balls,
}

/// One connected G1 logical face, covered by regular exact rational charts.
/// This proves chart regularity and gluing, not global body admissibility.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct RationalAtlas {
    data: Arc<Data>,
}

#[derive(Clone)]
struct Band {
    source_span: usize,
    bounds: [Rational; 2],
}

type CertifiedCover = (Vec<Band>, Vec<Band>, Vec<RationalPatch>);

const NO_JOINS: [Vec<Rational>; 2] = [Vec::new(), Vec::new()];

/// What a source with algebraic coefficients brings to its join decisions.
#[derive(Clone, Copy)]
struct AlgebraicJoins<'a> {
    /// Knots per axis, a periodic axis's domain end included, where the
    /// caller has proved that the rows on either side are the same points
    /// with one tangent plane and one normal orientation.
    proved: &'a [Vec<Rational>; 2],
    /// Each knot span's ball nets, which decide every other knot line once.
    nets: &'a BTreeMap<[usize; 2], BallBounds>,
}

enum CoverProof<'a> {
    General,
    Directions(&'a Directions),
    Polynomial(&'a BTreeMap<[usize; 2], PolynomialBounds>),
    Balls(&'a BTreeMap<[usize; 2], BallBounds>),
    Graph(&'a [crate::Vector3; 2]),
    RollingEnvelope,
}

fn side_index(side: SplineBoundary) -> usize {
    match side {
        SplineBoundary::UMin => 0,
        SplineBoundary::UMax => 1,
        SplineBoundary::VMin => 2,
        SplineBoundary::VMax => 3,
    }
}

fn unproven(detail: &str) -> Refusal {
    Refusal::new("shapes.rational-atlas-unproven", detail)
}

fn bands(source: &BSplineSurface, axis: usize) -> Vec<Band> {
    let degree = source.degrees()[axis];
    let knots = source.knots()[axis];
    (degree..source.control_count()[axis])
        .filter(|&i| knots[i] < knots[i + 1])
        .map(|i| Band {
            source_span: i,
            bounds: [knots[i].clone(), knots[i + 1].clone()],
        })
        .collect()
}

fn domain(u: &Band, v: &Band) -> Domain {
    [u.bounds.clone(), v.bounds.clone()]
}

fn split_band(bands: &mut Vec<Band>, index: usize) {
    let old = &mut bands[index];
    let middle = (&old.bounds[0] + &old.bounds[1]).mul_pow2(-1);
    let high = Band {
        source_span: old.source_span,
        bounds: [middle.clone(), old.bounds[1].clone()],
    };
    old.bounds[1] = middle;
    bands.insert(index + 1, high);
}

/// A chart carrier with algebraic coefficients, its homogeneous net replaced
/// by normal forms in one real quadratic tower where the decider finds them.
/// Subdividing a source span combines many of its coefficients, and every
/// later question about the chart (its cover proof, its boundary rows as
/// edges, sections and point location) would otherwise walk those sums.
fn reduced(carrier: BSplineSurface, dec: &mut Decider) -> Result<BSplineSurface, Refusal> {
    let degrees = carrier.degrees();
    let mut net = carrier.span_bezier_controls(degrees, dec)?;
    let mut slots: Vec<&mut catallax_numbers::Real> = net
        .iter_mut()
        .flat_map(|point| point.iter_mut())
        .filter(|value| value.rational_ref().is_none())
        .collect();
    if slots.is_empty() {
        return Ok(carrier);
    }
    let inputs: Vec<_> = slots.iter().map(|value| (**value).clone()).collect();
    let Some(forms) = dec.quadratic_normal_forms(&inputs)? else {
        return Ok(carrier);
    };
    for (slot, form) in slots.iter_mut().zip(forms) {
        **slot = form;
    }
    BSplineSurface::from_homogeneous(
        degrees,
        carrier.knots().map(|knots| knots.to_vec()),
        carrier.control_count(),
        net,
        dec,
    )
}

fn cover(
    source: &BSplineSurface,
    proof: CoverProof<'_>,
    dec: &mut Decider,
) -> Result<CertifiedCover, Refusal> {
    let mut u = bands(source, 0);
    let mut v = bands(source, 1);
    let mut cells: Vec<Option<RationalPatch>> = vec![None; u.len() * v.len()];
    let widths = source.domain().map(|[lo, hi]| hi - lo);
    loop {
        dec.check_deadline()?;
        // The first cell without a proof, and the direction to cut it across
        // where its proof names one.
        let mut failed: Option<(usize, usize, Option<usize>)> = None;
        'rows: for (i, ub) in u.iter().enumerate() {
            for (j, vb) in v.iter().enumerate() {
                let slot = &mut cells[i * v.len() + j];
                if slot.is_some() {
                    continue;
                }
                let bounds = domain(ub, vb);
                let span = [ub.source_span, vb.source_span];
                if let CoverProof::Directions(directions) = proof {
                    dec.charge_work(1)?;
                    let side = match directions.span(span) {
                        Some(side) => Ok(*side),
                        None => {
                            let carrier = source.bezier_patch(
                                span,
                                bounds.each_ref().map(|x| x.each_ref()),
                                dec,
                            )?;
                            cell_directions(&carrier, dec)?
                        }
                    };
                    match side {
                        Ok(side) => {
                            *slot = Some(RationalPatch::proved_cell(source, span, bounds, &side)?);
                        }
                        Err(axis) => {
                            failed = Some((i, j, Some(axis)));
                            break 'rows;
                        }
                    }
                    continue;
                }
                let carrier =
                    source.bezier_patch(span, bounds.each_ref().map(|x| x.each_ref()), dec)?;
                let carrier = match proof {
                    CoverProof::Balls(_) => reduced(carrier, dec)?,
                    _ => carrier,
                };
                let result = match proof {
                    CoverProof::Polynomial(bounds) => {
                        RationalPatch::new_cell_with_polynomial_bounds(
                            carrier,
                            bounds.get(&span).expect("precomputed source span"),
                            dec,
                        )
                    }
                    CoverProof::Balls(bounds) => RationalPatch::new_cell_with_ball_bounds(
                        carrier,
                        bounds.get(&span).expect("precomputed source span"),
                        dec,
                    ),
                    CoverProof::Graph(frame) => RationalPatch::graph_cell(carrier, frame, dec),
                    CoverProof::RollingEnvelope => RationalPatch::new_regular_cell(carrier, dec),
                    CoverProof::General | CoverProof::Directions(_) => {
                        RationalPatch::new_cell(carrier, dec)
                    }
                };
                match result {
                    Ok(patch) => *slot = Some(patch),
                    Err(error) if error.code == "shapes.rational-patch-unproven" => {
                        failed = Some((i, j, None));
                        break 'rows;
                    }
                    Err(error) => return Err(error),
                }
            }
        }
        let Some((i, j, across)) = failed else {
            return Ok((
                u,
                v,
                cells
                    .into_iter()
                    .map(|x| x.expect("complete cover"))
                    .collect(),
            ));
        };
        let axis = across.unwrap_or_else(|| {
            usize::from(
                &(&v[j].bounds[1] - &v[j].bounds[0]) * &widths[0]
                    > &(&u[i].bounds[1] - &u[i].bounds[0]) * &widths[1],
            )
        });
        let count = if axis == 0 {
            (u.len() + 1) * v.len()
        } else {
            u.len() * (v.len() + 1)
        };
        if count > MAX_PROOF_CELLS || dec.policy().max_precision_bits == 0 {
            return Err(unproven(
                "the complete regular chart cover could not be proved",
            ));
        }
        let old_u = u.len();
        let old_v = v.len();
        if axis == 0 {
            split_band(&mut u, i);
        } else {
            split_band(&mut v, j);
        }
        let mut next = vec![None; u.len() * v.len()];
        for a in 0..u.len() {
            for b in 0..v.len() {
                let old_a = if axis == 0 && a > i { a - 1 } else { a };
                let old_b = if axis == 1 && b > j { b - 1 } else { b };
                debug_assert!(old_a < old_u && old_b < old_v);
                if let Some(patch) = &cells[old_a * old_v + old_b] {
                    let bounds = domain(&u[a], &v[b]);
                    next[a * v.len() + b] = Some(if patch.domain() == &bounds {
                        patch.clone()
                    } else {
                        patch.restricted(bounds, dec)?
                    });
                }
            }
        }
        cells = next;
    }
}

impl RationalAtlas {
    /// Covers the complete tensor domain and partitions only at genuine non-G1
    /// joins. `periodic` identifies the exact end rows of each parameter; it never
    /// closes a geometric gap. Every accepted identification is proved C0/G1.
    pub fn partition(
        source: BSplineSurface,
        periodic: [bool; 2],
        dec: &mut Decider,
    ) -> Result<Vec<Self>, Refusal> {
        let cover = cover(&source, CoverProof::General, dec)?;
        Self::joined(source, periodic, Bounds::General, false, None, cover, dec)
    }

    /// [`Self::partition`] for a source with algebraic coefficients. Each
    /// knot span's tangent numerators are formed once in balls, so their exact
    /// cancellations stay narrow (see [`BallBounds`]), and each cell's
    /// derivatives are enclosed from them in place of the cell's interval
    /// jets.
    ///
    /// `joins[axis]` lists knots of that axis, the domain end of a periodic
    /// axis included, where the caller has proved that the rows on either side
    /// are the same points with one tangent plane and one normal orientation.
    /// Those joins are not decided again. Every other join between source
    /// spans is decided once for its whole knot line, and a crease the ball
    /// nets prove needs no exact zero proof.
    pub fn partition_with_ball_bounds(
        source: BSplineSurface,
        periodic: [bool; 2],
        joins: &[Vec<Rational>; 2],
        dec: &mut Decider,
    ) -> Result<Vec<Self>, Refusal> {
        let bits = dec.policy().max_precision_bits.min(128);
        if bits == 0 {
            return Err(unproven(
                "no arithmetic precision is available for the embedding proof",
            ));
        }
        let mut bounds = BTreeMap::new();
        for indices in source.span_indices() {
            bounds.insert(indices, BallBounds::from_span(&source, indices, bits, dec)?);
        }
        let cover = cover(&source, CoverProof::Balls(&bounds), dec)?;
        Self::joined(
            source,
            periodic,
            Bounds::Balls,
            false,
            Some(AlgebraicJoins {
                proved: joins,
                nets: &bounds,
            }),
            cover,
            dec,
        )
    }

    /// Covers the unchanged carrier of a certified rolling envelope. Its
    /// existing proof gives regularity, and its shared Hermite data gives
    /// smooth interior knots. Chart partition still uses the usual projection.
    pub fn partition_rolling_envelope(
        envelope: &RollingEnvelope,
        dec: &mut Decider,
    ) -> Result<Vec<Self>, Refusal> {
        let source = envelope.carrier().clone();
        let cover = cover(&source, CoverProof::RollingEnvelope, dec)?;
        Self::joined(
            source,
            [false, false],
            Bounds::General,
            true,
            None,
            cover,
            dec,
        )
    }

    /// Admission from exact rational coefficients, which refuses any other.
    ///
    /// A polynomial spline is proved from its control differences, one test
    /// for as many spans as one projection serves ([`Directions`]). Where the
    /// weights differ, each span's derivative numerators are formed exactly
    /// and enclosed for each cell. The complete cover and the exact C0/G1
    /// joins are the same for both.
    pub fn partition_with_polynomial_bounds(
        source: BSplineSurface,
        periodic: [bool; 2],
        dec: &mut Decider,
    ) -> Result<Vec<Self>, Refusal> {
        let cover = if let Some(directions) = Directions::new(&source, dec)? {
            cover(&source, CoverProof::Directions(&directions), dec)?
        } else {
            let mut bounds = BTreeMap::new();
            for indices in source.span_indices() {
                bounds.insert(indices, PolynomialBounds::from_span(&source, indices, dec)?);
            }
            cover(&source, CoverProof::Polynomial(&bounds), dec)?
        };
        Self::joined(
            source,
            periodic,
            Bounds::Polynomial,
            false,
            None,
            cover,
            dec,
        )
    }

    /// A single projection separates all the spans of a polynomial graph.
    /// Recheck that projection on the actual controls, including on STEP replay.
    pub(crate) fn partition_graph(
        source: BSplineSurface,
        frame: &[crate::Vector3; 2],
        dec: &mut Decider,
    ) -> Result<Vec<Self>, Refusal> {
        let cover = cover(&source, CoverProof::Graph(frame), dec)?;
        Self::joined(source, [false; 2], Bounds::Graph, false, None, cover, dec)
    }

    /// Re-admit a rewritten source with this atlas's finite-cover method and
    /// periodicity. The caller must still check the resulting component and
    /// chart domains; this does not preserve or accept topology by itself.
    pub fn repartition(
        &self,
        source: BSplineSurface,
        dec: &mut Decider,
    ) -> Result<Vec<Self>, Refusal> {
        match self.data.bounds {
            Bounds::General => Self::partition(source, self.data.periodic, dec),
            Bounds::Polynomial => {
                Self::partition_with_polynomial_bounds(source, self.data.periodic, dec)
            }
            Bounds::Balls => {
                Self::partition_with_ball_bounds(source, self.data.periodic, &NO_JOINS, dec)
            }
            Bounds::Graph => {
                Self::partition_graph(source, &self.data.charts[0].patch.graph_frame(), dec)
            }
        }
    }

    fn joined(
        source: BSplineSurface,
        periodic: [bool; 2],
        bounds: Bounds,
        smooth_source: bool,
        algebraic: Option<AlgebraicJoins<'_>>,
        (u, v, patches): CertifiedCover,
        dec: &mut Decider,
    ) -> Result<Vec<Self>, Refusal> {
        let mut links = vec![[None; 4]; patches.len()];
        let mut seams = BTreeMap::new();
        for (i, ub) in u.iter().enumerate() {
            for (j, vb) in v.iter().enumerate() {
                let here = i * v.len() + j;
                for axis in 0..2 {
                    let (next, next_span, wrap, same_span, knot) = if axis == 0 {
                        if i + 1 == u.len() && !periodic[0] {
                            continue;
                        }
                        let ni = (i + 1) % u.len();
                        (
                            ni * v.len() + j,
                            [u[ni].source_span, vb.source_span],
                            ni == 0,
                            ub.source_span == u[ni].source_span,
                            &ub.bounds[1],
                        )
                    } else {
                        if j + 1 == v.len() && !periodic[1] {
                            continue;
                        }
                        let nj = (j + 1) % v.len();
                        (
                            i * v.len() + nj,
                            [ub.source_span, v[nj].source_span],
                            nj == 0,
                            vb.source_span == v[nj].source_span,
                            &vb.bounds[1],
                        )
                    };
                    let multiplicity = source.knots()[axis].iter().filter(|k| *k == knot).count();
                    let smooth = if (!wrap
                        && (smooth_source || same_span || multiplicity < source.degrees()[axis]))
                        || algebraic.is_some_and(|joins| joins.proved[axis].contains(knot))
                    {
                        true
                    } else {
                        let check = wrap || multiplicity > source.degrees()[axis];
                        match algebraic {
                            // Algebraic sources decide each knot line once,
                            // from their source spans: every cell pair along
                            // it between the same two spans has one answer.
                            Some(AlgebraicJoins { nets, .. }) => {
                                let key =
                                    (axis, [ub.source_span, vb.source_span], next_span, check);
                                match seams.get(&key) {
                                    Some(smooth) => *smooth,
                                    None => {
                                        // Rows that continuity does not
                                        // already make equal keep their exact
                                        // position check.
                                        let smooth = (check
                                            || !nets[&key.1].proves_crease(
                                                &nets[&key.2],
                                                axis,
                                                dec,
                                            )?)
                                            && RationalPatch::source_seam(
                                                &source,
                                                [key.1, key.2],
                                                axis,
                                                check,
                                                dec,
                                            )?;
                                        seams.insert(key, smooth);
                                        smooth
                                    }
                                }
                            }
                            None => patches[here].seam(&patches[next], axis, check, dec)?,
                        }
                    };
                    if smooth {
                        links[here][2 * axis + 1] = Some(next);
                        links[next][2 * axis] = Some(here);
                    }
                }
            }
        }
        let mut seen = vec![false; patches.len()];
        let mut result = Vec::new();
        for start in 0..patches.len() {
            if seen[start] {
                continue;
            }
            let mut queue = VecDeque::from([start]);
            let mut members = Vec::new();
            seen[start] = true;
            while let Some(index) = queue.pop_front() {
                members.push(index);
                for next in links[index].iter().flatten() {
                    if !seen[*next] {
                        seen[*next] = true;
                        queue.push_back(*next);
                    }
                }
            }
            members.sort_unstable();
            let whole = members.len() == patches.len();
            let mut local = vec![usize::MAX; patches.len()];
            for (index, global) in members.iter().enumerate() {
                local[*global] = index;
            }
            let charts = members
                .into_iter()
                .map(|global| AtlasChart {
                    patch: patches[global].clone(),
                    neighbors: links[global].map(|next| next.map(|index| local[index])),
                })
                .collect();
            result.push(Self {
                data: Arc::new(Data {
                    source: source.clone(),
                    charts,
                    periodic,
                    bounds,
                    whole,
                    revolution: std::sync::OnceLock::new(),
                }),
            });
        }
        Ok(result)
    }

    /// The retained full tensor definition. A component can cover only a subset.
    pub fn source(&self) -> &BSplineSurface {
        &self.data.source
    }
    /// Complete regular chart cover of this logical face.
    pub fn charts(&self) -> &[AtlasChart] {
        &self.data.charts
    }
    /// Whether the charts cover the source's whole domain, which is a
    /// rectangle. A crease splits a source into atlases that each cover a
    /// part.
    pub fn covers_source(&self) -> bool {
        self.data.whole
    }
    /// Whether the source's u end rows are identified by an exact position proof.
    pub fn periodic_u(&self) -> bool {
        self.data.periodic[0]
    }

    /// Whether the source's v end rows are identified by an exact position proof.
    pub fn periodic_v(&self) -> bool {
        self.data.periodic[1]
    }

    /// The axis about which the source is a surface of revolution whose
    /// height is strictly monotone, when the exact checks of
    /// [`RevolutionChart`] prove one. Its turn and height then chart the
    /// whole source one to one.
    pub fn revolution(&self) -> Option<&RevolutionChart> {
        self.data
            .revolution
            .get_or_init(|| {
                catallax_numbers::uncounted_memo(|| {
                    revolution::chart(self.source(), self.data.periodic)
                })
            })
            .as_ref()
    }

    /// Whether this atlas joins its charts across the source's periodic end
    /// rows on `axis`, so that it wraps round that parameter.
    pub fn has_periodic_join(&self, axis: usize) -> bool {
        let first = self.source().domain()[axis][0];
        let side = [SplineBoundary::UMin, SplineBoundary::VMin][axis];
        self.data.periodic[axis]
            && self.charts().iter().any(|chart| {
                &chart.patch().domain()[axis][0] == first && chart.neighbor(side).is_some()
            })
    }

    /// Exact analytic reduction when all Euclidean poles are rational and
    /// coplanar. The clamped corner tangents fix the natural chart orientation;
    /// the positive control hull proves the complete face lies on this plane.
    pub fn rational_plane(&self) -> Option<crate::Plane> {
        let carrier = self.charts().first()?.patch().carrier();
        let nv = carrier.control_count()[1];
        let origin = carrier.controls()[0].as_rational()?;
        let u = carrier.controls()[nv].as_rational()?.minus(&origin);
        let v = carrier.controls()[1].as_rational()?.minus(&origin);
        let normal = u.cross(&v);
        if normal.is_zero() {
            return None;
        }
        for chart in self.charts() {
            for point in chart.patch().carrier().controls() {
                if !normal.dot(&point.as_rational()?.minus(&origin)).is_zero() {
                    return None;
                }
            }
        }
        Some(crate::Plane {
            origin: origin.to_real(),
            normal: normal.to_real(),
            ref_dir: u.to_real(),
        })
    }
}
