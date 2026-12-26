//! Retained finite parameter curves and sampled surface composition.

use super::edge_proof::{EdgeUseBounds, UseBounds};
use super::*;
use catallax_numbers::Real;
use catallax_shapes::BSplineCurve;
use std::collections::BTreeMap;

mod domain;
mod joins;
pub(super) use joins::samples as join_samples;

/// A native parameter curve bound to one stable finite coedge use.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct NumericalNativeTrim {
    /// Stable face key.
    pub face: String,
    /// Loop index, with zero naming the outer boundary.
    pub boundary: usize,
    /// Coedge index within that loop.
    pub use_index: usize,
    /// Stable edge key at that address.
    pub edge: String,
    /// X/y are surface parameters at the 3D edge's native parameter. Z is unused.
    /// The full carrier may extend beyond the edge's finite interval.
    pub curve: BSplineCurve,
    /// What this curve was made from.
    #[transfer(skip)]
    pub tag: CopyTag,
}

/// These uses encode a full turn or a seam sheet in their elementary ends.
pub(super) fn elementary_reason(
    face: &NumericalFace,
    edge: &NumericalEdge,
) -> Option<&'static str> {
    if matches!(edge.curve, Curve::Ellipse(_)) && edge.vertices[0] == edge.vertices[1] {
        return Some("a complete ellipse rim requires its elementary trim");
    }
    if matches!(face.surface, Surface::EllipticCylinder(_)) && matches!(edge.curve, Curve::Line(_))
    {
        return Some("an elliptic wall seam requires its elementary trim");
    }
    None
}

/// Check and index a native trim after resolving its face, slot and edge.
pub fn index_native_trim<'a>(
    curves: &mut BTreeMap<(usize, usize, usize), &'a BSplineCurve>,
    face_index: usize,
    face: &NumericalFace,
    edge: &NumericalEdge,
    binding: &'a NumericalNativeTrim,
) -> Result<(), Refusal> {
    if let Some(reason) = elementary_reason(face, edge) {
        return Err(bad("trim", reason));
    }
    let [lo, hi] = binding.curve.domain();
    if edge.parameters.iter().any(|t| t < lo || t > hi) {
        return Err(bad(
            "trim",
            "native trim does not cover the complete finite edge interval",
        ));
    }
    let address = (face_index, binding.boundary, binding.use_index);
    let std::collections::btree_map::Entry::Vacant(slot) = curves.entry(address) else {
        return Err(bad("trim", "duplicate native trim binding"));
    };
    slot.insert(&binding.curve);
    Ok(())
}

/// Recheck the geometry of one resolved native trim against the admission limit.
pub fn check_native_trim_geometry(
    face: &NumericalFace,
    trim: &NumericalTrim,
    edge: &NumericalEdge,
    curve: &BSplineCurve,
    limit: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let scope = format!("face {:?}, edge {:?}", face.key, edge.key);
    let endpoint_check = NumericalCheck::Samples {
        name: "trim.native-endpoint-position".into(),
        scope: scope.clone(),
        samples: endpoints(face, trim, edge, curve, dec)?,
    };
    tolerance::check_by_class(&[endpoint_check], limit, limit)?;
    let mut accounts = edge_gap::Accounts::of_one_use(gap::Limits::default());
    let (_, sample) = edge_gap::stored_sample(
        face,
        trim,
        edge,
        Some(curve),
        &CopyTag::Independent,
        limit,
        accounts.draw(0)?,
        dec,
    )?;
    let gap_check = NumericalCheck::Samples {
        name: "trim.edge-surface-distance".into(),
        scope,
        samples: vec![sample],
    };
    tolerance::check_by_class(&[gap_check], limit, limit)
}

/// Continuous edge bounds tied to the body that supplied the face copies.
pub struct BooleanEdgeBounds<'a> {
    source: &'a NumericalBody,
    pub(super) mode: edge_proof::ProofMode,
    uses: EdgeUseBounds,
    bounds: BTreeMap<&'a str, Rational>,
}

impl<'a> BooleanEdgeBounds<'a> {
    /// The same bounds, with the result's new edges proved cell by cell from
    /// a predicted depth. For a Boolean whose new edges lie on certified
    /// sections.
    pub fn sectioned(mut self) -> Self {
        self.mode = edge_proof::ProofMode::Sectioned;
        self
    }

    /// The proved bounds by stable edge key.
    pub fn as_map(&self) -> &BTreeMap<&'a str, Rational> {
        &self.bounds
    }
}

/// A parameter range in increasing order.
fn ordered(range: &[Rational; 2]) -> [&Rational; 2] {
    if range[0] <= range[1] {
        [&range[0], &range[1]]
    } else {
        [&range[1], &range[0]]
    }
}

#[derive(Default)]
pub(super) struct EdgeCertificates {
    /// Edges to prove: new, changed, or certified with no bound to keep.
    pub check: BTreeSet<usize>,
    /// Unchanged edges and the proved bound each keeps.
    pub keep: EdgeUseBounds,
    /// Unchanged source edges that can stay exact under the result's floor.
    pub keep_exact: BTreeSet<usize>,
}

pub(super) struct Index<'a> {
    curves: BTreeMap<(usize, usize, usize), &'a BSplineCurve>,
    tags: BTreeMap<(usize, usize, usize), &'a CopyTag>,
    faces: BTreeSet<usize>,
    sampled_carriers: &'a BTreeSet<String>,
    numerical_edges: BTreeSet<usize>,
}

impl<'a> Index<'a> {
    pub fn new(
        definition: &NumericalDefinition,
        bindings: &'a [NumericalNativeTrim],
        sampled_carriers: &'a BTreeSet<String>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut index = Self {
            curves: BTreeMap::new(),
            tags: BTreeMap::new(),
            faces: BTreeSet::new(),
            sampled_carriers,
            numerical_edges: BTreeSet::new(),
        };
        for face in &definition.faces {
            if sampled_carriers.contains(&face.key) {
                for trim in face.loops.iter().flatten() {
                    dec.charge_work(1)?;
                    index.numerical_edges.insert(trim.edge);
                }
            }
        }
        if bindings.is_empty() {
            return Ok(index);
        }
        let mut faces = BTreeMap::new();
        for (i, face) in definition.faces.iter().enumerate() {
            dec.charge_work(1)?;
            faces.insert(face.key.as_str(), i);
        }
        for binding in bindings {
            dec.charge_work(1)?;
            let face = *faces
                .get(binding.face.as_str())
                .ok_or_else(|| bad("trim", "native trim names an unknown face"))?;
            let trim = definition.faces[face]
                .loops
                .get(binding.boundary)
                .and_then(|row| row.get(binding.use_index))
                .ok_or_else(|| bad("trim", "native trim has a stale loop/use address"))?;
            let edge = definition
                .edges
                .get(trim.edge)
                .ok_or_else(|| bad("trim", "native trim names an unknown edge"))?;
            if edge.key != binding.edge {
                return Err(bad("trim", "native trim address names a different edge"));
            }
            index_native_trim(
                &mut index.curves,
                face,
                &definition.faces[face],
                edge,
                binding,
            )?;
            index
                .tags
                .insert((face, binding.boundary, binding.use_index), &binding.tag);
            index.faces.insert(face);
        }
        Ok(index)
    }
    pub fn get(&self, face: usize, boundary: usize, use_index: usize) -> Option<&'a BSplineCurve> {
        self.curves.get(&(face, boundary, use_index)).copied()
    }

    pub fn curves_for_face(&self, face: usize) -> impl Iterator<Item = &'a BSplineCurve> + '_ {
        self.curves
            .range((face, 0, 0)..=(face, usize::MAX, usize::MAX))
            .map(|(_, curve)| *curve)
    }
    /// The tag of the native curve bound to this use, if one is.
    pub fn tag(&self, face: usize, boundary: usize, use_index: usize) -> Option<&'a CopyTag> {
        self.tags.get(&(face, boundary, use_index)).copied()
    }
    pub fn has_face(&self, face: usize) -> bool {
        self.faces.contains(&face)
    }
    pub fn numerical_pair(&self, edge: usize) -> bool {
        self.numerical_edges.contains(&edge)
    }
}

fn parameters(
    edge: &NumericalEdge,
    curve: &BSplineCurve,
    sense: Sense,
    dec: &mut Decider,
) -> Result<Vec<Rational>, Refusal> {
    let mut interval = edge.parameters.clone();
    interval.sort();
    let mut breaks = BTreeSet::from(interval.clone());
    let xyz_knots = match &edge.curve {
        Curve::BSpline(c) => c.knots(),
        _ => &[],
    };
    for t in curve.knots().iter().chain(xyz_knots) {
        dec.charge_work(1)?;
        if t > &interval[0] && t < &interval[1] {
            breaks.insert(t.clone());
        }
    }
    let breaks: Vec<_> = breaks.into_iter().collect();
    let mut points = Vec::new();
    for span in breaks.windows(2) {
        for i in 0..SUBDIVISIONS {
            dec.charge_work(1)?;
            let share = Rational::from_ratio(i, SUBDIVISIONS).unwrap();
            points.push(&span[0] + &(&share * &(&span[1] - &span[0])));
        }
    }
    points.push(interval[1].clone());
    let first = if sense == Sense::Same {
        &edge.parameters[0]
    } else {
        &edge.parameters[1]
    };
    if first == &interval[1] {
        points.reverse();
    }
    Ok(points)
}

fn uv(curve: &BSplineCurve, t: &Rational, dec: &mut Decider) -> Result<[Real; 2], Refusal> {
    let point = curve.point_at(&Real::from(t.clone()), dec)?;
    Ok([point.x, point.y])
}

/// One place on a u/v curve for the polygon that stands for it.
fn corner(curve: &BSplineCurve, t: &Rational, dec: &Decider) -> Result<[Rational; 2], Refusal> {
    let [u, v, _] = curve.sample(t, BITS, dec)?;
    Ok([u.mid(), v.mid()])
}

/// Whether a u/v curve runs straight from its first control to another at its
/// last. Then its own two ends say all that a polygon can.
fn straight(curve: &BSplineCurve, dec: &mut Decider) -> Result<bool, Refusal> {
    dec.charge_work(curve.control_count() as u64)?;
    let mut controls = Vec::with_capacity(curve.control_count());
    for control in curve.controls() {
        let (Some(u), Some(v)) = (control.x.rational_ref(), control.y.rational_ref()) else {
            return Ok(false);
        };
        controls.push([u, v]);
    }
    let step = |a: [&Rational; 2], b: [&Rational; 2]| [b[0] - a[0], b[1] - a[1]];
    let whole = step(controls[0], controls[controls.len() - 1]);
    if whole.iter().all(Rational::is_zero) {
        return Ok(false);
    }
    Ok(controls.windows(2).all(|pair| {
        let part = step(pair[0], pair[1]);
        (&part[0] * &whole[1] - &part[1] * &whole[0]).is_zero()
            && (&part[0] * &whole[0] + &part[1] * &whole[1]).sign() != Sign::Negative
    }))
}

pub(super) fn point(
    surface: &Surface,
    uv: &[Real; 2],
    dec: &mut Decider,
) -> Result<[Ball; 3], Refusal> {
    if let Surface::BSpline(SplineSupport::RationalPatch(patch)) = surface {
        let p = patch.point_at(uv, dec)?;
        [&p.x, &p.y, &p.z]
            .map(|q| dec.enclose_budgeted_at(q, BITS))
            .into_iter()
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| unreachable!())
    } else {
        let mut read = |value: &Real| match value.rational_ref() {
            Some(value) => Ok(Ball::from_rational(value, BITS)),
            None => dec.enclose_budgeted_at(value, BITS),
        };
        let (u, v) = (read(&uv[0])?, read(&uv[1])?);
        surface.evaluate(&u, &v, dec)
    }
}

/// Where a native u/v curve's two ends land on the surface against where the
/// trim's declared end values land, in traversal order.
pub(super) fn endpoints(
    face: &NumericalFace,
    trim: &NumericalTrim,
    edge: &NumericalEdge,
    curve: &BSplineCurve,
    dec: &mut Decider,
) -> Result<Vec<NumericalSample>, Refusal> {
    let ends = edge_gap::traversal(trim, edge);
    let mut samples = Vec::with_capacity(2);
    for (slot, t) in ends.into_iter().enumerate() {
        dec.charge_work(1)?;
        let at = uv(curve, t, dec)?;
        let found = point(&face.surface, &at, dec)?;
        let declared = trim.uv[slot].clone().map(Real::from);
        let expected = point(&face.surface, &declared, dec)?;
        samples.push(NumericalSample {
            parameters: vec![t.clone()],
            distance_upper_mm: distance(&found, &expected),
        });
    }
    Ok(samples)
}

pub(super) fn check_loops(
    face_index: usize,
    face: &NumericalFace,
    definition: &NumericalDefinition,
    index: &Index<'_>,
    tolerance: &Rational,
    ends: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let edges = &definition.edges;
    if index.has_face(face_index) && matches!(face.surface, Surface::Sphere(_) | Surface::Torus(_))
    {
        domain::check(face_index, face, edges, index, dec)?;
        analytic::check_periodic_domain(face, edges, dec)?;
    }
    if index.has_face(face_index)
        && (matches!(face.surface, Surface::Cone(_))
            || (matches!(face.surface, Surface::Cylinder(_))
                && index
                    .tags
                    .range((face_index, 0, 0)..=(face_index, usize::MAX, usize::MAX))
                    .any(|(_, tag)| **tag == CopyTag::FittedCylinder))
            || matches!(&face.surface, Surface::BSpline(source)
                if !matches!(source, SplineSupport::RationalPatch(_) | SplineSupport::RationalAtlas(_))))
    {
        domain::check(face_index, face, edges, index, dec)?;
    }
    if index.sampled_carriers.contains(&face.key) {
        return check_numerical_loops(face_index, face, edges, index, dec);
    }
    if let Surface::EllipticCylinder(cylinder) = &face.surface {
        analytic::check_elliptic_wall(face, cylinder, edges, &definition.vertices, dec)?;
    }
    if !index.has_face(face_index) {
        return analytic::check_loops(face, edges, tolerance, ends, dec);
    }
    let analytic_family = matches!(
        face.surface,
        Surface::Cylinder(_) | Surface::EllipticCylinder(_)
    ) || (matches!(face.surface, Surface::Plane(_))
        && face.loops.iter().flatten().any(|trim| {
            edges
                .get(trim.edge)
                .is_some_and(|edge| analytic::is_conic(&edge.curve))
        }));
    if analytic_family {
        analytic::check_loops(face, edges, tolerance, ends, dec)?;
    }
    let mut sampled = face.clone();
    sampled.loops.clear();
    for (row, boundary) in face.loops.iter().enumerate() {
        let mut polygon = Vec::new();
        for (use_index, trim) in boundary.iter().enumerate() {
            let edge = edges
                .get(trim.edge)
                .ok_or_else(|| bad("trim", "trim names an unknown edge"))?;
            if let Some(curve) = index.get(face_index, row, use_index) {
                if straight(curve, dec)? {
                    polygon.push(trim.clone());
                    continue;
                }
                let ts = parameters(edge, curve, trim.sense, dec)?;
                let mut previous = trim.uv[0].clone();
                for t in &ts[1..] {
                    let at = if t == ts.last().unwrap() {
                        trim.uv[1].clone()
                    } else {
                        corner(curve, t, dec)?
                    };
                    polygon.push(NumericalTrim {
                        tag: crate::numerical::CopyTag::Independent,
                        edge: trim.edge,
                        sense: trim.sense,
                        uv: [previous, at.clone()],
                    });
                    previous = at;
                }
            } else if (analytic::is_conic(&edge.curve) || matches!(edge.curve, Curve::BSpline(_)))
                && matches!(face.surface, Surface::Plane(_))
            {
                let [a, b] = if trim.sense == Sense::Same {
                    edge.parameters.each_ref()
                } else {
                    [&edge.parameters[1], &edge.parameters[0]]
                };
                let mut previous = trim.uv[0].clone();
                for i in 1..=SUBDIVISIONS {
                    dec.charge_work(1)?;
                    let at = if i == SUBDIVISIONS {
                        trim.uv[1].clone()
                    } else {
                        let share = Rational::from_ratio(i, SUBDIVISIONS).unwrap();
                        let t = a + &(&share * &(b - a));
                        let p = crate::numerical::curve_at(&edge.curve, &t, dec)?
                            .ok_or_else(|| bad("unsupported", "edge has no parameter evaluator"))?;
                        curved::parameters(&face.surface, &p, dec)?
                    };
                    polygon.push(NumericalTrim {
                        tag: crate::numerical::CopyTag::Independent,
                        edge: trim.edge,
                        sense: trim.sense,
                        uv: [previous, at.clone()],
                    });
                    previous = at;
                }
            } else {
                polygon.push(trim.clone());
            }
        }
        sampled.loops.push(polygon);
    }
    super::check_loops(
        &sampled,
        analytic_family.then(|| analytic::ClearedCircles::for_native_polygon(face, edges)),
        dec,
    )
}

// Face-local UV topology uses nine locations per coedge for a declared
// numerical carrier. Its edge uses are measured like every other use, under
// labelled check names.
fn check_numerical_loops(
    face_index: usize,
    face: &NumericalFace,
    edges: &[NumericalEdge],
    index: &Index<'_>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut loops = Vec::with_capacity(face.loops.len());
    for (row, boundary) in face.loops.iter().enumerate() {
        let mut polygon = Vec::with_capacity(boundary.len() * SUBDIVISIONS as usize);
        for (use_index, trim) in boundary.iter().enumerate() {
            let edge = edges
                .get(trim.edge)
                .ok_or_else(|| bad("trim", "trim names an unknown edge"))?;
            let curve = index.get(face_index, row, use_index).ok_or_else(|| {
                bad(
                    "trim",
                    "a numerical atlas face needs a native UV curve on every edge",
                )
            })?;
            if straight(curve, dec)? {
                polygon.push(trim.clone());
                continue;
            }
            let [a, b] = if trim.sense == Sense::Same {
                edge.parameters.each_ref()
            } else {
                [&edge.parameters[1], &edge.parameters[0]]
            };
            let step = (b - a) / Rational::from_i64(SUBDIVISIONS);
            let mut previous = trim.uv[0].clone();
            for i in 1..=SUBDIVISIONS {
                dec.charge_work(1)?;
                let at = if i == SUBDIVISIONS {
                    trim.uv[1].clone()
                } else {
                    let t = a + &(&step * &Rational::from_i64(i));
                    corner(curve, &t, dec)?
                };
                polygon.push(NumericalTrim {
                    tag: crate::numerical::CopyTag::Independent,
                    edge: trim.edge,
                    sense: trim.sense,
                    uv: [previous, at.clone()],
                });
                previous = at;
            }
        }
        loops.push(polygon);
    }
    super::check_boundaries(face, &loops, None, dec)
}

/// Builds with retained native UV curves at the 3D edges' finite parameters.
/// Every binding is checked; continuations retain and recheck these definitions.
/// Empty bindings preserve the ordinary numerical build path.
/// Cone parameter-curve hulls must retain a finite angular domain and stay
/// strictly above the apex.
pub fn build_with_native_trims(
    definition: NumericalDefinition,
    native_trims: Vec<NumericalNativeTrim>,
    options: NumericalOptions,
    dec: &mut Decider,
) -> Result<NumericalBody, Refusal> {
    guarded(|| {
        build_inner(
            definition,
            native_trims,
            BTreeSet::new(),
            options,
            Vec::new(),
            dec,
        )
    })
}

/// Admits explicitly numerical atlas carriers with sampled face-local checks.
/// Their UV walks use nine locations per coedge; chart coverage uses a 9 by 9
/// grid. Their edge uses are measured like every other use, under labelled
/// check names and the unchanged tolerance.
/// Undeclared face-local checks retain their original admission path.
pub fn build_with_sampled_carriers(
    definition: NumericalDefinition,
    native_trims: Vec<NumericalNativeTrim>,
    sampled_carriers: BTreeSet<String>,
    options: NumericalOptions,
    dec: &mut Decider,
) -> Result<NumericalBody, Refusal> {
    guarded(|| {
        build_inner(
            definition,
            native_trims,
            sampled_carriers,
            options,
            Vec::new(),
            dec,
        )
    })
}

/// Proves the face-copy gaps for an embedded Boolean operand.
pub fn boolean_operand_bounds<'a>(
    definition: &'a NumericalDefinition,
    native_trims: &[NumericalNativeTrim],
    limit: &Rational,
    dec: &mut Decider,
) -> Result<BTreeMap<&'a str, Rational>, Refusal> {
    dec.charge_work(definition.edges.len() as u64)?;
    let selected = (0..definition.edges.len()).collect();
    let uses = edge_proof::certified_bounds(
        definition,
        native_trims,
        &selected,
        limit,
        edge_proof::ProofMode::Boolean,
        dec,
    )?;
    Ok(by_edge_key(definition, &uses))
}

fn by_edge_key<'a>(
    definition: &'a NumericalDefinition,
    uses: &EdgeUseBounds,
) -> BTreeMap<&'a str, Rational> {
    uses.iter()
        .map(|(&index, uses)| {
            (
                definition.edges[index].key.as_str(),
                uses.values()
                    .max()
                    .expect("a proved edge has a use")
                    .clone(),
            )
        })
        .collect()
}

impl NumericalBody {
    /// Original native parameter curves, including curves retained through edits.
    pub fn source_native_trims(&self) -> &[NumericalNativeTrim] {
        &self.source_native_trims
    }
    /// Original carriers declared numerical, retained through continuations.
    pub fn source_sampled_carriers(&self) -> &BTreeSet<String> {
        &self.source_sampled_carriers
    }
    /// Current declared numerical carriers using sampled face-local checks.
    pub fn sampled_carriers(&self) -> &BTreeSet<String> {
        &self.sampled_carriers
    }
    /// Current native parameter curves, bound to stable finite coedge uses.
    pub fn native_trims(&self) -> &[NumericalNativeTrim] {
        &self.native_trims
    }
    /// Rechecks an edited definition and explicitly replaced native trim bindings.
    ///
    /// A derived copy tag of the edit is kept only where this body shows both
    /// copies unchanged; every other one is reset and its use measured.
    /// The fitted fillet builder on the exact-source path resets the uses
    /// it takes over and calls [`NumericalBody::rebuild_with_sampled_carriers`].
    /// Fillets and chamfers of numerical sources use
    /// [`NumericalBody::rebuild_with_certified_edges`].
    pub fn rebuild_with_native_trims(
        &self,
        definition: NumericalDefinition,
        native_trims: Vec<NumericalNativeTrim>,
        options: NumericalOptions,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        self.rebuild_native(definition, native_trims, options, None, dec)
    }

    /// Rebuilds under this body's cap and certifies new or changed edge gaps
    /// before storing the new tolerances. The edit keeps its fitted curves.
    ///
    /// `proved` contains continuous bounds for this
    /// body's edges. An edge the edit leaves as it is, range and face copies
    /// alike, carries its proved bound into the result. An unchanged exact
    /// edge stays exact when its proved gap is within rule T1's floor.
    /// Admission requires a whole-range proof for every face use.
    pub fn rebuild_with_certified_edges(
        &self,
        definition: NumericalDefinition,
        native_trims: Vec<NumericalNativeTrim>,
        proved: &BooleanEdgeBounds<'_>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if !std::ptr::eq(self, proved.source) {
            return Err(Refusal::new(
                "numerical.edge-proof",
                "the bounds belong to a different source body",
            ));
        }
        self.rebuild_native(
            definition,
            native_trims,
            self.options.clone(),
            Some(proved),
            dec,
        )
    }

    /// Bounds the face copies of edges for a numerical Boolean's classification.
    pub fn boolean_edge_bounds(&self, dec: &mut Decider) -> Result<BooleanEdgeBounds<'_>, Refusal> {
        self.certify_edge_bounds(edge_proof::ProofMode::Boolean, dec)
    }

    /// Bounds the face copies of edges for a fillet or chamfer.
    pub fn edge_edit_bounds(&self, dec: &mut Decider) -> Result<BooleanEdgeBounds<'_>, Refusal> {
        self.certify_edge_bounds(edge_proof::ProofMode::EdgeEdit, dec)
    }

    fn certify_edge_bounds(
        &self,
        mode: edge_proof::ProofMode,
        dec: &mut Decider,
    ) -> Result<BooleanEdgeBounds<'_>, Refusal> {
        let mut uses = self.proved_uses();
        let mut check = BTreeSet::new();
        for index in 0..self.definition.edges.len() {
            dec.charge_work(1)?;
            if !uses.contains_key(&index) {
                check.insert(index);
            }
        }
        uses.extend(edge_proof::certified_bounds(
            &self.definition,
            &self.native_trims,
            &check,
            &self.options.tolerance_mm,
            mode,
            dec,
        )?);
        Ok(BooleanEdgeBounds {
            source: self,
            mode,
            bounds: by_edge_key(&self.definition, &uses),
            uses,
        })
    }

    fn proved_uses(&self) -> EdgeUseBounds {
        tolerance::proved_uses(&self.definition, &self.evidence)
    }

    pub(super) fn edge_certificates(
        &self,
        definition: &NumericalDefinition,
        native_trims: &[NumericalNativeTrim],
        certify: Option<&BooleanEdgeBounds<'_>>,
        options: &NumericalOptions,
        dec: &mut Decider,
    ) -> Result<EdgeCertificates, Refusal> {
        let certify_changes = certify.is_some();
        let mut result = EdgeCertificates::default();
        let stored;
        let previous = match certify {
            Some(proof) => &proof.uses,
            None => {
                stored = self.proved_uses();
                if stored.is_empty() {
                    return Ok(result);
                }
                &stored
            }
        };
        let keys: BTreeSet<_> = if certify_changes {
            BTreeSet::new()
        } else {
            certified_edge_keys(&self.evidence).collect()
        };
        let uses = |definition: &NumericalDefinition, dec: &mut Decider| -> Result<_, Refusal> {
            let mut by_edge = vec![Vec::new(); definition.edges.len()];
            for (face, f) in definition.faces.iter().enumerate() {
                for (boundary, row) in f.loops.iter().enumerate() {
                    for (slot, trim) in row.iter().enumerate() {
                        dec.charge_work(1)?;
                        by_edge[trim.edge].push((face, boundary, slot));
                    }
                }
            }
            Ok(by_edge)
        };
        let old_uses = uses(&self.definition, dec)?;
        let new_uses = uses(definition, dec)?;
        let [old_native, new_native] = [&self.native_trims[..], native_trims].map(|bindings| {
            bindings
                .iter()
                .map(|b| ((b.face.as_str(), b.boundary, b.use_index), b))
                .collect::<BTreeMap<_, _>>()
        });
        let handles = self.model.edge_handles();
        let before: BTreeMap<_, _> = self
            .definition
            .edges
            .iter()
            .enumerate()
            .map(|(index, edge)| (edge.key.as_str(), (index, edge)))
            .collect();
        // A new edge that is a piece of a proved edge, on the same curve and
        // the same native face copies, keeps that edge's use bounds. Each one
        // bounds the gap over the whole proved range, and the piece's range
        // lies inside it.
        let piece_of = |index: usize, edge: &NumericalEdge| -> Option<UseBounds> {
            let [lo, hi] = ordered(&edge.parameters);
            self.definition
                .edges
                .iter()
                .enumerate()
                .find_map(|(old_index, old)| {
                    let [a, b] = ordered(&old.parameters);
                    let uses = previous.get(&old_index)?;
                    if lo < a
                        || hi > b
                        || std::mem::discriminant(&old.curve) != std::mem::discriminant(&edge.curve)
                        || self.model.edge(handles[old_index]).tolerance.is_none()
                        || old_uses[old_index].len() != new_uses[index].len()
                        || !uses.values().all(|bound| bound <= &options.tolerance_mm)
                        || !old.curve.same_definition(&edge.curve)
                    {
                        return None;
                    }
                    new_uses[index]
                        .iter()
                        .map(|&address @ (face, boundary, slot)| {
                            let f = &definition.faces[face];
                            let uv = new_native.get(&(f.key.as_str(), boundary, slot))?;
                            old_uses[old_index]
                                .iter()
                                .find_map(|&old_address @ (of, ob, os)| {
                                    let before = &self.definition.faces[of];
                                    let old_uv = old_native.get(&(before.key.as_str(), ob, os))?;
                                    (before.surface.same_definition(&f.surface)
                                        && old_uv.curve.same_definition(&uv.curve))
                                    .then(|| {
                                        uses.get(&old_address).map(|bound| (address, bound.clone()))
                                    })
                                    .flatten()
                                })
                        })
                        .collect::<Option<UseBounds>>()
                })
        };
        for (index, edge) in definition.edges.iter().enumerate() {
            let certified = keys.contains(edge.key.as_str());
            let Some(&(old_index, old)) = before.get(edge.key.as_str()) else {
                if certify_changes {
                    match piece_of(index, edge) {
                        Some(reused) => {
                            result.keep.insert(index, reused);
                        }
                        None => {
                            result.check.insert(index);
                        }
                    }
                }
                continue;
            };
            let prior = previous.get(&old_index);
            if !certified && !certify_changes && prior.is_none() {
                continue;
            }
            let old_uses = &old_uses[old_index];
            let new_uses = &new_uses[index];
            let reusable = prior.filter(|uses| {
                old.curve.same_definition(&edge.curve)
                    && old.parameters == edge.parameters
                    && old_uses.len() == new_uses.len()
                    && uses.values().all(|bound| bound <= &options.tolerance_mm)
            });
            let reused = reusable.and_then(|uses| {
                new_uses
                    .iter()
                    .map(|&address @ (face, boundary, slot)| {
                        let f = &definition.faces[face];
                        let trim = &f.loops[boundary][slot];
                        let uv = new_native.get(&(f.key.as_str(), boundary, slot)).copied();
                        old_uses.iter().find_map(|&old_address @ (of, ob, os)| {
                            let before = &self.definition.faces[of];
                            let previous = &before.loops[ob][os];
                            let old_uv = old_native.get(&(before.key.as_str(), ob, os)).copied();
                            let mut ends = previous.uv.clone();
                            if trim.sense != previous.sense {
                                ends.reverse();
                            }
                            if before.surface.same_definition(&f.surface)
                                && same_face_copy(old_uv, uv)
                                && (uv.is_some() || ends == trim.uv)
                            {
                                uses.get(&old_address).map(|bound| (address, bound.clone()))
                            } else {
                                None
                            }
                        })
                    })
                    .collect::<Option<UseBounds>>()
            });
            if let Some(reused) = reused {
                result.keep.insert(index, reused);
                if self.model.edge(handles[old_index]).tolerance.is_none() {
                    result.keep_exact.insert(index);
                }
            } else if certify_changes || certified {
                result.check.insert(index);
            }
        }
        Ok(result)
    }

    fn rebuild_native(
        &self,
        mut definition: NumericalDefinition,
        mut native_trims: Vec<NumericalNativeTrim>,
        options: NumericalOptions,
        certify: Option<&BooleanEdgeBounds<'_>>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        self.keep_unchanged_copy_tags(&mut definition, &mut native_trims);
        let sampled_carriers = self
            .sampled_carriers
            .iter()
            .filter(|key| {
                definition.faces.iter().any(|face| {
                    &face.key == *key
                        && matches!(
                            face.surface,
                            Surface::BSpline(SplineSupport::RationalAtlas(_))
                        )
                })
            })
            .cloned()
            .collect();
        if certify.is_none() {
            return self.rebuild_with_sampled_carriers(
                definition,
                native_trims,
                sampled_carriers,
                options,
                dec,
            );
        }
        guarded(|| {
            let mut next = super::build_inner_kind_on(
                self.kind(),
                definition,
                native_trims,
                sampled_carriers,
                options,
                self.evidence.repairs().to_vec(),
                None,
                None,
                Some((self, certify)),
                dec,
            )?;
            next.inherit(self, dec)?;
            Ok(next)
        })
    }

    /// Rechecks an edit with an explicit current numerical-carrier declaration.
    /// Source declarations and earlier check records remain historical.
    ///
    /// Copy tags are taken as stated, as [`build`](super::build) takes them:
    /// this is the producer path, for code that builds the copies it tags.
    /// Such code resets every use it takes over from this body
    /// ([`NumericalDefinition::reset_copy_tags`]) and tags only what it made,
    /// and the audit of section 4.4 checks each producer's rule. An edit that
    /// does not make both copies goes through
    /// [`NumericalBody::rebuild_with_native_trims`], which keeps only tags it
    /// can show still hold.
    pub fn rebuild_with_sampled_carriers(
        &self,
        definition: NumericalDefinition,
        native_trims: Vec<NumericalNativeTrim>,
        sampled_carriers: BTreeSet<String>,
        options: NumericalOptions,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        guarded(|| {
            let mut next = super::build_inner_kind_on(
                self.kind(),
                definition,
                native_trims,
                sampled_carriers,
                options,
                self.evidence.repairs().to_vec(),
                None,
                None,
                Some((self, None)),
                dec,
            )?;
            next.inherit(self, dec)?;
            next.lower_growth(self, dec)
        })
    }
}

#[cfg(test)]
mod straight_tests {
    use super::*;

    #[test]
    fn only_a_curve_that_runs_on_from_end_to_end_stands_for_itself() {
        let dec = &mut Decider::default();
        for (controls, expected) in [
            ([[0, 0], [1, 1], [3, 3]], true),
            ([[0, 0], [1, 2], [3, 3]], false),
            ([[0, 0], [4, 4], [3, 3]], false),
            // Out and back: it has no chord to stand for it.
            ([[0, 0], [2, 2], [0, 0]], false),
        ] {
            let curve = BSplineCurve::new(
                2,
                [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
                controls
                    .map(|[u, v]| {
                        let at = |value| Real::from(Rational::from_i64(value));
                        catallax_shapes::Point3::new(at(u), at(v), Real::zero())
                    })
                    .to_vec(),
                vec![Real::one(); 3],
                dec,
            )
            .unwrap();
            assert_eq!(straight(&curve, dec).unwrap(), expected, "{controls:?}");
        }
    }
}
