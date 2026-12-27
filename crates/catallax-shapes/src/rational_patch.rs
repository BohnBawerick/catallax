//! Finite rational charts with a checked global embedding projection.

use std::sync::{Arc, OnceLock};

use catallax_numbers::{
    Ball, Decider, MPoly, Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign, ZeroProof,
};

use catallax_numbers::transfer::{Codec, Reader, Registry, Writer};

use crate::{BSplineCurve, BSplineSurface, Isometry, Point3, Pose, SplineBoundary, Vector3, math};

mod grid;
mod hull;
pub use grid::{RationalGridEmbedding, RationalPatchGrid};
mod pair;
pub(crate) use ball_bounds::BallBounds;
pub(crate) use pair::curve_hulls_disjoint;
pub use pair::{
    AtlasPairMeeting, OffsetPatch, PairArc, PairCertificate, PairPoint, PairTracePiece,
    PatchPairBranch, PatchPairCurve, PatchPairIntersection, PatchPairSearch,
};
pub(crate) use pair::{PolynomialBounds, ProjectedJacobian};
mod differential;
mod directions;
pub(crate) use directions::{Directions, Side, cell as cell_directions};
mod query;
pub use query::SpanEquation;
pub(crate) use query::{SplineParameterHits, spline_parameters, spline_points};
mod range;
mod ruled;
mod section;
mod trace_series;
pub(crate) use section::{
    Cover, axis_section, boundary_rows, interior_product_rows, search_cover, vanishing_side_row,
};
pub use section::{
    PatchSectionBranch, RationalPatchSection, RowCrossing, SectionBranchApproximation,
    SectionCandidate, SectionHits, SectionModel, SectionSearch, SectionSurface, SectionTracePiece,
};
mod ball_bounds;
mod boundary;
mod join;

pub(crate) const MAX_PROOF_CELLS: usize = 16_384;
/// Precision of the enclosures that screen a seam identity's coefficients.
const SEAM_SCREEN_BITS: u32 = 64;
const MAX_PROOF_DEPTH: u32 = 24;

type Domain = [[Rational; 2]; 2];
type BezierSpanView<'a> = (&'a Domain, &'a [[Real; 4]]);

#[derive(Debug, catallax_numbers::Transfer)]
struct Span {
    indices: [usize; 2],
    domain: Domain,
    coordinates: [RealPoly; 4],
    first: [[RealPoly; 4]; 2],
    normal: OnceLock<[RealPoly; 3]>,
}

impl Span {
    fn new(indices: [usize; 2], domain: Domain, coordinates: [RealPoly; 4]) -> Self {
        let first = std::array::from_fn(|axis| coordinates.each_ref().map(|p| p.partial(axis)));
        Self {
            indices,
            domain,
            coordinates,
            first,
            normal: OnceLock::new(),
        }
    }

    /// The image under an isometry, over the same parameters.
    fn mapped(&self, map: &Isometry) -> Self {
        let matrix = map.matrix();
        let translation = [&map.translation.x, &map.translation.y, &map.translation.z];
        let coordinates = std::array::from_fn(|axis| {
            if axis == 3 {
                return self.coordinates[3].clone();
            }
            let mut value = self.coordinates[3].scale(translation[axis]);
            for (coefficient, coordinate) in matrix[axis].iter().zip(&self.coordinates[..3]) {
                value = value + coordinate.scale(coefficient);
            }
            value
        });
        Self::new(self.indices, self.domain.clone(), coordinates)
    }

    fn point(&self, at: &[Real; 2]) -> Point3 {
        let weight = self.coordinates[3].eval_real(at);
        Point3::new(
            &self.coordinates[0].eval_real(at) / &weight,
            &self.coordinates[1].eval_real(at) / &weight,
            &self.coordinates[2].eval_real(at) / &weight,
        )
    }

    fn derivatives(&self, at: &[Real; 2]) -> [Vector3; 2] {
        let weight = self.coordinates[3].eval_real(at);
        let point = self.point(at);
        let xyz = [&point.x, &point.y, &point.z];
        std::array::from_fn(|axis| {
            let dw = self.first[axis][3].eval_real(at);
            let value: [Real; 3] = std::array::from_fn(|i| {
                &(&self.first[axis][i].eval_real(at) - &(xyz[i] * &dw)) / &weight
            });
            let [x, y, z] = value;
            Vector3::new(x, y, z)
        })
    }

    fn normal_polynomials(&self) -> &[RealPoly; 3] {
        // An uncharged memo on a shared patch: its fill is not counted.
        self.normal.get_or_init(|| {
            catallax_numbers::uncounted_memo(|| {
                let tangents: [[RealPoly; 3]; 2] = std::array::from_fn(|axis| {
                    std::array::from_fn(|i| {
                        &self.first[axis][i] * &self.coordinates[3]
                            - &self.coordinates[i] * &self.first[axis][3]
                    })
                });
                let [u, v] = &tangents;
                [
                    &u[1] * &v[2] - &u[2] * &v[1],
                    &u[2] * &v[0] - &u[0] * &v[2],
                    &u[0] * &v[1] - &u[1] * &v[0],
                ]
            })
        })
    }
}

/// Derivative enclosures of an atlas cell from its whole source span, in
/// place of the cell's interval jets.
#[derive(Clone, Copy)]
enum DerivativeBounds<'a> {
    /// Exact rational numerators.
    Exact(&'a PolynomialBounds),
    /// Algebraic numerators enclosed once, in balls.
    Balls(&'a BallBounds),
}

impl DerivativeBounds<'_> {
    fn derivatives(
        self,
        cell: &Domain,
        bits: u32,
        dec: &mut Decider,
    ) -> Result<[[Ball; 3]; 2], Refusal> {
        match self {
            Self::Exact(bounds) => bounds.derivatives(cell, bits, dec),
            Self::Balls(bounds) => bounds.derivatives(cell, bits, dec),
        }
    }
}

/// A part of a patch that is written out when it is first read. Filling it
/// asks for exact arithmetic but no decision, and is not charged: a reader
/// pays for what it does with the value.
#[derive(Debug)]
struct Late<T> {
    value: OnceLock<T>,
}

impl<T> Late<T> {
    const fn new() -> Self {
        Self {
            value: OnceLock::new(),
        }
    }

    fn get_or_write(&self, write: impl FnOnce() -> T) -> &T {
        self.value
            .get_or_init(|| catallax_numbers::uncharged_memo(write))
    }
}

impl<T> From<T> for Late<T> {
    fn from(value: T) -> Self {
        Self {
            value: value.into(),
        }
    }
}

/// The version of the body record from which a patch can name its origin.
const ORIGIN_VERSION: u32 = 6;

impl<T: Codec> Codec for Late<T> {
    fn write(&self, writer: &mut Writer) -> Result<(), Refusal> {
        self.value.write(writer)
    }
    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        // Older records always hold the value.
        if reader.version() < ORIGIN_VERSION {
            return T::read(reader).map(Self::from);
        }
        Ok(Self {
            value: OnceLock::read(reader)?,
        })
    }
    fn register(registry: &mut Registry) {
        registry.add::<T>();
    }
}

/// Why a patch's projection takes no two of its points to one, with its
/// parameters run over the unit square.
#[derive(Clone, Debug)]
enum Embedding {
    /// The projected Jacobian's symmetric part is at least this everywhere.
    Monotone(Rational),
    /// The cross product of any mean of the derivatives by u and any mean of
    /// those by v has at least `least` along the cross product of the
    /// projection's axes. `most` bounds the derivatives' lengths.
    Sided {
        least: Rational,
        most: [Rational; 2],
    },
}

impl Codec for Embedding {
    fn write(&self, writer: &mut Writer) -> Result<(), Refusal> {
        self.lower().write(writer)?;
        match self {
            Self::Monotone(_) => None,
            Self::Sided { most, .. } => Some(most.clone()),
        }
        .write(writer)
    }
    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal> {
        let lower = Rational::read(reader)?;
        // Older records hold the one proof there was.
        let most = if reader.version() < ORIGIN_VERSION {
            None
        } else {
            Option::<[Rational; 2]>::read(reader)?
        };
        Ok(match most {
            None => Self::Monotone(lower),
            Some(most) => Self::Sided { least: lower, most },
        })
    }
    fn register(registry: &mut Registry) {
        registry.add::<Rational>();
    }
}

impl Embedding {
    fn lower(&self) -> &Rational {
        match self {
            Self::Monotone(lower) | Self::Sided { least: lower, .. } => lower,
        }
    }
}

#[derive(Clone, Debug, catallax_numbers::Transfer)]
struct ProjectionCell {
    domain: Domain,
    lower: Rational,
}

#[derive(Debug, catallax_numbers::Transfer)]
struct BezierSpan {
    domain: Domain,
    controls: Vec<[Real; 4]>,
}

/// Points already placed in a patch's parameters or on a section branch,
/// each with what placing it found. A point is known again by its very
/// coordinate nodes, or by equal rational coordinates.
///
/// Placing a point is charged and a kept place skips the charge, so only
/// the writer keeps and reads its request's list. A run-ahead worker
/// places its points anew, as does a different request.
#[derive(Debug)]
pub(crate) struct Placed<T> {
    writer: std::sync::Mutex<RequestPlaces<T>>,
}

/// Placed points with what placing each found.
type Places<T> = Vec<([Real; 3], catallax_numbers::BudgetPolicy, T)>;

type RequestPlaces<T> = Vec<(catallax_numbers::ProofOwner, Places<T>)>;

/// The most places one list keeps, oldest dropped first. The probes of one
/// face ask again for the few points they have just placed, so a patch that
/// many operations reuse pays a bounded scan.
const PLACED_LIMIT: usize = 64;

impl<T> Default for Placed<T> {
    fn default() -> Self {
        Self {
            writer: std::sync::Mutex::new(Vec::new()),
        }
    }
}

impl<T: Clone> Placed<T> {
    fn list(
        &self,
    ) -> Option<(
        catallax_numbers::ProofOwner,
        std::sync::MutexGuard<'_, RequestPlaces<T>>,
    )> {
        let owner = catallax_numbers::ProofOwner::current()?;
        let lists = self
            .writer
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        Some((owner, lists))
    }
    fn same(kept: &[Real; 3], point: &Point3) -> bool {
        kept.iter()
            .zip([&point.x, &point.y, &point.z])
            .all(|(kept, asked)| {
                kept.same_node(asked)
                    || matches!(
                        (kept.rational_ref(), asked.rational_ref()),
                        (Some(kept), Some(asked)) if kept == asked
                    )
            })
    }
    pub(crate) fn get(&self, point: &Point3, dec: &mut Decider) -> Result<Option<T>, Refusal> {
        let Some((owner, lists)) = self.list() else {
            return Ok(None);
        };
        let found = lists
            .iter()
            .find(|(key, _)| *key == owner)
            .and_then(|(_, list)| {
                list.iter()
                    .find(|(kept, policy, _)| policy == dec.policy() && Self::same(kept, point))
            });
        if let Some((_, _, place)) = found {
            dec.check_proof_reuse()?;
            Ok(Some(place.clone()))
        } else {
            Ok(None)
        }
    }
    pub(crate) fn keep(&self, point: &Point3, place: &T, dec: &Decider) {
        let Some((owner, mut lists)) = self.list() else {
            return;
        };
        let list = if let Some(index) = lists.iter().position(|(key, _)| *key == owner) {
            &mut lists[index].1
        } else {
            lists.retain(|(key, _)| key.is_live());
            lists.push((owner, Vec::new()));
            &mut lists.last_mut().unwrap().1
        };
        if !list
            .iter()
            .any(|(kept, policy, _)| policy == dec.policy() && Self::same(kept, point))
        {
            if list.len() >= PLACED_LIMIT {
                list.remove(0);
            }
            list.push((
                [point.x.clone(), point.y.clone(), point.z.clone()],
                *dec.policy(),
                place.clone(),
            ));
        }
    }
}

/// What the carrier and spans of a patch are written out from.
#[derive(Debug, catallax_numbers::Transfer)]
enum Origin {
    /// A part of one knot span of a source.
    Cell {
        source: BSplineSurface,
        span: [usize; 2],
    },
    /// Another patch, moved.
    Moved { from: RationalPatch, map: Isometry },
}

#[derive(Debug, catallax_numbers::Transfer)]
struct Data {
    /// The controls and polynomials of a patch with an origin are written out
    /// when they are first read. A body can have many thousand charts, and
    /// most are never asked for more than their domain.
    #[transfer(since = 6)]
    origin: Option<Origin>,
    carrier: Late<BSplineSurface>,
    domain: Domain,
    widths: [Rational; 2],
    spans: Late<Vec<Span>>,
    projection: [Vector3; 2],
    cover: Arc<[ProjectionCell]>,
    embedding: Embedding,
    beziers: OnceLock<Vec<BezierSpan>>,
    // The same spans for run-ahead workers. Filling `beziers` is charged, so a
    // worker must not fill it for the writer; it fills this cell instead.
    ahead_beziers: OnceLock<Vec<BezierSpan>>,
    /// Points whose preimage is already known, or known to be absent.
    #[transfer(skip)]
    placed: Placed<Option<[Real; 2]>>,
    /// The control net in hardware intervals, for exclusions.
    #[transfer(skip)]
    hull: OnceLock<Option<hull::Net>>,
}

/// An exact finite rational patch whose projected chart is strongly monotone.
/// The positive symmetric-Jacobian bound proves both regularity and injectivity
/// over the complete knot rectangle, including piecewise-smooth knot joins.
/// A failed proof is an implementation gap, never an impossible-geometry claim.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct RationalPatch {
    data: Arc<Data>,
}

fn unproven(detail: &str) -> Refusal {
    Refusal::new("shapes.rational-patch-unproven", detail)
}

fn domain_error(detail: &str) -> Refusal {
    Refusal::new("shapes.rational-patch-domain", detail)
}

// Work profiles attribute each proof to the line that asked for it.
#[track_caller]
pub(crate) fn exact_sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => {
            Ok(Sign::Zero)
        }
        Outcome::ProvenCoincident(_) => Err(unproven(
            "a patch proof requires exact equality, not bounded coincidence",
        )),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

/// Whether span `a` joins span `b` along their shared knot line of `axis`
/// with one tangent plane and one orientation. With `check_position` the two
/// rows must also be the same points.
fn seam(
    a: &Span,
    b: &Span,
    axis: usize,
    check_position: bool,
    screen: bool,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let left_value = RealPoly::constant(2, Real::from_rational(a.domain[axis][1].clone()));
    let right_value = RealPoly::constant(2, Real::from_rational(b.domain[axis][0].clone()));
    let zero = |poly: &RealPoly, dec: &mut Decider| -> Result<bool, Refusal> {
        let terms = poly.terms();
        // A coefficient whose enclosure excludes zero settles the identity
        // without an exact zero proof of the coefficients before it.
        if screen {
            for (_, coefficient) in &terms {
                if !dec
                    .enclose_at(coefficient, SEAM_SCREEN_BITS)?
                    .contains_zero()
                {
                    return Ok(false);
                }
            }
        }
        for (_, coefficient) in terms {
            if exact_sign(&coefficient, dec)? != Sign::Zero {
                return Ok(false);
            }
        }
        Ok(true)
    };
    if check_position {
        let left = a
            .coordinates
            .each_ref()
            .map(|poly| poly.substitute(axis, &left_value));
        let right = b
            .coordinates
            .each_ref()
            .map(|poly| poly.substitute(axis, &right_value));
        for (a, b) in left[..3].iter().zip(&right[..3]) {
            if !zero(&(a * &right[3] - b * &left[3]), dec)? {
                return Err(Refusal::new(
                    "shapes.rational-atlas-open",
                    "identified atlas rows have different exact positions",
                ));
            }
        }
    }
    let left = a
        .normal_polynomials()
        .each_ref()
        .map(|poly| poly.substitute(axis, &left_value));
    let right = b
        .normal_polynomials()
        .each_ref()
        .map(|poly| poly.substitute(axis, &right_value));
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        if !zero(&(&left[i] * &right[j] - &left[j] * &right[i]), dec)? {
            return Ok(false);
        }
    }
    let mut at = [Real::zero(), Real::zero()];
    at[1 - axis] =
        Real::from_rational((&a.domain[1 - axis][0] + &a.domain[1 - axis][1]).mul_pow2(-1));
    let left = left.map(|poly| poly.eval_real(&at));
    let right = right.map(|poly| poly.eval_real(&at));
    let dot = left
        .iter()
        .zip(&right)
        .fold(Real::zero(), |sum, (a, b)| sum + a * b);
    if exact_sign(&dot, dec)? != Sign::Positive {
        return Err(Refusal::new(
            "shapes.rational-atlas-folded",
            "identified regular atlas rows have opposing normal orientations",
        ));
    }
    Ok(true)
}

fn midpoint(domain: &Domain) -> [Rational; 2] {
    std::array::from_fn(|axis| (&domain[axis][0] + &domain[axis][1]).mul_pow2(-1))
}

fn box_balls(domain: &Domain, bits: u32) -> [Ball; 2] {
    domain
        .each_ref()
        .map(|[lo, hi]| Ball::from_rational(lo, bits).hull(&Ball::from_rational(hi, bits)))
}

fn magnitude(value: &Ball) -> Rational {
    value.lo().abs().max(value.hi().abs())
}

fn dot(a: &[Ball; 3], b: &[Ball; 3]) -> Ball {
    &(&a[0] * &b[0]) + &(&a[1] * &b[1]) + &a[2] * &b[2]
}

fn cross(a: &[Ball; 3], b: &[Ball; 3]) -> [Ball; 3] {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}

fn split(domain: &Domain, widths: &[Rational; 2]) -> [Domain; 2] {
    let extent = domain.each_ref().map(|[lo, hi]| hi - lo);
    let axis = usize::from(&extent[1] * &widths[0] > &extent[0] * &widths[1]);
    let middle = (&domain[axis][0] + &domain[axis][1]).mul_pow2(-1);
    let mut low = domain.clone();
    let mut high = domain.clone();
    low[axis][1] = middle.clone();
    high[axis][0] = middle;
    [low, high]
}

fn insert(values: &mut Vec<Real>, value: Real, dec: &mut Decider) -> Result<(), Refusal> {
    for i in 0..values.len() {
        match exact_sign(&(&value - &values[i]), dec)? {
            Sign::Negative => {
                values.insert(i, value);
                return Ok(());
            }
            Sign::Zero => return Ok(()),
            Sign::Positive => (),
        }
    }
    values.push(value);
    Ok(())
}

fn projection_margin(
    derivatives: &[[Ball; 3]; 2],
    frame: &[[Ball; 3]; 2],
    scales: &[Ball; 2],
    bits: u32,
) -> Rational {
    let diagonal = [
        &dot(&frame[0], &derivatives[0]) * &scales[0],
        &dot(&frame[1], &derivatives[1]) * &scales[1],
    ];
    let off = (&(&dot(&frame[0], &derivatives[1]) * &scales[1])
        + &(&dot(&frame[1], &derivatives[0]) * &scales[0]))
        * Ball::from_rational(&Rational::from_ratio(1, 2).expect("nonzero"), bits);
    diagonal[0].lo().min(diagonal[1].lo()) - magnitude(&off)
}

impl RationalPatch {
    /// Proves the complete chart using a centre-tangent projection or rational
    /// Bernstein bounds for a ruled chart. Single rational bicubic spans couple
    /// the projected Jacobian before bounding it; other spans use interval jets.
    /// Controls stay unchanged and no sample supplies the embedding proof.
    /// Patches without a proved global projection retain a typed refusal.
    pub fn new(carrier: BSplineSurface, dec: &mut Decider) -> Result<Self, Refusal> {
        Self::certified(carrier, MAX_PROOF_DEPTH, MAX_PROOF_CELLS, None, false, dec)
    }

    pub(crate) fn new_cell(carrier: BSplineSurface, dec: &mut Decider) -> Result<Self, Refusal> {
        Self::certified(carrier, 0, 1, None, false, dec)
    }

    // The owning rolling envelope proves regularity on every source span.
    /// Recover the common frame from a graph chart's unit-square projection.
    pub(crate) fn graph_frame(&self) -> [Vector3; 2] {
        std::array::from_fn(|i| {
            self.data.projection[i].scaled(&Real::from_rational(self.data.widths[i].clone()))
        })
    }

    /// The derivative of a polynomial Bezier patch on the unit square is
    /// a convex combination of degree-scaled control differences. Project
    /// *before* taking hulls: even a steep graph has near-identity projected
    /// derivatives. A strictly positive symmetric-part bound is the same
    /// injectivity certificate as in `projection_margin`.
    pub(crate) fn graph_cell(
        carrier: BSplineSurface,
        frame: &[Vector3; 2],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let indices = carrier.degrees();
        let [nu, nv] = carrier.control_count();
        let bits = dec.policy().max_precision_bits.min(128);
        let invalid = || {
            Refusal::new(
                "shapes.graph-unproven",
                "the polynomial graph has no positive projected derivative bound",
            )
        };
        if bits == 0
            || [nu, nv] != indices.map(|degree| degree + 1)
            || carrier
                .weights()
                .iter()
                .any(|w| w.rational_ref().is_none_or(|x| x != &Rational::one()))
        {
            return Err(invalid());
        }
        let domain = carrier.domain().map(|ends| ends.map(Clone::clone));
        let widths = domain.each_ref().map(|[a, b]| b - a);
        let projection: [Vector3; 2] = std::array::from_fn(|i| {
            frame[i].scaled(&Real::from_rational(&Rational::one() / &widths[i]))
        });
        let rows = [
            math::budgeted_vector(&projection[0], bits, dec)?,
            math::budgeted_vector(&projection[1], bits, dec)?,
        ];
        let mut diagonal = Rational::one();
        let mut off = Rational::zero();
        for (axis, stride) in [nv, 1].into_iter().enumerate() {
            let degree = Ball::from_rational(&Rational::from_i64(indices[axis] as i64), bits);
            for (k, p) in carrier.controls().iter().enumerate() {
                if (axis == 0 && k / nv + 1 == nu) || (axis == 1 && k % nv + 1 == nv) {
                    continue;
                }
                dec.charge_work(1)?;
                let delta = carrier.controls()[k + stride].minus(p);
                let v = math::budgeted_vector(&delta, bits, dec)?;
                diagonal = diagonal.min((&dot(&rows[axis], &v) * &degree).lo());
                off = off.max(magnitude(&(&dot(&rows[1 - axis], &v) * &degree)));
            }
        }
        let lower = diagonal - off;
        if lower.sign() != Sign::Positive {
            return Err(invalid());
        }
        let span = Span::new(
            indices,
            domain.clone(),
            carrier.span_polynomials(indices, dec)?,
        );
        Ok(Self {
            data: Arc::new(Data {
                origin: None,
                carrier: carrier.into(),
                domain: domain.clone(),
                widths,
                spans: vec![span].into(),
                projection,
                cover: Arc::from([ProjectionCell {
                    domain,
                    lower: lower.clone(),
                }]),
                embedding: Embedding::Monotone(lower),
                beziers: OnceLock::new(),
                ahead_beziers: OnceLock::new(),
                placed: Placed::default(),
                hull: OnceLock::new(),
            }),
        })
    }

    pub(crate) fn new_regular_cell(
        carrier: BSplineSurface,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::certified(carrier, 0, 1, None, true, dec)
    }

    pub(crate) fn new_cell_with_polynomial_bounds(
        carrier: BSplineSurface,
        bounds: &PolynomialBounds,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::certified(
            carrier,
            0,
            1,
            Some(DerivativeBounds::Exact(bounds)),
            false,
            dec,
        )
    }

    pub(crate) fn new_cell_with_ball_bounds(
        carrier: BSplineSurface,
        bounds: &BallBounds,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::certified(
            carrier,
            0,
            1,
            Some(DerivativeBounds::Balls(bounds)),
            false,
            dec,
        )
    }

    fn certified(
        carrier: BSplineSurface,
        max_depth: u32,
        max_cells: usize,
        polynomial: Option<DerivativeBounds<'_>>,
        regular: bool,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.check_deadline()?;
        // One test most often finds the projection of a patch of several spans.
        if max_depth > 0
            && !regular
            && polynomial.is_none()
            && carrier.span_indices().nth(1).is_some()
            && let Some((projection, embedding)) = directions::whole(&carrier, dec)?
        {
            return Self::whole(carrier, projection, embedding, dec);
        }
        let domain = carrier.domain().map(|bounds| bounds.map(Clone::clone));
        let widths = domain.each_ref().map(|[lo, hi]| hi - lo);
        let knots = carrier.knots();
        let mut spans = Vec::new();
        for indices in carrier.span_indices() {
            let bounds = std::array::from_fn(|axis| {
                [
                    knots[axis][indices[axis]].clone(),
                    knots[axis][indices[axis] + 1].clone(),
                ]
            });
            spans.push(Span::new(
                indices,
                bounds,
                carrier.span_polynomials(indices, dec)?,
            ));
        }
        let center_rational = midpoint(&domain);
        let span = spans
            .iter()
            .find(|span| {
                center_rational
                    .iter()
                    .zip(&span.domain)
                    .all(|(value, [lo, hi])| value >= lo && value <= hi)
            })
            .expect("active spline rectangle has a centre span");
        let center = center_rational.clone().map(Real::from_rational);
        let [a, b] = match polynomial {
            // Only the cell's projected margin is proved, for whatever fixed
            // projection it uses. Rounded centre tangents from the span's ball
            // nets spare enclosing exact algebraic ones on every cell.
            Some(DerivativeBounds::Balls(bounds)) => bounds
                .rounded_tangents(&center_rational, dec)?
                .map(|[x, y, z]| {
                    Vector3::new(
                        Real::from_rational(x),
                        Real::from_rational(y),
                        Real::from_rational(z),
                    )
                }),
            _ => span.derivatives(&center),
        };
        // Use the unit-domain metric, not the arbitrary units of authored knots.
        let a = a.scaled(&Real::from_rational(widths[0].clone()));
        let b = b.scaled(&Real::from_rational(widths[1].clone()));
        let aa = a.norm_squared();
        let bb = b.norm_squared();
        let ab = a.dot(&b);
        let determinant = &aa * &bb - ab.square();
        if !regular && exact_sign(&determinant, dec)? != Sign::Positive {
            return Err(unproven(
                "centre tangents do not provide an independent projection",
            ));
        }
        let mut projection = [
            a.scaled(&bb)
                .minus(&b.scaled(&ab))
                .scaled(&(&Real::one() / &determinant)),
            b.scaled(&aa)
                .minus(&a.scaled(&ab))
                .scaled(&(&Real::one() / &determinant)),
        ];
        let bits = dec.policy().max_precision_bits.min(128);
        if bits == 0 {
            return Err(unproven(
                "no arithmetic precision is available for the embedding proof",
            ));
        }
        let projected = if max_depth > 0
            && polynomial.is_none()
            && spans.len() == 1
            && carrier.degrees().iter().all(|degree| *degree <= 3)
        {
            let [x, y, z, w] = span.coordinates.each_ref().map(RealPoly::as_rational);
            match (x, y, z, w) {
                (Some(x), Some(y), Some(z), Some(w)) => {
                    let aa = aa.as_rational().expect("rational centre tangent");
                    let bb = bb.as_rational().expect("rational centre tangent");
                    dec.reserve_uncounted_arithmetic(&aa, &bb, true)?;
                    let exponent = bb.numerator().bit_length() as i64
                        + aa.denominator().bit_length() as i64
                        - bb.denominator().bit_length() as i64
                        - aa.numerator().bit_length() as i64;
                    let balance = Rational::one().mul_pow2(exponent);
                    Some(ProjectedJacobian::new(
                        &[x, y, z, w],
                        &mut projection,
                        domain.clone(),
                        &balance,
                        dec,
                    )?)
                }
                _ => None,
            }
        } else {
            None
        };
        let interval_frame = if projected.is_none() {
            Some((
                [
                    math::budgeted_vector(&projection[0], bits, dec)?,
                    math::budgeted_vector(&projection[1], bits, dec)?,
                ],
                widths
                    .each_ref()
                    .map(|width| Ball::from_rational(width, bits)),
            ))
        } else {
            None
        };
        let mut cover = Vec::new();
        let mut pending: Vec<_> = spans
            .iter()
            .rev()
            .map(|span| (span.indices, span.domain.clone(), 0u32))
            .collect();
        let mut workspace =
            (polynomial.is_none() && projected.is_none()).then(|| carrier.span_workspace());
        let mut visited = 0usize;
        let mut sampled = false;
        // A polynomial patch of several spans that one test did not prove is
        // covered from its control differences. Boxes round its derivatives
        // are wider and cost a hundred times as much.
        let mut settled: Option<(Vec<ProjectionCell>, Rational)> = None;
        if max_depth > 0 && polynomial.is_none() && projected.is_none() && spans.len() > 1 {
            let refused =
                || unproven("the centre-tangent projection folds the patch or turns it over");
            sampled = true;
            if directions::fails_at_a_point(&carrier, &projection, false, dec)? {
                return Err(refused());
            }
            match directions::covered(&carrier, &projection, dec)? {
                directions::Covered::By(cells) => {
                    let lower = cells.iter().map(|(_, lower)| lower.clone()).min();
                    let cells = cells
                        .into_iter()
                        .map(|(domain, lower)| ProjectionCell { domain, lower })
                        .collect();
                    settled = Some((cells, lower.expect("a patch has a cell")));
                }
                directions::Covered::Not => return Err(refused()),
                directions::Covered::Unread => {}
            }
        }
        let mut lower: Option<Rational> = None;
        if let Some((cells, least)) = settled {
            pending.clear();
            cover = cells;
            lower = Some(least);
        }
        while let Some((indices, cell, depth)) = pending.pop() {
            dec.check_deadline()?;
            visited += 1;
            if visited > max_cells {
                return Err(unproven(
                    "the embedding proof exceeded its finite cell allowance",
                ));
            }
            let margin = if let Some(bounds) = &projected {
                bounds.margin(&cell, dec)?
            } else {
                let derivatives = match polynomial {
                    Some(bounds) => bounds.derivatives(&cell, bits, dec)?,
                    // The interval quotient rule carries the position. Measured
                    // from the span's first control, a moved face keeps the
                    // cover it has in place.
                    None => carrier.derivatives_on_span_centred(
                        indices,
                        &cell,
                        bits,
                        dec,
                        workspace.as_mut().expect("interval span workspace"),
                    )?,
                };
                let (frame, scales) = interval_frame.as_ref().expect("interval projection");
                projection_margin(&derivatives, frame, scales, bits)
            };
            if margin > Rational::zero() {
                lower = Some(lower.map_or_else(|| margin.clone(), |old| old.min(margin.clone())));
                cover.push(ProjectionCell {
                    domain: cell,
                    lower: margin,
                });
            } else {
                // Atlas cells keep their original interval criterion so that
                // their partition also retains the cells used by integration.
                if max_depth > 0
                    && depth == 0
                    && spans.len() == 1
                    && let Some((axis, margin)) = ruled::certificate(&carrier, &projection[0], dec)?
                {
                    projection[1] = axis;
                    lower = Some(margin.clone());
                    cover.clear();
                    cover.push(ProjectionCell {
                        domain: domain.clone(),
                        lower: margin,
                    });
                    pending.clear();
                    break;
                }
                if max_depth > 0
                    && !std::mem::replace(&mut sampled, true)
                    && directions::fails_at_a_point(
                        &carrier,
                        &projection,
                        projected.is_some(),
                        dec,
                    )?
                {
                    return Err(unproven(
                        "the centre-tangent projection folds the patch or turns it over",
                    ));
                }
                if depth == max_depth {
                    return Err(unproven(
                        "no positive whole-domain projected Jacobian bound was proved",
                    ));
                }
                let [low, high] = split(&cell, &widths);
                pending.push((indices, high, depth + 1));
                pending.push((indices, low, depth + 1));
            }
        }
        join::check(&carrier, &spans, dec)?;
        Ok(Self {
            data: Arc::new(Data {
                origin: None,
                carrier: carrier.into(),
                domain,
                widths,
                spans: spans.into(),
                projection,
                cover: cover.into(),
                embedding: Embedding::Monotone(lower.expect("nonempty certified parameter cover")),
                beziers: OnceLock::new(),
                ahead_beziers: OnceLock::new(),
                placed: Placed::default(),
                hull: OnceLock::new(),
            }),
        })
    }

    /// A patch that one test proves over its whole domain.
    fn whole(
        carrier: BSplineSurface,
        projection: [Vector3; 2],
        embedding: Embedding,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let domain = carrier.domain().map(|bounds| bounds.map(Clone::clone));
        let creased = (0..2).any(|axis| {
            let (degree, knots) = (carrier.degrees()[axis], carrier.knots()[axis]);
            knots[degree + 1..carrier.control_count()[axis]]
                .windows(degree)
                .any(|run| run[0] == run[degree - 1])
        });
        let patch = Self {
            data: Arc::new(Data {
                origin: None,
                carrier: carrier.into(),
                domain: domain.clone(),
                widths: domain.each_ref().map(|[lo, hi]| hi - lo),
                spans: Late::new(),
                projection,
                cover: Arc::from([ProjectionCell {
                    domain,
                    lower: embedding.lower().clone(),
                }]),
                embedding,
                beziers: OnceLock::new(),
                ahead_beziers: OnceLock::new(),
                placed: Placed::default(),
                hull: OnceLock::new(),
            }),
        };
        if creased {
            join::check(patch.carrier(), patch.spans(), dec)?;
        }
        Ok(patch)
    }

    pub(crate) fn restricted(&self, bounds: Domain, dec: &Decider) -> Result<Self, Refusal> {
        assert_eq!(
            self.data.cover.len(),
            1,
            "atlas cells have one proof domain"
        );
        let widths = bounds.each_ref().map(|[lo, hi]| hi - lo);
        let ratios: [Rational; 2] =
            std::array::from_fn(|axis| &widths[axis] / &self.data.widths[axis]);
        let (projection, embedding) = match &self.data.embedding {
            Embedding::Monotone(lower) => {
                let minimum = ratios[0].clone().min(ratios[1].clone());
                let minimum_squared = &minimum * &minimum;
                // Diagonal congruence preserves the parent's positive symmetric
                // Jacobian. Rescale so its certified unit-domain lower bound
                // remains valid without reevaluating an already proved cell.
                let projection = std::array::from_fn(|axis| {
                    self.data.projection[axis]
                        .scaled(&Real::from_rational(&ratios[axis] / &minimum_squared))
                });
                (projection, Embedding::Monotone(lower.clone()))
            }
            Embedding::Sided { least, most } => (
                self.data.projection.clone(),
                Embedding::Sided {
                    least: &(least * &ratios[0]) * &ratios[1],
                    most: std::array::from_fn(|axis| &most[axis] * &ratios[axis]),
                },
            ),
        };
        let (origin, carrier, spans) =
            if let Some(Origin::Cell { source, span }) = &self.data.origin {
                let origin = Origin::Cell {
                    source: source.clone(),
                    span: *span,
                };
                (Some(origin), Late::new(), Late::new())
            } else {
                let [parent] = self.spans() else {
                    panic!("atlas cells have one Bezier span");
                };
                let carrier = self.carrier().bezier_patch(
                    parent.indices,
                    bounds.each_ref().map(|part| part.each_ref()),
                    dec,
                )?;
                let span = Span {
                    indices: parent.indices,
                    domain: bounds.clone(),
                    coordinates: parent.coordinates.clone(),
                    first: parent.first.clone(),
                    normal: parent.normal.clone(),
                };
                (None, carrier.into(), vec![span].into())
            };
        Ok(Self {
            data: Arc::new(Data {
                origin,
                carrier,
                domain: bounds.clone(),
                widths,
                spans,
                projection,
                cover: Arc::from([ProjectionCell {
                    domain: bounds,
                    lower: embedding.lower().clone(),
                }]),
                embedding,
                beziers: OnceLock::new(),
                ahead_beziers: OnceLock::new(),
                placed: Placed::default(),
                hull: OnceLock::new(),
            }),
        })
    }

    pub(crate) fn seam(
        &self,
        other: &Self,
        axis: usize,
        check_position: bool,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        assert_eq!(self.spans().len(), 1);
        assert_eq!(other.spans().len(), 1);
        seam(
            &self.spans()[0],
            &other.spans()[0],
            axis,
            check_position,
            false,
            dec,
        )
    }

    /// The same join decision as [`Self::seam`], made once from the source
    /// spans that two atlas cells restrict. A cell's span polynomials are its
    /// source span's polynomials in the same global parameters, so every cell
    /// pair along one knot line between the same two source spans gets this
    /// answer: an identity of polynomials holds on a subinterval exactly when
    /// it holds on the span, and the normals of a regular cover never vanish,
    /// so their orientation along the line has one sign. Coefficients are
    /// screened by enclosure first, so a crease needs no exact zero proof.
    pub(crate) fn source_seam(
        source: &BSplineSurface,
        spans: [[usize; 2]; 2],
        axis: usize,
        check_position: bool,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let [a, b] = spans.map(|indices| {
            let knots = source.knots();
            let domain = std::array::from_fn(|axis| {
                [
                    knots[axis][indices[axis]].clone(),
                    knots[axis][indices[axis] + 1].clone(),
                ]
            });
            source
                .span_polynomials(indices, dec)
                .map(|coordinates| Span::new(indices, domain, coordinates))
        });
        seam(&a?, &b?, axis, check_position, true, dec)
    }

    /// The unchanged exact rational definition, including knots and weights.
    pub fn carrier(&self) -> &BSplineSurface {
        self.data.carrier.get_or_write(|| match self.origin() {
            Origin::Cell { source, span } => source
                .bezier_patch(
                    *span,
                    self.data.domain.each_ref().map(|part| part.each_ref()),
                    &Decider::default(),
                )
                .expect("a chart is a part of a span of its source"),
            Origin::Moved { from, map } => from.carrier().mapped(map),
        })
    }

    /// The polynomials of each knot span.
    fn spans(&self) -> &[Span] {
        const WRITTEN: &str = "a chart is a part of a span of its source";
        self.data.spans.get_or_write(|| match &self.data.origin {
            Some(Origin::Cell { source, span }) => vec![Span::new(
                *span,
                self.data.domain.clone(),
                source
                    .span_polynomials(*span, &Decider::default())
                    .expect(WRITTEN),
            )],
            Some(Origin::Moved { from, map }) => {
                from.spans().iter().map(|span| span.mapped(map)).collect()
            }
            None => {
                let (carrier, knots) = (self.carrier(), self.carrier().knots());
                carrier
                    .span_indices()
                    .map(|span| {
                        let domain = std::array::from_fn(|axis| {
                            [0, 1].map(|i| knots[axis][span[axis] + i].clone())
                        });
                        let polynomials = carrier.span_polynomials(span, &Decider::default());
                        Span::new(span, domain, polynomials.expect(WRITTEN))
                    })
                    .collect()
            }
        })
    }

    fn origin(&self) -> &Origin {
        self.data
            .origin
            .as_ref()
            .expect("a patch has its definition or an origin to write it from")
    }

    /// The cell of one span of `source` that `side` proves.
    pub(crate) fn proved_cell(
        source: &BSplineSurface,
        span: [usize; 2],
        domain: Domain,
        side: &Side,
    ) -> Result<Self, Refusal> {
        let widths = domain.each_ref().map(|[lo, hi]| hi - lo);
        let (projection, embedding) = side
            .certificate(&widths)
            .ok_or_else(|| unproven("a chart is too small for its projection"))?;
        Ok(Self {
            data: Arc::new(Data {
                origin: Some(Origin::Cell {
                    source: source.clone(),
                    span,
                }),
                carrier: Late::new(),
                domain: domain.clone(),
                widths,
                spans: Late::new(),
                projection,
                cover: Arc::from([ProjectionCell {
                    domain,
                    lower: embedding.lower().clone(),
                }]),
                embedding,
                beziers: OnceLock::new(),
                ahead_beziers: OnceLock::new(),
                placed: Placed::default(),
                hull: OnceLock::new(),
            }),
        })
    }

    /// Each knot span's rectangle and exact homogeneous polynomials in the
    /// global parameters, or `None` when a coefficient is not rational.
    pub(crate) fn rational_span_polynomials(&self) -> Option<Vec<(Domain, [MPoly; 4])>> {
        self.spans()
            .iter()
            .map(|span| {
                let coordinates: Option<Vec<MPoly>> =
                    span.coordinates.iter().map(RealPoly::as_rational).collect();
                Some((
                    span.domain.clone(),
                    coordinates?.try_into().expect("four coordinates"),
                ))
            })
            .collect()
    }

    /// The same rational map over a larger parameter rectangle, for a patch
    /// of one knot span. Its exact polynomials are written as Bernstein
    /// controls on `domain`, and the new patch is proved like any other. A
    /// spline fillet's supports are extended past their faces, so that the
    /// fillet can reach and be cut by the faces' neighbours.
    pub fn extended(&self, domain: [[Rational; 2]; 2], dec: &mut Decider) -> Result<Self, Refusal> {
        let spans = self.rational_span_polynomials().ok_or_else(|| {
            domain_error("only a patch with rational coefficients can be extended")
        })?;
        let [(old, h)] = <[_; 1]>::try_from(spans)
            .map_err(|_| domain_error("only a patch of one knot span can be extended"))?;
        if (0..2).any(|i| domain[i][0] > old[i][0] || domain[i][1] < old[i][1]) {
            return Err(domain_error(
                "an extended domain must contain the patch's own domain",
            ));
        }
        let degree = self.carrier().degrees();
        // The tables below grow with the degree: binomials, their ratios,
        // each axis's shifted powers, and the coefficient grids. Their size
        // is charged before any of them is built.
        let entries = |d: usize| {
            let n = d as u64 + 1;
            n * (n + 1) / 2 + 2 * n * n
        };
        dec.charge_work(
            entries(degree[0])
                + entries(degree[1])
                + 4 * (degree[0] as u64 + 1) * (degree[1] as u64 + 1),
        )?;
        // Each size-dependent exact operation is reserved before it runs.
        let mul = |a: &Rational, b: &Rational, dec: &mut Decider| -> Result<Rational, Refusal> {
            dec.reserve_exact_arithmetic(a, b, true)?;
            Ok(a * b)
        };
        let add = |a: &Rational, b: &Rational, dec: &mut Decider| -> Result<Rational, Refusal> {
            dec.reserve_exact_arithmetic(a, b, false)?;
            Ok(a + b)
        };
        // Each coordinate's coefficients of sigma^i omega^j, where
        // u = a + (b - a) sigma and v = c + (d - c) omega.
        let mut width = Vec::with_capacity(2);
        for side in &domain {
            width.push(add(&side[1], &-&side[0], dec)?);
        }
        // Binomials by Pascal's rule, each sum reserved.
        let top = degree[0].max(degree[1]);
        let mut pascal: Vec<Vec<Rational>> = Vec::with_capacity(top + 1);
        for n in 0..=top {
            dec.check_deadline()?;
            let mut row = Vec::with_capacity(n + 1);
            for k in 0..=n {
                row.push(if k == 0 || k == n {
                    Rational::one()
                } else {
                    add(&pascal[n - 1][k - 1], &pascal[n - 1][k], dec)?
                });
            }
            pascal.push(row);
        }
        // The Bernstein conversion's ratios C(a, i) / C(d, i), per axis, each
        // division reserved as a multiplication of its operands.
        let mut ratios: Vec<Vec<Vec<Rational>>> = Vec::with_capacity(2);
        for &d in &degree {
            let mut table = Vec::with_capacity(d + 1);
            for row in pascal.iter().take(d + 1) {
                let mut ratio = Vec::with_capacity(row.len());
                for (top, bottom) in row.iter().zip(&pascal[d]) {
                    dec.check_deadline()?;
                    dec.reserve_exact_arithmetic(top, bottom, true)?;
                    ratio.push(top.checked_div(bottom).expect("a positive binomial"));
                }
                table.push(ratio);
            }
            ratios.push(table);
        }
        // Powers of each axis's start and width, up to its degree.
        let mut starts: Vec<Vec<Rational>> = Vec::with_capacity(2);
        let mut widths: Vec<Vec<Rational>> = Vec::with_capacity(2);
        for axis in 0..2 {
            let mut start = vec![Rational::one()];
            let mut span = vec![Rational::one()];
            for _ in 0..degree[axis] {
                dec.check_deadline()?;
                start.push(mul(start.last().expect("one"), &domain[axis][0], dec)?);
                span.push(mul(span.last().expect("one"), &width[axis], dec)?);
            }
            starts.push(start);
            widths.push(span);
        }
        // The coefficient of sigma^p in (a + w sigma)^i, per axis.
        let mut shifts: Vec<Vec<Vec<Rational>>> = Vec::with_capacity(2);
        for axis in 0..2 {
            let mut table = Vec::with_capacity(degree[axis] + 1);
            for i in 0..=degree[axis] {
                let mut row = Vec::with_capacity(i + 1);
                for p in 0..=i {
                    dec.check_deadline()?;
                    let power = mul(&starts[axis][i - p], &widths[axis][p], dec)?;
                    row.push(mul(&pascal[i][p], &power, dec)?);
                }
                table.push(row);
            }
            shifts.push(table);
        }
        let mut controls = Vec::with_capacity((degree[0] + 1) * (degree[1] + 1));
        let mut weights = Vec::with_capacity(controls.capacity());
        let mut grids: Vec<Vec<Vec<Rational>>> = Vec::with_capacity(4);
        for poly in &h {
            let mut grid = vec![vec![Rational::zero(); degree[1] + 1]; degree[0] + 1];
            for (monomial, coefficient) in poly.terms() {
                let e = monomial.exponents();
                let (i, j) = (e[0] as usize, e[1] as usize);
                if i > degree[0] || j > degree[1] {
                    return Err(domain_error("a span polynomial exceeds its degree"));
                }
                for (p, row) in grid.iter_mut().enumerate().take(i + 1) {
                    let along = mul(&coefficient, &shifts[0][i][p], dec)?;
                    for (q, slot) in row.iter_mut().enumerate().take(j + 1) {
                        dec.check_deadline()?;
                        let term = mul(&along, &shifts[1][j][q], dec)?;
                        *slot = add(slot, &term, dec)?;
                    }
                }
            }
            grids.push(grid);
        }
        for a in 0..=degree[0] {
            for b in 0..=degree[1] {
                let mut point: [Rational; 4] = std::array::from_fn(|_| Rational::zero());
                for (value, grid) in point.iter_mut().zip(&grids) {
                    for (i, row) in grid.iter().enumerate().take(a + 1) {
                        for (j, coefficient) in row.iter().enumerate().take(b + 1) {
                            dec.check_deadline()?;
                            let factor = mul(&ratios[0][a][i], &ratios[1][b][j], dec)?;
                            let term = mul(&factor, coefficient, dec)?;
                            *value = add(value, &term, dec)?;
                        }
                    }
                }
                let [x, y, z, w] = point;
                if w.sign() != Sign::Positive {
                    return Err(domain_error(
                        "an extended patch needs positive weights over its whole domain",
                    ));
                }
                let mut cartesian = Vec::with_capacity(3);
                for value in [&x, &y, &z] {
                    // A division costs as a multiplication of its operands.
                    dec.reserve_exact_arithmetic(value, &w, true)?;
                    cartesian.push(Real::from_rational(value / &w));
                }
                let [x, y, z]: [Real; 3] = cartesian.try_into().expect("three coordinates");
                controls.push(Point3::new(x, y, z));
                weights.push(Real::from_rational(w));
            }
        }
        let knots = |axis: usize| -> Vec<Rational> {
            let mut out = vec![domain[axis][0].clone(); degree[axis] + 1];
            out.extend(std::iter::repeat_n(
                domain[axis][1].clone(),
                degree[axis] + 1,
            ));
            out
        };
        let carrier = BSplineSurface::new(
            degree,
            [knots(0), knots(1)],
            [degree[0] + 1, degree[1] + 1],
            controls,
            weights,
            dec,
        )?;
        Self::new(carrier, dec)
    }

    /// The point at parameters of a patch of one span.
    pub(crate) fn single_span_point(&self, at: &[Real; 2]) -> Option<Point3> {
        match self.spans() {
            [span] => Some(span.point(at)),
            _ => None,
        }
    }

    /// Closed complete parameter rectangle in original knot coordinates.
    pub fn domain(&self) -> &[[Rational; 2]; 2] {
        &self.data.domain
    }

    /// The positive margin of the proof that the projection is injective, over
    /// the whole domain run over the unit square: a lower bound of the projected
    /// Jacobian's symmetric part, or of the part of `u x v` along the cross
    /// product of the projection's axes, for any means of the derivatives. It
    /// is a regularity/embedding proof, not a positional tolerance.
    pub fn embedding_lower_bound(&self) -> &Rational {
        self.data.embedding.lower()
    }

    /// World projection axes whose projected Jacobian was checked over this
    /// complete finite patch. The projection is injective.
    pub fn embedding_projection(&self) -> &[Vector3; 2] {
        &self.data.projection
    }

    /// The checked finite parameter cover and each cell's positive projected
    /// Jacobian margin. Together the cells cover the complete active domain.
    pub fn embedding_cover(&self) -> impl Iterator<Item = (&[[Rational; 2]; 2], &Rational)> {
        self.data
            .cover
            .iter()
            .map(|cell| (&cell.domain, &cell.lower))
    }

    /// Exact positive homogeneous Bézier controls on each complete original
    /// knot rectangle. The controls use unit-interval local u and v parameters.
    pub fn bezier_spans<'a>(
        &'a self,
        dec: &Decider,
    ) -> Result<impl Iterator<Item = BezierSpanView<'a>> + 'a + use<'a>, Refusal> {
        let beziers = if catallax_numbers::shared_caches() {
            &self.data.beziers
        } else {
            &self.data.ahead_beziers
        };
        // A filled cache skips the controls' charge, so a reader waits for
        // the fill.
        #[cfg(feature = "work-span")]
        let span_owner = std::ptr::from_ref(beziers) as usize as u64;
        #[cfg(feature = "work-span")]
        if beziers.get().is_some() {
            catallax_numbers::work_span::read_at("shared cache: patch spans", span_owner, 0);
        }
        if beziers.get().is_none() {
            let knots = self.carrier().knots();
            let mut pieces = Vec::with_capacity(self.spans().len());
            for span in self.carrier().span_indices() {
                dec.check_deadline()?;
                let domain = std::array::from_fn(|axis| {
                    [
                        knots[axis][span[axis]].clone(),
                        knots[axis][span[axis] + 1].clone(),
                    ]
                });
                pieces.push(BezierSpan {
                    domain,
                    controls: self.carrier().span_bezier_controls(span, dec)?,
                });
            }
            // Only successful, policy-independent exact definitions are cached.
            // A racing reader may finish first; neither reader caches a refusal.
            let _ = beziers.set(pieces);
            #[cfg(feature = "work-span")]
            catallax_numbers::work_span::write_at("shared cache: patch spans", span_owner, 0);
        }
        Ok(beziers
            .get()
            .expect("completed exact span cache")
            .iter()
            .map(|span| (&span.domain, span.controls.as_slice())))
    }

    /// A boundary view sharing the authoritative carrier's exact control table.
    /// Where the carrier's knot rectangle is the patch domain, the view records
    /// that it is the patch's row on that side.
    pub fn boundary(&self, side: SplineBoundary) -> BSplineCurve {
        let view = BSplineCurve::boundary(self.carrier(), side);
        let knots = self.carrier().knots();
        let domain = self.domain();
        let whole = (0..2).all(|axis| {
            knots[axis].first() == Some(&domain[axis][0])
                && knots[axis].last() == Some(&domain[axis][1])
        });
        if !whole {
            return view;
        }
        let (along, at) = match side {
            SplineBoundary::UMin => (1, &domain[0][0]),
            SplineBoundary::UMax => (1, &domain[0][1]),
            SplineBoundary::VMin => (0, &domain[1][0]),
            SplineBoundary::VMax => (0, &domain[1][1]),
        };
        view.with_rows(vec![crate::bspline::PatchRow::new(
            self.clone(),
            along,
            Real::from_rational(at.clone()),
            domain[along].clone(),
        )])
    }

    fn span_at(&self, at: &[Real; 2], dec: &mut Decider) -> Result<&Span, Refusal> {
        for span in self.spans() {
            if contains(&span.domain, at, dec)? {
                return Ok(span);
            }
        }
        Err(domain_error("the exact parameter leaves the finite patch"))
    }

    /// Exact algebraic point, without rounded intermediate coordinates.
    pub fn point_at(&self, at: &[Real; 2], dec: &mut Decider) -> Result<Point3, Refusal> {
        Ok(self.span_at(at, dec)?.point(at))
    }

    /// Exact first partials on the selected finite knot span.
    pub fn derivatives_at(
        &self,
        at: &[Real; 2],
        dec: &mut Decider,
    ) -> Result<[Vector3; 2], Refusal> {
        Ok(self.span_at(at, dec)?.derivatives(at))
    }

    /// Outward enclosures of the authoritative Euclidean controls and weights.
    pub fn enclosed_controls(&self, dec: &mut Decider) -> Result<Vec<([Ball; 3], Ball)>, Refusal> {
        let bits = dec.policy().max_precision_bits.min(192);
        if bits == 0 {
            return Err(unproven("no control enclosure precision is available"));
        }
        self.carrier()
            .controls()
            .iter()
            .zip(self.carrier().weights())
            .map(|(p, w)| {
                Ok((
                    math::budgeted_point(p, bits, dec)?,
                    dec.enclose_budgeted_at(w, bits)?,
                ))
            })
            .collect()
    }

    /// Exact rigid transport. Dot products retain the same certified projection
    /// inequalities; reflecting the tensor chart reverses its natural normal.
    pub fn transformed(&self, pose: &Pose) -> Self {
        self.mapped(&Isometry::from(pose))
    }

    pub(crate) fn mapped(&self, map: &Isometry) -> Self {
        let (origin, carrier, spans) = if self.data.origin.is_some() {
            let origin = Origin::Moved {
                from: self.clone(),
                map: map.clone(),
            };
            (Some(origin), Late::new(), Late::new())
        } else {
            let spans: Vec<Span> = self.spans().iter().map(|span| span.mapped(map)).collect();
            (None, self.carrier().mapped(map).into(), spans.into())
        };
        Self {
            data: Arc::new(Data {
                origin,
                carrier,
                domain: self.data.domain.clone(),
                widths: self.data.widths.clone(),
                spans,
                projection: self.data.projection.each_ref().map(|p| map.apply_vector(p)),
                cover: self.data.cover.clone(),
                embedding: self.data.embedding.clone(),
                beziers: OnceLock::new(),
                ahead_beziers: OnceLock::new(),
                placed: Placed::default(),
                hull: OnceLock::new(),
            }),
        }
    }

    /// Positive identity of the complete retained definition and checked cover.
    pub fn shares_definition_nodes(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.data, &other.data)
    }
    /// The equation of a cut in the parameters of a patch of one span. `None`
    /// for a patch of several spans.
    pub fn cut_equation(&self, cut: &SectionSurface) -> Option<RealPoly> {
        match self.spans() {
            [span] => Some(cut.equation(span)),
            _ => None,
        }
    }
    pub(crate) fn definition_address(&self) -> usize {
        crate::mover::address(&self.data)
    }
}

fn contains(domain: &Domain, at: &[Real; 2], dec: &mut Decider) -> Result<bool, Refusal> {
    for (value, [lo, hi]) in at.iter().zip(domain) {
        if exact_sign(&(value - &Real::from_rational(lo.clone())), dec)? == Sign::Negative
            || exact_sign(&(&Real::from_rational(hi.clone()) - value), dec)? == Sign::Negative
        {
            return Ok(false);
        }
    }
    Ok(true)
}
