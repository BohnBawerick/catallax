//! Implicit graph pieces of the existing complete patch-pair cover.

use super::*;
use crate::rational_patch::trace_series::series;
use catallax_numbers::Interval;
use std::collections::BTreeMap;

pub(super) mod affine;
mod bounds;
mod compiled;
mod contract;
mod curve;
pub use curve::PatchPairCurve;

#[derive(Clone, Debug, catallax_numbers::Transfer)]
struct Definition {
    first: RetainedSource,
    second: RetainedSource,
    branch: PatchPairBranch,
    reconstruct: bool,
}

#[derive(Debug, catallax_numbers::Transfer)]
struct Equations {
    polynomials: [RealPoly; 3],
    jacobian: [[RealPoly; 4]; 3],
}

/// One producer-owned regular graph in four patch parameters. Its fifth
/// polynomial variable is the unit trace parameter, not another unknown.
/// The selected branch and its complete cell-pair certificate remain retained.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct PairTracePiece {
    definition: Arc<Definition>,
    arc: usize,
    system: Arc<Equations>,
    parameter: RealPoly,
    parameter_jacobian: [RealPoly; 4],
    clipped_ends: Option<Arc<[[Real; 4]; 2]>>,
    /// Panels covering `[0, 1]` in order, found once when a piece's cell is a
    /// whole source span; `None` for a chart's cell.
    /// Whether the piece was refined on whole source spans: it then has a
    /// parameter tube, its queries search boxes round its points, and its
    /// roots carry both sources' parameters.
    #[transfer(since = 5)]
    refined: bool,
    #[transfer(since = 5)]
    tube: Option<Arc<[TubePanel]>>,
    /// The trace polynomials compiled per precision; see [`Self::compiled`].
    #[transfer(skip)]
    compiled: Arc<std::sync::Mutex<CompiledForms>>,
    /// Each side's tube boxes in space; see [`Self::side_boxes`].
    #[transfer(skip)]
    side_boxes: Arc<[OnceLock<SpaceBoxes>; 2]>,
    /// The trace polynomials in double intervals; see [`Self::intervals`].
    #[transfer(skip)]
    intervals: Arc<OnceLock<Option<Arc<compiled::Intervals>>>>,
}

/// A part of a piece's parameter range with a box of the four parameters
/// that holds every graph point over it. The box's Jacobian is strict and
/// its weight is clear of zero, so contracting it round any smaller range
/// converges.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub(crate) struct TubePanel {
    panel: [Rational; 2],
    cell: [[Rational; 2]; 4],
}

/// A box in a piece's four source parameters, as closed rational ranges.
type ParameterBox = [[Rational; 2]; 4];

/// A piece's trace polynomials compiled per precision.
type CompiledForms = Vec<(u32, Option<Arc<compiled::Compiled>>)>;

/// One side's space boxes round a piece's tube panels.
type SpaceBoxes = Option<Arc<[[Ball; 3]]>>;

/// The root certificate a narrowed search runs on a small box.
type Certify<'a> = dyn FnMut(&ParameterBox, &mut Decider) -> Result<Vec<Real>, Refusal> + 'a;

/// A box contracted round graph points, with the parameters' slopes there
/// when the Jacobian is strict.
type Narrowed = ([Ball; 4], Option<[Ball; 4]>);

/// A box after Krawczyk steps, with the Jacobian over it.
type Contracted = ([Ball; 4], [[Ball; 4]; 4]);

fn failure(detail: &str) -> Refusal {
    Refusal::new("intersect.patch-pair-trace", detail)
}

/// The precision of the search for small boxes round graph points.
const NARROW_BITS: u32 = 64;

/// Most boxes one search for small boxes round graph points examines.
const NARROWING_BOXES: usize = 4096;

/// A piece's tube has `2^TUBE_LEVELS` panels.
const TUBE_LEVELS: usize = 7;

/// The tube's first level whose panels are searched; coarser levels only
/// split the range.
const TUBE_FIRST_SEARCH: usize = 6;

/// More halvings for a tube panel whose search fails or whose cell is wider
/// than `2^-TUBE_WIDTH` in a parameter.
const TUBE_RETRIES: usize = 4;

/// A tube cell this narrow in every parameter needs no more halving.
const TUBE_WIDTH: i64 = 6;

/// Whether two closed ranges meet.
fn overlaps(a: &[Rational; 2], b: &[Rational; 2]) -> bool {
    a[0] <= b[1] && b[0] <= a[1]
}

/// Panels wider than `2^-WIDE_PANEL` get a control-net box for their points.
const WIDE_PANEL: i64 = 6;

fn lift(poly: &RealPoly, targets: &[usize], variables: usize) -> RealPoly {
    RealPoly::from_terms(
        variables,
        poly.terms()
            .into_iter()
            .map(|(monomial, coefficient)| {
                let mut powers = vec![0; variables];
                for (axis, target) in targets.iter().enumerate() {
                    powers[*target] = monomial.exponents()[axis];
                }
                (powers, coefficient)
            })
            .collect(),
    )
}

impl PatchPairIntersection {
    /// Ordered graph pieces of one complete rational-patch branch. No fitted
    /// curve is admitted. Exact-offset inputs require their offset-graph proof.
    pub fn trace_branch(
        &self,
        branch: usize,
        dec: &mut Decider,
    ) -> Result<Vec<PairTracePiece>, Refusal> {
        self.trace_branch_inner(branch, (false, false), dec)
    }

    pub(super) fn trace_branch_inner(
        &self,
        branch: usize,
        (reconstruct, refine): (bool, bool),
        dec: &mut Decider,
    ) -> Result<Vec<PairTracePiece>, Refusal> {
        if self.distance.is_some() || self.second_distance.is_some() {
            return Err(Refusal::new(
                "intersect.patch-pair-offset-trace",
                "offset branches need a retained offset graph certificate",
            ));
        }
        let mut branch = self
            .branches
            .get(branch)
            .ok_or_else(|| {
                Refusal::new(
                    "intersect.patch-pair-trace-domain",
                    "branch index is outside the complete patch-pair meeting",
                )
            })?
            .clone();
        if reconstruct {
            for index in 0..branch.arcs.len() {
                let [first, second] = branch.arcs[index].ends.each_ref();
                let replacements = [
                    first.reconstruction.reconstruct(&first.parameters, dec)?,
                    second.reconstruction.reconstruct(&second.parameters, dec)?,
                ];
                if replacements.iter().any(Option::is_some) {
                    let arc = &mut Arc::make_mut(&mut branch.arcs)[index];
                    for (point, parameters) in arc.ends.iter_mut().zip(replacements) {
                        if let Some(parameters) = parameters {
                            point.parameters = parameters;
                        }
                    }
                }
            }
        }
        let definition = Arc::new(Definition {
            first: self.first.clone(),
            second: self.second.clone(),
            branch,
            reconstruct,
        });
        let branch = &definition.branch;
        let mut cache = BTreeMap::new();
        let mut pieces = Vec::with_capacity(branch.arcs.len());
        for (index, arc) in branch.arcs.iter().enumerate() {
            let first = definition.first.span(arc.first_chart, arc.first_span);
            let second = definition.second.span(arc.second_chart, arc.second_span);
            let key = (
                arc.first_chart,
                arc.first_span,
                arc.second_chart,
                arc.second_span,
            );
            let equalities: &Arc<Equations> = match cache.entry(key) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    let a = first.coordinates.each_ref().map(|p| {
                        embed(&p.as_rational().expect("pair input is rational"), [0, 1], 5)
                    });
                    let b = second.coordinates.each_ref().map(|p| {
                        embed(&p.as_rational().expect("pair input is rational"), [2, 3], 5)
                    });
                    let mut equations = Vec::with_capacity(3);
                    for k in 0..3 {
                        equations.push(difference(
                            &product(&a[k], &b[3], dec)?,
                            &product(&b[k], &a[3], dec)?,
                            dec,
                        )?);
                    }
                    let polynomials =
                        affine::reduce(equations.try_into().expect("three patch equations"), dec)?
                            .map(RealPoly::from);
                    let jacobian = std::array::from_fn(|row| {
                        std::array::from_fn(|column| polynomials[row].partial(column))
                    });
                    entry.insert(Arc::new(Equations {
                        polynomials,
                        jacobian,
                    }))
                }
                std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
            };
            let (coordinate, weight) = match arc.certificate {
                PairCertificate::FieldFirst([dx, dy]) => (
                    &RealPoly::var(5, 1).scale(&Real::from_i64(i64::from(dx)))
                        - &RealPoly::var(5, 0).scale(&Real::from_i64(i64::from(dy))),
                    RealPoly::constant(5, Real::one()),
                ),
                PairCertificate::FieldSecond([dx, dy]) => (
                    &RealPoly::var(5, 2).scale(&Real::from_i64(i64::from(dy)))
                        - &RealPoly::var(5, 3).scale(&Real::from_i64(i64::from(dx))),
                    RealPoly::constant(5, Real::one()),
                ),
                PairCertificate::NormalCone(axis) => {
                    let mut coordinate = RealPoly::zero(5);
                    for k in 0..3 {
                        coordinate = &coordinate
                            + &lift(&first.coordinates[k], &[0, 1], 5)
                                .scale(&Real::from(self.rotation[usize::from(axis)][k].clone()));
                    }
                    (coordinate, lift(&first.coordinates[3], &[0, 1], 5))
                }
            };
            let at = |end: usize| {
                let mut p = arc.ends[end].parameters().to_vec();
                p.push(Real::zero());
                coordinate.eval_real(&p) / weight.eval_real(&p)
            };
            let start = at(0);
            let end = at(1);
            if exact_sign(&(&end - &start), dec)? == Sign::Zero {
                return Err(failure(
                    "the cell certificate lost its strict graph coordinate",
                ));
            }
            let parameter = &RealPoly::constant(5, start.clone())
                + &RealPoly::var(5, 4).scale(&(&end - &start));
            let parameter = &coordinate - &(&parameter * &weight);
            let parameter_jacobian = std::array::from_fn(|column| parameter.partial(column));
            pieces.push(PairTracePiece {
                definition: definition.clone(),
                arc: index,
                system: equalities.clone(),
                parameter,
                parameter_jacobian,
                clipped_ends: None,
                refined: false,
                tube: None,
                compiled: Arc::default(),
                side_boxes: Arc::default(),
                intervals: Arc::default(),
            });
        }
        // A whole source span is far too wide a cell for one contraction.
        // A refined piece finds its parameter tube once, here.
        if refine {
            for piece in &mut pieces {
                piece.refined = true;
                piece.tube = piece.build_tube(dec)?;
            }
        }
        Ok(pieces)
    }
}

impl PairTracePiece {
    fn endpoint_parameters(&self, end: usize) -> &[Real; 4] {
        match &self.clipped_ends {
            Some(ends) => &ends[end],
            None => self.arc().ends[end].parameters(),
        }
    }

    fn equation(&self, row: usize) -> &RealPoly {
        if row < 3 {
            &self.system.polynomials[row]
        } else {
            &self.parameter
        }
    }
    fn derivative(&self, row: usize, column: usize) -> &RealPoly {
        if row < 3 {
            &self.system.jacobian[row][column]
        } else {
            &self.parameter_jacobian[column]
        }
    }
    /// The trace polynomials compiled at `bits`, for a piece whose cell is a
    /// whole source span and whose coefficients are rational. Compiling only
    /// converts coefficients to balls and decides nothing, so it runs in
    /// `uncounted_memo` and is kept for every later evaluation.
    fn compiled(&self, bits: u32) -> Option<Arc<compiled::Compiled>> {
        if !self.refined {
            return None;
        }
        let mut kept = self
            .compiled
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some((_, found)) = kept.iter().find(|(precision, _)| *precision == bits) {
            return found.clone();
        }
        let made = catallax_numbers::uncounted_memo(|| {
            let rate = self.parameter.partial(4);
            let mut polynomials: Vec<&RealPoly> = (0..4).map(|row| self.equation(row)).collect();
            for row in 0..4 {
                for column in 0..4 {
                    polynomials.push(self.derivative(row, column));
                }
            }
            polynomials.push(&rate);
            compiled::Compiled::new(&polynomials, bits).map(Arc::new)
        });
        kept.push((bits, made.clone()));
        made
    }

    /// The four trace equations at `x`.
    fn equations_at(&self, x: &[Ball; 5], dec: &Decider) -> Result<[Ball; 4], Refusal> {
        if let Some(compiled) = self.compiled(x[0].precision()) {
            dec.check_deadline()?;
            let powers = compiled.powers(x);
            return Ok(std::array::from_fn(|row| compiled.eval(row, &powers)));
        }
        Ok([
            self.equation(0).eval_ball(x, dec)?,
            self.equation(1).eval_ball(x, dec)?,
            self.equation(2).eval_ball(x, dec)?,
            self.equation(3).eval_ball(x, dec)?,
        ])
    }

    /// The graph row's derivative in `t` at `x`.
    fn rate_at(&self, x: &[Ball; 5], dec: &Decider) -> Result<Ball, Refusal> {
        if let Some(compiled) = self.compiled(x[0].precision()) {
            dec.check_deadline()?;
            return Ok(compiled.eval(20, &compiled.powers(x)));
        }
        self.parameter.partial(4).eval_ball(x, dec)
    }

    fn jacobian_at(&self, at: &[Ball; 5], dec: &Decider) -> Result<[[Ball; 4]; 4], Refusal> {
        if let Some(compiled) = self.compiled(at[0].precision()) {
            dec.check_deadline()?;
            let powers = compiled.powers(at);
            return Ok(std::array::from_fn(|row| {
                std::array::from_fn(|column| compiled.eval(4 + 4 * row + column, &powers))
            }));
        }
        let row = |r| -> Result<[Ball; 4], Refusal> {
            Ok([
                self.derivative(r, 0).eval_ball(at, dec)?,
                self.derivative(r, 1).eval_ball(at, dec)?,
                self.derivative(r, 2).eval_ball(at, dec)?,
                self.derivative(r, 3).eval_ball(at, dec)?,
            ])
        };
        Ok([row(0)?, row(1)?, row(2)?, row(3)?])
    }
    fn arc(&self) -> &PairArc {
        &self.definition.branch.arcs[self.arc]
    }
    fn first(&self) -> &Span {
        let arc = self.arc();
        self.definition.first.span(arc.first_chart, arc.first_span)
    }
    /// The arc's cell, or the hull of the tube's cells over `range` when the
    /// piece has a tube.
    fn start_box(&self, range: &[Rational; 2]) -> [[Rational; 2]; 4] {
        let arc = self.arc();
        let cell = [
            arc.first_cell[0].clone(),
            arc.first_cell[1].clone(),
            arc.second_cell[0].clone(),
            arc.second_cell[1].clone(),
        ];
        let Some(cells) = self.tube_cells(range) else {
            return cell;
        };
        cells
            .into_iter()
            .reduce(|known, next| {
                std::array::from_fn(|axis| {
                    [
                        known[axis][0].clone().min(next[axis][0].clone()),
                        known[axis][1].clone().max(next[axis][1].clone()),
                    ]
                })
            })
            .unwrap_or(cell)
    }

    /// The tube's cells over `range`, in order, when its panels cover the
    /// whole range; a panel whose search failed leaves a gap.
    fn tube_cells(&self, range: &[Rational; 2]) -> Option<Vec<[[Rational; 2]; 4]>> {
        let tube = self.tube.as_ref()?;
        let mut reached = range[0].clone();
        let mut cells = Vec::new();
        for panel in tube.iter().filter(|panel| overlaps(&panel.panel, range)) {
            if panel.panel[0] > reached {
                return None;
            }
            reached = reached.max(panel.panel[1].clone());
            cells.push(panel.cell.clone());
        }
        (reached >= range[1]).then_some(cells)
    }

    /// The trace equations, their Jacobian and the graph row's rate in double
    /// intervals, for a refined piece whose coefficients are rational. Like
    /// [`Self::compiled`], the fill decides nothing.
    fn intervals(&self) -> Option<Arc<compiled::Intervals>> {
        if !self.refined {
            return None;
        }
        self.intervals
            .get_or_init(|| {
                catallax_numbers::uncounted_memo(|| {
                    let rate = self.parameter.partial(4);
                    let mut polynomials: Vec<&RealPoly> =
                        (0..4).map(|row| self.equation(row)).collect();
                    for row in 0..4 {
                        for column in 0..4 {
                            polynomials.push(self.derivative(row, column));
                        }
                    }
                    polynomials.push(&rate);
                    compiled::Intervals::new(&polynomials).map(Arc::new)
                })
            })
            .clone()
    }

    /// Boxes holding every graph point in the `start` boxes over the
    /// parameter range `t`, found in outward-rounded double intervals: each
    /// box is dropped when an equation is clear of zero over it, contracted
    /// by Krawczyk steps, and kept once it is no wider than half its steepest
    /// slope times the range, or else halved. `None` when the
    /// search outgrows its limit, reaches a box too narrow to halve, or the
    /// piece has no interval form.
    fn narrow_cells(
        &self,
        start: Vec<ParameterBox>,
        t: &[Rational; 2],
        dec: &Decider,
    ) -> Result<Option<Vec<ParameterBox>>, Refusal> {
        let Some(compiled) = self.intervals() else {
            return Ok(None);
        };
        let time = Interval::from_rational(&t[0]).hull(&Interval::from_rational(&t[1]));
        let span = time.width();
        let floor = (-16f64).exp2();
        let mut pending: Vec<[Interval; 4]> = start
            .iter()
            .rev()
            .map(|rect| {
                rect.each_ref()
                    .map(|[lo, hi]| Interval::from_rational(lo).hull(&Interval::from_rational(hi)))
            })
            .collect();
        let mut found = Vec::new();
        for _ in 0..NARROWING_BOXES {
            let Some(rect) = pending.pop() else {
                return Ok(Some(found));
            };
            dec.check_deadline()?;
            let values = with_time(&rect, time);
            let powers = compiled.powers(&values);
            if (0..4).any(|row| !compiled.eval(row, &powers).contains_zero()) {
                continue;
            }
            let Some((at, steep)) = interval_krawczyk(&compiled, rect, time) else {
                continue;
            };
            let widths = at.map(|value| value.width());
            let mut axis = 0;
            for other in 1..4 {
                if widths[other] > widths[axis] {
                    axis = other;
                }
            }
            if steep.is_some_and(|steep| widths[axis] <= (0.5 * steep * span).max(floor)) {
                let mut cell: ParameterBox =
                    std::array::from_fn(|_| [Rational::zero(), Rational::zero()]);
                for (slot, value) in cell.iter_mut().zip(&at) {
                    let (Some(lo), Some(hi)) = (
                        Rational::from_f64_exact(value.lo()),
                        Rational::from_f64_exact(value.hi()),
                    ) else {
                        return Ok(None);
                    };
                    *slot = [lo, hi];
                }
                found.push(cell);
                continue;
            }
            if widths[axis] <= floor {
                return Ok(None);
            }
            let middle = at[axis].mid();
            let (Some(low_half), Some(high_half)) = (
                Interval::new(at[axis].lo(), middle),
                Interval::new(middle, at[axis].hi()),
            ) else {
                return Ok(None);
            };
            let mut low = at;
            low[axis] = low_half;
            let mut high = at;
            high[axis] = high_half;
            pending.push(high);
            pending.push(low);
        }
        Ok(None)
    }

    /// Panels over `[0, 1]`, at most `2^-TUBE_LEVELS` wide, each with a box
    /// holding its graph points: the hull of the boxes the local search
    /// narrows round them. A panel's search starts from its parent panel's
    /// boxes, which hold its points too; the first searched level starts from
    /// the cell contracted to its own part of the range. A panel whose search
    /// fails is halved up to [`TUBE_RETRIES`] more times, and a part that
    /// still fails is left out, so queries over it use the arc's cell.
    fn build_tube(&self, dec: &Decider) -> Result<Option<Arc<[TubePanel]>>, Refusal> {
        let bits = 128.min(dec.policy().max_precision_bits);
        let ball = |range: &[Rational; 2]| {
            Ball::from_rational(&range[0], bits).hull(&Ball::from_rational(&range[1], bits))
        };
        let hull = |rects: Vec<[[Rational; 2]; 4]>| {
            rects.into_iter().reduce(|known, next| {
                std::array::from_fn(|axis| {
                    [
                        known[axis][0].clone().min(next[axis][0].clone()),
                        known[axis][1].clone().max(next[axis][1].clone()),
                    ]
                })
            })
        };
        // Parts in order, each with the boxes its search starts from and its
        // depth; `None` boxes start from the contracted cell.
        let mut pending: Vec<([Rational; 2], Option<Vec<ParameterBox>>, usize)> =
            vec![([Rational::zero(), Rational::one()], None, 0)];
        let mut panels = Vec::new();
        while let Some((range, start, depth)) = pending.pop() {
            dec.check_deadline()?;
            let middle = (&range[0] + &range[1]).mul_pow2(-1);
            let halves = [
                [middle.clone(), range[1].clone()],
                [range[0].clone(), middle],
            ];
            // The first levels only split the range: a search over a long
            // stretch of the graph needs too many boxes.
            if depth < TUBE_FIRST_SEARCH {
                for half in halves {
                    pending.push((half, None, depth + 1));
                }
                continue;
            }
            let from = match start {
                Some(boxes) => boxes,
                None => {
                    let at = self.parameters(&ball(&range), dec)?;
                    vec![at.each_ref().map(|value| [value.lo(), value.hi()])]
                }
            };
            let rects = self.narrow_cells(from.clone(), &range, dec)?;
            let narrow_enough = |rects: &[[[Rational; 2]; 4]]| {
                hull(rects.to_vec()).is_some_and(|cell| {
                    cell.iter()
                        .all(|[lo, hi]| hi - lo <= Rational::one().mul_pow2(-TUBE_WIDTH))
                })
            };
            match rects {
                Some(rects)
                    if !rects.is_empty()
                        && depth >= TUBE_LEVELS
                        && (narrow_enough(&rects) || depth >= TUBE_LEVELS + TUBE_RETRIES) =>
                {
                    panels.push(TubePanel {
                        panel: range,
                        cell: hull(rects).expect("nonempty boxes"),
                    });
                }
                Some(rects) if !rects.is_empty() => {
                    for half in halves {
                        pending.push((half, Some(rects.clone()), depth + 1));
                    }
                }
                _ if depth < TUBE_LEVELS + TUBE_RETRIES => {
                    for half in halves {
                        pending.push((half, Some(from.clone()), depth + 1));
                    }
                }
                _ => {}
            }
        }
        Ok(Some(panels.into()))
    }

    /// This piece's tube for its part `[from, to]` of the parameter, with
    /// panels moved to the part's own parameter and widened outward to
    /// rationals.
    pub(crate) fn clipped_tube(
        &self,
        from: &Real,
        to: &Real,
        dec: &mut Decider,
    ) -> Result<Option<Arc<[TubePanel]>>, Refusal> {
        let Some(tube) = &self.tube else {
            return Ok(None);
        };
        let bits = 128.min(dec.policy().max_precision_bits);
        let from = dec.enclose_at(from, bits)?;
        let width = &dec.enclose_at(to, bits)? - &from;
        let mut panels = Vec::new();
        for panel in tube.iter() {
            let ends = panel
                .panel
                .each_ref()
                .map(|value| (&Ball::from_rational(value, bits) - &from).checked_div(&width));
            let [Some(lo), Some(hi)] = ends else {
                return Ok(None);
            };
            let range = [lo.lo().max(Rational::zero()), hi.hi().min(Rational::one())];
            if range[0] <= range[1] {
                panels.push(TubePanel {
                    panel: range,
                    cell: panel.cell.clone(),
                });
            }
        }
        Ok(Some(panels.into()))
    }

    fn parameters(&self, t: &Ball, dec: &Decider) -> Result<[Ball; 4], Refusal> {
        let bits = t.precision();
        if bits > dec.policy().max_precision_bits
            || t.lo() < Rational::zero()
            || t.hi() > Rational::one()
        {
            return Err(failure(
                "the graph enclosure is outside its finite domain or precision policy",
            ));
        }
        if t.lo() == t.hi() {
            for end in 0..2 {
                if t.lo() == Rational::from_i64(end as i64) {
                    let p = self.endpoint_parameters(end);
                    return Ok([
                        dec.enclose_at(&p[0], bits)?,
                        dec.enclose_at(&p[1], bits)?,
                        dec.enclose_at(&p[2], bits)?,
                        dec.enclose_at(&p[3], bits)?,
                    ]);
                }
            }
        }
        let domain = self.start_box(&[t.lo(), t.hi()]);
        let at: [Ball; 4] = domain
            .each_ref()
            .map(|[lo, hi]| Ball::from_rational(lo, bits).hull(&Ball::from_rational(hi, bits)));
        self.contract(at, t, dec)?.map_err(failure)
    }

    /// Contracts `at` round every graph point at `t` that it holds, by
    /// coordinate and coupled interval Newton steps. The inner error names
    /// the step that proved the box holds no graph point.
    fn contract(
        &self,
        mut at: [Ball; 4],
        t: &Ball,
        dec: &Decider,
    ) -> Result<Result<[Ball; 4], &'static str>, Refusal> {
        let bits = t.precision();
        for _ in 0..bits {
            dec.check_deadline()?;
            let before = at.clone();
            let middle: [Ball; 5] = std::array::from_fn(|axis| {
                if axis < 4 {
                    Ball::from_rational(&at[axis].mid(), bits)
                } else {
                    t.clone()
                }
            });
            let all: [Ball; 5] = std::array::from_fn(|axis| {
                if axis < 4 {
                    at[axis].clone()
                } else {
                    t.clone()
                }
            });
            let residual = self.equations_at(&middle, dec)?;
            let Some(factor) = Factor::new(self.jacobian_at(&all, dec)?, dec)? else {
                for row in [3, 0, 1, 2] {
                    for axis in 0..4 {
                        if !contract::coordinate(
                            self.equation(row),
                            self.derivative(row, axis),
                            axis,
                            &mut at,
                            t,
                            dec,
                        )? {
                            return Ok(Err(
                                "coordinate Newton contraction lost its certified graph",
                            ));
                        }
                    }
                }
                if contract::unchanged(&before, &at) {
                    break;
                }
                continue;
            };
            let Some(delta) = factor.solve(residual, dec)? else {
                break;
            };
            let mut next = at.clone();
            for axis in 0..4 {
                let image = &middle[axis] - &delta[axis];
                let lo = at[axis].lo().max(image.lo());
                let hi = at[axis].hi().min(image.hi());
                if lo > hi {
                    return Ok(Err("interval Newton contraction lost its certified graph"));
                }
                next[axis] = Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits));
            }
            let unchanged = contract::unchanged(&before, &next);
            at = next;
            if unchanged {
                break;
            }
        }
        Ok(Ok(at))
    }

    /// Exact point on the selected four-parameter graph, with shared system roots.
    pub fn point_at(&self, t: &Rational, dec: &mut Decider) -> Result<Point3, Refusal> {
        if t < &Rational::zero() || t > &Rational::one() {
            return Err(failure("graph point is outside [0, 1]"));
        }
        for end in 0..2 {
            if t == &Rational::from_i64(end as i64) {
                let p = self.endpoint_parameters(end);
                return Ok(self.first().point(&[p[0].clone(), p[1].clone()]));
            }
        }
        let bounds = self.start_box(&[t.clone(), t.clone()]);
        let equations: Vec<_> = (0..4)
            .map(|row| {
                let p = self.equation(row);
                let fixed = p.substitute(4, &RealPoly::constant(5, Real::from(t.clone())));
                RealPoly::from_terms(
                    4,
                    fixed
                        .terms()
                        .into_iter()
                        .map(|(m, c)| (m.exponents()[..4].to_vec(), c))
                        .collect(),
                )
            })
            .collect();
        let bits = 128.min(dec.policy().max_precision_bits);
        let whole = self.refined;
        let root = |bounds: &[[Rational; 2]; 4], dec: &mut Decider| {
            if self.definition.reconstruct {
                // A whole-span piece reconstructs both sources' parameters, so
                // that later preimages of the point on either source are kept.
                RealPoly::simple_algebraic_root_in_reconstructed(
                    &equations,
                    bounds,
                    if whole { &[0, 1, 2, 3] } else { &[0, 1] },
                    bits,
                    dec,
                )
            } else {
                RealPoly::simple_algebraic_root_in(&equations, bounds, bits, dec)
            }
        };
        let at = match root(&bounds, dec) {
            // A whole tensor span can be too wide a box for the root
            // certificate. The pair certificate makes the graph point at `t`
            // the cell's only one, so the certificate may run on any small
            // box that holds it: search the cell for one.
            Err(error) if error.code == "numbers.root-not-certified" => self
                .narrowed_root(t, &bounds, bits, &mut |bounds, dec| root(bounds, dec), dec)?
                .ok_or(error)?,
            other => other?,
        };
        let place = [at[0].clone(), at[1].clone()];
        let point = self.first().point(&place);
        if self.refined {
            self.keep_place(&point, &at, dec)?;
        }
        Ok(point)
    }

    /// Keeps the exact parameters of a point this piece made, on each chart
    /// of either source whose closed domain is proved to hold them, so that a
    /// later preimage of the same point there needs no solve. A root found by
    /// reconstruction carries only the first source's two parameters.
    fn keep_place(&self, point: &Point3, at: &[Real], dec: &mut Decider) -> Result<(), Refusal> {
        let arc = self.arc();
        let mut sides = vec![(&self.definition.first, arc.first_chart, [&at[0], &at[1]])];
        if at.len() == 4 {
            sides.push((&self.definition.second, arc.second_chart, [&at[2], &at[3]]));
        }
        for (source, unit, place) in sides {
            // A place on a unit's border is on the neighbouring unit's charts
            // too: an original-span source offers every chart whose domain
            // meets the place's enclosure.
            let charts: Vec<&RationalPatch> = match source {
                RetainedSource::Original(original) => {
                    let bounds = [
                        dec.enclose_at(place[0], NARROW_BITS)?,
                        dec.enclose_at(place[1], NARROW_BITS)?,
                    ];
                    original
                        .atlas
                        .charts()
                        .iter()
                        .map(|chart| chart.patch())
                        .filter(|patch| {
                            (0..2).all(|axis| {
                                bounds[axis].lo() <= patch.domain()[axis][1]
                                    && patch.domain()[axis][0] <= bounds[axis].hi()
                            })
                        })
                        .collect()
                }
                _ => source.query_charts(unit).map(|(_, patch)| patch).collect(),
            };
            for patch in charts {
                let mut inside = true;
                for (value, [lo, hi]) in place.iter().zip(patch.domain()) {
                    if exact_sign(&(*value - &Real::from_rational(lo.clone())), dec)?
                        == Sign::Negative
                        || exact_sign(&(&Real::from_rational(hi.clone()) - *value), dec)?
                            == Sign::Negative
                    {
                        inside = false;
                        break;
                    }
                }
                if inside {
                    patch
                        .data
                        .placed
                        .keep(point, &Some([place[0].clone(), place[1].clone()]), dec);
                }
            }
        }
        Ok(())
    }

    /// A small box round the graph point at `t`: the boxes the contracted
    /// cell narrows to round it, each widened by `2^(-bits/2)` within the
    /// cell, go to `certify`. Its first answer is returned; `None` when none
    /// gives one.
    fn narrowed_root(
        &self,
        t: &Rational,
        cell: &[[Rational; 2]; 4],
        bits: u32,
        certify: &mut Certify<'_>,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Real>>, Refusal> {
        let parameter = Ball::from_rational(t, bits);
        let start = self.parameters(&parameter, dec)?;
        let start = vec![start.each_ref().map(|value| [value.lo(), value.hi()])];
        let Some(boxes) = self.narrow_boxes(start, &parameter, dec)? else {
            return Ok(None);
        };
        let slack = Rational::one().mul_pow2(-i64::from(bits / 2));
        for at in &boxes {
            let candidate = std::array::from_fn(|axis| {
                [
                    (&at[axis].lo() - &slack).max(cell[axis][0].clone()),
                    (&at[axis].hi() + &slack).min(cell[axis][1].clone()),
                ]
            });
            match certify(&candidate, dec) {
                Ok(at) => return Ok(Some(at)),
                Err(error) if error.code == "numbers.root-not-certified" => continue,
                Err(error) => return Err(error),
            }
        }
        Ok(None)
    }

    /// Whole-panel Taylor enclosures of the graph, not derivatives of a fit.
    pub fn taylor(&self, t: &Ball, order: usize, dec: &Decider) -> Result<Vec<[Ball; 3]>, Refusal> {
        let at = self.parameters(t, dec)?;
        self.taylor_in(&at, t, order, dec)
    }

    /// [`Self::taylor`], with enclosures that narrow as `t` does where one
    /// contraction of the piece's cell stays wide. A cell that is a whole
    /// source span can stay wide where one chart's cell does not, so such a
    /// piece always takes the narrowing path: a panel wider than
    /// `2^-WIDE_PANEL` gets its points' control-net box, and otherwise the
    /// cell is halved round the graph points over `t` as in
    /// [`Self::narrow_boxes`]. A chart's piece takes it only where its own
    /// denominator or Jacobian enclosure fails. Every graph point over `t`
    /// lies in a kept box, so the hull of their enclosures holds the graph's.
    pub fn taylor_narrowing(
        &self,
        t: &Ball,
        order: usize,
        dec: &Decider,
    ) -> Result<Vec<[Ball; 3]>, Refusal> {
        let at = self.parameters(t, dec)?;
        if !self.refined {
            match self.taylor_in(&at, t, order, dec) {
                Err(error)
                    if error.code == "intersect.patch-pair-trace-jacobian"
                        || (error.code == "intersect.patch-pair-trace"
                            && error.detail
                                == "graph homogeneous denominator needs a positive enclosure") =>
                {
                    return self.narrowed_taylor(&at, t, order, dec)?.ok_or(error);
                }
                other => return other,
            }
        }
        self.narrowed_taylor(&at, t, order, dec)?
            .ok_or_else(|| failure("the graph enclosure needs narrower parameter boxes"))
    }

    fn narrowed_taylor(
        &self,
        at: &[Ball; 4],
        t: &Ball,
        order: usize,
        dec: &Decider,
    ) -> Result<Option<Vec<[Ball; 3]>>, Refusal> {
        let range = [t.lo(), t.hi()];
        let start = match self.tube_cells(&range) {
            Some(cells) => cells,
            None => {
                // A wide panel's points need only a valid box: a sampler that
                // finds it wide halves the panel.
                if order == 0 && &range[1] - &range[0] > Rational::one().mul_pow2(-WIDE_PANEL) {
                    return Ok(self.control_box(t.precision()).map(|found| vec![found]));
                }
                vec![at.each_ref().map(|value| [value.lo(), value.hi()])]
            }
        };
        let Some(boxes) = self.narrow_boxes(start, t, dec)? else {
            return Ok(None);
        };
        let mut joined: Option<Vec<[Ball; 3]>> = None;
        for at in &boxes {
            let mut found = self.taylor_in(at, t, order, dec)?;
            if let Some(centered) = self.centered_points(at, dec)? {
                for (value, other) in found[0].iter_mut().zip(&centered) {
                    let lo = value.lo().max(other.lo());
                    let hi = value.hi().min(other.hi());
                    if lo <= hi {
                        *value = Ball::from_rational(&lo, value.precision())
                            .hull(&Ball::from_rational(&hi, value.precision()));
                    }
                }
            }
            joined = Some(match joined {
                None => found,
                Some(known) => known
                    .iter()
                    .zip(&found)
                    .map(|(a, b)| std::array::from_fn(|axis| a[axis].hull(&b[axis])))
                    .collect(),
            });
        }
        Ok(joined)
    }

    /// A box round the first surface's points over the parameter box; see
    /// [`Self::side_points`].
    fn centered_points(&self, at: &[Ball; 4], dec: &Decider) -> Result<Option<[Ball; 3]>, Refusal> {
        self.side_points(0, &[at[0].clone(), at[1].clone()], dec)
    }

    /// The source span of one side: 0 for the first source, 1 for the second.
    fn side_span(&self, side: usize) -> &Span {
        let arc = self.arc();
        if side == 0 {
            self.definition.first.span(arc.first_chart, arc.first_span)
        } else {
            self.definition
                .second
                .span(arc.second_chart, arc.second_span)
        }
    }

    /// A box round one side's surface points over a box of its parameters,
    /// in centered form: the point at the box's middle plus the derivatives
    /// over the box times the offsets. It holds every point of the box by the
    /// mean value theorem and is much tighter than evaluating the coordinates
    /// over the whole box. `None` when the weight over the box is not clear
    /// of zero or the box leaves the span.
    fn side_points(
        &self,
        side: usize,
        rect: &[Ball; 2],
        dec: &Decider,
    ) -> Result<Option<[Ball; 3]>, Refusal> {
        let span = self.side_span(side);
        if !within(rect, &span.domain) {
            return Ok(None);
        }
        let bits = rect[0].precision();
        let middle = [
            Ball::from_rational(&rect[0].mid(), bits),
            Ball::from_rational(&rect[1].mid(), bits),
        ];
        let offsets = [&rect[0] - &middle[0], &rect[1] - &middle[1]];
        let weight = span.coordinates[3].eval_ball(rect, dec)?;
        let weight_middle = span.coordinates[3].eval_ball(&middle, dec)?;
        if weight.contains_zero() || weight_middle.contains_zero() {
            return Ok(None);
        }
        let jacobian = surface_jacobian(span, rect, &weight, dec)?;
        let mut found: [Option<Ball>; 3] = [None, None, None];
        for (k, slot) in found.iter_mut().enumerate() {
            let mut point = span.coordinates[k]
                .eval_ball(&middle, dec)?
                .checked_div(&weight_middle)
                .expect("the weight is clear of zero");
            for axis in 0..2 {
                point = &point + &(&jacobian[k][axis] * &offsets[axis]);
            }
            *slot = Some(point);
        }
        Ok(Some(found.map(|value| value.expect("three coordinates"))))
    }

    /// One side's tube boxes in space, one per tube panel, kept for later
    /// queries. The fill only encloses and decides nothing, so it runs in
    /// `uncounted_memo`. `None` for a piece without a complete tube or a
    /// panel whose box cannot be enclosed.
    fn side_boxes(&self, side: usize, dec: &Decider) -> Result<Option<Arc<[[Ball; 3]]>>, Refusal> {
        if let Some(found) = self.side_boxes[side].get() {
            return Ok(found.clone());
        }
        let whole = [Rational::zero(), Rational::one()];
        let Some(cells) = self.tube_cells(&whole) else {
            return Ok(None);
        };
        let made = catallax_numbers::uncounted_memo(|| -> Result<_, Refusal> {
            let mut boxes = Vec::with_capacity(cells.len());
            for cell in &cells {
                let rect = [&cell[2 * side], &cell[2 * side + 1]].map(|[lo, hi]| {
                    Ball::from_rational(lo, NARROW_BITS).hull(&Ball::from_rational(hi, NARROW_BITS))
                });
                let Some(found) = self.side_points(side, &rect, dec)? else {
                    return Ok(None);
                };
                boxes.push(found);
            }
            Ok(Some(boxes.into()))
        })?;
        let _ = self.side_boxes[side].set(made.clone());
        Ok(made)
    }

    /// Whether one side's surface maps the parameter box one to one. With
    /// `J` the surface's Jacobian enclosed over the box and `M` a fixed
    /// left inverse of its middle, every matrix in `M J` lies within less
    /// than one of the identity in the row-sum norm, so each is regular. For
    /// two points of the convex box, `M` times their images' difference is
    /// such a matrix times their difference, so distinct points have
    /// distinct images.
    fn injective_over(
        &self,
        side: usize,
        rect: &[Ball; 2],
        dec: &Decider,
    ) -> Result<bool, Refusal> {
        let span = self.side_span(side);
        if !within(rect, &span.domain) {
            return Ok(false);
        }
        let bits = rect[0].precision();
        let weight = span.coordinates[3].eval_ball(rect, dec)?;
        if weight.contains_zero() {
            return Ok(false);
        }
        let jacobian = surface_jacobian(span, rect, &weight, dec)?;
        let middle: [[f64; 2]; 3] = jacobian
            .each_ref()
            .map(|row| row.each_ref().map(|value| value.mid().to_f64_nearest()));
        // The left inverse (J^T J)^-1 J^T of the middle, in floating point:
        // any matrix serves, a good one makes the test pass.
        let gram: [[f64; 2]; 2] = std::array::from_fn(|i| {
            std::array::from_fn(|j| (0..3).map(|k| middle[k][i] * middle[k][j]).sum())
        });
        let determinant = gram[0][0] * gram[1][1] - gram[0][1] * gram[1][0];
        if !determinant.is_normal() {
            return Ok(false);
        }
        let inverse = [
            [gram[1][1] / determinant, -gram[0][1] / determinant],
            [-gram[1][0] / determinant, gram[0][0] / determinant],
        ];
        let mut left: [[Ball; 3]; 2] = std::array::from_fn(|_| {
            std::array::from_fn(|_| Ball::from_rational(&Rational::zero(), bits))
        });
        for (i, row) in left.iter_mut().enumerate() {
            for (k, entry) in row.iter_mut().enumerate() {
                let value: f64 = (0..2).map(|j| inverse[i][j] * middle[k][j]).sum();
                let Some(value) = Rational::from_f64_exact(value) else {
                    return Ok(false);
                };
                *entry = Ball::from_rational(&value, bits);
            }
        }
        let one = Rational::one();
        for (i, row) in left.iter().enumerate() {
            let mut sum = Rational::zero();
            for j in 0..2 {
                let mut entry = Ball::from_rational(&Rational::from_i64(i64::from(i == j)), bits);
                for (k, factor) in row.iter().enumerate() {
                    entry = &entry - &(factor * &jacobian[k][j]);
                }
                sum = &sum + &entry.lo().abs().max(entry.hi().abs());
            }
            if sum >= one {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The derivatives of this piece's parameters along its graph parameter
    /// over one tube panel, from the trace system's Jacobian over the panel's
    /// cell: every graph point over the panel lies in the cell. `None` when
    /// that Jacobian is not proved regular.
    fn panel_slopes(&self, panel: &TubePanel, dec: &Decider) -> Result<Option<[Ball; 4]>, Refusal> {
        let ball = |[lo, hi]: &[Rational; 2]| {
            Ball::from_rational(lo, NARROW_BITS).hull(&Ball::from_rational(hi, NARROW_BITS))
        };
        let at: [Ball; 4] = panel.cell.each_ref().map(ball);
        let t = ball(&panel.panel);
        let jacobian = self.jacobian_over(&at, &t, dec)?;
        let Some(factor) = Factor::new(jacobian, dec)? else {
            return Ok(None);
        };
        let values: [Ball; 5] = std::array::from_fn(|axis| {
            if axis < 4 {
                at[axis].clone()
            } else {
                t.clone()
            }
        });
        let zero = Ball::from_rational(&Rational::zero(), NARROW_BITS);
        let rate = -self.rate_at(&values, dec)?;
        factor.solve([zero.clone(), zero.clone(), zero, rate], dec)
    }

    /// Boxes round this piece's points, one per tube panel; `None` for a
    /// piece without a complete tube.
    pub(crate) fn tube_boxes(&self, dec: &Decider) -> Result<Option<Arc<[[Ball; 3]]>>, Refusal> {
        self.side_boxes(0, dec)
    }

    /// A box round every point of this piece. Each chart of its first source
    /// unit that meets the arc's first cell lies within the hull of its
    /// control points, as its weights are positive. `None` when a weight is
    /// not proved positive.
    fn control_box(&self, bits: u32) -> Option<[Ball; 3]> {
        let arc = self.arc();
        let enclose = |value: &Real| -> Option<Ball> {
            let approx = value.approx();
            let lo = Rational::from_f64_exact(approx.lo())?;
            let hi = Rational::from_f64_exact(approx.hi())?;
            Some(Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits)))
        };
        let mut found: Option<[Ball; 3]> = None;
        for (_, patch) in self.definition.first.query_charts(arc.first_chart) {
            let domain = patch.domain();
            if (0..2).any(|axis| {
                domain[axis][1] < arc.first_cell[axis][0]
                    || arc.first_cell[axis][1] < domain[axis][0]
            }) {
                continue;
            }
            let carrier = patch.carrier();
            if carrier
                .weights()
                .iter()
                .any(|weight| weight.approx().lo() <= 0.0)
            {
                return None;
            }
            for point in carrier.controls() {
                let next = [enclose(&point.x)?, enclose(&point.y)?, enclose(&point.z)?];
                found = Some(match found {
                    None => next,
                    Some(known) => std::array::from_fn(|axis| known[axis].hull(&next[axis])),
                });
            }
        }
        found
    }

    /// Boxes inside `start` that hold every graph point over `t` in it: a
    /// box whose equations exclude zero is dropped, and the others are
    /// contracted round those points and halved until the Jacobian is strict
    /// and each is no wider than four times the parameters' slope times the
    /// width of `t`, or `2^(-bits/4)` when that is wider. `None` when the
    /// boxes outgrow their limit.
    fn narrow_boxes(
        &self,
        start: Vec<[[Rational; 2]; 4]>,
        t: &Ball,
        dec: &Decider,
    ) -> Result<Option<Vec<[Ball; 4]>>, Refusal> {
        // The search needs boxes, not digits: it runs at `NARROW_BITS`.
        let narrow = NARROW_BITS.min(t.precision());
        let t = &Ball::from_rational(&t.lo(), narrow).hull(&Ball::from_rational(&t.hi(), narrow));
        let floor = Rational::one().mul_pow2(-i64::from(t.precision() / 4));
        let span = t.hi() - t.lo();
        let mut pending = start;
        pending.reverse();
        let mut found = Vec::new();
        for _ in 0..NARROWING_BOXES {
            let Some(rect) = pending.pop() else {
                return Ok(Some(found));
            };
            dec.check_deadline()?;
            // A box whose Jacobian is not strict is halved without contracting:
            // coordinate steps on a wide box converge slowly.
            let Some((at, slopes)) = self.narrowed(&rect, t, dec)? else {
                continue;
            };
            let narrow = slopes.map(|slopes| {
                let steep = slopes
                    .iter()
                    .map(|slope| slope.lo().abs().max(slope.hi().abs()))
                    .max()
                    .expect("four parameters");
                (&(&steep * &span) * &Rational::from_i64(4)).max(floor.clone())
            });
            // Contraction stays inside the box it was given.
            let rect: [[Rational; 2]; 4] = std::array::from_fn(|axis| {
                [
                    at[axis].lo().max(rect[axis][0].clone()),
                    at[axis].hi().min(rect[axis][1].clone()),
                ]
            });
            let widths = rect.each_ref().map(|[lo, hi]| hi - lo);
            let mut axis = 0;
            for other in 1..4 {
                if widths[other] > widths[axis] {
                    axis = other;
                }
            }
            if narrow.is_some_and(|narrow| widths[axis] <= narrow) {
                found.push(at);
                continue;
            }
            if widths[axis] <= floor {
                return Ok(None);
            }
            let middle = (&rect[axis][0] + &rect[axis][1]).mul_pow2(-1);
            let mut low = rect.clone();
            low[axis][1] = middle.clone();
            let mut high = rect;
            high[axis][0] = middle;
            pending.push(high);
            pending.push(low);
        }
        Ok(None)
    }

    /// `rect` as balls, contracted round the graph points over `t` it holds
    /// by Krawczyk steps, with the parameters' slopes there when its Jacobian
    /// is strict. `None` when it is proved to hold none.
    fn narrowed(
        &self,
        rect: &[[Rational; 2]; 4],
        t: &Ball,
        dec: &Decider,
    ) -> Result<Option<Narrowed>, Refusal> {
        let bits = t.precision();
        let at: [Ball; 4] = rect
            .each_ref()
            .map(|[lo, hi]| Ball::from_rational(lo, bits).hull(&Ball::from_rational(hi, bits)));
        let values: [Ball; 5] = std::array::from_fn(|axis| {
            if axis < 4 {
                at[axis].clone()
            } else {
                t.clone()
            }
        });
        if self
            .equations_at(&values, dec)?
            .iter()
            .any(|value| !value.contains_zero())
        {
            return Ok(None);
        }
        let Some((at, jacobian)) = self.krawczyk(at, t, dec)? else {
            return Ok(None);
        };
        let Some(factor) = Factor::new(jacobian, dec)? else {
            return Ok(Some((at, None)));
        };
        // Only the graph row holds `t`: its derivative there is the
        // right-hand side of the slopes.
        let values: [Ball; 5] = std::array::from_fn(|axis| {
            if axis < 4 {
                at[axis].clone()
            } else {
                t.clone()
            }
        });
        let zero = Ball::from_rational(&Rational::zero(), bits);
        let rate = -self.rate_at(&values, dec)?;
        let slopes = factor.solve([zero.clone(), zero.clone(), zero, rate], dec)?;
        Ok(Some((at, slopes)))
    }

    /// Krawczyk steps on `at` for every `t` in the ball: each intersects the
    /// box with its Krawczyk image, which holds every graph point in the box.
    /// The steps stop when one shrinks the box by less than an eighth. `None`
    /// when a step leaves nothing of the box; otherwise the box and its
    /// Jacobian.
    fn krawczyk(
        &self,
        mut at: [Ball; 4],
        t: &Ball,
        dec: &Decider,
    ) -> Result<Option<Contracted>, Refusal> {
        let bits = t.precision();
        let widest = |at: &[Ball; 4]| {
            at.iter()
                .map(|value| value.hi() - value.lo())
                .max()
                .expect("four parameters")
        };
        let mut jacobian = self.jacobian_over(&at, t, dec)?;
        for _ in 0..16 {
            dec.check_deadline()?;
            let before = widest(&at);
            let Some(image) = self.krawczyk_image(&at, t, &jacobian, dec)? else {
                break;
            };
            let mut next = at.clone();
            for row in 0..4 {
                let lo = image[row].lo().max(at[row].lo());
                let hi = image[row].hi().min(at[row].hi());
                if lo > hi {
                    return Ok(None);
                }
                next[row] = Ball::from_rational(&lo, bits).hull(&Ball::from_rational(&hi, bits));
            }
            at = next;
            jacobian = self.jacobian_over(&at, t, dec)?;
            if widest(&at) * Rational::from_i64(8) > before * Rational::from_i64(7) {
                break;
            }
        }
        Ok(Some((at, jacobian)))
    }

    /// The Jacobian of the trace system over a box and every `t` in the ball.
    fn jacobian_over(
        &self,
        at: &[Ball; 4],
        t: &Ball,
        dec: &Decider,
    ) -> Result<[[Ball; 4]; 4], Refusal> {
        let all: [Ball; 5] = std::array::from_fn(|axis| {
            if axis < 4 {
                at[axis].clone()
            } else {
                t.clone()
            }
        });
        self.jacobian_at(&all, dec)
    }

    /// With `y` an approximate inverse of the middle of `jacobian`, the
    /// Krawczyk image `m - y f(m, t) + (1 - y J) (at - m)` of the box round its
    /// middle `m`. It holds every graph point in `at` over `t`, whatever
    /// `y` is, by the mean value theorem; when it lies inside `at`, every
    /// `t` has exactly one graph point in `at`. `None` when no inverse is
    /// found.
    fn krawczyk_image(
        &self,
        at: &[Ball; 4],
        t: &Ball,
        jacobian: &[[Ball; 4]; 4],
        dec: &Decider,
    ) -> Result<Option<[Ball; 4]>, Refusal> {
        let bits = t.precision();
        let Some(inverse) = approximate_inverse(jacobian) else {
            return Ok(None);
        };
        let y: [[Ball; 4]; 4] =
            inverse.map(|row| row.map(|value| Ball::from_rational(&value, bits)));
        let middle: [Rational; 4] = std::array::from_fn(|axis| at[axis].mid());
        let point: [Ball; 5] = std::array::from_fn(|axis| {
            if axis < 4 {
                Ball::from_rational(&middle[axis], bits)
            } else {
                t.clone()
            }
        });
        let residual = self.equations_at(&point, dec)?;
        let offsets: [Ball; 4] =
            std::array::from_fn(|axis| &at[axis] - &Ball::from_rational(&middle[axis], bits));
        let mut image: [Ball; 4] =
            std::array::from_fn(|axis| Ball::from_rational(&middle[axis], bits));
        for row in 0..4 {
            for column in 0..4 {
                image[row] = &image[row] - &(&y[row][column] * &residual[column]);
                // (1 - y J) row, applied to the offsets.
                let mut entry = if row == column {
                    Ball::from_rational(&Rational::one(), bits)
                } else {
                    Ball::from_rational(&Rational::zero(), bits)
                };
                for inner in 0..4 {
                    entry = &entry - &(&y[row][inner] * &jacobian[inner][column]);
                }
                image[row] = &image[row] + &(&entry * &offsets[column]);
            }
        }
        Ok(Some(image))
    }

    fn taylor_in(
        &self,
        at: &[Ball; 4],
        t: &Ball,
        order: usize,
        dec: &Decider,
    ) -> Result<Vec<[Ball; 3]>, Refusal> {
        let bits = t.precision();
        let zero = || Ball::from_rational(&Rational::zero(), bits);
        let parameters = self.parameter_series(at, t, order, dec)?;
        let homogeneous: Vec<_> = self
            .first()
            .coordinates
            .iter()
            .map(|p| series(p, &parameters[..2], order, bits, dec))
            .collect::<Result<_, _>>()?;
        let mut result: Vec<[Ball; 3]> = Vec::with_capacity(order + 1);
        for n in 0..=order {
            let mut xyz = std::array::from_fn(|_| zero());
            for axis in 0..3 {
                let mut numerator = homogeneous[axis][n].clone();
                for k in 1..=n {
                    numerator = &numerator - &(&homogeneous[3][k] * &result[n - k][axis]);
                }
                xyz[axis] = numerator.checked_div(&homogeneous[3][0]).ok_or_else(|| {
                    failure("graph homogeneous denominator needs a positive enclosure")
                })?;
            }
            result.push(xyz);
        }
        Ok(result)
    }

    /// Taylor coefficients of the four parameters, then `t`, over the panel.
    fn parameter_series(
        &self,
        at: &[Ball; 4],
        t: &Ball,
        order: usize,
        dec: &Decider,
    ) -> Result<[Vec<Ball>; 5], Refusal> {
        let bits = t.precision();
        let zero = || Ball::from_rational(&Rational::zero(), bits);
        let mut parameters: [Vec<Ball>; 5] = std::array::from_fn(|axis| {
            let mut row = vec![zero(); order + 1];
            row[0] = if axis < 4 {
                at[axis].clone()
            } else {
                t.clone()
            };
            row
        });
        if order > 0 {
            parameters[4][1] = Ball::from_rational(&Rational::one(), bits);
            let all: [Ball; 5] = std::array::from_fn(|axis| {
                if axis < 4 {
                    at[axis].clone()
                } else {
                    t.clone()
                }
            });
            let factor = Factor::new(self.jacobian_at(&all, dec)?, dec)?.ok_or_else(|| {
                Refusal::new(
                    "intersect.patch-pair-trace-jacobian",
                    "the graph panel needs a strict interval Jacobian enclosure",
                )
            })?;
            for n in 1..=order {
                let coefficient = |row| -> Result<Ball, Refusal> {
                    Ok(-series(self.equation(row), &parameters, n, bits, dec)?
                        .pop()
                        .expect("nonempty series"))
                };
                let residual = [
                    coefficient(0)?,
                    coefficient(1)?,
                    coefficient(2)?,
                    coefficient(3)?,
                ];
                let values = factor.solve(residual, dec)?.ok_or_else(|| {
                    Refusal::new(
                        "intersect.patch-pair-trace-jacobian",
                        "the graph panel needs a strict interval Jacobian enclosure",
                    )
                })?;
                for axis in 0..4 {
                    parameters[axis][n] = values[axis].clone();
                }
            }
        }
        Ok(parameters)
    }
}

/// An approximate inverse of the middles of a ball matrix, by Gauss-Jordan
/// elimination in hardware arithmetic. It only preconditions Krawczyk
/// steps, whose enclosure holds for any matrix. `None` when a pivot
/// vanishes or a value is not finite.
fn approximate_inverse(matrix: &[[Ball; 4]; 4]) -> Option<[[Rational; 4]; 4]> {
    let mut a: [[f64; 8]; 4] = std::array::from_fn(|row| {
        std::array::from_fn(|column| {
            if column < 4 {
                matrix[row][column].mid().to_f64_nearest()
            } else if column - 4 == row {
                1.0
            } else {
                0.0
            }
        })
    });
    for column in 0..4 {
        let pivot =
            (column..4).max_by(|&p, &q| a[p][column].abs().total_cmp(&a[q][column].abs()))?;
        if !a[pivot][column].is_normal() {
            return None;
        }
        a.swap(column, pivot);
        let scale = a[column][column];
        for value in &mut a[column] {
            *value /= scale;
        }
        for row in 0..4 {
            if row != column {
                let factor = a[row][column];
                let pivot_row = a[column];
                for (value, source) in a[row].iter_mut().zip(pivot_row) {
                    *value -= factor * source;
                }
            }
        }
    }
    let mut inverse: [[Rational; 4]; 4] =
        std::array::from_fn(|_| std::array::from_fn(|_| Rational::zero()));
    for (row, values) in inverse.iter_mut().enumerate() {
        for (column, value) in values.iter_mut().enumerate() {
            *value = Rational::from_f64_exact(a[row][column + 4])?;
        }
    }
    Some(inverse)
}

/// One interval factorization for all Taylor right-hand sides on a panel.
/// Strict pivots cover every matrix in the original interval box.
struct Factor {
    upper: [[Ball; 4]; 4],
    multipliers: [[Option<Ball>; 4]; 4],
    pivots: [usize; 4],
}

impl Factor {
    // Prefer the narrowest relative interval, not the first nonzero entry.
    // In particular, keep a pinned graph-coordinate row ahead of a wide
    // nonlinear surface row. Cross products compare ratios exactly.
    fn pivot(a: &[[Ball; 4]; 4], column: usize) -> Option<usize> {
        let mut best: Option<(usize, Rational, Rational)> = None;
        for (row, values) in a.iter().enumerate().skip(column) {
            let value = &values[column];
            if value.contains_zero() {
                continue;
            }
            let lo = value.lo();
            let hi = value.hi();
            let width = &hi - &lo;
            let margin = if lo.sign() == Sign::Positive {
                lo
            } else {
                -&hi
            };
            if best
                .as_ref()
                .is_none_or(|(_, old_width, old_margin)| &width * old_margin < old_width * &margin)
            {
                best = Some((row, width, margin));
            }
        }
        best.map(|(row, _, _)| row)
    }

    fn new(mut a: [[Ball; 4]; 4], dec: &Decider) -> Result<Option<Self>, Refusal> {
        let mut multipliers: [[Option<Ball>; 4]; 4] =
            std::array::from_fn(|_| std::array::from_fn(|_| None));
        let mut pivots = [0; 4];
        for column in 0..4 {
            dec.check_deadline()?;
            let Some(pivot) = Self::pivot(&a, column) else {
                return Ok(None);
            };
            pivots[column] = pivot;
            a.swap(column, pivot);
            let (leading, trailing) = a.split_at_mut(column + 1);
            let pivot_row = &leading[column];
            for (offset, values) in trailing.iter_mut().enumerate() {
                let Some(scale) = values[column].checked_div(&pivot_row[column]) else {
                    return Ok(None);
                };
                for (target, source) in values.iter_mut().zip(pivot_row).skip(column + 1) {
                    *target = &*target - &(&scale * source);
                }
                multipliers[column + 1 + offset][column] = Some(scale);
            }
        }
        Ok(Some(Self {
            upper: a,
            multipliers,
            pivots,
        }))
    }

    fn solve(&self, mut b: [Ball; 4], dec: &Decider) -> Result<Option<[Ball; 4]>, Refusal> {
        for column in 0..4 {
            dec.check_deadline()?;
            b.swap(column, self.pivots[column]);
            for row in column + 1..4 {
                let scale = self.multipliers[row][column]
                    .as_ref()
                    .expect("retained elimination step");
                b[row] = &b[row] - &(scale * &b[column]);
            }
        }
        for row in (0..4).rev() {
            let mut value = b[row].clone();
            for (coefficient, solved) in self.upper[row].iter().zip(&b).skip(row + 1) {
                value = &value - &(coefficient * solved);
            }
            let Some(value) = value.checked_div(&self.upper[row][row]) else {
                return Ok(None);
            };
            b[row] = value;
        }
        Ok(Some(b))
    }
}

/// Whether a box of balls lies in a closed parameter domain.
fn within(rect: &[Ball; 2], domain: &Domain) -> bool {
    rect.iter()
        .zip(domain)
        .all(|(value, [lo, hi])| &value.lo() >= lo && &value.hi() <= hi)
}

/// The surface's 3 by 2 Jacobian over a parameter box, by the quotient rule
/// on its homogeneous coordinates, given its weight over the box.
fn surface_jacobian(
    span: &Span,
    rect: &[Ball; 2],
    weight: &Ball,
    dec: &Decider,
) -> Result<[[Ball; 2]; 3], Refusal> {
    let square = weight.square();
    let weight_rates = [
        span.first[0][3].eval_ball(rect, dec)?,
        span.first[1][3].eval_ball(rect, dec)?,
    ];
    let mut rows: [[Option<Ball>; 2]; 3] = Default::default();
    for (k, row) in rows.iter_mut().enumerate() {
        let value = span.coordinates[k].eval_ball(rect, dec)?;
        for (axis, slot) in row.iter_mut().enumerate() {
            let rate = span.first[axis][k].eval_ball(rect, dec)?;
            *slot = Some(
                (&(&rate * weight) - &(&value * &weight_rates[axis]))
                    .checked_div(&square)
                    .expect("the weight is clear of zero"),
            );
        }
    }
    Ok(rows.map(|row| row.map(|value| value.expect("two rates"))))
}

/// A box of the four source parameters with the graph parameter's range.
fn with_time(at: &[Interval; 4], time: Interval) -> [Interval; 5] {
    std::array::from_fn(|axis| if axis < 4 { at[axis] } else { time })
}

/// The trace system's Jacobian over a box and range, in intervals.
fn interval_jacobian(
    compiled: &compiled::Intervals,
    at: &[Interval; 4],
    time: Interval,
) -> [[Interval; 4]; 4] {
    let powers = compiled.powers(&with_time(at, time));
    std::array::from_fn(|row| {
        std::array::from_fn(|column| compiled.eval(4 + 4 * row + column, &powers))
    })
}

/// Krawczyk steps on `at` for every graph parameter in `time`, in
/// intervals: with `y` an approximate inverse of the middle Jacobian, each
/// step intersects the box with `m - y f(m, t) + (1 - y J)(at - m)`, which
/// holds every graph point in the box by the mean value theorem. The steps
/// stop when one shrinks the box by less than an eighth. `None` when a step
/// leaves nothing. Otherwise the box and, when `q = |1 - y J|` is below one
/// in the row-sum norm, a bound on the parameters' slopes along the graph:
/// they solve `J s = -r`, `r` the graph row's rate, so `|s| <= |y r| / (1 - q)`.
fn interval_krawczyk(
    compiled: &compiled::Intervals,
    mut at: [Interval; 4],
    time: Interval,
) -> Option<([Interval; 4], Option<f64>)> {
    let widest = |at: &[Interval; 4]| at.iter().map(Interval::width).fold(0.0, f64::max);
    let zero = Interval::point(0.0).expect("finite");
    let one = Interval::point(1.0).expect("finite");
    let mut steep = None;
    for _ in 0..16 {
        let before = widest(&at);
        let jacobian = interval_jacobian(compiled, &at, time);
        let middle: [[f64; 4]; 4] = jacobian.map(|row| row.map(|value| value.mid()));
        let Some(y) = double_inverse(&middle) else {
            return Some((at, None));
        };
        let y: [[Interval; 4]; 4] =
            y.map(|row| row.map(|value| Interval::point(value).unwrap_or(Interval::entire())));
        let centre: [Interval; 4] = at.map(|value| Interval::point(value.mid()).expect("finite"));
        let powers = compiled.powers(&with_time(&centre, time));
        let residual: [Interval; 4] = std::array::from_fn(|row| compiled.eval(row, &powers));
        let mut contraction = 0.0f64;
        let mut image = centre;
        for row in 0..4 {
            let mut norm = 0.0f64;
            for column in 0..4 {
                image[row] = image[row] - y[row][column] * residual[column];
                let mut entry = if row == column { one } else { zero };
                for inner in 0..4 {
                    entry = entry - y[row][inner] * jacobian[inner][column];
                }
                norm += entry.lo().abs().max(entry.hi().abs());
                image[row] = image[row] + entry * (at[column] - centre[column]);
            }
            contraction = contraction.max(norm);
        }
        let mut next = at;
        for row in 0..4 {
            let lo = image[row].lo().max(at[row].lo());
            let hi = image[row].hi().min(at[row].hi());
            if lo > hi {
                return None;
            }
            next[row] = Interval::new(lo, hi)?;
        }
        steep = (contraction < 1.0).then(|| {
            let powers = compiled.powers(&with_time(&at, time));
            let rate = compiled.eval(20, &powers);
            let rate = rate.lo().abs().max(rate.hi().abs());
            let column = (0..4)
                .map(|row| {
                    let entry = y[row][3];
                    entry.lo().abs().max(entry.hi().abs())
                })
                .fold(0.0, f64::max);
            // Rounded up: the bound only decides when a box is small enough.
            (column * rate / (1.0 - contraction)).next_up()
        });
        at = next;
        if widest(&at) * 8.0 > before * 7.0 {
            break;
        }
    }
    Some((at, steep))
}

/// The inverse of a double matrix by Gauss-Jordan elimination with partial
/// pivoting, or `None` for a pivot that vanishes or is not finite.
fn double_inverse(matrix: &[[f64; 4]; 4]) -> Option<[[f64; 4]; 4]> {
    let mut a = *matrix;
    let mut inverse = [[0.0; 4]; 4];
    for (index, row) in inverse.iter_mut().enumerate() {
        row[index] = 1.0;
    }
    for column in 0..4 {
        let pivot =
            (column..4).max_by(|&i, &j| a[i][column].abs().total_cmp(&a[j][column].abs()))?;
        if !a[pivot][column].is_normal() {
            return None;
        }
        a.swap(column, pivot);
        inverse.swap(column, pivot);
        let scale = a[column][column];
        for k in 0..4 {
            a[column][k] /= scale;
            inverse[column][k] /= scale;
        }
        for row in 0..4 {
            if row != column {
                let factor = a[row][column];
                for k in 0..4 {
                    a[row][k] -= factor * a[column][k];
                    inverse[row][k] -= factor * inverse[column][k];
                }
            }
        }
    }
    inverse
        .iter()
        .flatten()
        .all(|value| value.is_finite())
        .then_some(inverse)
}
