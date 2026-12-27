//! Complete regular zero sets of a cut equation in patch parameters.

use super::*;

mod hits;
pub use hits::SectionHits;
mod germ;
mod row;
pub use row::RowCrossing;
mod tube;
pub use tube::{SectionBranchApproximation, SectionCandidate};
mod trace;
pub use trace::{SectionModel, SectionTracePiece};
mod contact;

/// Counts for the candidate-independent complete cell search.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SectionSearch {
    /// Cells certified to contain no zero.
    pub empty_cells: usize,
    /// Cells certified to contain exactly one regular arc.
    pub arc_cells: usize,
    /// Cells whose only zeros are retained isolated corner contacts.
    pub contact_cells: usize,
    /// Deepest binary split, counted from each knot span.
    pub depth: u32,
    /// Deterministic decision work, including exact boundary roots and joins.
    pub work: u64,
}

#[derive(Clone, Debug, catallax_numbers::Transfer)]
struct ArcCell {
    chart: usize,
    span: usize,
    domain: Domain,
    solved: usize,
    ends: [[Real; 2]; 2],
}

/// One exact connected regular component, selected by its ordered cell cover.
/// The fitted candidate is never used as the geometric definition.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct PatchSectionBranch {
    charts: Arc<[RationalPatch]>,
    surface: SectionSurface,
    cells: Arc<[ArcCell]>,
    closed: bool,
    /// The charts and the cutting surface before a motion with coordinates that
    /// are not rational. The cut has one equation in the parameters before and
    /// after it, and its coefficients are plain numbers only there.
    #[transfer(skip)]
    unmoved: Option<Arc<(Arc<[RationalPatch]>, SectionSurface)>>,
    /// Where the branch has already placed a point, shared by its clones.
    #[transfer(skip)]
    placed: Arc<crate::rational_patch::Placed<Place>>,
}

/// The cell that holds a point, the point's traversal fraction there and its
/// chart parameters: what [`PatchSectionBranch::locate`] finds.
type Place = (usize, Real, Option<[Real; 2]>);

/// A Bezier net's degrees and homogeneous controls.
pub(crate) type CellNet = ([usize; 2], Vec<[Real; 4]>);

impl PatchSectionBranch {
    pub(crate) fn same_definition(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.cells, &other.cells) && Arc::ptr_eq(&self.charts, &other.charts)
    }
    /// The image under a rigid motion. The branch is a zero set in the chart
    /// parameters, and the motion moves the chart and the cutting surface
    /// together, so the certified cells and their ends hold unchanged.
    pub(crate) fn moved(&self, mover: &mut crate::Mover<'_>) -> Self {
        Self {
            charts: self.charts.iter().map(|chart| mover.patch(chart)).collect(),
            surface: self.surface.mapped(mover.map()),
            cells: self.cells.clone(),
            closed: self.closed,
            unmoved: if mover.map().rational_matrix().is_some() {
                self.unmoved.clone()
            } else {
                self.unmoved
                    .clone()
                    .or_else(|| Some(Arc::new((self.charts.clone(), self.surface.clone()))))
            },
            // Places are found from points in space, which moved.
            placed: Arc::default(),
        }
    }
    /// Each cell's homogeneous Bezier net, its chart restricted to the cell,
    /// with the net's degrees. The branch lies in the union of these patches.
    pub(crate) fn cell_nets(&self, dec: &mut Decider) -> Result<Vec<CellNet>, Refusal> {
        self.cells
            .iter()
            .map(|cell| {
                let carrier = self.charts[cell.chart].carrier();
                let bounds = cell.domain.each_ref().map(|[lo, hi]| [lo, hi]);
                carrier
                    .span_bezier_controls_on(self.span(cell).indices, bounds, dec)
                    .map(|controls| (carrier.degrees(), controls))
            })
            .collect()
    }
    /// The chart holding a point of the branch and the point's parameters
    /// there. `None` for a point off the branch.
    pub fn parameters_of(
        &self,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<Option<(usize, [Real; 2])>, Refusal> {
        let Some((index, fraction, at)) = self.locate(point, dec)? else {
            return Ok(None);
        };
        let cell = &self.cells[index];
        let at = match at {
            Some(at) => at,
            None => cell.ends[usize::from(exact_sign(&fraction, dec)? != Sign::Zero)].clone(),
        };
        Ok(Some((cell.chart, at)))
    }
    /// Exact carrier charts retained beside the branch selector. A single
    /// patch is one chart; a joined atlas keeps every chart of its face, in
    /// the source's own parameters.
    pub fn charts(&self) -> &[RationalPatch] {
        &self.charts
    }

    /// Whether every knot span visited by the branch has rational homogeneous
    /// coefficients. A clipped edge may start anywhere on the branch.
    pub fn spans_are_rational(&self) -> bool {
        self.cells.iter().all(|cell| {
            self.span(cell)
                .coordinates
                .iter()
                .all(|p| p.rational().is_some())
        })
    }

    /// Ordered graph cells, as `(chart index, solved axis, UV bounds, ends)`.
    /// All parameters are in the retained chart's knot coordinates.
    #[allow(clippy::type_complexity)]
    pub fn display_cells(
        &self,
    ) -> impl Iterator<Item = (usize, usize, &[[Rational; 2]; 2], &[[Real; 2]; 2])> {
        self.cells
            .iter()
            .map(|cell| (cell.chart, cell.solved, &cell.domain, &cell.ends))
    }
    fn span(&self, cell: &ArcCell) -> &Span {
        &self.charts[cell.chart].data.spans[cell.span]
    }
    /// The cut's equation in the parameters of a chart of one span.
    pub(crate) fn chart_equation(&self, chart: usize) -> Option<RealPoly> {
        (self.charts[chart].data.spans.len() == 1).then(|| self.cut_on(chart, 0))
    }
    /// The cut's equation in the parameters of a span.
    fn cut_on(&self, chart: usize, span: usize) -> RealPoly {
        let (charts, surface) = match self.unmoved.as_deref() {
            Some((charts, surface)) => (charts, surface),
            None => (&self.charts, &self.surface),
        };
        surface.equation(&charts[chart].data.spans[span])
    }
    /// Exact cutting surface.
    pub fn surface(&self) -> &SectionSurface {
        &self.surface
    }
    /// Whether the exact endpoint graph is a cycle.
    pub fn is_closed(&self) -> bool {
        self.closed
    }
    /// Endpoints of an open component, or its common seam point when closed.
    pub fn endpoints(&self) -> [Point3; 2] {
        let last = self.cells.last().unwrap();
        [
            self.span(&self.cells[0]).point(&self.cells[0].ends[0]),
            self.span(last).point(&last.ends[1]),
        ]
    }
    /// Parameter endpoints of the retained component.
    pub fn parameter_endpoints(&self) -> [[Real; 2]; 2] {
        [
            self.cells[0].ends[0].clone(),
            self.cells.last().unwrap().ends[1].clone(),
        ]
    }
    /// Exact cell-join witnesses in traversal order, including the first end.
    pub fn witnesses(&self) -> impl Iterator<Item = Point3> + '_ {
        self.cells
            .iter()
            .map(|cell| self.span(cell).point(&cell.ends[0]))
    }
    /// Reverse the natural traversal without changing the point set.
    pub fn reversed(&self) -> Self {
        let cells = self
            .cells
            .iter()
            .rev()
            .cloned()
            .map(|mut c| {
                c.ends.swap(0, 1);
                c
            })
            .collect::<Vec<_>>();
        Self {
            cells: cells.into(),
            // Cell numbers change with the traversal, so no place carries over.
            placed: Arc::default(),
            ..self.clone()
        }
    }
    /// Whether the retained traversal follows surface-normal cross
    /// patch-normal. The cutting surface's normal is its equation gradient.
    pub fn follows_surface_first(&self, dec: &mut Decider) -> Result<bool, Refusal> {
        let cell = &self.cells[0];
        let equation = self.cut_on(cell.chart, cell.span);
        let derivative = equation.partial(cell.solved).eval_real(&cell.ends[0]);
        let delta = &cell.ends[1][1 - cell.solved] - &cell.ends[0][1 - cell.solved];
        let sense = exact_sign(&(&derivative * &delta), dec)?;
        if sense == Sign::Zero {
            return Err(failure(
                "a regular branch needs a nonzero pair-normal orientation",
            ));
        }
        Ok((sense == Sign::Positive) == (cell.solved == 1))
    }
    /// The cell holding a point, its traversal fraction there and, away from
    /// exact cell ends, its chart parameters.
    fn locate(&self, point: &Point3, dec: &mut Decider) -> Result<Option<Place>, Refusal> {
        if let Some(place) = self.placed.get(point, dec)? {
            return Ok(Some(place));
        }
        let place = self.locate_anew(point, dec)?;
        if let Some(place) = &place {
            self.placed.keep(point, place, dec);
        }
        Ok(place)
    }
    /// Whether `point` is `end`. Two points that enclosures tell apart need no
    /// decision.
    fn is_end(end: &Point3, point: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        let gap = end.minus(point);
        if [&gap.x, &gap.y, &gap.z]
            .into_iter()
            .any(|value| value.approx().sign().is_some())
        {
            return Ok(false);
        }
        Ok(exact_sign(&gap.norm_squared(), dec)? == Sign::Zero)
    }
    /// The points in traversal order, each with what came with it. A closed
    /// component starts at its seam.
    pub fn in_order<T>(
        &self,
        points: Vec<(Point3, T)>,
        dec: &mut Decider,
    ) -> Result<Vec<(Point3, T)>, Refusal> {
        let mut found: Vec<(usize, Real, (Point3, T))> = Vec::with_capacity(points.len());
        for (point, with) in points {
            let (cell, fraction, _) = self
                .locate(&point, dec)?
                .ok_or_else(|| failure("order point is outside the patch branch"))?;
            let mut at = found.len();
            while at > 0 {
                let (before, reached, _) = &found[at - 1];
                if *before < cell
                    || *before == cell && exact_sign(&(&fraction - reached), dec)? != Sign::Negative
                {
                    break;
                }
                at -= 1;
            }
            found.insert(at, (cell, fraction, (point, with)));
        }
        Ok(found.into_iter().map(|(_, _, point)| point).collect())
    }
    fn locate_anew(&self, point: &Point3, dec: &mut Decider) -> Result<Option<Place>, Refusal> {
        for (i, cell) in self.cells.iter().enumerate() {
            let span = self.span(cell);
            for (end, parameters) in cell.ends.iter().enumerate() {
                if Self::is_end(&span.point(parameters), point, dec)? {
                    return Ok(Some((i, Real::from_i64(end as i64), None)));
                }
            }
        }
        if exact_sign(&self.surface.value_at(point), dec)? != Sign::Zero {
            return Ok(None);
        }
        for (chart, patch) in self.charts.iter().enumerate() {
            if self.cells.iter().all(|cell| cell.chart != chart) {
                continue;
            }
            // A chart whose control box misses the point does not hold it.
            if patch.controls_miss(point) {
                continue;
            }
            let Some(at) = patch.parameters_at(point, dec)? else {
                continue;
            };
            for (i, cell) in self.cells.iter().enumerate() {
                if cell.chart == chart && contains(&cell.domain, &at, dec)? {
                    let axis = 1 - cell.solved;
                    let t = (&at[axis] - &cell.ends[0][axis])
                        / (&cell.ends[1][axis] - &cell.ends[0][axis]);
                    return Ok(Some((i, t, Some(at))));
                }
            }
        }
        Ok(None)
    }
    /// A point of the component strictly after `a` and before `b` in its
    /// traversal, which wraps round on a closed component. The cut equation
    /// is solved at a rational value of one cell's free parameter between
    /// theirs, so no second surface is cut. `None` when `a` and `b` are one
    /// point, lie off the component, or no such value is found.
    pub fn between(
        &self,
        a: &Point3,
        b: &Point3,
        dec: &mut Decider,
    ) -> Result<Option<Point3>, Refusal> {
        let (Some(mut from), Some(mut to)) = (self.locate(a, dec)?, self.locate(b, dec)?) else {
            return Ok(None);
        };
        let later = if from.0 != to.0 {
            from.0 > to.0
        } else {
            match exact_sign(&(&from.1 - &to.1), dec)? {
                Sign::Positive => true,
                Sign::Negative => false,
                Sign::Zero => return Ok(None),
            }
        };
        if later && !self.closed {
            std::mem::swap(&mut from, &mut to);
        }
        // Exact cell ends come back with no parameters and a fraction of 0 or 1.
        let at_end = |place: &(usize, Real, Option<[Real; 2]>), end: i64| {
            place.2.is_none() && place.1.rational_ref() == Some(&Rational::from_i64(end))
        };
        let free = |place: &(usize, Real, Option<[Real; 2]>)| {
            let cell = &self.cells[place.0];
            let axis = 1 - cell.solved;
            match &place.2 {
                Some(at) => at[axis].clone(),
                None => cell.ends[usize::from(at_end(place, 1))][axis].clone(),
            }
        };
        let whole = |index: usize| {
            let cell = &self.cells[index];
            let axis = 1 - cell.solved;
            (
                index,
                cell.ends[0][axis].clone(),
                cell.ends[1][axis].clone(),
            )
        };
        let (index, lo, hi) = if from.0 == to.0 && !(later && self.closed) {
            (from.0, free(&from), free(&to))
        } else if !at_end(&from, 1) {
            let (index, _, end) = whole(from.0);
            (index, free(&from), end)
        } else if !at_end(&to, 0) {
            let (index, start, _) = whole(to.0);
            (index, start, free(&to))
        } else {
            let next = (from.0 + 1) % self.cells.len();
            if next == to.0 || (!self.closed && from.0 + 1 >= self.cells.len()) {
                return Ok(None);
            }
            whole(next)
        };
        let Some(value) = rational_between(&lo, &hi, dec)? else {
            return Ok(None);
        };
        let cell = &self.cells[index];
        let axis = 1 - cell.solved;
        let span = self.span(cell);
        let restricted = self.cut_on(cell.chart, cell.span).substitute(
            axis,
            &RealPoly::constant(2, Real::from_rational(value.clone())),
        );
        let polynomial = axis_polynomial(&restricted, cell.solved, dec)?;
        let mut found = None;
        for root in polynomial.real_roots_with_coarse_brackets(dec)? {
            if in_range(&root, &cell.domain[cell.solved], dec)? {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some(root);
            }
        }
        let Some(root) = found else {
            return Ok(None);
        };
        let mut at = [
            Real::from_rational(value.clone()),
            Real::from_rational(value),
        ];
        at[cell.solved] = root;
        let point = span.point(&at);
        let fraction =
            (&at[axis] - &cell.ends[0][axis]) / (&cell.ends[1][axis] - &cell.ends[0][axis]);
        self.charts[cell.chart]
            .data
            .placed
            .keep(&point, &Some(at.clone()), dec);
        self.placed.keep(&point, &(index, fraction, Some(at)), dec);
        Ok(Some(point))
    }
    /// Whether two branches have the same point set. Components of one
    /// complete section are maximal and pairwise disjoint, and the search is
    /// exact and deterministic, so with equal carrier definitions one shared
    /// cell end decides. Cutting surfaces written in different ways count as
    /// one where their equations on the charts are multiples of each other. A
    /// cell end where the other cut polynomial is nonzero proves the sets
    /// differ. `None` when no proof applies.
    pub fn same_component(&self, other: &Self, dec: &mut Decider) -> Result<Option<bool>, Refusal> {
        if !self.on_charts_of(other) {
            return Ok(None);
        }
        if self
            .surface
            .surface()
            .same_definition(&other.surface.surface())
        {
            // The search is exact and deterministic, so equal definitions give
            // equal cells: one component has the same cell ends in both.
            let start = &self.cells[0].ends[0];
            for cell in other.cells.iter() {
                for end in &cell.ends {
                    if same_uv(start, end, dec)? {
                        return Ok(Some(true));
                    }
                }
            }
            return Ok(Some(false));
        }
        // One surface can be written in many ways: a round moved along its own
        // axis is the same round. Its equation on the patch then differs by a
        // constant factor at most, and with one zero set a point of this
        // component lies on the other or the two have none in common.
        if self.same_zeros(other, dec)? {
            let (chart, start) = (self.cells[0].chart, &self.cells[0].ends[0]);
            for cell in other.cells.iter().filter(|cell| cell.chart == chart) {
                if contains(&cell.domain, start, dec)? {
                    return Ok(Some(true));
                }
            }
            // A point on a seam has other parameters in the next chart.
            return Ok((self.charts.len() == 1).then_some(false));
        }
        for (a, b) in [(self, other), (other, self)] {
            for cell in a.cells.iter() {
                let equation = b.surface.equation(a.span(cell));
                for end in &cell.ends {
                    if exact_sign(&equation.eval_real(end), dec)? != Sign::Zero {
                        return Ok(Some(false));
                    }
                }
            }
        }
        Ok(None)
    }
    /// Whether both branches are known by places on the same charts.
    pub fn on_charts_of(&self, other: &Self) -> bool {
        self.charts.len() == other.charts.len()
            && self
                .charts
                .iter()
                .zip(other.charts.iter())
                .all(|(a, b)| a.carrier().same_definition(b.carrier()))
    }
    /// Whether two branches on the same charts belong to one section, so that
    /// they are one component of it or have no point in common.
    pub fn same_section(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(self.on_charts_of(other)
            && (self
                .surface
                .surface()
                .same_definition(&other.surface.surface())
                || self.same_zeros(other, dec)?))
    }
    /// Whether both cuts have one zero set on every span that either branch
    /// visits, because their equations there are multiples of each other.
    fn same_zeros(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        let mut seen: Vec<(usize, usize)> = Vec::new();
        for cell in self.cells.iter().chain(other.cells.iter()) {
            if seen.contains(&(cell.chart, cell.span)) {
                continue;
            }
            seen.push((cell.chart, cell.span));
            let ours = self.cut_on(cell.chart, cell.span);
            if !ours.has_multiple(&other.cut_on(cell.chart, cell.span), dec)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
    /// The same branch on `chart`, a patch of one span whose parameters are
    /// `rate * parameter + start` of this branch's own, for each axis. The caller
    /// proves that both patches have the same points there. `None` where the
    /// branch is not on one patch of one span.
    pub fn rebased(&self, chart: &RationalPatch, change: [&[Rational; 2]; 2]) -> Option<Self> {
        let [own] = &*self.charts else {
            return None;
        };
        if own.data.spans.len() != 1 || chart.data.spans.len() != 1 {
            return None;
        }
        let cells = self
            .cells
            .iter()
            .map(|cell| ArcCell {
                chart: 0,
                span: 0,
                domain: std::array::from_fn(|axis| {
                    let [rate, start] = change[axis];
                    let [a, b] = cell.domain[axis].each_ref().map(|at| &(at * rate) + start);
                    if a <= b { [a, b] } else { [b, a] }
                }),
                solved: cell.solved,
                ends: cell.ends.each_ref().map(|end| {
                    std::array::from_fn(|axis| {
                        let [rate, start] = change[axis].each_ref().map(|v| Real::from(v.clone()));
                        &(&end[axis] * &rate) + &start
                    })
                }),
            })
            .collect::<Vec<_>>();
        Some(Self {
            charts: vec![chart.clone()].into(),
            surface: self.surface.clone(),
            cells: cells.into(),
            closed: self.closed,
            unmoved: None,
            placed: Arc::default(),
        })
    }
    /// Two points of an open component in its traversal order, and whether they
    /// came in it. `None` where they are one point.
    pub fn ordered(
        &self,
        [a, b]: [Point3; 2],
        dec: &mut Decider,
    ) -> Result<Option<([Point3; 2], bool)>, Refusal> {
        Ok(match self.compare(&a, &b, dec)? {
            Sign::Positive => Some(([a, b], true)),
            Sign::Negative => Some(([b, a], false)),
            Sign::Zero => None,
        })
    }
    /// Exact membership through the finite patch parameters and component cells.
    pub fn contains(&self, point: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        self.locate(point, dec).map(|v| v.is_some())
    }
    /// Traversal order on an open component: positive where `a` comes first.
    /// Equal points compare equal.
    pub fn compare(&self, a: &Point3, b: &Point3, dec: &mut Decider) -> Result<Sign, Refusal> {
        if self.closed {
            return Err(failure("linear order requires an open patch branch"));
        }
        let (i, a, _) = self
            .locate(a, dec)?
            .ok_or_else(|| failure("order point is outside the patch branch"))?;
        let (j, b, _) = self
            .locate(b, dec)?
            .ok_or_else(|| failure("order point is outside the patch branch"))?;
        if i < j {
            Ok(Sign::Positive)
        } else if i > j {
            Ok(Sign::Negative)
        } else {
            exact_sign(&(b - a), dec)
        }
    }
    /// Sign selecting cyclic order for three points on a closed component.
    /// Positive means a,b,c follow the retained traversal. Zero means coincidence.
    pub fn cyclic_sign(&self, points: &[Point3; 3], dec: &mut Decider) -> Result<Sign, Refusal> {
        if !self.closed {
            return Err(failure("cyclic order requires a closed patch branch"));
        }
        let mut positions = Vec::new();
        for point in points {
            let (i, t, _) = self
                .locate(point, dec)?
                .ok_or_else(|| failure("cyclic-order point is outside the patch branch"))?;
            positions.push(Real::from_i64(i as i64) + t);
        }
        exact_sign(
            &(&(&positions[1] - &positions[0])
                * &(&(&positions[2] - &positions[0]) * &(&positions[2] - &positions[1]))),
            dec,
        )
    }
    /// Exact arriving and leaving tangents, retaining both sides of knot joins.
    pub fn tangents(&self, point: &Point3, dec: &mut Decider) -> Result<[Vector3; 2], Refusal> {
        let mut arriving = None;
        let mut leaving = None;
        for cell in self.cells.iter() {
            let span = self.span(cell);
            for end in 0..2 {
                if Self::is_end(&span.point(&cell.ends[end]), point, dec)? {
                    let tangent = self.cell_tangent(cell, &cell.ends[end]);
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
                let (i, _, at) = self
                    .locate(point, dec)?
                    .ok_or_else(|| failure("tangent point is outside the patch branch"))?;
                let at = at.ok_or_else(|| failure("a cell end was not matched as one"))?;
                let tangent = self.cell_tangent(&self.cells[i], &at);
                Ok([tangent.clone(), tangent])
            }
        }
    }
    fn cell_tangent(&self, cell: &ArcCell, at: &[Real; 2]) -> Vector3 {
        let span = self.span(cell);
        let equation = self.cut_on(cell.chart, cell.span);
        let fu = equation.partial(0).eval_real(at);
        let fv = equation.partial(1).eval_real(at);
        let free = 1 - cell.solved;
        let along = &cell.ends[1][free] - &cell.ends[0][free];
        let velocity = if cell.solved == 1 {
            [Real::one(), -(&fu / &fv)]
        } else {
            [-(&fv / &fu), Real::one()]
        };
        let [du, dv] = span.derivatives(at);
        du.scaled(&(&velocity[0] * &along))
            .plus(&dv.scaled(&(&velocity[1] * &along)))
    }
}

#[derive(Clone)]
struct Net {
    count: [usize; 2],
    values: Vec<Real>,
    domain: Domain,
    depth: u32,
}
impl Net {
    fn edges(&self) -> [Vec<Real>; 4] {
        let [nu, nv] = self.count;
        [
            self.values[..nv].to_vec(),
            self.values[(nu - 1) * nv..].to_vec(),
            (0..nu).map(|i| self.values[i * nv].clone()).collect(),
            (0..nu)
                .map(|i| self.values[i * nv + nv - 1].clone())
                .collect(),
        ]
    }
    fn derivative(&self, axis: usize, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
        let [nu, nv] = self.count;
        let mut result = Vec::new();
        for i in 0..nu - usize::from(axis == 0) {
            for j in 0..nv - usize::from(axis == 1) {
                let k = i * nv + j;
                let next = &self.values[k + if axis == 0 { nv } else { 1 }];
                reserve_values(next, &self.values[k], false, dec)?;
                result.push(next - &self.values[k]);
            }
        }
        Ok(result)
    }
    fn halves(&self, dec: &mut Decider) -> Result<[Self; 2], Refusal> {
        let axis = usize::from(
            (&self.domain[0][1] - &self.domain[0][0]) < (&self.domain[1][1] - &self.domain[1][0]),
        );
        let mut left = self.clone();
        let mut right = self.clone();
        let degree = self.count[axis] - 1;
        for fixed in 0..self.count[1 - axis] {
            let at = |k| {
                if axis == 0 {
                    k * self.count[1] + fixed
                } else {
                    fixed * self.count[1] + k
                }
            };
            let mut work = (0..=degree)
                .map(|k| self.values[at(k)].clone())
                .collect::<Vec<_>>();
            for level in 1..=degree {
                for k in 0..=degree - level {
                    reserve_values(&work[k], &work[k + 1], false, dec)?;
                    let sum = &work[k] + &work[k + 1];
                    reserve_values(&sum, &Real::from_i64(2), true, dec)?;
                    work[k] = sum / Real::from_i64(2);
                }
                left.values[at(level)] = work[0].clone();
                right.values[at(degree - level)] = work[degree - level].clone();
            }
        }
        let mid = (&self.domain[axis][0] + &self.domain[axis][1]).mul_pow2(-1);
        left.domain[axis][1] = mid.clone();
        right.domain[axis][0] = mid;
        left.depth += 1;
        right.depth += 1;
        Ok([left, right])
    }
}
fn reserve_values(a: &Real, b: &Real, multiply: bool, dec: &mut Decider) -> Result<(), Refusal> {
    if let (Some(a), Some(b)) = (a.rational_ref(), b.rational_ref()) {
        dec.reserve_uncounted_arithmetic(a, b, multiply)?;
    }
    Ok(())
}
fn uniform(values: &[Real], dec: &mut Decider) -> Result<Option<Sign>, Refusal> {
    let mut sign = None;
    for value in values {
        let next = exact_sign(value, dec)?;
        if next == Sign::Zero || sign.is_some_and(|s| s != next) {
            return Ok(None);
        }
        sign = Some(next);
    }
    Ok(sign)
}
fn variation(values: &[Real], dec: &mut Decider) -> Result<Option<usize>, Refusal> {
    let mut previous = None;
    let mut changes = 0;
    for value in values {
        let sign = exact_sign(value, dec)?;
        if sign == Sign::Zero {
            continue;
        }
        if previous.is_some_and(|s| s != sign) {
            changes += 1;
        }
        previous = Some(sign);
    }
    Ok(previous.map(|_| changes))
}
/// A rational strictly between two values, from enclosures that part them.
fn rational_between(a: &Real, b: &Real, dec: &mut Decider) -> Result<Option<Rational>, Refusal> {
    let limit = dec.policy().max_precision_bits;
    if limit == 0 {
        return Ok(None);
    }
    let mut bits = limit.min(64);
    loop {
        let first = dec.enclose_budgeted_at(a, bits)?;
        let second = dec.enclose_budgeted_at(b, bits)?;
        let gap = if first.hi() < second.lo() {
            Some((first.hi(), second.lo()))
        } else if second.hi() < first.lo() {
            Some((second.hi(), first.lo()))
        } else {
            None
        };
        if let Some((lo, hi)) = gap {
            return Ok(Some((lo + hi).mul_pow2(-1)));
        }
        if bits == limit {
            return Ok(None);
        }
        bits = bits.saturating_mul(2).min(limit);
    }
}

fn same_uv(a: &[Real; 2], b: &[Real; 2], dec: &mut Decider) -> Result<bool, Refusal> {
    for i in 0..2 {
        if !a[i].same_definition(&b[i]) && exact_sign(&(&a[i] - &b[i]), dec)? != Sign::Zero {
            return Ok(false);
        }
    }
    Ok(true)
}

fn edge_root(
    equation: &RealPoly,
    domain: &Domain,
    edge: usize,
    dec: &mut Decider,
) -> Result<[Real; 2], Refusal> {
    let fixed = edge / 2;
    let bound = &domain[fixed][edge % 2];
    let restricted = equation.substitute(
        fixed,
        &RealPoly::constant(2, Real::from_rational(bound.clone())),
    );
    let polynomial = axis_polynomial(&restricted, 1 - fixed, dec)?;
    let mut found = None;
    for root in polynomial.real_roots_with_coarse_brackets(dec)? {
        if in_range(&root, &domain[1 - fixed], dec)? {
            if found.is_some() {
                return Err(failure("a certified cell edge has multiple isolated roots"));
            }
            found = Some(root);
        }
    }
    let root = found.ok_or_else(|| failure("a certified edge crossing has no isolated root"))?;
    let mut at = [
        Real::from_rational(bound.clone()),
        Real::from_rational(bound.clone()),
    ];
    at[1 - fixed] = root;
    Ok(at)
}

/// Charts searched together, in one shared parameter space.
pub(crate) struct Cover {
    pub(crate) charts: Arc<[RationalPatch]>,
    /// Whether each chart side, ordered `u` low, `u` high, `v` low, `v` high,
    /// is a physical border rather than a join to another chart.
    pub(crate) physical: Vec<[bool; 4]>,
    /// Exactly identified end rows of each periodic parameter.
    pub(crate) wrap: [Option<[Rational; 2]>; 2],
}

pub(super) fn search(
    patch: &RationalPatch,
    surface: &SectionSurface,
    dec: &mut Decider,
) -> Result<RationalPatchSection, Refusal> {
    let cover = Cover {
        charts: Arc::from([patch.clone()]),
        physical: vec![[true; 4]],
        wrap: [None, None],
    };
    let section = search_cover(&cover, surface, false, dec)?;
    Ok(RationalPatchSection {
        patch: patch.clone(),
        surface: surface.clone(),
        curves: Vec::new(),
        middles: Vec::new(),
        ends: Vec::new(),
        points: section.points,
        branches: section.branches,
        search: Some(section.search),
    })
}

pub(crate) struct CoverSection {
    pub branches: Vec<PatchSectionBranch>,
    pub points: Vec<Point3>,
    pub search: SectionSearch,
}

pub(super) const CELL_SEARCH_LIMIT: &str =
    "the complete section cell search reached its unchanged proof allowance";

/// Complete regular arcs and certified isolated contacts over a chart cover.
/// Arc ends join exactly; an open end must lie on a physical border.
pub(crate) fn search_cover(
    cover: &Cover,
    surface: &SectionSurface,
    trace_ready: bool,
    dec: &mut Decider,
) -> Result<CoverSection, Refusal> {
    enum Crossing {
        Edge(usize),
        Corner([Real; 2]),
    }
    struct CornerContact {
        chart: usize,
        parameters: [Real; 2],
        point: Point3,
    }
    let start = dec.stats().work;
    let mut record = SectionSearch::default();
    let mut arcs = Vec::new();
    let mut points: Vec<CornerContact> = Vec::new();
    for (ci, patch) in cover.charts.iter().enumerate() {
        let [du, dv] = patch.carrier().degrees();
        for (si, span) in patch.data.spans.iter().enumerate() {
            let h = patch.carrier().span_bezier_controls(span.indices, dec)?;
            if !surface.retains_span(&h, dec)? {
                record.empty_cells += 1;
                continue;
            }
            let (values, count) = surface.net(&h, [du, dv], dec)?;
            let equation = surface.equation(span);
            let mut pending = vec![Net {
                count,
                values,
                domain: span.domain.clone(),
                depth: 0,
            }];
            while let Some(net) = pending.pop() {
                dec.check_deadline()?;
                record.depth = record.depth.max(net.depth);
                if uniform(&net.values, dec)?.is_some() {
                    record.empty_cells += 1;
                    continue;
                }
                if let Some(corners) = contact::corners(&net, dec)? {
                    let isolated = !corners.is_empty();
                    for at in corners {
                        let point = span.point(&at);
                        let mut duplicate = false;
                        for previous in &points {
                            if exact_sign(&point.minus(&previous.point).norm_squared(), dec)?
                                == Sign::Zero
                            {
                                duplicate = true;
                                break;
                            }
                        }
                        if !duplicate {
                            points.push(CornerContact {
                                chart: ci,
                                parameters: at,
                                point,
                            });
                        }
                    }
                    if isolated {
                        record.contact_cells += 1;
                    } else {
                        record.empty_cells += 1;
                    }
                    continue;
                }
                let mut classified = false;
                for solved in [1, 0] {
                    if uniform(&net.derivative(solved, dec)?, dec)?.is_none() {
                        continue;
                    }
                    if trace_ready {
                        // Retained trace jets also need a strict power-form bound.
                        let derivative = equation.partial(solved).eval_ball(
                            &box_balls(&net.domain, dec.policy().max_precision_bits.min(128)),
                            dec,
                        )?;
                        if derivative.sign().is_none() {
                            continue;
                        }
                    }
                    let mut crossings = Vec::new();
                    let mut unresolved = false;
                    for (edge, values) in net.edges().iter().enumerate() {
                        let first = exact_sign(&values[0], dec)? == Sign::Zero;
                        let last = exact_sign(values.last().unwrap(), dec)? == Sign::Zero;
                        match variation(values, dec)? {
                            Some(0) => {
                                for (end, zero) in [first, last].into_iter().enumerate() {
                                    if zero {
                                        let mut at = net
                                            .domain
                                            .each_ref()
                                            .map(|bounds| Real::from(bounds[edge % 2].clone()));
                                        at[1 - edge / 2] =
                                            Real::from(net.domain[1 - edge / 2][end].clone());
                                        let mut duplicate = false;
                                        for old in &crossings {
                                            if let Crossing::Corner(old) = old {
                                                duplicate |= same_uv(old, &at, dec)?;
                                            }
                                        }
                                        if !duplicate {
                                            crossings.push(Crossing::Corner(at));
                                        }
                                    }
                                }
                            }
                            Some(1) if !first && !last => crossings.push(Crossing::Edge(edge)),
                            _ => {
                                unresolved = true;
                                break;
                            }
                        }
                    }
                    if unresolved {
                        break;
                    }
                    if crossings.is_empty() {
                        record.empty_cells += 1;
                        classified = true;
                        break;
                    }
                    if crossings.len() == 2 {
                        let point = |crossing, dec: &mut Decider| match crossing {
                            Crossing::Edge(edge) => edge_root(&equation, &net.domain, edge, dec),
                            Crossing::Corner(point) => Ok(point),
                        };
                        let a = point(crossings.remove(0), dec)?;
                        let b = point(crossings.remove(0), dec)?;
                        if exact_sign(&(&a[1 - solved] - &b[1 - solved]), dec)? == Sign::Zero {
                            continue;
                        }
                        arcs.push(ArcCell {
                            chart: ci,
                            span: si,
                            domain: net.domain.clone(),
                            solved,
                            ends: [a, b],
                        });
                        record.arc_cells += 1;
                        classified = true;
                        break;
                    }
                }
                if classified {
                    continue;
                }
                let at = midpoint(&net.domain).map(Real::from_rational);
                if exact_sign(&equation.eval_real(&at), dec)? == Sign::Zero
                    && exact_sign(&equation.partial(0).eval_real(&at), dec)? == Sign::Zero
                    && exact_sign(&equation.partial(1).eval_real(&at), dec)? == Sign::Zero
                    && !(matches!(surface, SectionSurface::Plane(_))
                        && contact::definite_hessian(&equation, &at, dec)?)
                {
                    let point = span.point(&at);
                    let display = |v: &Real| {
                        v.rational_ref()
                            .map(ToString::to_string)
                            .unwrap_or_else(|| format!("{v:?}"))
                    };
                    return Err(Refusal::new(
                        surface.codes().tangent,
                        format!(
                            "nonregular contact at ({}, {}, {}), parameters ({}, {})",
                            display(&point.x),
                            display(&point.y),
                            display(&point.z),
                            display(&at[0]),
                            display(&at[1])
                        ),
                    ));
                }
                if net.depth >= MAX_PROOF_DEPTH
                    || record.empty_cells
                        + record.arc_cells
                        + record.contact_cells
                        + pending.len()
                        + 2
                        > MAX_PROOF_CELLS
                {
                    return Err(surface.unresolved(CELL_SEARCH_LIMIT));
                }
                let [left, right] = net.halves(dec)?;
                pending.push(right);
                pending.push(left);
            }
        }
    }
    let mut vertices: Vec<[Real; 2]> = Vec::new();
    let mut links: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut endpoints = Vec::new();
    for (i, arc) in arcs.iter().enumerate() {
        let mut ids = [0, 0];
        for (end, at) in arc.ends.iter().enumerate() {
            let mut at = at.clone();
            for (axis, wrap) in cover.wrap.iter().enumerate() {
                if let Some([lo, hi]) = wrap
                    && at[axis].rational_ref() == Some(hi)
                {
                    at[axis] = Real::from_rational(lo.clone());
                }
            }
            let at = &at;
            let mut existing = None;
            for (j, old) in vertices.iter().enumerate() {
                if same_uv(old, at, dec)? {
                    existing = Some(j);
                    break;
                }
            }
            let j = existing.unwrap_or_else(|| {
                vertices.push(at.clone());
                links.push(Vec::new());
                vertices.len() - 1
            });
            links[j].push((i, end));
            ids[end] = j;
        }
        endpoints.push(ids);
    }
    for adjacent in &links {
        if adjacent.len() == 2 {
            continue;
        }
        let border = adjacent.len() == 1 && {
            let (arc, end) = adjacent[0];
            let chart = arcs[arc].chart;
            let domain = cover.charts[chart].domain();
            let at = &arcs[arc].ends[end];
            (0..4).any(|side| {
                cover.physical[chart][side]
                    && at[side / 2].rational_ref() == Some(&domain[side / 2][side % 2])
            })
        };
        if adjacent.len() != 1 || !border {
            return Err(failure(
                "section endpoints do not form a complete manifold cover with exact patch-border ends",
            ));
        }
    }
    let mut used = vec![false; arcs.len()];
    let mut branches = Vec::new();
    while let Some(seed) = used.iter().position(|v| !v) {
        let mut start = endpoints[seed][0];
        // Find an open end before traversing, otherwise retain the first seam.
        let mut stack = vec![start];
        let mut visited = vec![false; vertices.len()];
        while let Some(v) = stack.pop() {
            if visited[v] {
                continue;
            }
            visited[v] = true;
            if links[v].len() == 1 {
                start = v;
                break;
            }
            for &(i, end) in &links[v] {
                stack.push(endpoints[i][1 - end]);
            }
        }
        let mut here = start;
        let mut ordered = Vec::new();
        while let Some(&(i, end)) = links[here].iter().find(|(i, _)| !used[*i]) {
            used[i] = true;
            let mut arc = arcs[i].clone();
            if end == 1 {
                arc.ends.swap(0, 1);
            }
            ordered.push(arc);
            here = endpoints[i][1 - end];
        }
        branches.push(PatchSectionBranch {
            charts: cover.charts.clone(),
            surface: surface.clone(),
            cells: ordered.into(),
            closed: here == start,
            unmoved: None,
            placed: Arc::default(),
        });
    }
    let mut isolated = Vec::new();
    for contact in points {
        let mut covered = false;
        'branches: for branch in &branches {
            for (chart, patch) in branch.charts.iter().enumerate() {
                if branch.cells.iter().all(|cell| cell.chart != chart) {
                    continue;
                }
                if chart == contact.chart {
                    // A certified regular cell contains every cut zero in its
                    // box. This contact already has its exact native binding.
                    for cell in branch.cells.iter() {
                        if cell.chart == chart && contains(&cell.domain, &contact.parameters, dec)?
                        {
                            covered = true;
                            break 'branches;
                        }
                    }
                    continue;
                }
                // A different atlas chart need not use the same parameters.
                // Retain its original exact endpoint and preimage checks.
                for cell in branch.cells.iter() {
                    if cell.chart == chart {
                        for end in &cell.ends {
                            if exact_sign(
                                &branch
                                    .span(cell)
                                    .point(end)
                                    .minus(&contact.point)
                                    .norm_squared(),
                                dec,
                            )? == Sign::Zero
                            {
                                covered = true;
                                break 'branches;
                            }
                        }
                    }
                }
                let Some(at) = patch.parameters_at(&contact.point, dec)? else {
                    continue;
                };
                for cell in branch.cells.iter() {
                    if cell.chart == chart && contains(&cell.domain, &at, dec)? {
                        covered = true;
                        break 'branches;
                    }
                }
            }
        }
        if !covered {
            isolated.push(contact.point);
        }
    }
    record.work = dec.stats().work - start;
    Ok(CoverSection {
        branches,
        points: isolated,
        search: record,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BSplineSurface, Cylinder, Vector3};

    #[test]
    fn a_regular_section_joins_exact_cell_corners() {
        let mut dec = Decider::default();
        let knots = vec![
            Rational::zero(),
            Rational::zero(),
            Rational::one(),
            Rational::one(),
        ];
        let patch = RationalPatch::new(
            BSplineSurface::new(
                [1, 1],
                [knots.clone(), knots],
                [2, 2],
                [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0]]
                    .map(|[x, y, z]| Point3::new(x.into(), y.into(), z.into()))
                    .to_vec(),
                vec![Real::one(); 4],
                &mut dec,
            )
            .unwrap(),
            &mut dec,
        )
        .unwrap();
        let plane = |x: i64| {
            SectionSurface::Plane(Plane {
                origin: Point3::new(x.into(), Real::zero(), Real::zero()),
                normal: Vector3::new(Real::one(), Real::one(), Real::zero()),
                ref_dir: Vector3::new(Real::zero(), Real::zero(), Real::one()),
            })
        };
        let section = search(&patch, &plane(1), &mut dec).unwrap();
        let [branch] = section.branches() else {
            panic!("one open diagonal");
        };
        assert!(!branch.is_closed());
        assert!(
            branch
                .contains(
                    &Point3::new(
                        Real::from(Rational::from_ratio(1, 2).unwrap()),
                        Real::from(Rational::from_ratio(1, 2).unwrap()),
                        Real::zero(),
                    ),
                    &mut dec
                )
                .unwrap()
        );
        let contact = search(&patch, &plane(0), &mut dec).unwrap();
        assert!(contact.branches().is_empty());
        let [point] = contact.points() else {
            panic!("one certified corner point");
        };
        assert!(dec.sign(&point.x).is_coincident());
        assert!(dec.sign(&point.y).is_coincident());
        assert!(dec.sign(&point.z).is_coincident());
    }

    #[test]
    fn one_round_written_twice_cuts_one_section() {
        let mut dec = Decider::default();
        let q = |n, d| Real::from(Rational::from_ratio(n, d).unwrap());
        let knots = |degree: usize| {
            std::iter::repeat_n(Rational::zero(), degree + 1)
                .chain(std::iter::repeat_n(Rational::one(), degree + 1))
                .collect::<Vec<_>>()
        };
        // The wall z = 2x - x^2/2 from y = `low` to `low + long`.
        let wall = |low: i64, long: i64, dec: &mut Decider| {
            let points = [[0, 0], [2, 4], [4, 0]]
                .into_iter()
                .flat_map(|[x, z]| {
                    [low, low + long].map(|y| Point3::new(x.into(), y.into(), z.into()))
                })
                .collect();
            let carrier = BSplineSurface::new(
                [2, 1],
                [knots(2), knots(1)],
                [3, 2],
                points,
                vec![Real::one(); 6],
                dec,
            )?;
            RationalPatch::new(carrier, dec)
        };
        let round = |height: i64, radius: (i64, i64)| {
            SectionSurface::Cylinder(Cylinder {
                origin: Point3::new(q(21, 10), q(19, 10), height.into()),
                axis: Vector3::new(Real::zero(), Real::zero(), Real::one()),
                radius_sq: q(radius.0, radius.1),
                ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
            })
        };
        let patch = wall(0, 4, &mut dec).unwrap();
        let ring = |patch: &RationalPatch, cut: &SectionSurface, dec: &mut Decider| {
            let section = search(patch, cut, dec).unwrap();
            let [branch] = section.branches() else {
                panic!("one ring");
            };
            branch.clone()
        };
        let first = ring(&patch, &round(6, (1, 4)), &mut dec);
        let shifted = ring(&patch, &round(8, (1, 4)), &mut dec);
        assert_eq!(
            first.same_component(&shifted, &mut dec).unwrap(),
            Some(true)
        );
        assert!(first.same_section(&shifted, &mut dec).unwrap());
        let narrower = ring(&patch, &round(8, (1, 5)), &mut dec);
        assert_eq!(
            first.same_component(&narrower, &mut dec).unwrap(),
            Some(false)
        );
        // The same ring known by its places on a longer wall of the curve.
        let long = wall(-4, 8, &mut dec).unwrap();
        let there = ring(&long, &round(6, (1, 4)), &mut dec);
        assert_eq!(first.same_component(&there, &mut dec).unwrap(), None);
        let same = [Rational::one(), Rational::zero()];
        let half = Rational::from_ratio(1, 2).unwrap();
        let moved = first
            .rebased(&long, [&same, &[half.clone(), half]])
            .unwrap();
        assert_eq!(moved.same_component(&there, &mut dec).unwrap(), Some(true));
        for (a, b) in first.witnesses().zip(moved.witnesses()) {
            assert!(dec.sign(&a.minus(&b).norm_squared()).is_coincident());
        }
    }

    #[test]
    fn quadric_corner_contacts_do_not_discard_entering_arcs() {
        let (result, work) =
            catallax_numbers::with_operation_budget(20_000_000, || -> Result<(), Refusal> {
                let mut dec = Decider::default();
                let cut = SectionSurface::Cylinder(Cylinder {
                    origin: Point3::new(Real::zero(), Real::zero(), Real::zero()),
                    axis: Vector3::new(Real::zero(), Real::zero(), Real::one()),
                    radius_sq: Real::one(),
                    ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
                });
                let knots = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
                let corner = Point3::new(Real::one(), Real::zero(), Real::zero());
                for direction in [1, -1] {
                    // X=1±u,Y=v,Z=u+v: the cylinder either touches only
                    // the finite corner or enters the parameter rectangle.
                    let points = [0, 1]
                        .into_iter()
                        .flat_map(|u| {
                            [0, 1].map(move |v| {
                                Point3::new((1 + direction * u).into(), v.into(), (u + v).into())
                            })
                        })
                        .collect();
                    let carrier = BSplineSurface::new(
                        [1, 1],
                        [knots.clone(), knots.clone()],
                        [2, 2],
                        points,
                        vec![Real::one(); 4],
                        &mut dec,
                    )?;
                    let patch = RationalPatch::new(carrier, &mut dec)?;
                    let section = search(&patch, &cut, &mut dec)?;
                    if direction == 1 {
                        assert!(section.branches().is_empty());
                        let [point] = section.points() else {
                            panic!("one isolated finite-corner contact");
                        };
                        assert_eq!(
                            exact_sign(&point.minus(&corner).norm_squared(), &mut dec)?,
                            Sign::Zero
                        );
                    } else {
                        assert!(section.points().is_empty());
                        let [branch] = section.branches() else {
                            panic!("one entering section arc");
                        };
                        assert!(!branch.is_closed());
                        assert!(branch.contains(&corner, &mut dec)?);
                    }
                }
                Ok(())
            });
        assert!(!work.exhausted);
        result.unwrap();
    }

    #[test]
    fn native_contact_parameters_separate_an_isolated_point_from_an_arc() {
        let (result, work) =
            catallax_numbers::with_operation_budget(20_000_000, || -> Result<(), Refusal> {
                let mut dec = Decider::default();
                let q = |n, d| Rational::from_ratio(n, d).unwrap();
                let linear = [q(0, 1), q(1, 2), q(1, 1)];
                let square = [q(0, 1), q(0, 1), q(1, 1)];
                let mut points = Vec::new();
                for u in 0..3 {
                    for v in 0..3 {
                        // Z=(u+v)(u+v-1/2)/10 on [0,1]².
                        let z = (&square[u] + &square[v]) * q(1, 10)
                            + (&linear[u] * &linear[v]) * q(1, 5)
                            - (&linear[u] + &linear[v]) * q(1, 20);
                        points.push(Point3::new(
                            linear[u].clone().into(),
                            linear[v].clone().into(),
                            z.into(),
                        ));
                    }
                }
                let knots = [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec();
                let carrier = BSplineSurface::new(
                    [2, 2],
                    [knots.clone(), knots],
                    [3, 3],
                    points,
                    vec![Real::one(); 9],
                    &mut dec,
                )?;
                let patch = RationalPatch::new(carrier, &mut dec)?;
                let cut = SectionSurface::Plane(Plane {
                    origin: Point3::new(Real::zero(), Real::zero(), Real::zero()),
                    normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
                    ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
                });
                let section = search(&patch, &cut, &mut dec)?;
                let [point] = section.points() else {
                    panic!("only the origin is an isolated point");
                };
                for coordinate in [&point.x, &point.y, &point.z] {
                    assert_eq!(exact_sign(coordinate, &mut dec)?, Sign::Zero);
                }
                let [branch] = section.branches() else {
                    panic!("one separate regular arc");
                };
                assert!(branch.contains(
                    &Point3::new(q(1, 4).into(), q(1, 4).into(), Real::zero()),
                    &mut dec,
                )?);
                assert!(!branch.contains(point, &mut dec)?);
                Ok(())
            });
        assert!(!work.exhausted);
        result.unwrap();
    }
}
