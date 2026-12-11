//! Cubic fits of warped curves and surfaces, and the proof of each fit
//! (docs/evidence/p21-bend-twist.md).
//!
//! A fit interpolates the warped source at the nodes of a [`Layout`] and is
//! refined until two things hold: its error at the eighths of every span is
//! within the goal, as in the first build, and its proved bound over the
//! whole range is within twice the goal. Binary64 arithmetic only proposes
//! the fit. The proof reads the stored spline and the exact warp through
//! interval power series.

use super::jet::{I, Jet, Jet3, ORDER, Shape, between, magnitude, one, point, rational, up};
use super::source::{CurveSource, Join, SplineCurve, SplineSurface, SurfaceSource};
use super::space::WarpBounds;
use super::{V, Warp, distance, refusal};
use crate::numerical_embedding::nurbs;
use catallax_numbers::{Decider, Rational, Refusal};

/// The spans of each fit of a source without knots, doubled from the first
/// until the fit meets its goal. These are the numerical embedding's sample
/// densities: four spans to start, and at most 256, because admission checks
/// every span of every loop pairwise (`numerical_embedding::DENSITIES` and
/// `MAX_SPANS`).
pub(super) const FIRST_SPANS: usize = 4;
pub(super) const MAX_SPANS: usize = 256;
/// Each fit is checked at the eighths of every span, as the numerical
/// embedding's fits are; admission checks at its own, different locations.
const CHECKS_PER_SPAN: usize = 8;
/// A cell whose bound is over the limit is cut in two along each variable
/// this many times before the fit is refined instead.
const CELL_DEPTH: usize = 2;
/// The work charged for the proof of one cell of a curve and of a surface,
/// in the units of one fit sample: a cell costs a few thousand interval
/// operations on a curve and a few tens of thousands on a surface.
const CURVE_CELL_WORK: u64 = 8;
const SURFACE_CELL_WORK: u64 = 64;

pub(super) fn nodes(range: [f64; 2], spans: usize) -> Vec<f64> {
    (0..=spans)
        .map(|i| {
            if i == spans {
                range[1]
            } else {
                range[0] + (range[1] - range[0]) * i as f64 / spans as f64
            }
        })
        .collect()
}

fn fit_failure(detail: impl Into<String>) -> Refusal {
    refusal("deform.fit", detail)
}

/// One interpolation condition of a fit that follows a source's knots: the
/// value or the first derivative at a node, read from the piece that holds
/// `toward`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Condition {
    pub node: usize,
    pub order: usize,
    pub toward: f64,
}

/// A dense linear system, factored once with partial pivoting.
#[derive(Debug)]
struct Solver {
    n: usize,
    lu: Vec<f64>,
    pivots: Vec<usize>,
}

impl Solver {
    fn new(mut a: Vec<f64>, n: usize, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut pivots = Vec::with_capacity(n);
        for k in 0..n {
            dec.charge_work(1)?;
            let mut best = k;
            for i in k + 1..n {
                if a[i * n + k].abs() > a[best * n + k].abs() {
                    best = i;
                }
            }
            let pivot = a[best * n + k];
            if pivot.is_nan() || pivot.abs() <= 1e-300 {
                return Err(fit_failure("the interpolation matrix lost a pivot"));
            }
            pivots.push(best);
            if best != k {
                for j in 0..n {
                    a.swap(k * n + j, best * n + j);
                }
            }
            for i in k + 1..n {
                let factor = a[i * n + k] / pivot;
                if factor == 0.0 {
                    continue;
                }
                a[i * n + k] = factor;
                for j in k + 1..n {
                    a[i * n + j] -= factor * a[k * n + j];
                }
            }
        }
        Ok(Self { n, lu: a, pivots })
    }

    fn solve<const D: usize>(&self, rhs: &[[f64; D]]) -> Vec<[f64; D]> {
        let n = self.n;
        let mut x = rhs.to_vec();
        for k in 0..n {
            x.swap(k, self.pivots[k]);
            for i in k + 1..n {
                let factor = self.lu[i * n + k];
                if factor == 0.0 {
                    continue;
                }
                for c in 0..D {
                    x[i][c] -= factor * x[k][c];
                }
            }
        }
        for k in (0..n).rev() {
            for j in k + 1..n {
                let factor = self.lu[k * n + j];
                for c in 0..D {
                    x[k][c] -= factor * x[j][c];
                }
            }
            for c in 0..D {
                x[k][c] /= self.lu[k * n + k];
            }
        }
        x
    }
}

/// The nodes and knots of a cubic fit along one parameter.
///
/// A source without knots gets the first build's layout: equally spaced
/// nodes and not-a-knot ends. A spline source puts each of its knots at a
/// node, with the knot its smoothness there allows, and the fit takes the
/// first derivative at the ends of every smooth run and at every C1 knot.
#[derive(Debug)]
pub(super) struct Layout {
    range: [Rational; 2],
    breaks: Vec<(Rational, Join)>,
    /// How many equal parts each interval between source knots is cut into.
    parts: usize,
    nodes: Vec<Rational>,
    at: Vec<f64>,
    joins: Vec<Join>,
    knots: Vec<Rational>,
    knots64: Vec<f64>,
    conditions: Vec<Condition>,
    solver: Option<Solver>,
}

impl Layout {
    pub(super) fn new(
        range: [Rational; 2],
        breaks: Vec<(Rational, Join)>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let parts = if breaks.is_empty() { FIRST_SPANS } else { 1 };
        let mut layout = Self {
            range,
            breaks,
            parts,
            nodes: Vec::new(),
            at: Vec::new(),
            joins: Vec::new(),
            knots: Vec::new(),
            knots64: Vec::new(),
            conditions: Vec::new(),
            solver: None,
        };
        layout.place(dec)?;
        Ok(layout)
    }

    fn plain(&self) -> bool {
        self.breaks.is_empty()
    }

    pub(super) fn spans(&self) -> usize {
        self.nodes.len() - 1
    }

    /// The spans the next refinement would have.
    fn refined_spans(&self) -> usize {
        2 * self.spans()
    }

    fn refine(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        self.parts *= 2;
        self.place(dec)
    }

    fn place(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        let [lo, hi] = &self.range;
        if self.plain() {
            let range = [lo.to_f64_nearest(), hi.to_f64_nearest()];
            self.at = nodes(range, self.parts);
            self.nodes = self
                .at
                .iter()
                .map(|t| Rational::from_f64_exact(*t))
                .collect::<Option<_>>()
                .ok_or_else(|| fit_failure("a fit node is not finite"))?;
            // The ends are the exact ends, where they are not binary64.
            self.nodes[0] = lo.clone();
            self.nodes[self.parts] = hi.clone();
            self.joins = vec![Join::Smooth; self.parts + 1];
        } else {
            self.nodes.clear();
            self.joins.clear();
            let mut from = (lo.clone(), Join::Break);
            let ends = self
                .breaks
                .iter()
                .cloned()
                .chain(std::iter::once((hi.clone(), Join::Break)));
            for to in ends {
                let width = &to.0 - &from.0;
                for part in 0..self.parts {
                    dec.charge_work(1)?;
                    let share = Rational::from_ratio(part as i64, self.parts as i64)
                        .expect("a positive count of parts");
                    self.nodes.push(&from.0 + &(&width * &share));
                    self.joins
                        .push(if part == 0 { from.1 } else { Join::Smooth });
                }
                from = to;
            }
            self.nodes.push(from.0);
            self.joins.push(Join::Break);
            self.at = self.nodes.iter().map(Rational::to_f64_nearest).collect();
        }
        let last = self.spans();
        self.joins[0] = Join::Break;
        self.joins[last] = Join::Break;
        if !self.at.windows(2).all(|pair| pair[0] < pair[1])
            || !self.at.iter().all(|t| t.is_finite())
        {
            return Err(fit_failure(
                "the nodes of a fit are not distinct binary64 values",
            ));
        }
        self.knots = vec![self.nodes[0].clone(); 4];
        self.conditions.clear();
        self.solver = None;
        if self.plain() {
            self.knots.extend_from_slice(&self.nodes[2..last - 1]);
            self.conditions = (0..=last)
                .map(|node| Condition {
                    node,
                    order: 0,
                    toward: self.at[node],
                })
                .collect();
        } else {
            for node in 1..last {
                let copies = match self.joins[node] {
                    Join::Smooth => 1,
                    Join::Hermite => 2,
                    Join::Break => 3,
                };
                for _ in 0..copies {
                    self.knots.push(self.nodes[node].clone());
                }
            }
            let inside = |a: usize, b: usize| self.at[a] / 2.0 + self.at[b] / 2.0;
            let mut start = 0;
            while start < last {
                let end = (start + 1..=last)
                    .find(|node| self.joins[*node] == Join::Break)
                    .expect("the last node ends a run");
                let first = inside(start, start + 1);
                if start == 0 {
                    self.conditions.push(Condition {
                        node: start,
                        order: 0,
                        toward: first,
                    });
                }
                self.conditions.push(Condition {
                    node: start,
                    order: 1,
                    toward: first,
                });
                for node in start + 1..end {
                    let toward = inside(node, node + 1);
                    self.conditions.push(Condition {
                        node,
                        order: 0,
                        toward,
                    });
                    if self.joins[node] == Join::Hermite {
                        self.conditions.push(Condition {
                            node,
                            order: 1,
                            toward,
                        });
                    }
                }
                let toward = inside(end - 1, end);
                self.conditions.push(Condition {
                    node: end,
                    order: 1,
                    toward,
                });
                self.conditions.push(Condition {
                    node: end,
                    order: 0,
                    toward,
                });
                start = end;
            }
        }
        self.knots
            .extend(std::iter::repeat_n(self.nodes[last].clone(), 4));
        self.knots64 = self.knots.iter().map(Rational::to_f64_nearest).collect();
        if !self.plain() {
            let n = self.conditions.len();
            if n + 4 != self.knots.len() {
                return Err(fit_failure("a fit's conditions do not match its knots"));
            }
            let mut matrix = vec![0.0; n * n];
            for (row, condition) in self.conditions.iter().enumerate() {
                dec.charge_work(1)?;
                let site = self.at[condition.node];
                if !(self.at[0] < condition.toward && condition.toward < self.at[last]) {
                    return Err(fit_failure("a fit span is too short to read"));
                }
                let index = nurbs::span(&self.knots64, 3, n, condition.toward);
                let (values, first) = nurbs::basis(&self.knots64, 3, index, site);
                let weights = if condition.order == 0 { values } else { first };
                for (k, weight) in weights.into_iter().enumerate() {
                    matrix[row * n + index - 3 + k] = weight;
                }
            }
            self.solver = Some(Solver::new(matrix, n, dec)?);
        }
        Ok(())
    }

    /// The controls of the fit through one row of data, in the order of the
    /// conditions.
    fn solve<const D: usize>(
        &self,
        data: &[[f64; D]],
        dec: &mut Decider,
    ) -> Result<Vec<[f64; D]>, Refusal> {
        match &self.solver {
            None => Ok(nurbs::interpolate(&self.at, data, dec)?.1),
            Some(solver) => {
                dec.charge_work(data.len() as u64)?;
                Ok(solver.solve(data))
            }
        }
    }

    /// Where the fit is checked: the eighths of every span, each with
    /// whether it is a node.
    fn checks(&self) -> Vec<(f64, bool)> {
        if self.plain() {
            let range = [self.at[0], self.at[self.spans()]];
            return nodes(range, self.parts * CHECKS_PER_SPAN)
                .into_iter()
                .enumerate()
                .map(|(i, t)| (t, i % CHECKS_PER_SPAN == 0))
                .collect();
        }
        let mut out = Vec::with_capacity(self.spans() * CHECKS_PER_SPAN + 1);
        for pair in self.at.windows(2) {
            for part in 0..CHECKS_PER_SPAN {
                let share = part as f64 / CHECKS_PER_SPAN as f64;
                out.push((pair[0] + (pair[1] - pair[0]) * share, part == 0));
            }
        }
        out.push((self.at[self.spans()], true));
        out
    }

    /// The spans as intervals that hold them.
    fn cells(&self) -> Vec<I> {
        self.nodes
            .windows(2)
            .map(|pair| between(rational(&pair[0]).lo(), rational(&pair[1]).hi()))
            .collect()
    }
}

/// The middle of a cell and a bound on the distance from it to any point of
/// the cell.
fn middle(cell: I) -> (f64, f64) {
    let m = cell.mid();
    (m, up((m - cell.lo()).max(cell.hi() - m)))
}

fn halves(cell: I) -> [I; 2] {
    let m = cell.mid();
    [between(cell.lo(), m), between(m, cell.hi())]
}

/// The powers `h^0` to `h^ORDER` of a half width, as intervals.
fn powers(h: f64) -> [I; ORDER + 1] {
    let mut out = [one(); ORDER + 1];
    for i in 1..=ORDER {
        out[i] = out[i - 1] * point(h);
    }
    out
}

/// The Bernstein coefficients on `[-1, 1]` of the cubic with the monomial
/// coefficients `g`. Its values there lie in their hull.
fn bernstein(g: [I; 4]) -> [I; 4] {
    let third = one() / point(3.0);
    [
        g[0] - g[1] + g[2] - g[3],
        g[0] - g[1] * third - g[2] * third + g[3],
        g[0] + g[1] * third - g[2] * third - g[3],
        g[0] + g[1] + g[2] + g[3],
    ]
}

fn norm_up(parts: [f64; 3]) -> f64 {
    let sum = parts
        .iter()
        .fold(point(0.0), |sum, part| sum + point(*part).square());
    sum.sqrt().map_or(f64::INFINITY, |root| root.hi())
}

/// A proved bound on `|fit - warp(source)|` over one cell of a curve, or
/// infinity where an enclosure failed.
fn curve_cell(source: &CurveSource, fit: &SplineCurve, bounds: &WarpBounds, cell: I) -> f64 {
    let (m, h) = middle(cell);
    let at = Jet::variable(Shape::line(3), 0, point(m));
    let over = Jet::variable(Shape::line(ORDER), 0, cell);
    let (Some(source_at), Some(fit_at), Some(source_over)) =
        (source.jet(&at, m), fit.jet(&at, m), source.jet(&over, m))
    else {
        return f64::INFINITY;
    };
    let target = bounds.map(&source_at);
    let target_over = bounds.map(&source_over);
    let h = powers(h);
    norm_up(std::array::from_fn(|c| {
        let g = std::array::from_fn(|i| {
            (fit_at[c].coefficient(i, 0) - target[c].coefficient(i, 0)) * h[i]
        });
        let cubic = bernstein(g).iter().map(magnitude).fold(0.0, f64::max);
        let remainder = point(magnitude(&target_over[c].coefficient(ORDER, 0))) * h[ORDER];
        (point(cubic) + remainder).hi()
    }))
}

/// A proved bound on `|fit - warp(source)|` over the whole range, or `None`
/// where some cell stays over `limit` after subdivision.
fn certify_curve(
    source: &CurveSource,
    fit: &SplineCurve,
    layout: &Layout,
    bounds: &WarpBounds,
    limit: f64,
    dec: &mut Decider,
) -> Result<Option<f64>, Refusal> {
    let mut worst = 0.0_f64;
    let mut stack: Vec<(I, usize)> = layout.cells().into_iter().map(|c| (c, 0)).collect();
    while let Some((cell, depth)) = stack.pop() {
        dec.charge_work(CURVE_CELL_WORK)?;
        let bound = curve_cell(source, fit, bounds, cell);
        if bound <= limit {
            worst = worst.max(bound);
        } else if depth < CELL_DEPTH {
            stack.extend(halves(cell).map(|half| (half, depth + 1)));
        } else {
            return Ok(None);
        }
    }
    Ok(Some(worst))
}

/// A fitted cubic with its proof.
#[derive(Debug)]
pub(super) struct CurveFit {
    pub knots: Vec<Rational>,
    pub controls: Vec<V>,
    /// Proved upper bound on the distance from the warped source at every
    /// parameter of the range, in millimetres.
    pub bound: f64,
}

fn curve_data(
    source: &CurveSource,
    warp: &Warp,
    bounds: &WarpBounds,
    layout: &Layout,
    dec: &mut Decider,
) -> Result<Vec<V>, Refusal> {
    dec.charge_work(layout.conditions.len() as u64)?;
    layout
        .conditions
        .iter()
        .map(|condition| {
            let t = layout.at[condition.node];
            if condition.order == 0 {
                return Ok(warp.map(source.point(t)));
            }
            let seed = Jet::variable(Shape::line(1), 0, point(t));
            let jet = source
                .jet(&seed, condition.toward)
                .ok_or_else(|| fit_failure("a source edge has no derivative at a knot"))?;
            Ok(bounds.map(&jet).map(|c| c.coefficient(1, 0).mid()))
        })
        .collect()
}

/// Fits the warp of a source curve over `range`: sampled within `goal` and
/// proved within twice it.
pub(super) fn fit_curve(
    source: &CurveSource,
    range: [Rational; 2],
    warp: &Warp,
    bounds: &WarpBounds,
    goal: f64,
    dec: &mut Decider,
) -> Result<CurveFit, Refusal> {
    let breaks = source.breaks(range.each_ref());
    let mut layout = Layout::new(range, breaks, dec)?;
    let too_many = || {
        fit_failure(format!(
            "a warped edge needs more than {MAX_SPANS} spans to come within {goal:e} mm; no tolerance was enlarged"
        ))
    };
    if layout.spans() > MAX_SPANS {
        return Err(too_many());
    }
    loop {
        let data = curve_data(source, warp, bounds, &layout, dec)?;
        let controls = layout.solve(&data, dec)?;
        let locations = layout.checks();
        dec.charge_work(locations.len() as u64)?;
        let mut error = 0.0_f64;
        for (t, _) in locations {
            let fitted = nurbs::evaluate(&layout.knots64, &controls, t);
            error = error.max(distance(fitted, warp.map(source.point(t))));
        }
        if !error.is_finite() {
            return Err(fit_failure("a warped edge is not finite"));
        }
        if error <= goal {
            let spline = SplineCurve::fitted(layout.knots.clone(), &controls);
            if let Some(bound) = certify_curve(source, &spline, &layout, bounds, 2.0 * goal, dec)? {
                return Ok(CurveFit {
                    knots: layout.knots,
                    controls,
                    bound,
                });
            }
        }
        if layout.refined_spans() > MAX_SPANS {
            return Err(too_many());
        }
        layout.refine(dec)?;
    }
}

/// A tensor-product cubic B-spline in binary64, u-major controls.
struct Tensor<'a> {
    knots: [&'a [f64]; 2],
    controls: &'a [Vec<V>],
}

impl Tensor<'_> {
    fn point(&self, uv: [f64; 2]) -> V {
        let column: Vec<V> = self
            .controls
            .iter()
            .map(|row| nurbs::evaluate(self.knots[1], row, uv[1]))
            .collect();
        nurbs::evaluate(self.knots[0], &column, uv[0])
    }
}

/// The bound of one cell of a surface, with the parts of its remainder that
/// each variable's spacing drives.
struct CellBound {
    bound: f64,
    along: [f64; 2],
}

fn surface_cell(
    source: &SurfaceSource,
    fit: &SplineSurface,
    bounds: &WarpBounds,
    cell: [I; 2],
) -> CellBound {
    let failed = CellBound {
        bound: f64::INFINITY,
        along: [f64::INFINITY; 2],
    };
    let (mu, hu) = middle(cell[0]);
    let (mv, hv) = middle(cell[1]);
    let at = [mu, mv];
    let tight = Shape::square(3);
    let seeds = [
        Jet::variable(tight, 0, point(mu)),
        Jet::variable(tight, 1, point(mv)),
    ];
    let wide = Shape::square(ORDER);
    let over = [
        Jet::variable(wide, 0, cell[0]),
        Jet::variable(wide, 1, cell[1]),
    ];
    let (Some(source_at), Some(fit_at), Some(source_over)) = (
        source.jet(&seeds[0], &seeds[1], at),
        fit.jet(&seeds[0], &seeds[1], at),
        source.jet(&over[0], &over[1], at),
    ) else {
        return failed;
    };
    let target = bounds.map(&source_at);
    let target_over = bounds.map(&source_over);
    let (hu, hv) = (powers(hu), powers(hv));
    let mut along = [0.0_f64; 2];
    let bound = norm_up(std::array::from_fn(|c| {
        // The bicubic part, in Bernstein form over the cell.
        let mut g = [[point(0.0); 4]; 4];
        for (i, row) in g.iter_mut().enumerate() {
            for (j, slot) in row.iter_mut().enumerate() {
                *slot = (fit_at[c].coefficient(i, j) - target[c].coefficient(i, j)) * hu[i] * hv[j];
            }
        }
        let rows = g.map(bernstein);
        let mut cubic = 0.0_f64;
        for j in 0..4 {
            let column = bernstein(std::array::from_fn(|i| rows[i][j]));
            cubic = column.iter().map(magnitude).fold(cubic, f64::max);
        }
        // Taylor's remainder: the fourth power of u, then of v at each of
        // the kept powers of u.
        let in_u = (point(magnitude(&target_over[c].coefficient(ORDER, 0))) * hu[ORDER]).hi();
        let mut in_v = point(0.0);
        for i in 0..ORDER {
            in_v =
                in_v + point(magnitude(&target_over[c].coefficient(i, ORDER))) * hu[i] * hv[ORDER];
        }
        let in_v = in_v.hi();
        along = [along[0].max(in_u), along[1].max(in_v)];
        (point(cubic) + point(in_u) + point(in_v)).hi()
    }));
    CellBound { bound, along }
}

/// A proved bound on `|fit - warp(source)|` over the whole box, or the
/// variables to refine where some cell stays over `limit`.
fn certify_surface(
    source: &SurfaceSource,
    fit: &SplineSurface,
    layouts: &[Layout; 2],
    bounds: &WarpBounds,
    limit: f64,
    dec: &mut Decider,
) -> Result<Result<f64, [bool; 2]>, Refusal> {
    let mut worst = 0.0_f64;
    let v_cells = layouts[1].cells();
    let mut stack: Vec<([I; 2], usize)> = Vec::new();
    for u in layouts[0].cells() {
        for v in &v_cells {
            stack.push(([u, *v], 0));
        }
    }
    while let Some((cell, depth)) = stack.pop() {
        dec.charge_work(SURFACE_CELL_WORK)?;
        let found = surface_cell(source, fit, bounds, cell);
        if found.bound <= limit {
            worst = worst.max(found.bound);
        } else if depth < CELL_DEPTH {
            for u in halves(cell[0]) {
                for v in halves(cell[1]) {
                    stack.push(([u, v], depth + 1));
                }
            }
        } else {
            // The variable whose fourth derivative drives the remainder is
            // the one a finer fit helps; both where neither leads.
            let [u, v] = found.along;
            let mut refine = [u >= v / 4.0, v >= u / 4.0];
            if !u.is_finite() || !v.is_finite() || refine == [false; 2] {
                refine = [true; 2];
            }
            return Ok(Err(refine));
        }
    }
    Ok(Ok(worst))
}

/// A fitted bicubic with its proof.
#[derive(Debug)]
pub(super) struct SurfaceFit {
    pub knots: [Vec<Rational>; 2],
    /// Rows of controls, u-major.
    pub controls: Vec<Vec<V>>,
    /// Proved upper bound on the distance from the warped source at every
    /// point of the fitted box, in millimetres.
    pub bound: f64,
}

/// The warped source at one pair of conditions: a value, or a first or mixed
/// derivative from the series at the node.
fn surface_datum(
    source: &SurfaceSource,
    warp: &Warp,
    bounds: &WarpBounds,
    uv: [f64; 2],
    conditions: [&Condition; 2],
) -> Result<V, Refusal> {
    let orders = conditions.map(|c| c.order);
    if orders == [0, 0] {
        return Ok(warp.map(source.point(uv)));
    }
    let shape = Shape { u: 1, v: 1 };
    let jet: Jet3 = source
        .jet(
            &Jet::variable(shape, 0, point(uv[0])),
            &Jet::variable(shape, 1, point(uv[1])),
            conditions.map(|c| c.toward),
        )
        .ok_or_else(|| fit_failure("a source face has no derivative at a knot"))?;
    Ok(bounds
        .map(&jet)
        .map(|c| c.coefficient(orders[0], orders[1]).mid()))
}

/// Tensor-product interpolation (The NURBS Book, A9.4) of the warp of a
/// source surface over `region`: every row along u, then every control
/// column along v. The spans of each direction double until its own error,
/// measured where the other direction sits on its nodes, is within half the
/// goal and the whole grid of checks is within the goal, and then until the
/// proof holds within twice the goal.
pub(super) fn fit_surface(
    source: &SurfaceSource,
    region: [[Rational; 2]; 2],
    warp: &Warp,
    bounds: &WarpBounds,
    goal: f64,
    dec: &mut Decider,
) -> Result<SurfaceFit, Refusal> {
    let [u_range, v_range] = region;
    let u_breaks = source.breaks(0, u_range.each_ref());
    let v_breaks = source.breaks(1, v_range.each_ref());
    if u_breaks
        .iter()
        .chain(&v_breaks)
        .any(|(_, join)| *join == Join::Break)
    {
        return Err(refusal(
            "deform.unsupported-face",
            "the face's spline is only C0 across a knot inside the face, and a fitted face must be smooth there",
        ));
    }
    let mut layouts = [
        Layout::new(u_range, u_breaks, dec)?,
        Layout::new(v_range, v_breaks, dec)?,
    ];
    let too_many = || {
        fit_failure(format!(
            "a warped face needs more than {MAX_SPANS} spans a side to come within {goal:e} mm; no tolerance was enlarged"
        ))
    };
    if layouts.iter().any(|layout| layout.spans() > MAX_SPANS) {
        return Err(too_many());
    }
    loop {
        let [lu, lv] = &layouts;
        dec.charge_work((lu.conditions.len() * lv.conditions.len()) as u64)?;
        // Along u for each condition of v: the controls of each v row.
        let mut rows: Vec<Vec<V>> = Vec::new();
        for cv in &lv.conditions {
            let column = lu
                .conditions
                .iter()
                .map(|cu| {
                    surface_datum(
                        source,
                        warp,
                        bounds,
                        [lu.at[cu.node], lv.at[cv.node]],
                        [cu, cv],
                    )
                })
                .collect::<Result<Vec<V>, Refusal>>()?;
            let fitted = lu.solve(&column, dec)?;
            if rows.is_empty() {
                rows = vec![Vec::with_capacity(lv.conditions.len()); fitted.len()];
            }
            for (i, control) in fitted.into_iter().enumerate() {
                rows[i].push(control);
            }
        }
        // Along v for each u control.
        let mut controls = Vec::with_capacity(rows.len());
        for row in &rows {
            controls.push(lv.solve(row, dec)?);
        }
        let tensor = Tensor {
            knots: [&lu.knots64, &lv.knots64],
            controls: &controls,
        };
        let cu = lu.checks();
        let cv = lv.checks();
        dec.charge_work((cu.len() * cv.len()) as u64)?;
        let mut along = [0.0_f64; 2];
        let mut whole = 0.0_f64;
        for (uu, u_node) in &cu {
            for (vv, v_node) in &cv {
                let uv = [*uu, *vv];
                let error = distance(tensor.point(uv), warp.map(source.point(uv)));
                whole = whole.max(error);
                if *v_node {
                    along[0] = along[0].max(error);
                }
                if *u_node {
                    along[1] = along[1].max(error);
                }
            }
        }
        if !whole.is_finite() {
            return Err(fit_failure("a warped face is not finite"));
        }
        let refine = if whole <= goal {
            let spline = SplineSurface::fitted([lu.knots.clone(), lv.knots.clone()], &controls);
            match certify_surface(source, &spline, &layouts, bounds, 2.0 * goal, dec)? {
                Ok(bound) => {
                    let [lu, lv] = layouts;
                    return Ok(SurfaceFit {
                        knots: [lu.knots, lv.knots],
                        controls,
                        bound,
                    });
                }
                Err(refine) => refine,
            }
        } else {
            let mut refine = along.map(|error| error > goal / 2.0);
            if refine == [false; 2] {
                refine = [true; 2];
            }
            refine
        };
        for axis in 0..2 {
            if refine[axis] {
                if layouts[axis].refined_spans() > MAX_SPANS {
                    return Err(too_many());
                }
                layouts[axis].refine(dec)?;
            }
        }
    }
}

/// An upper bound on the warp's stretch along a source curve, for segments
/// that start on the curve and are `margin` long at most
/// ([`WarpBounds::stretch`]). The curve is read between its own knots, each
/// stretch in sixteen cells.
pub(super) fn curve_stretch(
    source: &CurveSource,
    range: &[Rational; 2],
    bounds: &WarpBounds,
    margin: f64,
    dec: &mut Decider,
) -> Result<f64, Refusal> {
    let shape = Shape::line(0);
    let mut cuts = vec![range[0].clone()];
    cuts.extend(
        source
            .breaks(range.each_ref())
            .into_iter()
            .map(|(knot, _)| knot),
    );
    cuts.push(range[1].clone());
    let mut worst = 1.0_f64;
    for pair in cuts.windows(2) {
        let mut cells = vec![between(rational(&pair[0]).lo(), rational(&pair[1]).hi())];
        for _ in 0..4 {
            cells = cells.into_iter().flat_map(halves).collect();
        }
        dec.charge_work(cells.len() as u64)?;
        for cell in cells {
            let Some(p) = source.jet(&Jet::constant(shape, cell), cell.mid()) else {
                return Ok(f64::INFINITY);
            };
            worst = worst.max(bounds.stretch(&p.map(|c| c.coefficient(0, 0)), margin));
        }
    }
    Ok(worst)
}

/// The range of the two coordinates the bend's domain rules read, `u` from
/// the axis and `v` along the binormal, over a face's box: the hulls of
/// interval enclosures of the source over cells, quartered where `u` is
/// undecided. The cells start between the source's own knots, so each reads
/// one polynomial piece. `Err` holds the `u` of a cell that reaches the
/// axis.
pub(super) fn bend_extent(
    source: &SurfaceSource,
    region: &[[Rational; 2]; 2],
    bounds: &WarpBounds,
    dec: &mut Decider,
) -> Result<Result<[I; 2], I>, Refusal> {
    // Every cell is halved this many times along each variable before it is
    // read, and up to this many times more where `u` is undecided.
    const FIRST: usize = 2;
    const DEPTH: usize = 6;
    let shape = Shape { u: 0, v: 0 };
    let sides: [Vec<I>; 2] = std::array::from_fn(|axis| {
        let [lo, hi] = region[axis].each_ref();
        let mut cuts = vec![lo.clone()];
        cuts.extend(
            source
                .breaks(axis, [lo, hi])
                .into_iter()
                .map(|(knot, _)| knot),
        );
        cuts.push(hi.clone());
        cuts.windows(2)
            .map(|pair| between(rational(&pair[0]).lo(), rational(&pair[1]).hi()))
            .collect()
    });
    let mut stack: Vec<([I; 2], usize)> = Vec::new();
    for u in &sides[0] {
        for v in &sides[1] {
            stack.push(([*u, *v], 0));
        }
    }
    let mut extent: Option<[I; 2]> = None;
    while let Some((cell, depth)) = stack.pop() {
        dec.charge_work(1)?;
        let quarter = |stack: &mut Vec<([I; 2], usize)>| {
            for a in halves(cell[0]) {
                for b in halves(cell[1]) {
                    stack.push(([a, b], depth + 1));
                }
            }
        };
        if depth < FIRST {
            quarter(&mut stack);
            continue;
        }
        let at = [cell[0].mid(), cell[1].mid()];
        let reading = source
            .jet(
                &Jet::constant(shape, cell[0]),
                &Jet::constant(shape, cell[1]),
                at,
            )
            .map(|p| p.map(|c| c.coefficient(0, 0)))
            .and_then(|p| bounds.bend_coordinates(&p));
        let Some([u, v]) = reading else {
            return Ok(Err(I::entire()));
        };
        if u.lo() > 0.0 {
            extent = Some(match extent {
                None => [u, v],
                Some([eu, ev]) => [eu.hull(&u), ev.hull(&v)],
            });
        } else if depth < DEPTH && u.hi() > 0.0 {
            quarter(&mut stack);
        } else {
            return Ok(Err(u));
        }
    }
    Ok(Ok(extent.expect("a box has cells")))
}
