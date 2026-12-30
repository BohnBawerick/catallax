//! Flux, area and moments of a rational patch face that sections trim.
//!
//! The face lies on one exact rational patch and is bounded by parts of the
//! patch's rows, by sections of its own chart and by plane cuts across it. By Green's theorem the
//! integral of a form `f(u, v)` over the trimmed domain is `∮ F dv` around
//! its loops, with `F(u, v)` the integral of `f(s, v)` from the first row
//! `u = u0` to `u`. Rows of constant `v` add nothing, nor does the first row.
//!
//! The form is one polynomial program per Bézier span. Along a boundary piece
//! in span column `i` and span row `j`, `F` is the whole width of each
//! column before `i` plus the reach into column `i`. In each span's own
//! Bézier parameters the knot widths cancel between `dσ` and `dv`, so every
//! term is an integral over the piece's parameter and the reach in those
//! parameters: the piece's own reach with its span's forms, and a full
//! column with each earlier span's. Span lines inside the face never need to
//! be found.
//!
//! The first rounds take box enclosures of each term. Later rounds take
//! sixteen-point Gauss panels over the piece and the reach, whose error
//! follows from the term's bound on complex disks round each panel; along a
//! section the solved chart coordinate is then a Taylor model of the cut's
//! root, certified on those disks (see [`crate::integrate::section`]).
//!
//! A loop runs counterclockwise in the chart when the face keeps the patch's
//! sense, so the face integral is the loop sum, negated for an opposite face.
//! The signed parameter area comes out of the same panels and must agree.

use crate::integrate::section::{Along, Halve};
use crate::integrate::{BoundaryJets, Builder, Checked, Program, Stop, Work};
use crate::surface::Property;
use catallax_boolean::EdgeOnPatch;
use catallax_intersect::{CurveTrace, TracePiece};
use catallax_numbers::{
    Ball, Decider, Integer, Outcome, Rational, Real, Refusal, StrictSign, ZeroProof,
};
use catallax_shapes::{Curve, RPoint3, RationalPatch, SplineBoundary, SplineSupport, Surface};
use catallax_topology::{CoedgeId, EdgeId, FaceId, Loop, Model, Sense};
use std::cmp::Ordering;
use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

mod separable;

/// How many times a panel may halve both ways where wide enclosures leave a
/// division or square root undecided.
const WIDE_SPLITS: u32 = 6;

pub(crate) struct Face {
    programs: Vec<Program>,
    sources: Vec<Source>,
    terms: Vec<Term>,
    base: Rational,
    same: bool,
    /// Each span's forms where its weight separates, by program.
    separable: Vec<Option<separable::SpanForms>>,
    /// Each term's program over its path and reach, or over its path alone
    /// where its span's weight separates, built on first use.
    composites: Vec<Program>,
    /// The latest contribution, with the level of tolerance its panels ran
    /// at.
    best: Option<(u32, Vec<Ball>)>,
}

/// A section trace piece of the patch's own chart, with each axis's map
/// `local = knot scale + offset` into its span.
struct Section {
    piece: TracePiece,
    map: [[Rational; 2]; 2],
}

/// Where a boundary piece runs, in the Bézier parameters of its span.
enum Source {
    /// A section of the patch's own chart.
    Section(Box<Section>),
    /// Part of a line of constant `u`, from one local `v` to another. Its terms
    /// hold the `u`.
    Line { v: [Real; 2] },
}

/// One integral along a source: with `u = None` the reach to the source's
/// own `u`, otherwise a whole column, reaching the constant far side.
struct Term {
    source: usize,
    u: Option<Real>,
    program: usize,
    reversed: bool,
}

struct Jets<'a> {
    source: &'a Source,
    u: Option<&'a Real>,
}

impl BoundaryJets for Jets<'_> {
    fn jets(&self, t: &Ball, order: usize, work: &mut Work) -> Checked<[Vec<Ball>; 2]> {
        let zero = work.rational(&Rational::zero())?;
        let [mut u_jet, v_jet] = match self.source {
            Source::Section(section) => {
                let Section { piece, map } = &**section;
                let found = piece
                    .section_parameters(t, order, work.dec)?
                    .ok_or_else(|| Stop::Refusal(domain("a section piece lost its chart")))?;
                let mut jets = [Vec::with_capacity(order + 1), Vec::with_capacity(order + 1)];
                for (k, coefficients) in found.iter().enumerate() {
                    for axis in 0..2 {
                        let scale = work.rational(&map[axis][0])?;
                        let mut value = work.mul(&coefficients[axis], &scale)?;
                        if k == 0 {
                            let offset = work.rational(&map[axis][1])?;
                            value = work.add(&value, &offset)?;
                        }
                        jets[axis].push(value);
                    }
                }
                jets
            }
            Source::Line { v } => {
                let start = work.dec.enclose_at(&v[0], work.precision)?;
                let end = work.dec.enclose_at(&v[1], work.precision)?;
                let rate = work.sub(&end, &start)?;
                let along = work.mul(&rate, t)?;
                let mut v_jet = vec![zero.clone(); order + 1];
                v_jet[0] = work.add(&start, &along)?;
                if order > 0 {
                    v_jet[1] = rate;
                }
                [vec![zero.clone(); order + 1], v_jet]
            }
        };
        if let Some(u) = self.u {
            u_jet = vec![zero; order + 1];
            u_jet[0] = work.dec.enclose_at(u, work.precision)?;
        }
        Ok([u_jet, v_jet])
    }
}

/// The factors `a(u)` and `b(v)` of a weight that is their product,
/// `b = 1` for a weight in `u` alone.
fn separated(weight: &catallax_numbers::MPoly) -> Option<[Vec<(u32, Rational)>; 2]> {
    let terms: Vec<(u32, u32, Rational)> = weight
        .terms()
        .into_iter()
        .filter(|(_, coefficient)| !coefficient.is_zero())
        .map(|(power, coefficient)| (power.exponents()[0], power.exponents()[1], coefficient))
        .collect();
    if terms.iter().all(|(_, v, _)| *v == 0) {
        let a = terms.into_iter().map(|(u, _, value)| (u, value)).collect();
        return Some([a, vec![(0, Rational::one())]]);
    }
    crate::rational_patch::weight_factors(weight)
}

fn domain(detail: &str) -> Refusal {
    Refusal::new("measure.rational-patch-domain", detail)
}

fn compare(a: &Real, b: &Real, dec: &mut Decider) -> Result<Option<Ordering>, Refusal> {
    Ok(match dec.sign(&(a - b)) {
        Outcome::Proven(StrictSign::Positive) => Some(Ordering::Greater),
        Outcome::Proven(StrictSign::Negative) => Some(Ordering::Less),
        Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => {
            Some(Ordering::Equal)
        }
        Outcome::ProvenCoincident(_) => None,
        Outcome::NotExact(error) => return Err(Refusal::from(error)),
        Outcome::Refused(error) => return Err(error),
    })
}

/// The span intervals of one axis, in order, and the map of each into its
/// span's Bézier parameter.
struct Axis {
    cuts: Vec<Rational>,
    shift: Rational,
}

impl Axis {
    fn index(&self, value: &Ball) -> Option<usize> {
        let (lo, hi) = (value.lo(), value.hi());
        self.cuts
            .windows(2)
            .position(|cut| cut[0] < lo && hi < cut[1])
    }

    fn map(&self, index: usize) -> [Rational; 2] {
        let (lo, hi) = (&self.cuts[index], &self.cuts[index + 1]);
        let scale = Rational::one() / (hi - lo);
        let offset = &(-(lo * &scale)) - &self.shift;
        [scale, offset]
    }

    fn local(&self, index: usize, knot: &Real) -> Real {
        let [scale, offset] = self.map(index);
        knot * &Real::from_rational(scale) + Real::from_rational(offset)
    }
}

/// A trimmed face whose every boundary curve is a patch row, a section of its
/// own chart or a plane's cut across it. `None` for any other face, which keeps the complete
/// patch's refusal.
pub(crate) fn prepare(
    model: &Model,
    face: FaceId,
    anchor: &RPoint3,
    property: Property,
    fitted: bool,
    curves: &mut HashMap<EdgeId, Arc<CurveTrace>>,
    dec: &mut Decider,
) -> Result<Option<Face>, Refusal> {
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) =
        model.geom().surface(model.face(face).surface)
    else {
        return Ok(None);
    };
    prepare_on(model, face, patch, anchor, property, fitted, curves, dec)
}

/// As [`prepare`], for a face whose support has the points of `patch` at the
/// same parameters.
#[allow(clippy::too_many_arguments)]
pub(crate) fn prepare_on(
    model: &Model,
    face: FaceId,
    patch: &RationalPatch,
    anchor: &RPoint3,
    property: Property,
    fitted: bool,
    curves: &mut HashMap<EdgeId, Arc<CurveTrace>>,
    dec: &mut Decider,
) -> Result<Option<Face>, Refusal> {
    let definition = model.face(face);
    let mut coedges = Vec::new();
    for lp in &definition.loops {
        let Loop::Coedges(cs) = model.loop_(*lp) else {
            return Ok(None);
        };
        for c in cs {
            let edge = model.edge(model.coedge(*c).edge);
            if edge.tolerance.is_some() {
                return Ok(None);
            }
            match model.geom().curve(edge.curve) {
                Curve::PatchSection(branch) => {
                    if branch.charts().len() != 1
                        || !branch.charts()[0].shares_definition_nodes(patch)
                    {
                        return Ok(None);
                    }
                }
                Curve::BSpline(_) | Curve::Line(_) => {}
                _ => return Ok(None),
            }
            coedges.push(*c);
        }
    }
    let shift = if fitted {
        Rational::one().mul_pow2(-1)
    } else {
        Rational::zero()
    };
    // The spans must tile the domain as a grid of columns and rows.
    let mut spans = BTreeMap::new();
    for (bounds, controls) in patch.bezier_spans(dec)? {
        spans.insert(bounds.clone(), controls.to_vec());
    }
    let axes: [Axis; 2] = std::array::from_fn(|axis| {
        let mut cuts: Vec<Rational> = spans.keys().map(|bounds| bounds[axis][0].clone()).collect();
        cuts.push(patch.domain()[axis][1].clone());
        cuts.sort();
        cuts.dedup();
        Axis {
            cuts,
            shift: shift.clone(),
        }
    });
    let columns = axes[0].cuts.len() - 1;
    let rows = axes[1].cuts.len() - 1;
    if spans.len() != columns * rows
        || spans.keys().any(|bounds| {
            (0..2).any(|axis| {
                axes[axis]
                    .cuts
                    .windows(2)
                    .all(|cut| bounds[axis][0] != cut[0] || bounds[axis][1] != cut[1])
            })
        })
    {
        return Ok(None);
    }
    let base = -shift.clone();
    let far = Real::from_rational(&base + &Rational::one());
    let mut sources = Vec::new();
    // Spans by column and row, each with its terms' sources.
    let mut needed: BTreeMap<[usize; 2], ()> = BTreeMap::new();
    let mut pending: Vec<(usize, Option<Real>, [usize; 2], bool)> = Vec::new();
    let half = Ball::from_rational(&Rational::one().mul_pow2(-1), 128);
    // Edges on a line of constant u, with that u.
    let mut lines: Vec<(CoedgeId, Real)> = Vec::new();
    // Whether an edge runs inside the patch. A face of rows alone keeps the
    // complete patch's refusal.
    let mut inner = false;
    for c in coedges {
        dec.check_deadline()?;
        let use_ = model.coedge(c);
        let edge = model.edge(use_.edge);
        let curve = model.geom().curve(edge.curve);
        let mut side = None;
        if !matches!(curve, Curve::PatchSection(_)) {
            for candidate in [
                SplineBoundary::VMin,
                SplineBoundary::VMax,
                SplineBoundary::UMin,
                SplineBoundary::UMax,
            ] {
                if patch.boundary_orientation(candidate, curve, dec)?.is_some() {
                    side = Some(candidate);
                    break;
                }
            }
        }
        let Some(side) = side else {
            inner = true;
            let mut from = edge.start.map(|v| model.vertex(v).point);
            let mut to = edge.end.map(|v| model.vertex(v).point);
            if edge.sense == Sense::Reversed {
                std::mem::swap(&mut from, &mut to);
            }
            let mut reversed = (edge.sense == Sense::Reversed) != (use_.sense == Sense::Reversed);
            let pieces = if matches!(curve, Curve::PatchSection(_)) {
                match curves.entry(use_.edge) {
                    Entry::Occupied(entry) => entry.into_mut(),
                    Entry::Vacant(entry) => entry.insert(Arc::new(
                        catallax_intersect::trace(model.geom(), edge.curve, from, to, dec)?.value,
                    )),
                }
                .pieces()
                .to_vec()
            } else {
                // A plane's cut has a closed form in space. In the parameters
                // it is followed as the section that it is.
                match catallax_boolean::edge_on_patch(
                    model,
                    definition.surface,
                    patch,
                    use_.edge,
                    dec,
                )? {
                    None => return Ok(None),
                    Some(EdgeOnPatch::Row { axis: 1, .. }) => continue,
                    Some(EdgeOnPatch::Row { at, .. }) => {
                        lines.push((c, at));
                        continue;
                    }
                    Some(EdgeOnPatch::Section {
                        branch,
                        ends: [from, to],
                        along,
                    }) => {
                        reversed ^= !along;
                        branch
                            .trace_arc(Some(&from), Some(&to), dec)?
                            .into_iter()
                            .map(TracePiece::section)
                            .collect()
                    }
                }
            };
            for piece in &pieces {
                let Some(middle) = piece.section_parameters(&half, 0, dec)? else {
                    return Ok(None);
                };
                let (Some(column), Some(row)) =
                    (axes[0].index(&middle[0][0]), axes[1].index(&middle[0][1]))
                else {
                    return Ok(None);
                };
                sources.push(Source::Section(Box::new(Section {
                    piece: piece.clone(),
                    map: [axes[0].map(column), axes[1].map(row)],
                })));
                let source = sources.len() - 1;
                pending.push((source, None, [column, row], reversed));
                for earlier in 0..column {
                    pending.push((source, Some(far.clone()), [earlier, row], reversed));
                }
            }
            continue;
        };
        // Rows of constant v, and the first row, add nothing.
        if side == SplineBoundary::UMax {
            lines.push((c, Real::from_rational(patch.domain()[0][1].clone())));
        }
    }
    if !inner {
        return Ok(None);
    }
    for (c, at) in lines {
        dec.check_deadline()?;
        let use_ = model.coedge(c);
        let edge = model.edge(use_.edge);
        let (start, end) = if use_.sense == Sense::Reversed {
            (edge.end, edge.start)
        } else {
            (edge.start, edge.end)
        };
        let (Some(start), Some(end)) = (start, end) else {
            return Ok(None);
        };
        let mut ends = Vec::with_capacity(2);
        for vertex in [start, end] {
            let point = model.geom().position(model.vertex(vertex).point);
            let Some(at) = patch.parameters_at(&point, dec)? else {
                return Ok(None);
            };
            ends.push(at[1].clone());
        }
        let Some(order) = compare(&ends[0], &ends[1], dec)? else {
            return Ok(None);
        };
        let reversed = match order {
            Ordering::Less => false,
            Ordering::Greater => true,
            Ordering::Equal => continue,
        };
        let (low, high) = if reversed {
            (&ends[1], &ends[0])
        } else {
            (&ends[0], &ends[1])
        };
        // Split the row where it crosses span rows.
        for row in 0..rows {
            let cut = |index: usize| Real::from_rational(axes[1].cuts[index].clone());
            let lo = match compare(low, &cut(row), dec)? {
                Some(Ordering::Less | Ordering::Equal) => cut(row),
                Some(Ordering::Greater) => low.clone(),
                None => return Ok(None),
            };
            let hi = match compare(high, &cut(row + 1), dec)? {
                Some(Ordering::Greater | Ordering::Equal) => cut(row + 1),
                Some(Ordering::Less) => high.clone(),
                None => return Ok(None),
            };
            if compare(&lo, &hi, dec)? != Some(Ordering::Less) {
                continue;
            }
            sources.push(Source::Line {
                v: [axes[1].local(row, &lo), axes[1].local(row, &hi)],
            });
            let source = sources.len() - 1;
            for column in 0..columns {
                // The reach is each whole column before the line and the part of
                // its own column up to it.
                let cut = |index: usize| Real::from_rational(axes[0].cuts[index].clone());
                match compare(&at, &cut(column + 1), dec)? {
                    Some(Ordering::Greater | Ordering::Equal) => {
                        pending.push((source, Some(far.clone()), [column, row], reversed));
                        continue;
                    }
                    Some(Ordering::Less) => {}
                    None => return Ok(None),
                }
                match compare(&at, &cut(column), dec)? {
                    Some(Ordering::Greater) => {
                        let reach = axes[0].local(column, &at);
                        pending.push((source, Some(reach), [column, row], reversed));
                    }
                    Some(Ordering::Less | Ordering::Equal) => {}
                    None => return Ok(None),
                }
            }
        }
    }
    for (_, _, span, _) in &pending {
        needed.insert(*span, ());
    }
    let coordinates = [&anchor.x, &anchor.y, &anchor.z].map(|r| Real::from_rational(r.clone()));
    let degrees = patch.carrier().degrees();
    let mut programs = Vec::new();
    let mut separable = Vec::new();
    let mut index = BTreeMap::new();
    for span in needed.keys() {
        let bounds = [
            [
                axes[0].cuts[span[0]].clone(),
                axes[0].cuts[span[0] + 1].clone(),
            ],
            [
                axes[1].cuts[span[1]].clone(),
                axes[1].cuts[span[1] + 1].clone(),
            ],
        ];
        let controls = &spans[&bounds];
        let equations =
            crate::rational_patch::unit_equations(controls, degrees[1] + 1, &coordinates, fitted);
        index.insert(*span, programs.len());
        separable.push(
            equations[3]
                .rational()
                .and_then(separated)
                .and_then(|factors| {
                    separable::SpanForms::new(&equations, factors, property, definition.sense)
                }),
        );
        programs.push(crate::rational_patch::boundary_forms(
            &equations,
            property,
            definition.sense,
        ));
    }
    let terms = pending
        .into_iter()
        .map(|(source, u, span, reversed)| Term {
            source,
            u,
            program: index[&span],
            reversed,
        })
        .collect();
    Ok(Some(Face {
        programs,
        sources,
        terms,
        base,
        same: definition.sense == Sense::Same,
        separable,
        composites: Vec::new(),
        best: None,
    }))
}

impl Face {
    pub(crate) fn integrate(
        &mut self,
        rest: &[Ball],
        depth: u32,
        rectangle: bool,
        work: &mut Work,
    ) -> Result<Vec<Ball>, Stop> {
        if rectangle {
            return self.rectangles(depth, work);
        }
        // A contribution far inside what the rest of the body leaves stands.
        // Otherwise it runs again a level finer: the panels' tolerance
        // follows the request, not the depth.
        let mut level = 0;
        if let Some((at, best)) = &self.best {
            let narrow = best.iter().zip(rest).all(|(own, rest)| {
                (own.hi() - own.lo()) * Rational::from_i64(8) <= rest.hi() - rest.lo()
            });
            if narrow {
                return Ok(best.clone());
            }
            level = at + 1;
        }
        self.settle(level, work)?;
        let mut separable = std::mem::take(&mut self.separable);
        let found = self.term_sums(&mut separable, level, work);
        self.separable = separable;
        let sums = found?;
        let values = self.oriented(sums.ok_or(Stop::Budget)?, work)?;
        self.best = Some((level, values.clone()));
        Ok(values)
    }

    /// Readies each term's program for panels at `level`. A span whose
    /// products do not serve them takes the panels across the reach.
    fn settle(&mut self, level: u32, work: &mut Work) -> Result<(), Stop> {
        let mut changed = vec![self.composites.is_empty(); self.programs.len()];
        let precision = work.precision;
        work.precision = crate::integrate::section::precision(work);
        let mut settled = Ok(());
        for (forms, changed) in self.separable.iter_mut().zip(&mut changed) {
            let Some(found) = forms else {
                continue;
            };
            match found.settle(&self.base, level, work) {
                Ok(separable::Products::Kept) => {}
                Ok(separable::Products::Changed) => *changed = true,
                Ok(separable::Products::Missing) => {
                    *forms = None;
                    *changed = true;
                }
                Err(stop) => {
                    settled = Err(stop);
                    break;
                }
            }
        }
        work.precision = precision;
        settled?;
        let mut composites = std::mem::take(&mut self.composites).into_iter();
        self.composites = self
            .terms
            .iter()
            .map(|term| {
                let built = composites.next();
                match (built, &self.separable[term.program]) {
                    (Some(program), _) if !changed[term.program] => program,
                    (_, Some(forms)) => forms.term_program(self, term),
                    (_, None) => self.composite(term),
                }
            })
            .collect();
        Ok(())
    }

    /// The sum of every term's integral, signed by its direction.
    fn term_sums(
        &self,
        separable: &mut [Option<separable::SpanForms>],
        level: u32,
        work: &mut Work,
    ) -> Result<Option<Vec<Ball>>, Stop> {
        let mut sums: Option<Vec<Ball>> = None;
        for (term, program) in self.terms.iter().zip(&self.composites) {
            let values = crate::integrate::section::precise(work, |work| {
                match &mut separable[term.program] {
                    Some(forms) => self.separable_term(forms, term, program, level, work),
                    None => self.term_integral(term, program, level, work),
                }
            })?;
            sums = Some(match sums {
                None if term.reversed => values.iter().map(|value| -value).collect(),
                None => values,
                Some(sums) => sums
                    .iter()
                    .zip(&values)
                    .map(|(sum, value)| {
                        if term.reversed {
                            work.sub(sum, value)
                        } else {
                            work.add(sum, value)
                        }
                    })
                    .collect::<Result<_, _>>()?,
            });
        }
        Ok(sums)
    }

    /// The face's values from the loop sums, after the signed parameter
    /// area, the last sum, has checked the loops' orientation.
    fn oriented(&self, mut values: Vec<Ball>, work: &mut Work) -> Result<Vec<Ball>, Stop> {
        let area = values.pop().expect("the signed parameter area");
        let (values, area) = if self.same {
            (values, area)
        } else {
            (values.iter().map(|value| -value).collect(), -&area)
        };
        if area.hi() <= Rational::zero() {
            return Err(Stop::Refusal(domain(
                "a trimmed patch loop does not run with its face's sense",
            )));
        }
        // Until the panels settle its sign, the area only asks for finer
        // panels; the forms' enclosures hold either way.
        if area.lo() <= Rational::zero() {
            work.quadrature_dominates = true;
        }
        Ok(values)
    }

    /// The program of one term over `(a0, a1, a2, tau)`: along a section the
    /// first three are its free and solved chart coordinates and the free
    /// one's rate, along a row the first is the row's own parameter.
    fn composite(&self, term: &Term) -> Program {
        let k = Builder::default();
        let forms = &self.programs[term.program];
        let tau = k.input(3);
        let base = k.r(self.base.clone());
        let (u, v, rate) = self.chart(&k, &self.sources[term.source]);
        let u = match &term.u {
            Some(far) => k.exact(far),
            None => u,
        };
        let reach = u - base;
        let point = base + reach * tau;
        let outputs = forms.inline(&k, &[point, v, reach, rate]);
        k.finish(&outputs)
    }

    /// A source's point `(u, v)` in its span's parameters and the rate of
    /// `v`, from `(a0, a1, a2)`: along a section its free and solved chart
    /// coordinates and the free one's rate, along a row the row's own
    /// parameter.
    fn chart<'a>(
        &self,
        k: &'a Builder,
        source: &Source,
    ) -> (
        crate::integrate::Expr<'a>,
        crate::integrate::Expr<'a>,
        crate::integrate::Expr<'a>,
    ) {
        match source {
            Source::Section(section) => {
                let Section { piece, map } = &**section;
                let section = piece.section_piece().expect("a section source");
                let (at, rates) = crate::integrate::section::chart(k, section);
                let local =
                    |axis: usize| at[axis] * k.r(map[axis][0].clone()) + k.r(map[axis][1].clone());
                (local(0), local(1), rates[1] * k.r(map[1][0].clone()))
            }
            Source::Line { v } => {
                let start = k.exact(&v[0]);
                let rate = k.exact(&(&v[1] - &v[0]));
                (k.r(self.base.clone()), start + rate * k.input(0), rate)
            }
        }
    }

    /// One term over its whole piece and reach. A panel whose error is too
    /// large halves along the piece or across the reach, whichever side's
    /// error is the larger; a bound that does not close at all halves the
    /// panel's wider side, since the inputs along a whole piece are ranges,
    /// as is the reach across a whole column.
    fn term_integral(
        &self,
        term: &Term,
        program: &Program,
        level: u32,
        work: &mut Work,
    ) -> Result<Vec<Ball>, Stop> {
        let rule = work.wide_gauss_rule()?;
        let section = match &self.sources[term.source] {
            Source::Section(section) => {
                Some(section.piece.section_piece().expect("a section source"))
            }
            Source::Line { .. } => None,
        };
        let unit = || [Rational::zero(), Rational::one()];
        let mut pending = vec![(unit(), unit(), 0u32)];
        let mut path: Option<([Rational; 2], Option<Along>)> = None;
        let zero = work.rational(&Rational::zero())?;
        let mut sums = vec![zero; program.outputs_len()];
        let halves = |range: &[Rational; 2]| {
            let middle = (&range[0] + &range[1]).mul_pow2(-1);
            [
                [range[0].clone(), middle.clone()],
                [middle, range[1].clone()],
            ]
        };
        while let Some((t, tau, split)) = pending.pop() {
            work.dec.check_deadline()?;
            if path.as_ref().is_none_or(|(range, _)| range != &t) {
                path = Some((t.clone(), Along::new(section, &t, &rule, work)?));
            }
            let found = match &mut path.as_mut().expect("this panel's path").1 {
                Some(along) => {
                    crate::integrate::section::panel_2d(program, along, &tau, level, &rule, work)?
                }
                None => Err(Halve::Along),
            };
            let side = match found {
                Ok(values) => {
                    for (sum, value) in sums.iter_mut().zip(values) {
                        *sum = work.add(sum, &value)?;
                    }
                    continue;
                }
                Err(_) if split >= PANEL_SPLITS => return Err(Stop::Split),
                Err(side) => side,
            };
            let widths = [&t[1] - &t[0], &tau[1] - &tau[0]];
            // Each bound reads the other side as a range, so a panel halves
            // its wider side, and on a tie the side whose error is larger.
            let along = match widths[0].cmp(&widths[1]) {
                Ordering::Greater => true,
                Ordering::Less => false,
                Ordering::Equal => !matches!(side, Halve::Across),
            };
            if along {
                for half in halves(&t).into_iter().rev() {
                    pending.push((half, tau.clone(), split + 1));
                }
            } else {
                for half in halves(&tau).into_iter().rev() {
                    pending.push((t.clone(), half, split + 1));
                }
            }
        }
        Ok(sums)
    }

    /// Box enclosures of every term, for the first rounds.
    fn rectangles(&self, depth: u32, work: &mut Work) -> Result<Vec<Ball>, Stop> {
        let count = 1u64.checked_shl(depth).ok_or(Stop::Budget)?;
        let cuts: Vec<Rational> = (0..=count)
            .map(|i| Rational::from_integer(Integer::from_u64(i)).mul_pow2(-i64::from(depth)))
            .collect();
        let base = work.rational(&self.base)?;
        let mut sums: Option<Vec<Ball>> = None;
        for term in &self.terms {
            let jets = Jets {
                source: &self.sources[term.source],
                u: term.u.as_ref(),
            };
            for t in cuts.windows(2) {
                for tau in cuts.windows(2) {
                    let values = self.rectangle(
                        term,
                        &jets,
                        [t[0].clone(), t[1].clone()],
                        [tau[0].clone(), tau[1].clone()],
                        &base,
                        0,
                        work,
                    )?;
                    sums = Some(match sums {
                        None if term.reversed => values.iter().map(|value| -value).collect(),
                        None => values,
                        Some(sums) => sums
                            .iter()
                            .zip(&values)
                            .map(|(sum, value)| {
                                if term.reversed {
                                    work.sub(sum, value)
                                } else {
                                    work.add(sum, value)
                                }
                            })
                            .collect::<Result<_, _>>()?,
                    });
                }
            }
        }
        self.oriented(sums.ok_or(Stop::Budget)?, work)
    }

    /// One box panel of a term. As along a trace, a panel whose section jets
    /// refuse over its range is halved along the piece while they hold at
    /// its midpoint. A panel whose enclosures are too wide to decide a
    /// division or square root is halved both ways.
    #[allow(clippy::too_many_arguments)]
    fn rectangle(
        &self,
        term: &Term,
        jets: &Jets<'_>,
        t: [Rational; 2],
        tau: [Rational; 2],
        base: &Ball,
        split: u32,
        work: &mut Work,
    ) -> Result<Vec<Ball>, Stop> {
        let found = self.programs[term.program].boundary_box(
            [&t[0], &t[1]],
            [&tau[0], &tau[1]],
            base,
            jets,
            work,
        );
        let halves = |range: &[Rational; 2]| {
            let middle = (&range[0] + &range[1]).mul_pow2(-1);
            [
                [range[0].clone(), middle.clone()],
                [middle, range[1].clone()],
            ]
        };
        let parts: Vec<([Rational; 2], [Rational; 2])> = match found {
            Err(Stop::Refusal(refusal))
                if refusal.code == crate::engine::SECTION_JETS
                    && split < crate::engine::SECTION_SPLITS =>
            {
                let point = work.rational(&(&t[0] + &t[1]).mul_pow2(-1))?;
                if jets.jets(&point, 1, work).is_err() {
                    return Err(Stop::Refusal(refusal));
                }
                halves(&t).into_iter().map(|t| (t, tau.clone())).collect()
            }
            Err(Stop::Split) if split < WIDE_SPLITS => halves(&t)
                .into_iter()
                .flat_map(|t| halves(&tau).into_iter().map(move |tau| (t.clone(), tau)))
                .collect(),
            other => return other,
        };
        let mut sums: Option<Vec<Ball>> = None;
        for (t, tau) in parts {
            let values = self.rectangle(term, jets, t, tau, base, split + 1, work)?;
            sums = Some(match sums {
                None => values,
                Some(sums) => sums
                    .iter()
                    .zip(&values)
                    .map(|(a, b)| work.add(a, b))
                    .collect::<Result<_, _>>()?,
            });
        }
        Ok(sums.expect("two or four parts"))
    }
}

/// How many times a Gauss panel of a term may halve, both ways together.
const PANEL_SPLITS: u32 = 48;
