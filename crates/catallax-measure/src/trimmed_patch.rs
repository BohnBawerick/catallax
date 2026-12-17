//! Flux, area and moments of a rational patch face that sections trim.
//!
//! The face lies on one exact rational patch and is bounded by parts of the
//! patch's rows and by sections of its own chart. By Green's theorem the
//! integral of a form `f(u, v)` over the trimmed domain is `∮ F dv` around
//! its loops, with `F(u, v)` the integral of `f(s, v)` from the first row
//! `u = u0` to `u`. Rows of constant `v` add nothing, nor does the first row.
//!
//! The form is one polynomial program per Bézier span. Along a boundary piece
//! in span column `i` and span row `j`, `F` is the whole width of each
//! column before `i` plus the reach into column `i`. In each span's own
//! Bézier parameters the knot widths cancel between `dσ` and `dv`, so every
//! term is a [`Program::boundary_panel`] in those parameters: the piece's own
//! reach with its span's forms, and a full column with each earlier span's.
//! Span lines inside the face never need to be found.
//!
//! A loop runs counterclockwise in the chart when the face keeps the patch's
//! sense, so the face integral is the loop sum, negated for an opposite face.
//! The signed parameter area comes out of the same panels and must agree.

use crate::integrate::{BoundaryJets, Checked, Program, Stop, Work};
use crate::surface::Property;
use catallax_intersect::{CurveTrace, TracePiece};
use catallax_numbers::{
    Ball, Decider, Integer, Outcome, Rational, Real, Refusal, StrictSign, ZeroProof,
};
use catallax_shapes::{Curve, RPoint3, SplineBoundary, SplineSupport, Surface};
use catallax_topology::{EdgeId, FaceId, Loop, Model, Sense};
use std::cmp::Ordering;
use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

/// How many times a panel may halve both ways where wide enclosures leave a
/// division or square root undecided.
const WIDE_SPLITS: u32 = 6;

pub(crate) struct Face {
    programs: Vec<Program>,
    sources: Vec<Source>,
    terms: Vec<Term>,
    base: Rational,
    same: bool,
    /// Panel depths along the pieces and across the reach.
    levels: [u32; 2],
    /// The last attempt's quadrature remainder widths on those two axes.
    errors: [f64; 2],
    best: Option<Vec<Ball>>,
}

/// Where a boundary piece runs, in the Bézier parameters of its span.
enum Source {
    /// A section trace piece of the patch's own chart, with each axis's map
    /// `local = knot scale + offset` into its span.
    Section {
        piece: TracePiece,
        map: [[Rational; 2]; 2],
    },
    /// Part of the last row of constant `u`, from one local `v` to another.
    Line { v: [Real; 2] },
}

/// One integral along a source: with `u = None` the reach to the source's
/// own `u`, otherwise a whole column, reaching the constant far side.
struct Term {
    source: usize,
    u: Option<Rational>,
    program: usize,
    reversed: bool,
}

struct Jets<'a> {
    source: &'a Source,
    u: Option<&'a Rational>,
}

impl BoundaryJets for Jets<'_> {
    fn jets(&self, t: &Ball, order: usize, work: &mut Work) -> Checked<[Vec<Ball>; 2]> {
        let zero = work.rational(&Rational::zero())?;
        let [mut u_jet, v_jet] = match self.source {
            Source::Section { piece, map } => {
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
            u_jet[0] = work.rational(u)?;
        }
        Ok([u_jet, v_jet])
    }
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

/// A trimmed face whose every boundary curve is a patch row or a section of
/// its own chart. `None` for any other face, which keeps the complete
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
    let definition = model.face(face);
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) =
        model.geom().surface(definition.surface)
    else {
        return Ok(None);
    };
    let mut coedges = Vec::new();
    let mut sections = 0;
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
                    sections += 1;
                }
                Curve::BSpline(_) | Curve::Line(_) => {}
                _ => return Ok(None),
            }
            coedges.push(*c);
        }
    }
    if sections == 0 {
        return Ok(None);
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
    let far = &base + &Rational::one();
    let mut sources = Vec::new();
    // Spans by column and row, each with its terms' sources.
    let mut needed: BTreeMap<[usize; 2], ()> = BTreeMap::new();
    let mut pending: Vec<(usize, Option<Rational>, [usize; 2], bool)> = Vec::new();
    let half = Ball::from_rational(&Rational::one().mul_pow2(-1), 128);
    for c in coedges {
        dec.check_deadline()?;
        let use_ = model.coedge(c);
        let edge = model.edge(use_.edge);
        let curve = model.geom().curve(edge.curve);
        if let Curve::PatchSection(_) = curve {
            let mut from = edge.start.map(|v| model.vertex(v).point);
            let mut to = edge.end.map(|v| model.vertex(v).point);
            if edge.sense == Sense::Reversed {
                std::mem::swap(&mut from, &mut to);
            }
            let traced = match curves.entry(use_.edge) {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => entry.insert(Arc::new(
                    catallax_intersect::trace(model.geom(), edge.curve, from, to, dec)?.value,
                )),
            };
            let reversed = (edge.sense == Sense::Reversed) != (use_.sense == Sense::Reversed);
            for piece in traced.pieces() {
                let Some(middle) = piece.section_parameters(&half, 0, dec)? else {
                    return Ok(None);
                };
                let (Some(column), Some(row)) =
                    (axes[0].index(&middle[0][0]), axes[1].index(&middle[0][1]))
                else {
                    return Ok(None);
                };
                sources.push(Source::Section {
                    piece: piece.clone(),
                    map: [axes[0].map(column), axes[1].map(row)],
                });
                let source = sources.len() - 1;
                pending.push((source, None, [column, row], reversed));
                for earlier in 0..column {
                    pending.push((source, Some(far.clone()), [earlier, row], reversed));
                }
            }
            continue;
        }
        let mut side = None;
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
        match side {
            None => return Ok(None),
            // Rows of constant v, and the first row, add nothing.
            Some(SplineBoundary::VMin | SplineBoundary::VMax | SplineBoundary::UMin) => {}
            Some(SplineBoundary::UMax) => {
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
                        pending.push((source, Some(far.clone()), [column, row], reversed));
                    }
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
        levels: [0; 2],
        errors: [0.; 2],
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
            return self
                .panels([depth; 2], false, work)
                .map(|(values, _)| values);
        }
        if let Some(best) = &self.best {
            if best.iter().zip(rest).all(|(own, rest)| {
                (own.hi() - own.lo()) * Rational::from_i64(8) <= rest.hi() - rest.lo()
            }) {
                return Ok(best.clone());
            }
            // Refine the axis whose quadrature remainder was the wider.
            let axis = usize::from(self.errors[1] > self.errors[0]);
            self.levels[axis] += 1;
        }
        let (values, errors) = self.panels(self.levels, true, work)?;
        self.errors = errors;
        self.best = Some(values.clone());
        Ok(values)
    }

    /// One panel of a term. As along a trace ([`crate::engine::trace_panel`]),
    /// a panel whose section jets refuse over its range is halved along the
    /// piece while they hold at its midpoint. A panel whose enclosures are
    /// too wide to decide a division or square root is halved both ways.
    #[allow(clippy::too_many_arguments)]
    fn panel(
        &self,
        term: &Term,
        jets: &Jets<'_>,
        t: [Rational; 2],
        tau: [Rational; 2],
        base: &Ball,
        rule: Option<&crate::integrate::GaussRule>,
        split: u32,
        errors: &mut [f64; 2],
        work: &mut Work,
    ) -> Result<Vec<Ball>, Stop> {
        let found = self.programs[term.program].boundary_panel(
            [&t[0], &t[1]],
            [&tau[0], &tau[1]],
            base,
            jets,
            rule,
            errors,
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
            let values = self.panel(term, jets, t, tau, base, rule, split + 1, errors, work)?;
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

    fn panels(
        &self,
        levels: [u32; 2],
        gauss: bool,
        work: &mut Work,
    ) -> Result<(Vec<Ball>, [f64; 2]), Stop> {
        let counts = [
            1u64.checked_shl(levels[0]).ok_or(Stop::Budget)?,
            1u64.checked_shl(levels[1]).ok_or(Stop::Budget)?,
        ];
        let panels = counts[0]
            .checked_mul(counts[1])
            .and_then(|cells| cells.checked_mul(self.terms.len() as u64))
            .ok_or(Stop::Budget)?;
        if panels > work.remaining() {
            return Err(Stop::Budget);
        }
        let rule = if gauss {
            Some(work.gauss_rule()?)
        } else {
            None
        };
        let cuts: [Vec<Rational>; 2] = std::array::from_fn(|axis| {
            (0..=counts[axis])
                .map(|i| {
                    Rational::from_integer(Integer::from_u64(i)).mul_pow2(-i64::from(levels[axis]))
                })
                .collect()
        });
        let base = work.rational(&self.base)?;
        let mut sums: Option<Vec<Ball>> = None;
        let mut errors = [0.; 2];
        for term in &self.terms {
            let jets = Jets {
                source: &self.sources[term.source],
                u: term.u.as_ref(),
            };
            for t in cuts[0].windows(2) {
                for tau in cuts[1].windows(2) {
                    let values = self.panel(
                        term,
                        &jets,
                        [t[0].clone(), t[1].clone()],
                        [tau[0].clone(), tau[1].clone()],
                        &base,
                        rule.as_deref(),
                        0,
                        &mut errors,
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
        let mut values = sums.ok_or(Stop::Budget)?;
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
        Ok((values, errors))
    }
}
