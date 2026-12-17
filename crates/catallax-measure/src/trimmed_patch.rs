//! Flux, area and moments of a rational patch face that sections trim.
//!
//! The face is one exact Bézier span of its patch, bounded by parts of the
//! patch's rows and by sections of its own chart. By Green's theorem the
//! integral of a form `f(u, v)` over the trimmed domain is `∮ F dv` around
//! its loops, with `F(u, v)` the integral of `f(s, v)` from the base row
//! `u = b` to `u`. Rows of constant `v` add nothing, nor does the base row.
//! The far row adds a rectangle, and each section piece adds an integral over
//! its own parameter and the reach from the base row
//! ([`Program::boundary_panel`]). A loop runs counterclockwise in the chart
//! when the face keeps the patch's sense, so the face integral is the loop
//! sum, negated for an opposite face. The signed parameter area comes out of
//! the same panels and must agree with that orientation.

use crate::integrate::{BoundaryJets, Checked, Program, Stop, Work};
use crate::surface::Property;
use catallax_intersect::{CurveTrace, TracePiece};
use catallax_numbers::{Ball, Decider, Integer, Rational, Real, Refusal};
use catallax_shapes::{Curve, RPoint3, SplineBoundary, SplineSupport, Surface};
use catallax_topology::{EdgeId, FaceId, Loop, Model, Sense};
use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::sync::Arc;

pub(crate) struct Face {
    program: Program,
    base: Rational,
    pieces: Vec<Piece>,
    same: bool,
    level: u32,
    best: Option<Vec<Ball>>,
}

struct Piece {
    jets: Jets,
    reversed: bool,
}

enum Jets {
    /// A section trace piece in the patch's own chart, with each axis's
    /// map `local = knot scale + offset` to the span's Bézier parameters.
    Section {
        piece: TracePiece,
        map: [[Rational; 2]; 2],
    },
    /// The far row, at a fixed `u`, from one `v` to another.
    Row { u: Rational, v: [Real; 2] },
}

impl BoundaryJets for Jets {
    fn jets(&self, t: &Ball, order: usize, work: &mut Work) -> Checked<[Vec<Ball>; 2]> {
        match self {
            Self::Section { piece, map } => {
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
                Ok(jets)
            }
            Self::Row { u, v } => {
                let zero = work.rational(&Rational::zero())?;
                let start = work.dec.enclose_at(&v[0], work.precision)?;
                let end = work.dec.enclose_at(&v[1], work.precision)?;
                let rate = work.sub(&end, &start)?;
                let along = work.mul(&rate, t)?;
                let mut u_jet = vec![zero.clone(); order + 1];
                u_jet[0] = work.rational(u)?;
                let mut v_jet = vec![zero; order + 1];
                v_jet[0] = work.add(&start, &along)?;
                if order > 0 {
                    v_jet[1] = rate;
                }
                Ok([u_jet, v_jet])
            }
        }
    }
}

fn domain(detail: &str) -> Refusal {
    Refusal::new("measure.rational-patch-domain", detail)
}

/// A trimmed face of one Bézier span whose every boundary curve is a patch
/// row or a section of its own chart. `None` for any other face, which
/// keeps the complete patch's refusal.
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
    let carrier = patch.carrier();
    let spans: Vec<[usize; 2]> = carrier.span_indices().collect();
    let [span] = spans.as_slice() else {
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
    let map: [[Rational; 2]; 2] = std::array::from_fn(|axis| {
        let [lo, hi] = &patch.domain()[axis];
        let scale = Rational::one() / (hi - lo);
        let offset = -(lo * &scale) - &shift;
        [scale, offset]
    });
    let local = |axis: usize, knot: &Real| {
        knot * &Real::from_rational(map[axis][0].clone())
            + Real::from_rational(map[axis][1].clone())
    };
    let base = -shift.clone();
    let far = &base + &Rational::one();
    let mut pieces = Vec::new();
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
                if !piece.encloses_tighter() {
                    return Ok(None);
                }
                pieces.push(Piece {
                    jets: Jets::Section {
                        piece: piece.clone(),
                        map: map.clone(),
                    },
                    reversed,
                });
            }
            continue;
        }
        let mut row = None;
        for side in [
            SplineBoundary::VMin,
            SplineBoundary::VMax,
            SplineBoundary::UMin,
            SplineBoundary::UMax,
        ] {
            if patch.boundary_orientation(side, curve, dec)?.is_some() {
                row = Some(side);
                break;
            }
        }
        match row {
            None => return Ok(None),
            // Rows of constant v, and the base row, add nothing.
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
                let mut v = Vec::with_capacity(2);
                for vertex in [start, end] {
                    let point = model.geom().position(model.vertex(vertex).point);
                    let Some(at) = patch.parameters_at(&point, dec)? else {
                        return Ok(None);
                    };
                    v.push(local(1, &at[1]));
                }
                let v: [Real; 2] = v.try_into().expect("two ends");
                pieces.push(Piece {
                    jets: Jets::Row { u: far.clone(), v },
                    reversed: false,
                });
            }
        }
    }
    let degrees = carrier.degrees();
    let controls = carrier.span_bezier_controls(*span, dec)?;
    let coordinates = [&anchor.x, &anchor.y, &anchor.z].map(|r| Real::from_rational(r.clone()));
    let coordinates =
        crate::rational_patch::unit_equations(&controls, degrees[1] + 1, &coordinates, fitted);
    Ok(Some(Face {
        program: crate::rational_patch::boundary_forms(&coordinates, property, definition.sense),
        base,
        pieces,
        same: definition.sense == Sense::Same,
        level: 0,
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
            return self.panels(depth, false, work);
        }
        if let Some(best) = &self.best
            && best.iter().zip(rest).all(|(own, rest)| {
                (own.hi() - own.lo()) * Rational::from_i64(8) <= rest.hi() - rest.lo()
            })
        {
            return Ok(best.clone());
        }
        let level = depth.min(self.level);
        let values = self.panels(level, true, work)?;
        self.level = level + 1;
        self.best = Some(values.clone());
        Ok(values)
    }

    fn panels(&self, depth: u32, gauss: bool, work: &mut Work) -> Result<Vec<Ball>, Stop> {
        let count = 1u64.checked_shl(depth).ok_or(Stop::Budget)?;
        let panels = count
            .checked_mul(count)
            .and_then(|cells| cells.checked_mul(self.pieces.len() as u64))
            .ok_or(Stop::Budget)?;
        if panels > work.remaining() {
            return Err(Stop::Budget);
        }
        let rule = if gauss {
            Some(work.gauss_rule()?)
        } else {
            None
        };
        let cuts: Vec<Rational> = (0..=count)
            .map(|i| Rational::from_integer(Integer::from_u64(i)).mul_pow2(-i64::from(depth)))
            .collect();
        let base = work.rational(&self.base)?;
        let mut sums: Option<Vec<Ball>> = None;
        for piece in &self.pieces {
            for t in cuts.windows(2) {
                for tau in cuts.windows(2) {
                    let values = self.program.boundary_panel(
                        [&t[0], &t[1]],
                        [&tau[0], &tau[1]],
                        &base,
                        &piece.jets,
                        rule.as_deref(),
                        work,
                    )?;
                    sums = Some(match sums {
                        None if piece.reversed => values.iter().map(|value| -value).collect(),
                        None => values,
                        Some(sums) => sums
                            .iter()
                            .zip(&values)
                            .map(|(sum, value)| {
                                if piece.reversed {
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
        if gauss && area.lo() <= Rational::zero() {
            return Err(Stop::Split);
        }
        Ok(values)
    }
}
