//! Where a section branch crosses one line of its chart.

use super::*;
use catallax_numbers::Ball;

/// One crossing of a branch with the chart line at a fixed first parameter.
#[derive(Clone, Debug)]
pub struct RowCrossing {
    /// The second parameter of the crossing.
    pub at: Real,
    /// The crossing in space. The branch and the chart already know its place.
    pub point: Point3,
    /// Whether the branch's traversal raises the first parameter there.
    pub rising: bool,
}

impl PatchSectionBranch {
    /// Every crossing of a branch on one chart with the chart line at first
    /// parameter `u`. `None` where the line touches the branch or meets it at
    /// a cell's border, so that a nearby line has to be asked instead, and for
    /// a branch over several charts.
    ///
    /// A certified cell holds one regular arc and no other zero of the cut, so
    /// each root of the cut on the line within the cell is a point of the arc.
    /// Along the arc the traversal keeps to one side of the cut's gradient.
    pub fn row_crossings(
        &self,
        u: &Rational,
        dec: &mut Decider,
    ) -> Result<Option<Vec<RowCrossing>>, Refusal> {
        if self.charts.len() != 1 {
            return Ok(None);
        }
        let mut found = Vec::new();
        let fixed = RealPoly::constant(2, Real::from_rational(u.clone()));
        for (index, cell) in self.cells.iter().enumerate() {
            dec.check_deadline()?;
            if *u < cell.domain[0][0] || *u > cell.domain[0][1] {
                continue;
            }
            if *u == cell.domain[0][0] || *u == cell.domain[0][1] {
                return Ok(None);
            }
            let span = self.span(cell);
            let equation = self.surface.equation(span);
            let line = axis_polynomial(&equation.substitute(0, &fixed), 1, dec)?;
            if line.is_zero(dec)? {
                return Ok(None);
            }
            // The free parameter's change from one end to the other gives the
            // side of the gradient that the traversal keeps to: it moves by
            // (-f_v, f_u), or against it.
            let free = 1 - cell.solved;
            let ahead = exact_sign(&(&cell.ends[1][free] - &cell.ends[0][free]), dec)?;
            let slope = exact_sign(&equation.partial(cell.solved).eval_real(&cell.ends[0]), dec)?;
            if ahead == Sign::Zero || slope == Sign::Zero {
                return Ok(None);
            }
            let along_gradient = if free == 0 {
                ahead != slope
            } else {
                ahead == slope
            };
            for root in line.real_roots(dec)? {
                let low = exact_sign(
                    &(&root - &Real::from_rational(cell.domain[1][0].clone())),
                    dec,
                )?;
                let high = exact_sign(
                    &(&Real::from_rational(cell.domain[1][1].clone()) - &root),
                    dec,
                )?;
                if low == Sign::Negative || high == Sign::Negative {
                    continue;
                }
                if low == Sign::Zero || high == Sign::Zero {
                    return Ok(None);
                }
                let at = [Real::from_rational(u.clone()), root.clone()];
                let across = exact_sign(&equation.partial(1).eval_real(&at), dec)?;
                if across == Sign::Zero {
                    return Ok(None);
                }
                let point = span.point(&at);
                let fraction =
                    (&at[free] - &cell.ends[0][free]) / (&cell.ends[1][free] - &cell.ends[0][free]);
                self.charts[cell.chart]
                    .data
                    .placed
                    .keep(&point, &Some(at.clone()), dec);
                self.placed.keep(&point, &(index, fraction, Some(at)), dec);
                found.push(RowCrossing {
                    at: root,
                    point,
                    rising: (across == Sign::Negative) == along_gradient,
                });
            }
        }
        Ok(Some(found))
    }

    /// Whether the cut keeps one strict sign over a box of one chart's
    /// parameters, so that no part of the branch enters it. `false` is no
    /// answer. Read at the box's precision, with no exact decision.
    pub fn misses_parameters(&self, at: &[Ball; 2], dec: &Decider) -> Result<bool, Refusal> {
        for cell in self.cells.iter() {
            let apart = (0..2).any(|axis| {
                at[axis].hi() < cell.domain[axis][0] || cell.domain[axis][1] < at[axis].lo()
            });
            if !apart
                && self
                    .surface
                    .equation(self.span(cell))
                    .eval_ball(at, dec)?
                    .contains_zero()
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl RationalPatch {
    /// The points of the patch at first parameter `u` that lie on `cutter`,
    /// with their second parameters. `None` where the whole line lies on it or
    /// touches it. A cone's other nappe is included.
    #[allow(clippy::type_complexity)]
    pub fn row_cuts(
        &self,
        cutter: &SectionSurface,
        u: &Rational,
        dec: &mut Decider,
    ) -> Result<Option<Vec<(Real, Point3)>>, Refusal> {
        let mut found: Vec<(Real, Point3)> = Vec::new();
        let fixed = RealPoly::constant(2, Real::from_rational(u.clone()));
        for span in &self.data.spans {
            dec.check_deadline()?;
            let [[lo, hi], along] = &span.domain;
            if u <= lo || u >= hi {
                continue;
            }
            let equation = cutter.equation(span);
            let line = axis_polynomial(&equation.substitute(0, &fixed), 1, dec)?;
            if line.is_zero(dec)? {
                return Ok(None);
            }
            for root in line.real_roots(dec)? {
                if !in_range(&root, along, dec)? {
                    continue;
                }
                let at = [Real::from_rational(u.clone()), root.clone()];
                if exact_sign(&equation.partial(1).eval_real(&at), dec)? == Sign::Zero {
                    return Ok(None);
                }
                let point = span.point(&at);
                self.data.placed.keep(&point, &Some(at), dec);
                found.push((root, point));
            }
        }
        Ok(Some(found))
    }

    /// The parameter that is constant along the whole cut with `cutter`: 0 for
    /// the first, 1 for the second, where the other does not enter its equation.
    pub fn cut_along_rows(
        &self,
        cutter: &SectionSurface,
        dec: &mut Decider,
    ) -> Result<Option<usize>, Refusal> {
        'constant: for constant in 0..2 {
            for span in &self.data.spans {
                for (monomial, coefficient) in cutter.equation(span).terms() {
                    if monomial.exponents()[1 - constant] != 0
                        && exact_sign(&coefficient, dec)? != Sign::Zero
                    {
                        continue 'constant;
                    }
                }
            }
            return Ok(Some(constant));
        }
        Ok(None)
    }

    /// The complete regular arcs of the cut with `cutter`, as arcs in the
    /// parameters even where the cut has a closed form in space.
    pub fn section_arcs(
        &self,
        cutter: &SectionSurface,
        dec: &mut Decider,
    ) -> Result<Vec<PatchSectionBranch>, Refusal> {
        Ok(search(self, cutter, dec)?.branches().to_vec())
    }

    /// Whether `cutter`'s equation keeps one strict sign over a box of the
    /// parameters. `false` is no answer.
    pub fn misses_cut(
        &self,
        cutter: &SectionSurface,
        at: &[Ball; 2],
        dec: &Decider,
    ) -> Result<bool, Refusal> {
        for span in &self.data.spans {
            let apart = (0..2).any(|axis| {
                at[axis].hi() < span.domain[axis][0] || span.domain[axis][1] < at[axis].lo()
            });
            if !apart && cutter.equation(span).eval_ball(at, dec)?.contains_zero() {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BSplineSurface, Cylinder, Vector3};

    fn unit(axis: usize) -> Vector3 {
        let [x, y, z] = std::array::from_fn(|i| Real::from_i64(i64::from(i == axis)));
        Vector3::new(x, y, z)
    }

    #[test]
    fn a_round_cut_of_a_bent_patch_is_crossed_once_each_way() {
        let mut dec = Decider::default();
        // z = 2x - x^2/2 over [0, 4] x [0, 4], with x = 4u and y = 4v.
        let controls = [(0, 0), (2, 4), (4, 0)]
            .into_iter()
            .flat_map(|(x, z)| {
                [0, 4].map(|y| Point3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z)))
            })
            .collect();
        let knots = |values: &[i64]| values.iter().copied().map(Rational::from_i64).collect();
        let surface = BSplineSurface::new(
            [2, 1],
            [knots(&[0, 0, 0, 1, 1, 1]), knots(&[0, 0, 1, 1])],
            [3, 2],
            controls,
            vec![Real::one(); 6],
            &mut dec,
        )
        .unwrap();
        let patch = RationalPatch::new(surface, &mut dec).unwrap();
        let round = SectionSurface::Cylinder(Cylinder {
            origin: Point3::new(Real::from_i64(2), Real::from_i64(2), Real::zero()),
            axis: unit(2),
            radius_sq: Real::one(),
            ref_dir: unit(0),
        });
        let section = patch.sections(&round, &mut dec).unwrap();
        let [branch] = section.branches() else {
            panic!("one ring")
        };
        for branch in [branch.clone(), branch.reversed()] {
            // At u = 11/20 the ring is at y = 2 -+ sqrt(1 - 1/25).
            let u = Rational::from_ratio(11, 20).unwrap();
            let mut found: Vec<(f64, RowCrossing)> = branch
                .row_crossings(&u, &mut dec)
                .unwrap()
                .unwrap()
                .into_iter()
                .map(|crossing| {
                    let at = dec.enclose_at(&crossing.at, 80).unwrap();
                    (at.mid().to_f64_nearest(), crossing)
                })
                .collect();
            found.sort_by(|a, b| a.0.total_cmp(&b.0));
            let [low, high] = found.as_slice() else {
                panic!("two crossings, not {}", found.len())
            };
            let half = 0.25 * 0.96_f64.sqrt();
            assert!((low.0 - (0.5 - half)).abs() < 1e-12, "{}", low.0);
            assert!((high.0 - (0.5 + half)).abs() < 1e-12, "{}", high.0);
            assert_ne!(low.1.rising, high.1.rising);
            // The traversal is the one the branch's tangents have.
            for (_, crossing) in &found {
                let [_, along] = branch.tangents(&crossing.point, &mut dec).unwrap();
                assert_eq!(along.x.approx().lo() > 0.0, crossing.rising);
            }
            let middle =
                [1, 1].map(|v| Ball::from_rational(&Rational::from_ratio(v, 2).unwrap(), 64));
            assert!(branch.misses_parameters(&middle, &dec).unwrap());
            // The ring goes once round its own round and not round a line
            // beside it, and is boxed closely.
            let at = |x: i64, y: i64, z: i64| {
                Point3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z))
            };
            assert!(branch.goes_round(&at(2, 2, 0), &unit(2)));
            assert!(!branch.goes_round(&at(4, 4, 0), &unit(2)));
            let bounds = branch.enclosing_box().unwrap();
            for (side, [lo, hi]) in bounds.iter().zip([[1.0, 3.0], [1.0, 3.0], [1.5, 2.0]]) {
                assert!(side.lo() <= lo && lo - 0.2 < side.lo(), "{side:?}");
                assert!(side.hi() >= hi && side.hi() < hi + 0.2, "{side:?}");
            }
            // At (2, 3) the ring is at z = 2.
            assert_eq!(branch.side_along(&at(2, 3, 0), &unit(2)), Some(true));
            assert_eq!(branch.side_along(&at(2, 3, 5), &unit(2)), Some(false));
            assert_eq!(branch.side_along(&at(2, 3, 2), &unit(2)), None);
            assert_eq!(branch.side_along(&at(2, 2, 0), &unit(2)), None);
            // Beside the ring no line crosses it.
            let beside = Rational::from_ratio(1, 10).unwrap();
            assert!(
                branch
                    .row_crossings(&beside, &mut dec)
                    .unwrap()
                    .unwrap()
                    .is_empty()
            );
        }
    }
}
