//! The curvature-continuous patch that closes three curvature-continuous
//! strips of one radius at a corner of three faces square to each other
//! (RECIPE.md section 4.5.3).
//!
//! Take the corner ball's centre as origin, its radius as unit and the
//! directions to its three contacts `A`, `B`, `C` as axes, so the faces are
//! the planes `x = 1`, `y = 1` and `z = 1`. Each strip ends on its section
//! through the centre, in a coordinate plane. The section from `A` to `B` is
//! `c_AB(s) = (b(1 - s), b(s), 0)`, where `b` is the quintic with Bezier
//! controls 0, k, 2k, 1, 1, 1 and `k` the section's control step over the
//! contact distance.
//!
//! Sliding one section along the other from their shared contact gives a
//! surface for each contact:
//!
//! `S_A(s, t) = c_AB(s) + c_AC(t) - A = (b(1 - s) + b(1 - t) - 1, b(s), b(t))`,
//!
//! and `S_B`, `S_C` by turning the axes. `S_A` holds the two sections
//! through `A`. A section leaves its contact along the other strip's edge
//! with no curvature, so along both sections `S_A` keeps the tangent plane
//! and the curvature of the strip that ends there.
//!
//! All three are graphs over the plane square to the cube's diagonal, with
//! heights `h_A`, `h_B`, `h_C` over a point of that plane. The patch is the
//! graph of
//!
//! `h = (m_A^4 h_A + m_B^4 h_B + m_C^4 h_C) / (m_A^4 + m_B^4 + m_C^4)`,
//!
//! where `m_A` is the mean of the `x` coordinates of the points of `S_B` and
//! `S_C` over the same point of the plane, and likewise `m_B` and `m_C`. On
//! the section from `A` to `B` the surfaces `S_A` and `S_B` meet and `m_C` is
//! zero, so the patch ends on the three sections, and beside a section the
//! surface that does not hold it counts for nothing up to third order: the
//! patch keeps each strip's tangent plane and curvature there too.
//!
//! The carrier is a least-squares quintic spline of that graph. Binary64
//! arithmetic proposes it, with no library function but the square root, and
//! its distance from the definition is measured at samples only: against
//! half the fit target along the three sections, which the strips share,
//! and against half the class cap elsewhere.

use super::*;
use crate::{BSplineSurface, RationalAtlas};

#[path = "numerical_corner_sections.rs"]
mod sections;

const DEGREE: usize = 5;
/// Spans along each side of the carrier, tried in turn until the fit meets
/// its two limits.
const SPANS: [usize; 8] = [12, 16, 20, 24, 28, 32, 40, 48];
/// How much more a sample on one of the three sections counts in the fit
/// than one of the grid: the strips depend on the sections alone.
const SECTION_WEIGHT: f64 = 100.0;
/// The carrier's distance from the definition may reach this many times the
/// tolerance away from the sections, where no neighbour depends on it: half
/// the class cap of rule T2, which is ten times the fit target.
const INSIDE: f64 = 5.0;
/// Samples along each span, in each direction.
const SAMPLES: usize = 3;
/// How far the fitted rectangle reaches past the patch, over the radius.
const MARGIN: f64 = 0.02;
/// The carrier's controls are whole multiples of two to the minus this, in
/// millimetres. Short controls and whole-number knots keep the exact
/// polynomials of each span short.
const GRID_BITS: i64 = 40;
const GRID_STEP: f64 = 1.0 / (1u64 << GRID_BITS) as f64;

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The corner's definition in binary64.
#[derive(Clone, Debug)]
struct Shape {
    /// Unit directions from the centre to the three contacts.
    axes: [[f64; 3]; 3],
    radius: f64,
    /// The section's control step over the contact distance.
    step: f64,
    /// Two directions of the graph's plane and the height direction, in the
    /// axes above.
    frame: [[f64; 3]; 3],
}

impl Shape {
    /// `b(t)`, a coordinate along a section over the radius.
    fn along(&self, t: f64) -> f64 {
        let s = 1.0 - t;
        let k = self.step;
        5.0 * k * t * s * s * s * s
            + 20.0 * k * t * t * s * s * s
            + t * t * t * (10.0 * s * s + 5.0 * t * s + t * t)
    }

    /// `b'(t)`.
    fn slope(&self, t: f64) -> f64 {
        let s = 1.0 - t;
        let k = self.step;
        5.0 * s * s * (k * s * s + 4.0 * k * t * s + 6.0 * (1.0 - 2.0 * k) * t * t)
    }

    /// The point `S_i(s, t)` and its two parameter derivatives.
    fn slid(&self, i: usize, s: f64, t: f64) -> [[f64; 3]; 3] {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        let mut out = [[0.0; 3]; 3];
        out[0][i] = self.along(1.0 - s) + self.along(1.0 - t) - 1.0;
        out[0][j] = self.along(s);
        out[0][k] = self.along(t);
        out[1][i] = -self.slope(1.0 - s);
        out[1][j] = self.slope(s);
        out[2][i] = -self.slope(1.0 - t);
        out[2][k] = self.slope(t);
        out
    }

    /// The point of `S_i` over the plane point `(u, v)`, by Newton's method
    /// in the two section parameters from `seed`. The step is cut back
    /// while it does not bring the point nearer.
    fn over(&self, i: usize, at: [f64; 2], seed: &mut [f64; 2]) -> Result<[f64; 3], Refusal> {
        let miss = |point: &[f64; 3]| {
            [
                dot3(*point, self.frame[0]) - at[0],
                dot3(*point, self.frame[1]) - at[1],
            ]
        };
        let [mut s, mut t] = *seed;
        let mut jet = self.slid(i, s, t);
        let mut error = miss(&jet[0]);
        for _ in 0..80 {
            let size = error[0].abs().max(error[1].abs());
            if size <= 4e-16 {
                break;
            }
            let m = [
                [dot3(jet[1], self.frame[0]), dot3(jet[2], self.frame[0])],
                [dot3(jet[1], self.frame[1]), dot3(jet[2], self.frame[1])],
            ];
            let determinant = m[0][0] * m[1][1] - m[0][1] * m[1][0];
            if !determinant.is_finite() || determinant == 0.0 {
                return Err(bad("corner patch definition has no height here"));
            }
            let mut step = [
                (m[0][1] * error[1] - m[1][1] * error[0]) / determinant,
                (m[1][0] * error[0] - m[0][0] * error[1]) / determinant,
            ];
            let reach = step[0].abs().max(step[1].abs());
            if reach > 0.25 {
                step = step.map(|v| v * 0.25 / reach);
            }
            let mut moved = false;
            for _ in 0..40 {
                let next = self.slid(i, s + step[0], t + step[1]);
                let after = miss(&next[0]);
                if after[0].abs().max(after[1].abs()) < size {
                    (s, t, jet, error) = (s + step[0], t + step[1], next, after);
                    moved = true;
                    break;
                }
                step = step.map(|v| v * 0.5);
            }
            if !moved {
                break;
            }
        }
        if error[0].abs().max(error[1].abs()) > 1e-13 {
            return Err(bad("corner patch definition could not be evaluated"));
        }
        *seed = [s, t];
        Ok(jet[0])
    }

    /// The patch's height over `(u, v)`, all over the radius.
    fn height(&self, at: [f64; 2], seeds: &mut [[f64; 2]; 3]) -> Result<f64, Refusal> {
        let points = [
            self.over(0, at, &mut seeds[0])?,
            self.over(1, at, &mut seeds[1])?,
            self.over(2, at, &mut seeds[2])?,
        ];
        let mut sum = 0.0;
        let mut weights = 0.0;
        for i in 0..3 {
            let mean = 0.5 * (points[(i + 1) % 3][i] + points[(i + 2) % 3][i]);
            let weight = mean * mean * mean * mean;
            sum += weight * dot3(points[i], self.frame[2]);
            weights += weight;
        }
        if weights.is_nan() || weights <= 0.0 {
            return Err(bad("corner patch definition has no height here"));
        }
        Ok(sum / weights)
    }

    /// A direction of the frame in world coordinates.
    fn world(&self, row: usize) -> [f64; 3] {
        std::array::from_fn(|axis| {
            (0..3)
                .map(|j| self.frame[row][j] * self.axes[j][axis])
                .sum()
        })
    }
}

/// The values of the six quintic B-spline functions that are not zero at
/// `x`, on the whole-number knots of `spans` spans, and the index of the
/// first.
fn basis(spans: usize, x: f64) -> (usize, [f64; DEGREE + 1]) {
    let span = (x.floor().max(0.0) as usize).min(spans - 1);
    let knot = |index: usize| (index.max(DEGREE) - DEGREE).min(spans) as f64;
    let mut values = [0.0; DEGREE + 1];
    values[0] = 1.0;
    let mut left = [0.0; DEGREE + 1];
    let mut right = [0.0; DEGREE + 1];
    for j in 1..=DEGREE {
        left[j] = x - knot(span + DEGREE + 1 - j);
        right[j] = knot(span + DEGREE + j) - x;
        let mut saved = 0.0;
        for r in 0..j {
            let share = values[r] / (right[r + 1] + left[j - r]);
            values[r] = saved + right[r + 1] * share;
            saved = left[j - r] * share;
        }
        values[j] = saved;
    }
    (span, values)
}

/// Solves a banded symmetric positive definite system in place by Cholesky's
/// method. `matrix` holds, for each row, the entries from `band` columns
/// before the diagonal up to it.
fn solve(
    matrix: &mut [f64],
    right: &mut [f64],
    band: usize,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let n = right.len();
    let width = band + 1;
    let at = |row: usize, column: usize| row * width + column + band - row;
    for i in 0..n {
        dec.charge_work(1 + (band as u64) / 16)?;
        let first = i.saturating_sub(band);
        for j in first..=i {
            let mut sum = matrix[at(i, j)];
            for k in first.max(j.saturating_sub(band))..j {
                sum -= matrix[at(i, k)] * matrix[at(j, k)];
            }
            if i == j {
                if !sum.is_finite() || sum <= 0.0 {
                    return Err(bad("corner patch fit has a singular normal matrix"));
                }
                matrix[at(i, i)] = sum.sqrt();
            } else {
                matrix[at(i, j)] = sum / matrix[at(j, j)];
            }
        }
    }
    for i in 0..n {
        let mut sum = right[i];
        for k in i.saturating_sub(band)..i {
            sum -= matrix[at(i, k)] * right[k];
        }
        right[i] = sum / matrix[at(i, i)];
    }
    for i in (0..n).rev() {
        let mut sum = right[i];
        for k in i + 1..n.min(i + band + 1) {
            sum -= matrix[at(k, i)] * right[k];
        }
        right[i] = sum / matrix[at(i, i)];
    }
    Ok(())
}

/// A fitted corner patch and the frame its carrier is a graph in.
#[derive(Clone, Debug)]
pub struct NumericalCornerPatch {
    surface: RationalAtlas,
    /// Each carrier parameter is a row's product with a point, less its
    /// last entry.
    rows: [[Rational; 4]; 2],
}

enum PatchGrid {
    Uniform(usize),
    Contacts([Vec<f64>; 2]),
}

impl NumericalCornerPatch {
    /// Fits the patch that closes three strips of `corner`'s radius and the
    /// given section fullness. The plane supports must pass the squareness
    /// check in RECIPE.md section 4.5.3.
    pub fn fit(
        corner: &NumericalFilletCorner,
        fullness: &Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let Some(plane_axes) = &corner.plane_axes else {
            return Err(Refusal::new(
                "fillet.unsupported-corner",
                "a curvature-continuous corner patch needs three plane supports",
            ));
        };
        let tolerance = corner.tolerance_mm().to_f64_nearest();
        let radius = corner.radius().to_f64_nearest();
        let fullness = fullness.to_f64_nearest();
        let sound = |x: f64| x.is_finite() && x > 0.0;
        if !sound(fullness) || fullness > 1.25 || !sound(radius) {
            return Err(bad(
                "a corner patch needs a positive radius and a fullness in (0, 5/4]",
            ));
        }
        let max_cosine_squared = Rational::parse("1e-18").expect("a decimal");
        for i in 0..3 {
            let a = &plane_axes[i];
            let b = &plane_axes[(i + 1) % 3];
            let [x, y, z] = std::array::from_fn(|j| &a[j] * &b[j]);
            if (x + y + z).square().hi() > max_cosine_squared {
                return Err(Refusal::new(
                    "fillet.unsupported-corner",
                    "a curvature-continuous corner patch needs three faces square to each other",
                ));
            }
        }
        let axes = plane_axes.each_ref().map(|axis| {
            axis.each_ref()
                .map(|component| component.mid().to_f64_nearest())
        });
        // The section between planes at a right angle: 6 w sin(45) over
        // 5 (1 + 2 sin(45)) of the contact distance to each next control.
        let sine = 0.5f64.sqrt();
        let third = (1.0f64 / 3.0).sqrt();
        let sixth = (1.0f64 / 6.0).sqrt();
        // The carrier's normal points from the centre to the corner whichever
        // way round the contacts are named.
        let turn = (0..3)
            .map(|i| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                axes[0][i] * (axes[1][j] * axes[2][k] - axes[1][k] * axes[2][j])
            })
            .sum::<f64>();
        let side = if turn < 0.0 { -sine } else { sine };
        let shape = Shape {
            axes,
            radius,
            step: 6.0 * fullness * sine / (5.0 * (1.0 + 2.0 * sine)),
            frame: [
                [side, -side, 0.0],
                [sixth, sixth, -2.0 * sixth],
                [third, third, third],
            ],
        };
        // The contacts lie at (1, 1, 0) / sqrt 2 +- and (0, -2) / sqrt 6 of
        // the plane, and a section bulges to twice its middle coordinate
        // over sqrt 6.
        let across = [-sine - MARGIN, sine + MARGIN];
        let upright = [
            -2.0 * sixth - MARGIN,
            2.0 * sixth * shape.along(0.5) + MARGIN,
        ];
        let mut worst = f64::INFINITY;
        let mut edge_worst = f64::INFINITY;
        for spans in SPANS {
            let count = spans + DEGREE;
            let size = count * count;
            let band = DEGREE * count + DEGREE;
            let width = band + 1;
            let mut matrix = vec![0.0; size * width];
            let mut heights = vec![0.0; size];
            let per_side = spans * SAMPLES;
            let place = |range: [f64; 2], index: usize, shift: f64| {
                let share = (index as f64 + shift) / per_side as f64;
                (
                    range[0] + (range[1] - range[0]) * share,
                    share * spans as f64,
                )
            };
            let mut seeds = [[0.25; 2]; 3];
            for i in 0..per_side {
                dec.charge_work(per_side as u64)?;
                let (u, x) = place(across, i, 0.5);
                let (first_u, values_u) = basis(spans, x);
                let mut row = seeds;
                for j in 0..per_side {
                    let (v, y) = place(upright, j, 0.5);
                    let (first_v, values_v) = basis(spans, y);
                    let h = shape.height([u, v], &mut row)?;
                    if j == 0 {
                        seeds = row;
                    }
                    for a in 0..=DEGREE {
                        for b in 0..=DEGREE {
                            let at = (first_u + a) * count + first_v + b;
                            let value = values_u[a] * values_v[b];
                            heights[at] += value * h;
                            for c in 0..=a {
                                let last = if c == a { b } else { DEGREE };
                                for d in 0..=last {
                                    let column = (first_u + c) * count + first_v + d;
                                    matrix[at * width + column + band - at] +=
                                        value * values_u[c] * values_v[d];
                                }
                            }
                        }
                    }
                }
            }
            // The three sections, each from one contact to the next.
            let on_section = |edge: usize, t: f64| -> ([f64; 2], f64) {
                let mut own = [0.0; 3];
                own[edge] = shape.along(1.0 - t);
                own[(edge + 1) % 3] = shape.along(t);
                (
                    [dot3(own, shape.frame[0]), dot3(own, shape.frame[1])],
                    dot3(own, shape.frame[2]),
                )
            };
            let place_in = |range: [f64; 2], value: f64| {
                ((value - range[0]) / (range[1] - range[0]) * spans as f64).clamp(0.0, spans as f64)
            };
            let along_section = 4 * spans;
            for edge in 0..3 {
                dec.charge_work(along_section as u64)?;
                for k in 0..=along_section {
                    let ([u, v], h) = on_section(edge, k as f64 / along_section as f64);
                    let (first_u, values_u) = basis(spans, place_in(across, u));
                    let (first_v, values_v) = basis(spans, place_in(upright, v));
                    for a in 0..=DEGREE {
                        for b in 0..=DEGREE {
                            let at = (first_u + a) * count + first_v + b;
                            let value = SECTION_WEIGHT * values_u[a] * values_v[b];
                            heights[at] += value * h;
                            for c in 0..=a {
                                let last = if c == a { b } else { DEGREE };
                                for d in 0..=last {
                                    let column = (first_u + c) * count + first_v + d;
                                    matrix[at * width + column + band - at] +=
                                        value * values_u[c] * values_v[d];
                                }
                            }
                        }
                    }
                }
            }
            for i in 0..size {
                matrix[i * width + band] += 1e-13;
            }
            solve(&mut matrix, &mut heights, band, dec)?;
            // The fit's distance from the definition along the height, an
            // upper bound of its distance from the patch, between the samples.
            worst = 0.0;
            let mut seeds = [[0.25; 2]; 3];
            for i in 0..=per_side {
                dec.charge_work(per_side as u64)?;
                let (u, x) = place(across, i, 0.0);
                let (first_u, values_u) = basis(spans, x.min(spans as f64));
                let mut row = seeds;
                for j in 0..=per_side {
                    let (v, y) = place(upright, j, 0.0);
                    let h = shape.height([u, v], &mut row)?;
                    if j == 0 {
                        seeds = row;
                    }
                    let own: [f64; 3] = std::array::from_fn(|axis| {
                        u * shape.frame[0][axis]
                            + v * shape.frame[1][axis]
                            + h * shape.frame[2][axis]
                    });
                    if own.iter().any(|x| !(-1e-9..=1.0 + 1e-9).contains(x)) {
                        continue;
                    }
                    let (first_v, values_v) = basis(spans, y.min(spans as f64));
                    let mut fitted = 0.0;
                    for a in 0..=DEGREE {
                        for b in 0..=DEGREE {
                            fitted += values_u[a]
                                * values_v[b]
                                * heights[(first_u + a) * count + first_v + b];
                        }
                    }
                    worst = worst.max((fitted - h).abs() * radius);
                }
            }
            // And its distance from the sections, between the fit's samples.
            edge_worst = 0.0;
            let checks = 8 * spans + 3;
            for edge in 0..3 {
                dec.charge_work(checks as u64)?;
                for k in 0..=checks {
                    let ([u, v], h) = on_section(edge, k as f64 / checks as f64);
                    let (first_u, values_u) = basis(spans, place_in(across, u));
                    let (first_v, values_v) = basis(spans, place_in(upright, v));
                    let mut fitted = 0.0;
                    for a in 0..=DEGREE {
                        for b in 0..=DEGREE {
                            fitted += values_u[a]
                                * values_v[b]
                                * heights[(first_u + a) * count + first_v + b];
                        }
                    }
                    edge_worst = edge_worst.max((fitted - h).abs() * radius);
                }
            }
            let height = heights.iter().fold(0.0f64, |max, h| max.max(h.abs()));
            let control_error = GRID_STEP + 16.0 * f64::EPSILON * radius * (1.0 + height);
            edge_worst += control_error;
            worst += control_error;
            if !(edge_worst <= tolerance / 2.0 && worst <= INSIDE * tolerance) {
                continue;
            }
            return Self::admitted(
                corner.centre(),
                shape.radius,
                [shape.world(0), shape.world(1), shape.world(2)],
                [across, upright],
                PatchGrid::Uniform(spans),
                &heights,
                dec,
            );
        }
        Err(bad(format!(
            "corner patch fit reaches a sampled {edge_worst:.3e} mm along its sections against {:.3e} mm, and {worst:.3e} mm elsewhere against {:.3e} mm",
            tolerance / 2.0,
            INSIDE * tolerance
        )))
    }

    /// The exact carrier of the fitted heights: the spline whose controls
    /// stand over the Greville points of the rectangle at those heights.
    fn admitted(
        centre: &[Rational; 3],
        radius: f64,
        directions: [[f64; 3]; 3],
        ranges: [[f64; 2]; 2],
        grid: PatchGrid,
        heights: &[f64],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let use_projection = matches!(grid, PatchGrid::Contacts(_));
        let knots = match grid {
            PatchGrid::Uniform(spans) => std::array::from_fn(|_| {
                (0..=spans + 2 * DEGREE)
                    .map(|i| i.saturating_sub(DEGREE).min(spans) as f64)
                    .collect()
            }),
            PatchGrid::Contacts(knots) => knots,
        };
        let [nu, nv] = knots.each_ref().map(|axis| axis.len() - DEGREE - 1);
        let spans = *knots[0].last().expect("carrier knots");
        // A spline with its Greville points for controls is the identity,
        // including across the triple knots at a fan's contacts.
        let greville = |axis: usize, index: usize| {
            let range = ranges[axis];
            let sum: f64 = knots[axis][index + 1..=index + DEGREE].iter().sum();
            range[0] + (range[1] - range[0]) * sum / (DEGREE as f64 * spans)
        };
        let mut controls = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            dec.charge_work(nv as u64)?;
            let u = greville(0, i);
            for j in 0..nv {
                let v = greville(1, j);
                let h = heights[i * nv + j];
                let coordinate = |axis: usize| -> Result<Real, Refusal> {
                    let offset = radius
                        * (u * directions[0][axis]
                            + v * directions[1][axis]
                            + h * directions[2][axis]);
                    let local = rational((offset / GRID_STEP).round())?.mul_pow2(-GRID_BITS);
                    Ok(Real::from_rational(&centre[axis] + &local))
                };
                controls.push(Point3::new(coordinate(0)?, coordinate(1)?, coordinate(2)?));
            }
        }
        let [u, v] = knots.map(|axis| {
            axis.into_iter()
                .map(rational)
                .collect::<Result<Vec<_>, _>>()
        });
        let carrier = BSplineSurface::new(
            [DEGREE, DEGREE],
            [u?, v?],
            [nu, nv],
            controls,
            vec![Real::one(); nu * nv],
            dec,
        )?;
        let vector = |[x, y, z]: [f64; 3]| -> Result<crate::RVector3, Refusal> {
            Ok(crate::RVector3::new(
                rational(x)?,
                rational(y)?,
                rational(z)?,
            ))
        };
        let [u, v, height] = directions.map(vector);
        let (u, v, height) = (u?, v?, height?);
        let dual_u = v.cross(&height);
        let dual_v = height.cross(&u);
        let determinant = u.dot(&dual_u);
        let mut rows = Vec::with_capacity(2);
        for (dual, range) in [dual_u, dual_v].into_iter().zip(ranges) {
            let per = spans / ((range[1] - range[0]) * radius);
            let scale = &rational(per)? / &determinant;
            let crate::RVector3 { x, y, z } = dual.scaled(&scale);
            let row = [x, y, z];
            let origin = row.iter().zip(centre).fold(
                rational(range[0] * radius * per)?,
                |sum, (coefficient, coordinate)| sum + coefficient * coordinate,
            );
            let [x, y, z] = row;
            rows.push([x, y, z, origin]);
        }
        let rows: [[Rational; 4]; 2] = rows.try_into().expect("two parameter rows");
        let patches = if use_projection {
            let frame = rows.each_ref().map(|[x, y, z, _]| {
                crate::Vector3::new(x.clone().into(), y.clone().into(), z.clone().into())
            });
            RationalAtlas::partition_graph(carrier, &frame, dec)?
        } else {
            RationalAtlas::partition_with_polynomial_bounds(carrier, [false, false], dec)?
        };
        let [surface] = <[_; 1]>::try_from(patches)
            .map_err(|_| bad("corner patch carrier does not form one regular logical face"))?;
        Ok(Self { surface, rows })
    }

    /// Exact regular atlas of the fitted carrier.
    pub fn surface(&self) -> &RationalAtlas {
        &self.surface
    }

    /// The carrier's parameters of the point of the carrier under or over
    /// `point` along the height direction. The map keeps straight lines.
    pub fn parameters(&self, point: &[Rational; 3]) -> [Rational; 2] {
        std::array::from_fn(|row| {
            let along = (0..3).fold(Rational::zero(), |sum, i| {
                sum + &self.rows[row][i] * &point[i]
            });
            &along - &self.rows[row][3]
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Plane, Surface, Vector3};

    fn q(n: i64) -> Real {
        Real::from_rational(Rational::from_i64(n))
    }

    /// The corner ball of radius 2 in the octant of negative coordinates.
    fn corner(dec: &mut Decider) -> NumericalFilletCorner {
        let plane = |normal: [i64; 3], reference: [i64; 3]| {
            Surface::Plane(Plane {
                origin: Point3::new(q(0), q(0), q(0)),
                normal: Vector3::new(q(normal[0]), q(normal[1]), q(normal[2])),
                ref_dir: Vector3::new(q(reference[0]), q(reference[1]), q(reference[2])),
            })
        };
        let supports = [
            plane([1, 0, 0], [0, 1, 0]),
            plane([0, 1, 0], [0, 0, 1]),
            plane([0, 0, 1], [1, 0, 0]),
        ]
        .map(|surface| NumericalFilletSupport::new(surface, Rational::from_i64(-2), dec).unwrap());
        let seed = || [Rational::from_i64(-2), Rational::from_i64(-2)];
        NumericalFilletCorner::solve(
            &supports,
            [seed(), seed(), seed()],
            Rational::parse("1e-6").unwrap(),
            dec,
        )
        .unwrap()
    }

    #[test]
    fn orthogonal_contacts_do_not_make_a_cylinder_a_plane_support() {
        let mut dec = Decider::default();
        let xyz = |x, y, z| Point3::new(q(x), q(y), q(z));
        let v = |x, y, z| Vector3::new(q(x), q(y), q(z));
        // Each offset passes through (-2,-2,-2). The contact directions
        // are square, but the first contact has cylinder curvature 1/10.
        let surfaces = [
            Surface::Cylinder(crate::Cylinder {
                origin: xyz(-10, -2, -2),
                axis: v(0, 0, 1),
                radius_sq: q(100),
                ref_dir: v(1, 0, 0),
            }),
            Surface::Plane(Plane {
                origin: xyz(-2, 0, -2),
                normal: v(0, 1, 0),
                ref_dir: v(1, 0, 0),
            }),
            Surface::Plane(Plane {
                origin: xyz(-2, -2, 0),
                normal: v(0, 0, 1),
                ref_dir: v(1, 0, 0),
            }),
        ];
        let supports = surfaces
            .map(|s| NumericalFilletSupport::new(s, Rational::from_i64(-2), &mut dec).unwrap());
        let corner = NumericalFilletCorner::solve(
            &supports,
            std::array::from_fn(|_| [Rational::zero(), Rational::zero()]),
            Rational::parse("1e-6").unwrap(),
            &mut dec,
        )
        .unwrap();
        let refusal = NumericalCornerPatch::fit(&corner, &Rational::one(), &mut dec).unwrap_err();
        assert_eq!(refusal.code, "fillet.unsupported-corner");
        assert!(refusal.detail.contains("three plane supports"));
    }

    #[test]
    fn the_patch_uses_support_planes_despite_contact_seed_residuals() {
        let solve = |tilt: Rational, seed_shift: Rational, dec: &mut Decider| {
            let supports = [
                Plane {
                    origin: Point3::new(q(0), q(-2), q(-2)),
                    normal: Vector3::new(q(1), q(0), q(0)),
                    ref_dir: Vector3::new(q(0), q(1), q(0)),
                },
                Plane {
                    origin: Point3::new(q(-2), q(0), q(-2)),
                    normal: Vector3::new(tilt.into(), q(1), q(0)),
                    ref_dir: Vector3::new(q(0), q(0), q(1)),
                },
                Plane {
                    origin: Point3::new(q(-2), q(-2), q(0)),
                    normal: Vector3::new(q(0), q(0), q(1)),
                    ref_dir: Vector3::new(q(1), q(0), q(0)),
                },
            ]
            .map(|plane| {
                NumericalFilletSupport::new(Surface::Plane(plane), Rational::from_i64(-2), dec)
                    .unwrap()
            });
            let zero = Rational::zero;
            NumericalFilletCorner::solve(
                &supports,
                [[zero(), zero()], [seed_shift, zero()], [zero(), zero()]],
                Rational::parse("1e-6").unwrap(),
                dec,
            )
            .unwrap()
        };
        let mut dec = Decider::default();
        let tilted = solve(Rational::parse("5e-9").unwrap(), Rational::zero(), &mut dec);
        let Err(refusal) = NumericalCornerPatch::fit(&tilted, &Rational::one(), &mut dec) else {
            panic!("a tilted support must refuse");
        };
        assert_eq!(refusal.code, "fillet.unsupported-corner");
        let square = solve(Rational::zero(), Rational::parse("1e-8").unwrap(), &mut dec);
        let patch = NumericalCornerPatch::fit(&square, &Rational::one(), &mut dec).unwrap();
        let point = [
            Rational::zero(),
            Rational::from_i64(-2),
            Rational::from_i64(-2),
        ];
        let [u, v] = patch.parameters(&point);
        let fitted = patch
            .surface()
            .source()
            .evaluate_box([&u, &u], [&v, &v], 128, &dec)
            .unwrap();
        for (coordinate, expected) in fitted.iter().zip(&point) {
            let error = (&coordinate.mid() - expected).abs();
            assert!(error <= Rational::parse("5e-7").unwrap(), "{error}");
        }
        let tilt = Rational::parse("5e-10").unwrap();
        let near_square = solve(tilt.clone(), Rational::zero(), &mut dec);
        let patch = NumericalCornerPatch::fit(&near_square, &Rational::one(), &mut dec).unwrap();
        let one = Rational::one();
        let along_height = [
            &point[0] + &(&one + &tilt),
            &point[1] + &one,
            &point[2] + &one,
        ];
        for (before, after) in patch
            .parameters(&point)
            .iter()
            .zip(patch.parameters(&along_height))
        {
            assert!((before - &after).abs() < Rational::parse("1e-12").unwrap());
        }
    }

    #[test]
    fn translating_square_contacts_translates_the_patch() {
        let sample = |translation: &Rational| {
            let mut dec = Decider::default();
            let supports = [
                ([3, 4, 0], [-4, 3, 0]),
                ([-4, 3, 0], [0, 0, 5]),
                ([0, 0, 5], [3, 4, 0]),
            ]
            .map(|(normal, reference)| {
                let [x, y, z] = normal.map(|n| Rational::from_ratio(n, 5).unwrap());
                let plane = Plane {
                    origin: Point3::new((translation + &x).into(), y.into(), z.into()),
                    normal: Vector3::new(q(normal[0]), q(normal[1]), q(normal[2])),
                    ref_dir: Vector3::new(q(reference[0]), q(reference[1]), q(reference[2])),
                };
                NumericalFilletSupport::new(Surface::Plane(plane), Rational::from_i64(-1), &mut dec)
                    .unwrap()
            });
            let corner = NumericalFilletCorner::solve(
                &supports,
                std::array::from_fn(|_| [Rational::zero(), Rational::zero()]),
                Rational::parse("1e-6").unwrap(),
                &mut dec,
            )
            .unwrap();
            let patch = NumericalCornerPatch::fit(&corner, &Rational::one(), &mut dec).unwrap();
            let surface = patch.surface().source();
            let domain = surface.domain();
            let uv = domain.map(|[a, b]| (a + b).mul_pow2(-1));
            let point = surface
                .evaluate_box([&uv[0], &uv[0]], [&uv[1], &uv[1]], 128, &dec)
                .unwrap()
                .map(|p| p.mid());
            let parameters = patch.parameters(&point);
            (point, parameters)
        };
        let origin = Rational::zero();
        let large = Rational::one().mul_pow2(40);
        let nearby = &large + &Rational::one().mul_pow2(-14);
        assert_eq!(large.to_f64_nearest(), nearby.to_f64_nearest());
        let (local, local_uv) = sample(&origin);
        for translation in [&large, &nearby] {
            let (moved, moved_uv) = sample(translation);
            for i in 0..3 {
                let shift = if i == 0 { translation } else { &origin };
                let error = &(&moved[i] - shift) - &local[i];
                assert!(error.abs() < Rational::parse("1e-6").unwrap(), "{error}");
            }
            for (moved, local) in moved_uv.iter().zip(&local_uv) {
                let error = (moved - local).abs();
                assert!(error < Rational::parse("1e-10").unwrap(), "{error}");
            }
        }
    }

    /// The section in the plane z = -2 from the contact (0, -2, -2) to the
    /// contact (-2, 0, -2), moved by `lift` along z.
    fn section(t: f64, lift: f64) -> [f64; 3] {
        let sine = 0.5f64.sqrt();
        let k = 6.0 * sine / (5.0 * (1.0 + 2.0 * sine));
        let x = [
            0.0,
            0.0,
            0.0,
            -2.0 * (1.0 - 2.0 * k),
            -2.0 * (1.0 - k),
            -2.0,
        ];
        let binomial = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
        let coordinate = |controls: &dyn Fn(usize) -> f64| {
            (0..6)
                .map(|j| {
                    binomial[j] * t.powi(j as i32) * (1.0 - t).powi(5 - j as i32) * controls(j)
                })
                .sum::<f64>()
        };
        [coordinate(&|j| x[j]), coordinate(&|j| x[5 - j]), lift - 2.0]
    }

    /// How far `point` stands over the patch of RECIPE.md section 4.5.3
    /// along the cube's diagonal, in millimetres: the definition written out
    /// again for this corner, apart from the fit. The section is evaluated
    /// by de Casteljau's rule. The point of a sliding surface over `point`
    /// is `point` moved along the diagonal, so its two section coordinates
    /// give its parameters, and its third then falls as the move grows:
    /// both are found by bisection.
    fn over_definition(point: [f64; 3]) -> f64 {
        let sine = 0.5f64.sqrt();
        let step = 6.0 * sine / (5.0 * (1.0 + 2.0 * sine));
        let along = |t: f64| {
            let mut row = [0.0, step, 2.0 * step, 1.0, 1.0, 1.0];
            for level in 1..6 {
                for i in 0..6 - level {
                    row[i] = (1.0 - t) * row[i] + t * row[i + 1];
                }
            }
            row[0]
        };
        // The section's coordinate rises from -1/2 to 3/2.
        let (first, last) = (-0.5, 1.5);
        let parameter = |value: f64| {
            let (mut lo, mut hi) = (first, last);
            for _ in 0..64 {
                let middle = 0.5 * (lo + hi);
                if along(middle) < value {
                    lo = middle;
                } else {
                    hi = middle;
                }
            }
            0.5 * (lo + hi)
        };
        // The ball's centre is (-2, -2, -2), its radius 2 and its contacts
        // lie along the axes from the centre.
        let own = point.map(|c| (c + 2.0) / 2.0);
        let moves: [f64; 3] = std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            let miss = |shift: f64| {
                let (s, t) = (parameter(own[j] + shift), parameter(own[k] + shift));
                along(1.0 - s) + along(1.0 - t) - 1.0 - own[i] - shift
            };
            let mut lo = along(first) - own[j].min(own[k]);
            let mut hi = along(last) - own[j].max(own[k]);
            assert!(
                miss(lo) >= 0.0 && miss(hi) <= 0.0,
                "sliding surface {i} has no point over {point:?}"
            );
            for _ in 0..64 {
                let middle = 0.5 * (lo + hi);
                if miss(middle) > 0.0 {
                    lo = middle;
                } else {
                    hi = middle;
                }
            }
            0.5 * (lo + hi)
        });
        let mut sum = 0.0;
        let mut weights = 0.0;
        for i in 0..3 {
            let mean = own[i] + 0.5 * (moves[(i + 1) % 3] + moves[(i + 2) % 3]);
            let weight = mean.powi(4);
            sum += weight * moves[i];
            weights += weight;
        }
        // A move of one along each axis is the square root of three along
        // the diagonal, and the unit is the radius.
        -sum / weights * 3.0f64.sqrt() * 2.0
    }

    #[test]
    fn a_fitted_corner_patch_lies_on_its_definition_and_ends_on_the_sections() {
        let mut dec = Decider::default();
        let corner = corner(&mut dec);
        let centre = corner.centre().each_ref().map(Rational::to_f64_nearest);
        assert!(centre.iter().all(|c| (c + 2.0).abs() <= 1e-9), "{centre:?}");
        let before = dec.stats().work;
        let patch = NumericalCornerPatch::fit(&corner, &Rational::one(), &mut dec).unwrap();
        println!(
            "corner patch: {} charts, work {}",
            patch.surface().charts().len(),
            dec.stats().work - before
        );
        let carrier = patch.surface().source();
        let on_carrier = |uv: &[Rational; 2], dec: &mut Decider| -> [f64; 3] {
            carrier
                .evaluate_box([&uv[0], &uv[0]], [&uv[1], &uv[1]], 128, dec)
                .unwrap()
                .map(|x| x.mid().to_f64_nearest())
        };
        // The carrier inside the cube of the patch lies on the definition.
        let domain = carrier.domain();
        let mut checked = 0;
        for i in 0..=12 {
            for j in 0..=12 {
                let at = |axis: usize, k: i64| {
                    domain[axis][0]
                        + &(&(domain[axis][1] - domain[axis][0])
                            * &Rational::from_ratio(k, 12).unwrap())
                };
                let p = on_carrier(&[at(0, i), at(1, j)], &mut dec);
                if !p.iter().all(|c| (-2.0..=0.0).contains(c)) {
                    continue;
                }
                let gap = over_definition(p);
                assert!(gap.abs() <= 5e-6, "{p:?} is {gap:e} from the patch");
                checked += 1;
            }
        }
        assert!(checked > 40, "{checked}");
        // A strip's end section is a curve of the patch and of its carrier.
        for step in 0..=20 {
            let point = section(f64::from(step) / 20.0, 0.0);
            let gap = over_definition(point);
            assert!(gap.abs() <= 1e-12, "{point:?} is {gap:e} from the patch");
            let exact = point.map(|c| Rational::from_f64_exact(c).unwrap());
            let on = on_carrier(&patch.parameters(&exact), &mut dec);
            let gap = (0..3)
                .map(|i| (on[i] - point[i]).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(gap <= 5e-7, "{point:?} is {gap:e} from the carrier");
        }
        // Beside the section the patch leaves the strip's cylinder as the
        // cube of the distance: no step in tangent plane or curvature. The
        // carrier over those points of the cylinder lies on the patch.
        for step in 1..20 {
            let t = f64::from(step) / 20.0;
            let near = over_definition(section(t, 0.01)).abs();
            let far = over_definition(section(t, 0.02)).abs();
            assert!(far <= 2e-5, "{far:e} at {t}");
            assert!(far <= 10.0 * near + 1e-12, "{near:e} then {far:e} at {t}");
            assert!(far >= 6.0 * near - 1e-12, "{near:e} then {far:e} at {t}");
            let beside = section(t, 0.02).map(|c| Rational::from_f64_exact(c).unwrap());
            let on = on_carrier(&patch.parameters(&beside), &mut dec);
            let gap = over_definition(on);
            assert!(gap.abs() <= 5e-6, "{on:?} is {gap:e} from the patch");
        }
    }
}
