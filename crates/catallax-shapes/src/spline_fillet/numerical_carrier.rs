//! Circular or curvature-continuous sections joined by a C1 homogeneous
//! cubic fit.
//!
//! The atlas proves only the carrier's regular charts and joins. Its agreement
//! with the rolling ball and support rails is numerical, checked at the stated
//! finite sample locations and retained separately from that atlas authority.

use super::*;
use crate::BSplineSurface;

/// Three homogeneous rows of a circular section and two parameter pairs.
const ROWS: usize = 16;
type Packed = [Rational; ROWS];
/// Six polynomial rows of a curvature-continuous section and two parameter pairs.
const SMOOTH_ROWS: usize = 28;

/// The section a fitted strip carries between its two contact rails.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum NumericalFilletSection {
    /// The rolling ball's circular arc (RECIPE.md section 4.5).
    Circular,
    /// SMLib's degree-5 blend curve of continuity 2 between the same
    /// contacts, with tangent lengths scaled by `fullness` (RECIPE.md
    /// section 4.5.3).
    Curvature {
        /// The thumbweight `w`, `0 < w <= 5/4`.
        fullness: Rational,
    },
    /// The rolling ball's arc, passing to the curvature-continuous section
    /// of fullness one where the strip's law runs into a corner (RECIPE.md
    /// section 4.5.3). A corner law requires this section. The walked
    /// interval must include a corner run and its endpoints must be farther
    /// apart than the spine tolerance.
    IntoCorner,
}

#[cfg(test)]
#[path = "numerical_carrier/tests.rs"]
mod tests;

#[path = "numerical_carrier/validation.rs"]
mod validation;

/// A numerical rolling-ball carrier and its checked native parameter rails.
#[derive(Clone, Debug)]
pub struct NumericalSplineFillet {
    spine: NumericalFilletSpine,
    pub(in crate::spline_fillet) cover: Arc<std::sync::OnceLock<Arc<crate::RollingCover>>>,
    surface: RationalAtlas,
    rails: [BSplineCurve; 2],
    parameter_rails: [BSplineCurve; 2],
    sampled_error_mm: Rational,
    samples: usize,
}

fn packed(
    problem: &Problem,
    node: &NumericalSpineNode,
    dec: &mut Decider,
) -> Result<Packed, Refusal> {
    let radius = match problem.scale(&node.tau, dec)? {
        None => problem.supports[0].distance.abs().to_f64_nearest(),
        Some((scale, _)) => problem.supports[0].distance.abs().to_f64_nearest() * scale,
    };
    let mut points = [[0.0; 3]; 2];
    let mut directions = [[0.0; 3]; 2];
    for side in 0..2 {
        let support = &problem.supports[side];
        let at = node.parameters[side]
            .each_ref()
            .map(Rational::to_f64_nearest);
        let (point, normal) = support.contact_f64(at, dec)?;
        points[side] = point;
        let sign = if support.distance.sign() == Sign::Negative {
            1.0
        } else {
            -1.0
        };
        directions[side] = normal.map(|v| sign * v);
    }
    let cosine = (0..3)
        .map(|i| directions[0][i] * directions[1][i])
        .sum::<f64>();
    let denominator = 1.0 + cosine;
    if !denominator.is_finite() || denominator <= 1e-12 {
        return Err(bad("rolling-ball section has opposite contact directions"));
    }
    let weight = (0.5 * denominator).sqrt();
    let centre = node.centre.each_ref().map(Rational::to_f64_nearest);
    let middle: [f64; 3] = std::array::from_fn(|i| {
        centre[i] + radius * (directions[0][i] + directions[1][i]) / denominator
    });
    let mut result: Packed = std::array::from_fn(|_| Rational::zero());
    for (row, (point, w)) in [(points[0], 1.0), (middle, weight), (points[1], 1.0)]
        .into_iter()
        .enumerate()
    {
        for i in 0..3 {
            result[row * 4 + i] = rational(point[i] * w)?;
        }
        result[row * 4 + 3] = rational(w)?;
    }
    for side in 0..2 {
        for axis in 0..2 {
            result[12 + side * 2 + axis] = node.parameters[side][axis].clone();
        }
    }
    Ok(result)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

/// A station's two contact points, the unit directions from the centre to
/// them and their native parameters.
struct Feet {
    points: [[f64; 3]; 2],
    directions: [[f64; 3]; 2],
    parameters: [[f64; 2]; 2],
}

/// The contact points and the unit directions from the centre to them.
fn feet(problem: &Problem, node: &NumericalSpineNode, dec: &mut Decider) -> Result<Feet, Refusal> {
    let mut points = [[0.0; 3]; 2];
    let mut directions = [[0.0; 3]; 2];
    let mut parameters = [[0.0; 2]; 2];
    for side in 0..2 {
        let support = &problem.supports[side];
        let at = node.parameters[side]
            .each_ref()
            .map(Rational::to_f64_nearest);
        let (point, normal) = support.contact_f64(at, dec)?;
        points[side] = point;
        parameters[side] = at;
        let sign = if support.distance.sign() == Sign::Negative {
            1.0
        } else {
            -1.0
        };
        directions[side] = normal.map(|v| sign * v);
    }
    Ok(Feet {
        points,
        directions,
        parameters,
    })
}

/// The smallest positive root of `a t^2 + b t + c`.
fn smallest_positive_root(a: f64, b: f64, c: f64) -> Option<f64> {
    let roots = if a.abs() <= 1e-14 * (b.abs() + c.abs()) {
        vec![-c / b]
    } else {
        let discriminant = b * b - 4.0 * a * c;
        if discriminant < 0.0 {
            return None;
        }
        let q = -0.5 * (b + b.signum() * discriminant.sqrt());
        vec![q / a, c / q]
    };
    roots
        .into_iter()
        .filter(|t| t.is_finite() && *t > 0.0)
        .min_by(f64::total_cmp)
}

/// SMLib's blend curve of continuity 2 between the station's contacts
/// (`SmBlendCurveCrossSectionFSG::CreateSurfaceFromCurves`), as six Bezier
/// controls of weight one. Its end tangents run along the circular arc's,
/// at the length of `SmBSplineCurve::FairBlendCurveDerivatives` times the
/// fullness, and its end second derivatives are those of each support's
/// straight parameter line through the contact (RECIPE.md section 4.5.3).
fn smooth_packed(
    problem: &Problem,
    node: &NumericalSpineNode,
    fullness: f64,
    dec: &mut Decider,
) -> Result<[Rational; SMOOTH_ROWS], Refusal> {
    let Feet {
        points,
        directions,
        parameters,
    } = feet(problem, node, dec)?;
    let chord: [f64; 3] = std::array::from_fn(|i| points[1][i] - points[0][i]);
    // The arc's unit tangent at a contact, running from the first contact to
    // the second: the chord less its part along the radius there.
    let tangent = |direction: [f64; 3]| -> Result<[f64; 3], Refusal> {
        let along = dot(chord, direction);
        let t: [f64; 3] = std::array::from_fn(|i| chord[i] - along * direction[i]);
        let length = norm(t);
        if !length.is_finite() || length <= 1e-12 * norm(chord).max(1e-300) {
            return Err(bad("curvature-continuous section has no arc tangent"));
        }
        Ok(t.map(|v| v / length))
    };
    let tangents = [tangent(directions[0])?, tangent(directions[1])?];
    // SMLib's fairing: the smallest positive t with |a + t T_a - (b - t T_b)|
    // = t makes the three legs of the cubic Hermite polygon equal.
    let gap: [f64; 3] = std::array::from_fn(|i| points[0][i] - points[1][i]);
    let sum: [f64; 3] = std::array::from_fn(|i| tangents[0][i] + tangents[1][i]);
    let leg = smallest_positive_root(dot(sum, sum) - 1.0, 2.0 * dot(gap, sum), dot(gap, gap))
        .ok_or_else(|| bad("curvature-continuous section has no fairing length"))?;
    let length = 3.0 * leg * fullness;
    let mut accelerations = [[0.0; 3]; 2];
    for side in 0..2 {
        accelerations[side] =
            problem.supports[side].line_acceleration(parameters[side], tangents[side], dec)?;
    }
    // Bezier controls from the end jets: q'(0) = 5 (P1 - P0) and
    // q''(0) = 20 (P2 - 2 P1 + P0), and the same backwards at the far end.
    let step = length / 5.0;
    let bend = length * length / 20.0;
    let p0 = points[0];
    let p1: [f64; 3] = std::array::from_fn(|i| p0[i] + step * tangents[0][i]);
    let p2: [f64; 3] = std::array::from_fn(|i| 2.0 * p1[i] - p0[i] + bend * accelerations[0][i]);
    let p5 = points[1];
    let p4: [f64; 3] = std::array::from_fn(|i| p5[i] - step * tangents[1][i]);
    let p3: [f64; 3] = std::array::from_fn(|i| 2.0 * p4[i] - p5[i] + bend * accelerations[1][i]);
    let mut result: [Rational; SMOOTH_ROWS] = std::array::from_fn(|_| Rational::zero());
    for (row, point) in [p0, p1, p2, p3, p4, p5].into_iter().enumerate() {
        for i in 0..3 {
            result[row * 4 + i] = rational(point[i])?;
        }
        result[row * 4 + 3] = Rational::one();
    }
    for side in 0..2 {
        for axis in 0..2 {
            result[24 + side * 2 + axis] = node.parameters[side][axis].clone();
        }
    }
    Ok(result)
}

/// The arc of [`packed`] raised to degree five, and where the strip's law
/// runs into a corner the blend of its homogeneous rows with
/// [`smooth_packed`]'s, by the law's share there. Both sections join the
/// same contacts along the same end tangents, so every blend of them does.
fn into_corner_packed(
    problem: &Problem,
    node: &NumericalSpineNode,
    dec: &mut Decider,
) -> Result<[Rational; SMOOTH_ROWS], Refusal> {
    let share = problem.morph(&node.tau);
    if share >= 1.0 {
        return smooth_packed(problem, node, 1.0, dec);
    }
    let arc = packed(problem, node, dec)?;
    let row = |j: usize, i: usize| arc[j * 4 + i].to_f64_nearest();
    // Degree elevation of a quadratic's homogeneous controls to a quintic's.
    let raise: [[f64; 3]; 6] = [
        [1.0, 0.0, 0.0],
        [0.6, 0.4, 0.0],
        [0.3, 0.6, 0.1],
        [0.1, 0.6, 0.3],
        [0.0, 0.4, 0.6],
        [0.0, 0.0, 1.0],
    ];
    let mut result: [Rational; SMOOTH_ROWS] = std::array::from_fn(|_| Rational::zero());
    let smooth = if share > 0.0 {
        Some(smooth_packed(problem, node, 1.0, dec)?)
    } else {
        None
    };
    for (index, weights) in raise.iter().enumerate() {
        for i in 0..4 {
            let raised = (0..3).map(|j| weights[j] * row(j, i)).sum::<f64>();
            let value = match &smooth {
                Some(smooth) => {
                    (1.0 - share) * raised + share * smooth[index * 4 + i].to_f64_nearest()
                }
                None => raised,
            };
            result[index * 4 + i] = rational(value)?;
        }
    }
    // The contacts are the arc's own, whatever the share.
    result[..4].clone_from_slice(&arc[..4]);
    result[20..24].clone_from_slice(&arc[8..12]);
    for side in 0..2 {
        for axis in 0..2 {
            result[24 + side * 2 + axis] = node.parameters[side][axis].clone();
        }
    }
    Ok(result)
}

/// Derivatives of the local interpolant through up to five stations. Quartic
/// endpoint jets avoid the third-order position error of quadratic slopes.
///
/// `breaks` are the stations, in order, where the values pass from one
/// polynomial piece to the next: no interpolant reaches across one, and a
/// break's own takes the side with more stations. Without breaks every
/// station's five are those about it.
pub(super) fn station_slopes<'a, const N: usize>(
    count: usize,
    parameter: impl Fn(usize) -> &'a Rational,
    values: impl Fn(usize) -> &'a [Rational; N],
    breaks: &[usize],
) -> Vec<[Rational; N]> {
    assert!(count >= 3);
    let mut slopes = Vec::with_capacity(count);
    for i in 0..count {
        // The piece that holds the station: from the last break at or
        // before it to the first at or after it.
        let before = breaks.iter().rev().find(|b| **b < i).copied().unwrap_or(0);
        let after = breaks
            .iter()
            .find(|b| **b > i)
            .copied()
            .unwrap_or(count - 1);
        let (low, high) = match breaks.binary_search(&i) {
            Ok(_) if i - before >= after - i => (before, i),
            Ok(_) => (i, after),
            Err(_) => (before, after),
        };
        let width = (high - low + 1).min(5);
        let first = i.saturating_sub(width / 2).clamp(low, high + 1 - width);
        let at = parameter(i);
        let base = values(i);
        let mut derivative = std::array::from_fn(|_| Rational::zero());
        for j in first..first + width {
            if j == i {
                continue;
            }
            let x = parameter(j);
            let mut numerator = Rational::one();
            let mut denominator = x - at;
            for k in first..first + width {
                if k == i || k == j {
                    continue;
                }
                let other = parameter(k);
                numerator = numerator * (at - other);
                denominator = denominator * (x - other);
            }
            let weight = numerator / denominator;
            let sample = values(j);
            for coordinate in 0..N {
                derivative[coordinate] = &derivative[coordinate]
                    + &(&weight * &(&sample[coordinate] - &base[coordinate]));
            }
        }
        slopes.push(derivative);
    }
    slopes
}

pub(super) fn hermite<'a, const N: usize>(
    nodes: &'a [NumericalSpineNode],
    values: impl Fn(usize) -> &'a [Rational; N],
    breaks: &[usize],
) -> (Vec<Rational>, Vec<[Rational; N]>) {
    let slopes = station_slopes(nodes.len(), |i| &nodes[i].tau, &values, breaks);
    let mut knots = vec![nodes[0].tau.clone(); 4];
    let mut controls = Vec::with_capacity(3 * (nodes.len() - 1) + 1);
    controls.push((*values(0)).clone());
    for i in 0..nodes.len() - 1 {
        let third = (&nodes[i + 1].tau - &nodes[i].tau) / Rational::from_i64(3);
        controls.push(std::array::from_fn(|j| {
            &values(i)[j] + &(&third * &slopes[i][j])
        }));
        controls.push(std::array::from_fn(|j| {
            &values(i + 1)[j] - &(&third * &slopes[i + 1][j])
        }));
        controls.push((*values(i + 1)).clone());
        if i + 1 < nodes.len() - 1 {
            knots.extend(std::iter::repeat_n(nodes[i + 1].tau.clone(), 3));
        }
    }
    knots.extend(std::iter::repeat_n(
        nodes.last().expect("stations").tau.clone(),
        4,
    ));
    (knots, controls)
}

struct Candidate<const N: usize> {
    surface: BSplineSurface,
    rails: [BSplineCurve; 2],
    parameters: [BSplineCurve; 2],
    data: Vec<[Rational; N]>,
}
/// Homogeneous section rows in a packed station of `N` values.
const fn rows(n: usize) -> usize {
    (n - 4) / 4
}
fn candidate<const N: usize>(
    nodes: &[NumericalSpineNode],
    values: &[[Rational; N]],
    breaks: &[usize],
    dec: &mut Decider,
) -> Result<Candidate<N>, Refusal> {
    let rows = rows(N);
    dec.charge_work((nodes.len() as u64) * 128)?;
    let (mut knots, data) = hermite(nodes, |i| &values[i], breaks);
    // The two handles at an interior station share the exact homogeneous jet.
    // Inserting a third knot recovers P = (h_right * left + h_left * right)
    // / (h_left + h_right). Remove that redundant endpoint and knot instead:
    // the same surface is then C1 by its spline basis, not a proved C0 seam.
    let last_clamp = knots.len() - 4;
    let mut position = 0;
    knots.retain(|_| {
        let keep = position < 4 || position >= last_clamp || (position - 4) % 3 < 2;
        position += 1;
        keep
    });
    let count = 2 * nodes.len();
    let mut controls = Vec::with_capacity(rows * count);
    let mut weights = Vec::with_capacity(rows * count);
    let mut rail_points: [Vec<Point3>; 2] = std::array::from_fn(|_| Vec::with_capacity(count));
    let mut rail_weights: [Vec<Real>; 2] = std::array::from_fn(|_| Vec::with_capacity(count));
    let mut parameters: [Vec<Point3>; 2] = std::array::from_fn(|_| Vec::with_capacity(count));
    for (index, entry) in data.iter().enumerate() {
        if index != 0 && index + 1 != data.len() && index % 3 == 0 {
            continue;
        }
        for row in 0..rows {
            let weight = &entry[4 * row + 3];
            if weight.sign() != Sign::Positive {
                return Err(bad(
                    "numerical carrier has a non-positive homogeneous weight",
                ));
            }
            let point = Point3::new(
                Real::from_rational(&entry[4 * row] / weight),
                Real::from_rational(&entry[4 * row + 1] / weight),
                Real::from_rational(&entry[4 * row + 2] / weight),
            );
            if row == 0 || row + 1 == rows {
                let side = usize::from(row != 0);
                rail_points[side].push(point.clone());
                rail_weights[side].push(Real::from_rational(weight.clone()));
            }
            controls.push(point);
            weights.push(Real::from_rational(weight.clone()));
        }
        for side in 0..2 {
            parameters[side].push(Point3::new(
                Real::from_rational(entry[4 * rows + 2 * side].clone()),
                Real::from_rational(entry[4 * rows + 1 + 2 * side].clone()),
                Real::zero(),
            ));
        }
    }
    let surface = BSplineSurface::new(
        [3, rows - 1],
        [
            knots.clone(),
            (0..2 * rows)
                .map(|i| Rational::from_i64(i64::from(i >= rows)))
                .collect(),
        ],
        [count, rows],
        controls,
        weights,
        dec,
    )?;
    let [a, b] = rail_points;
    let [wa, wb] = rail_weights;
    let rails = [
        BSplineCurve::new(3, knots.clone(), a, wa, dec)?,
        BSplineCurve::new(3, knots.clone(), b, wb, dec)?,
    ];
    let [a, b] = parameters;
    let parameters = [
        BSplineCurve::new(3, knots.clone(), a, vec![Real::one(); count], dec)?,
        BSplineCurve::new(3, knots, b, vec![Real::one(); count], dec)?,
    ];
    Ok(Candidate {
        surface,
        rails,
        parameters,
        data,
    })
}
/// Sets the last packed section to the first, the same station of a closed
/// strip walked once round. On a native support the contact parameters
/// stay: on a periodic one the last station's are a whole turn on. On an
/// atlas they close exactly, a whole number of periods on along a closed
/// axis ([`NumericalFilletSupport::closing_contact`]), and the fit's rail
/// check measures what that moves.
fn close_ring<const N: usize>(
    values: &mut [[Rational; N]],
    supports: &[NumericalFilletSupport; 2],
    tolerance: &Rational,
) -> Result<(), Refusal> {
    let rows = rows(N);
    let [first, .., last] = values else {
        return Err(bad("a closed strip needs two stations"));
    };
    let half = tolerance.mul_pow2(-1);
    for row in 0..rows {
        let at = |values: &[Rational; N], i: usize| &values[4 * row + i] / &values[4 * row + 3];
        let gap = (0..3).fold(Rational::zero(), |sum, i| {
            sum + (at(first, i) - at(last, i)).abs()
        });
        if gap > half {
            return Err(bad(format!(
                "a closed strip's last section misses its first by {:.3e} mm",
                gap.to_f64_nearest()
            )));
        }
    }
    last[..4 * rows].clone_from_slice(&first[..4 * rows]);
    for (side, support) in supports.iter().enumerate() {
        let at = 4 * rows + 2 * side;
        let contact = |values: &[Rational; N]| [values[at].clone(), values[at + 1].clone()];
        if let Some([u, v]) = support.closing_contact(&contact(first), &contact(last)) {
            last[at] = u;
            last[at + 1] = v;
        }
    }
    Ok(())
}

/// The section of one packed station at `parameter` across it.
fn section<const N: usize>(row: &[Rational; N], parameter: &Rational) -> [Rational; 3] {
    let degree = rows(N) - 1;
    let other = Rational::one() - parameter.clone();
    let basis: Vec<Rational> = (0..=degree)
        .map(|j| {
            let mut value = Rational::from_i64(validation::binomial(degree, j));
            for _ in 0..j {
                value = value * parameter.clone();
            }
            for _ in j..degree {
                value = value * other.clone();
            }
            value
        })
        .collect();
    let h: [Rational; 4] = std::array::from_fn(|i| {
        (0..=degree).fold(Rational::zero(), |sum, j| sum + &basis[j] * &row[j * 4 + i])
    });
    std::array::from_fn(|i| &h[i] / &h[3])
}
fn distance(point: &[Ball; 3], target: &[Rational; 3]) -> Rational {
    (0..3).fold(Rational::zero(), |sum, i| {
        sum + (&point[i].lo() - &target[i])
            .abs()
            .max((&point[i].hi() - &target[i]).abs())
    })
}
fn rail_error(
    problem: &Problem,
    point: &[Ball; 3],
    at: &[Rational; 2],
    side: usize,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let contact = problem.supports[side].contact(at, dec)?;
    Ok((0..3).fold(Rational::zero(), |sum, i| {
        sum + (&point[i].lo() - &contact.point[i].hi())
            .abs()
            .max((&point[i].hi() - &contact.point[i].lo()).abs())
    }))
}

impl NumericalSplineFillet {
    /// Fits equal-radius circular sections to this numerical branch. Quarter
    /// points of every longitudinal span and five points of each section check
    /// the fit. Both native rails are checked on their original supports there.
    /// No complete deviation bound or exact rolling-ball authority is claimed.
    pub fn fit(spine: NumericalFilletSpine, dec: &mut Decider) -> Result<Self, Refusal> {
        Self::fit_section(spine, &NumericalFilletSection::Circular, dec)
    }

    /// Fits `section` between the contacts of this numerical branch, checked
    /// as [`Self::fit`] checks circular sections: against the same section
    /// rebuilt at each sampled station.
    pub fn fit_section(
        spine: NumericalFilletSpine,
        section: &NumericalFilletSection,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::fit_closing(spine, section, false, dec)
    }

    /// [`Self::fit_section`] for a strip walked once round a closed edge,
    /// whose last station is its first. The last section is set to the first
    /// before each fit, so the carrier closes exactly: its two rails are
    /// closed curves and its first and last sections are one curve. The
    /// stations must agree to half the spine's tolerance. Closed fits
    /// accept the circular and curvature sections with laws free of corner runs.
    pub fn fit_closed_section(
        spine: NumericalFilletSpine,
        section: &NumericalFilletSection,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::fit_closing(spine, section, true, dec)
    }

    fn fit_closing(
        spine: NumericalFilletSpine,
        section: &NumericalFilletSection,
        closed: bool,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let law = spine.problem.law.as_ref();
        if law.is_some_and(NumericalRadiusLaw::has_corner)
            && !matches!(section, NumericalFilletSection::IntoCorner)
        {
            return Err(bad("a corner run requires an into-corner section"));
        }
        match section {
            NumericalFilletSection::Circular => Self::fit_rows(spine, packed, closed, dec),
            NumericalFilletSection::IntoCorner => {
                let first = &spine.nodes[0];
                let last = spine.nodes.last().expect("spine stations");
                if closed
                    || !law.is_some_and(|law| law.corner_run_in(&first.tau, &last.tau))
                    || (0..3).fold(Rational::zero(), |sum, i| {
                        let delta = &last.centre[i] - &first.centre[i];
                        sum + &delta * &delta
                    }) <= &spine.tolerance_mm * &spine.tolerance_mm
                {
                    return Err(bad(
                        "an into-corner section requires an open strip with a corner run",
                    ));
                }
                Self::fit_rows(spine, into_corner_packed, false, dec)
            }
            NumericalFilletSection::Curvature { fullness } => {
                let fullness = fullness.to_f64_nearest();
                if !(fullness > 0.0 && fullness <= 1.25) {
                    return Err(bad("curvature-continuous fullness must be in (0, 5/4]"));
                }
                Self::fit_rows(
                    spine,
                    |problem, node, dec| smooth_packed(problem, node, fullness, dec),
                    closed,
                    dec,
                )
            }
        }
    }

    fn fit_rows<const N: usize>(
        mut spine: NumericalFilletSpine,
        pack: impl Fn(&Problem, &NumericalSpineNode, &mut Decider) -> Result<[Rational; N], Refusal>,
        closed: bool,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let radius = spine.problem.supports[0].distance.abs();
        if radius.sign() != Sign::Positive || spine.problem.supports[1].distance.abs() != radius {
            return Err(bad(
                "a rolling-ball carrier requires equal positive offset radii",
            ));
        }
        let mut samples = 0;
        let basis = validation::Basis::new(rows(N) - 1);
        for round in 0..=MAX_DEPTH {
            let mut values = spine
                .nodes
                .iter()
                .map(|node| pack(&spine.problem, node, dec))
                .collect::<Result<Vec<_>, _>>()?;
            if closed {
                close_ring(&mut values, &spine.problem.supports, &spine.tolerance_mm)?;
            }
            // The stations where a law's sections pass from one cubic
            // piece to the next.
            let mut breaks: Vec<usize> = spine
                .problem
                .breaks()
                .iter()
                .filter_map(|tau| spine.nodes.iter().position(|node| node.tau == *tau))
                .collect();
            breaks.sort_unstable();
            let fitted = candidate(&spine.nodes, &values, &breaks, dec)?;
            let mut inserted = Vec::new();
            let mut upper = Rational::zero();
            let mut centre_upper = Rational::zero();
            for (index, pair) in spine.nodes.windows(2).enumerate() {
                let span = validation::Span::<N>::new(
                    fitted.data[3 * index..3 * index + 4]
                        .try_into()
                        .expect("one cubic span has four control rows"),
                );
                let mut span_upper = Rational::zero();
                let mut middle = None;
                for (quarter, share) in basis.shares.iter().enumerate() {
                    let tau = &pair[0].tau + &(&(&pair[1].tau - &pair[0].tau) * share);
                    let node = spine.problem.solve(
                        &tau,
                        spine
                            .problem
                            .guess(&pair[0], &pair[1], (quarter + 1) as f64 / 4.0),
                        dec,
                    )?;
                    let centre_error = spine.centre_error(&node, dec)?;
                    span_upper = span_upper.max(centre_error.clone());
                    centre_upper = centre_upper.max(centre_error);
                    let truth = pack(&spine.problem, &node, dec)?;
                    let actual = span.at(quarter, &basis)?;
                    for (j, section_at) in basis.section_shares.iter().enumerate() {
                        let error = distance(&actual.points[j], &section(&truth, section_at));
                        span_upper = span_upper.max(error);
                        samples += 1;
                    }
                    for side in 0..2 {
                        span_upper = span_upper.max(rail_error(
                            &spine.problem,
                            &actual.points[side * 4],
                            &actual.parameters[side],
                            side,
                            dec,
                        )?);
                    }
                    if quarter == 1 {
                        middle = Some(node);
                    }
                }
                if span_upper > spine.tolerance_mm.mul_pow2(-1) {
                    inserted.push((index + 1, middle.expect("checked midpoint")));
                }
                upper = upper.max(span_upper);
            }
            if inserted.is_empty() {
                // These homogeneous coefficients are exact rationals. Cancel
                // derivative numerators before enclosure: raw quotient jets
                // lose the position/weight correlation on thin curved strips.
                let [surface] = <[_; 1]>::try_from(
                    RationalAtlas::partition_with_polynomial_bounds(fitted.surface, [false, false], dec)
                        .map_err(|mut error| {
                            let smallest = spine.nodes.windows(2)
                                .map(|pair| &pair[1].tau - &pair[0].tau)
                                .min().expect("a fitted strip has longitudinal spans");
                            error.detail = format!(
                                "fitted rolling strip ({} stations, minimum parameter span {:.6e}, maximum sampled residual {:.6e} mm): {}",
                                spine.nodes.len(), smallest.to_f64_nearest(),
                                upper.to_f64_nearest(), error.detail,
                            );
                            error
                        })?,
                )
                .map_err(|_| {
                    bad("numerical fillet carrier does not form one regular G1 logical face")
                })?;
                spine.sampled_error_mm = centre_upper;
                spine.samples += samples / 5;
                return Ok(Self {
                    spine,
                    cover: Arc::default(),
                    surface,
                    rails: fitted.rails,
                    parameter_rails: fitted.parameters,
                    sampled_error_mm: upper,
                    samples,
                });
            }
            if round == MAX_DEPTH || spine.nodes.len() + inserted.len() > MAX_NODES {
                return Err(bad(
                    "numerical fillet carrier cannot meet its stated sampled tolerance within the subdivision limit",
                ));
            }
            for (index, node) in inserted.into_iter().rev() {
                spine.nodes.insert(index, node);
            }
            spine.centre_curve = super::centre_fit(&spine.nodes, dec)?;
        }
        unreachable!("fit returns at its subdivision limit")
    }
    /// Exact regular atlas of the fitted carrier, not an exact rolling-ball face.
    pub fn surface(&self) -> &RationalAtlas {
        &self.surface
    }
    /// Numerical spine and its explicitly stated tolerance.
    pub fn spine(&self) -> &NumericalFilletSpine {
        &self.spine
    }
    /// Three-dimensional boundary curve on the first or second support.
    pub fn rail(&self, side: usize) -> Option<&BSplineCurve> {
        self.rails.get(side)
    }
    /// Native support parameters corresponding to a boundary's curve parameter.
    pub fn parameter_rail(&self, side: usize) -> Option<&BSplineCurve> {
        self.parameter_rails.get(side)
    }
    /// Largest checked position or rail residual, in L1 millimetres.
    pub fn sampled_error_mm(&self) -> &Rational {
        &self.sampled_error_mm
    }
    /// Number of interior section sample positions checked during fitting.
    pub fn samples(&self) -> usize {
        self.samples
    }
}
