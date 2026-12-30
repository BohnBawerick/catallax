//! Gauss panels along a finite patch section.
//!
//! A section piece runs through one certified cell of a patch chart: one
//! chart coordinate is affine in the piece's parameter and the other is the
//! cut's root. A panel's Gauss nodes read the section's Taylor model about
//! the panel's middle, and the rule's error follows from the integrand's
//! modulus on a disk round the panel ([`super::disk`]). The model and the
//! disk bound are both certified on complex disks, so no derivative of the
//! implicit root is bounded over a range.
//!
//! A sixteen-point rule's error on a panel of half-width `h` is at most
//! `h (64/15) M rho^-32 / (rho^2 - 1)` for an integrand bounded by `M` on
//! the Bernstein ellipse `rho` round it: near `3e-10` of `h M` at 2,
//! `3e-16` at 3, `1e-20` at 4 and `5e-31` at 8. A panel is kept when its
//! error is within a share of the request's relative accuracy of the
//! integrand's size at its nodes; otherwise it halves, so panels shrink only
//! where the section or the integrand comes near a singularity.

use super::disk::{Disk, Model};
use super::{Ball, Builder, Checked, Coefficients, Expr, GaussRule, Node, Program, Stop, Work};
use catallax_numbers::{Rational, RealPoly};
use catallax_shapes::{SectionModel, SectionTracePiece};

/// Order of the section's Taylor polynomial about each panel's middle.
pub(crate) const MODEL_ORDER: usize = 24;
/// How many times a panel may halve along a section.
const SPLITS: u32 = 40;
/// The largest Bernstein ellipse a panel tries.
pub(crate) const LARGEST_ELLIPSE: i64 = 1 << 12;

impl Program {
    /// This program's outputs with its inputs replaced by expressions.
    pub(crate) fn inline<'a>(&self, k: &'a Builder, inputs: &[Expr<'a>]) -> Vec<Expr<'a>> {
        let mut values: Vec<Expr<'a>> = Vec::with_capacity(self.nodes.len());
        for node in self.nodes.iter() {
            let value = match node {
                Node::Constant(r) => k.r(r.clone()),
                Node::Exact(index) => k.exact(&self.exact[*index]),
                Node::Input(i) => inputs[*i],
                Node::Add(a, b) => values[*a] + values[*b],
                Node::Mul(a, b) => values[*a] * values[*b],
                Node::Div(a, b) => values[*a] / values[*b],
                Node::GaugeDiv(a, b) => values[*a].gauge_div(values[*b]),
                Node::Neg(a) => -values[*a],
                Node::Sqrt(a) => values[*a].sqrt(),
                Node::Angle(a, b) => values[*a].angle_to(values[*b]),
            };
            values.push(value);
        }
        self.outputs.iter().map(|output| values[*output]).collect()
    }
}

/// A real polynomial in two expressions, by powers.
pub(crate) fn polynomial<'a>(k: &'a Builder, p: &RealPoly, at: [Expr<'a>; 2]) -> Expr<'a> {
    p.terms()
        .into_iter()
        .fold(k.k(0), |sum, (monomial, coefficient)| {
            let exponents = monomial.exponents();
            let mut term = k.exact(&coefficient);
            for axis in 0..2 {
                for _ in 0..exponents[axis] {
                    term = term * at[axis];
                }
            }
            sum + term
        })
}

/// The chart point and its rate along a section, from inputs `(free, solved,
/// rate)`: the free coordinate moves at `rate` and the solved one keeps the
/// cut at zero.
pub(crate) fn chart<'a>(
    k: &'a Builder,
    piece: &SectionTracePiece,
) -> ([Expr<'a>; 2], [Expr<'a>; 2]) {
    let solved = piece.solved_axis();
    let (free_value, solved_value, rate) = (k.input(0), k.input(1), k.input(2));
    let mut at = [free_value, free_value];
    at[solved] = solved_value;
    let along = polynomial(k, piece.along(), at);
    let transverse = polynomial(k, piece.transverse(), at);
    let mut rates = [rate, rate];
    rates[solved] = -(along * rate) / transverse;
    (at, rates)
}

/// A program over a section piece, reading `(free, solved, rate)`, whose
/// outputs are `boundary`'s at the section's point and its derivative:
/// `boundary` reads x, y, z and then their derivatives.
pub(crate) fn arc_program(boundary: &Program, piece: &SectionTracePiece) -> Program {
    let k = Builder::default();
    let (at, rates) = chart(&k, piece);
    let coordinates = piece.coordinates();
    let value = |p: &RealPoly| polynomial(&k, p, at);
    let rate = |p: &RealPoly| value(&p.partial(0)) * rates[0] + value(&p.partial(1)) * rates[1];
    let weight = value(&coordinates[3]);
    let weight_rate = rate(&coordinates[3]);
    let position: Vec<Expr<'_>> = (0..3).map(|i| value(&coordinates[i]) / weight).collect();
    let mut inputs = position.clone();
    for i in 0..3 {
        inputs.push((rate(&coordinates[i]) - position[i] * weight_rate) / weight);
    }
    let outputs = boundary.inline(&k, &inputs);
    k.finish(&outputs)
}

/// The rule's error on a panel of half-width `half` for an integrand
/// bounded by `modulus` on the ellipse `rho`, with `points` nodes:
/// `half (64/15) M rho^(-2n) / (rho^2 - 1)`.
pub(crate) fn ellipse_error(
    half: &Rational,
    modulus: &Rational,
    rho: &Rational,
    points: usize,
) -> Rational {
    let power = rho
        .pow(i32::try_from(2 * points).unwrap())
        .expect("positive exponent");
    let square = rho * rho;
    let factor = Rational::from_ratio(64, 15).unwrap() / (&power * &(&square - &Rational::one()));
    &(half * modulus) * &factor
}

/// The disk round the middle of a panel of half-width `half` that holds the
/// Bernstein ellipse `rho`: radius `half (rho + 1/rho) / 2`.
pub(crate) fn ellipse_radius(half: &Rational, rho: &Rational) -> Rational {
    (half * &(rho + &(Rational::one() / rho.clone()))).mul_pow2(-1)
}

/// The shares of a panel's size, and of the request's absolute accuracy,
/// that a panel's width may reach per unit of its area, at `level`: `2^-12`
/// of the request's accuracy at level 0, and `2^-10` less at each level. A
/// body's terms can be much larger than their sum, so the margin keeps the
/// sum inside the request; a face that is no longer far narrower than the
/// rest of its body runs again a level finer.
fn tolerance(level: u32, work: &Work) -> [Rational; 2] {
    let scale = -12 - 10 * i64::from(level.min(16));
    [
        work.relative
            .clone()
            .min(Rational::one().mul_pow2(-24))
            .mul_pow2(scale),
        work.absolute.clone().mul_pow2(scale),
    ]
}

/// The bits of a value's size that a panel's width may reach at `level`.
pub(crate) fn tolerance_bits(level: u32, work: &Work) -> u32 {
    let [relative, _] = tolerance(level, work);
    (-relative.to_f64_nearest().log2()).ceil().clamp(0., 4096.) as u32
}

/// Precision of the work along sections. Patch polynomials read absolute
/// knot parameters, and at 64 bits their rounding can reach the third
/// digit; the allowance counts operations, not bits.
pub(crate) const PRECISION: u32 = 128;

/// The precision work along sections runs at under `work`.
pub(crate) fn precision(work: &Work) -> u32 {
    PRECISION
        .max(work.precision)
        .min(work.dec.policy().max_precision_bits)
}

/// Runs `run` at [`precision`], and rounds its balls back.
pub(crate) fn precise(
    work: &mut Work,
    run: impl FnOnce(&mut Work) -> Checked<Vec<Ball>>,
) -> Checked<Vec<Ball>> {
    let precision = work.precision;
    work.precision = self::precision(work);
    let found = run(work);
    work.precision = precision;
    Ok(found?
        .into_iter()
        .map(|value| value.with_precision(precision))
        .collect())
}

/// Turns a refused enclosure into a request for a shorter panel.
pub(crate) fn shorter_on_split<T>(found: Checked<T>) -> Checked<Option<T>> {
    match found {
        Ok(value) => Ok(Some(value)),
        Err(Stop::Split | Stop::GaugeSplit) => Ok(None),
        Err(stop) => Err(stop),
    }
}

/// Part `part` of `parts` equal parts of a range.
fn part_range(range: &[Rational; 2], part: u32, parts: u32) -> [Rational; 2] {
    let step = (&range[1] - &range[0]) / Rational::from_i64(i64::from(parts));
    let start = &range[0] + &(&step * &Rational::from_i64(i64::from(part)));
    let end = &start + &step;
    [start, end]
}

/// A panel's disk and the models of its inputs on it.
type OnDisk = (Disk, [Model; 3]);

/// One panel along a section piece or a row: the inputs `(a0, a1, a2)` at
/// its Gauss nodes and over its whole range, and its models on disks round
/// it, built for each ellipse on first use.
pub(crate) struct Along {
    half: Rational,
    centre: Rational,
    nodes: Vec<[Ball; 3]>,
    ranges: [Ball; 3],
    model: Option<SectionModel>,
    disks: Vec<(i64, Option<OnDisk>)>,
}

impl Along {
    /// The panel `t` of a section piece, or of a row's own parameter for
    /// `None`. `None` where the section's model does not close on the real
    /// panel.
    pub(crate) fn new(
        section: Option<&SectionTracePiece>,
        t: &[Rational; 2],
        rule: &GaussRule,
        work: &mut Work,
    ) -> Checked<Option<Self>> {
        let centre = (&t[0] + &t[1]).mul_pow2(-1);
        let half = (&t[1] - &t[0]).mul_pow2(-1);
        let half_ball = work.rational(&half)?;
        let zero = work.rational(&Rational::zero())?;
        let mut nodes = Vec::with_capacity(rule.points.len());
        let Some(piece) = section else {
            let middle = work.rational(&centre)?;
            for (point, _) in &rule.points {
                let offset = work.mul(&half_ball, point)?;
                nodes.push([work.add(&middle, &offset)?, zero.clone(), zero.clone()]);
            }
            let range = work.interval(&t[0], &t[1])?;
            return Ok(Some(Self {
                half,
                centre,
                nodes,
                ranges: [range, zero.clone(), zero],
                model: None,
                disks: Vec::new(),
            }));
        };
        let Some(model) = piece.model(&centre, &half, MODEL_ORDER, work.precision, work.dec)?
        else {
            return Ok(None);
        };
        let rest = work.interval(&-model.real_rest().clone(), model.real_rest())?;
        for (point, _) in &rule.points {
            let offset = work.mul(&half_ball, point)?;
            nodes.push(node_input(&model, &offset, &rest, work)?);
        }
        let reach = work.interval(&-half.clone(), &half)?;
        let ranges = node_input(&model, &reach, &rest, work)?;
        Ok(Some(Self {
            half,
            centre,
            nodes,
            ranges,
            model: Some(model),
            disks: Vec::new(),
        }))
    }

    /// The inputs' ranges over part `part` of `parts` equal parts of the
    /// panel.
    fn ranges_part(&self, part: u32, parts: u32, work: &mut Work) -> Checked<[Ball; 3]> {
        if parts == 1 {
            return Ok(self.ranges.clone());
        }
        let offsets = part_range(&[-self.half.clone(), self.half.clone()], part, parts);
        match &self.model {
            None => {
                let t = [&self.centre + &offsets[0], &self.centre + &offsets[1]];
                let zero = work.rational(&Rational::zero())?;
                Ok([work.interval(&t[0], &t[1])?, zero.clone(), zero])
            }
            Some(model) => {
                let rest = work.interval(&-model.real_rest().clone(), model.real_rest())?;
                let reach = work.interval(&offsets[0], &offsets[1])?;
                node_input(model, &reach, &rest, work)
            }
        }
    }

    /// The models on the disk of the ellipse `rho` round the panel, or
    /// `None` where the section's model does not close on that disk.
    /// The panel's half-width in the path parameter.
    pub(crate) fn half(&self) -> &Rational {
        &self.half
    }

    /// The inputs `(a0, a1, a2)` at the panel's Gauss nodes.
    pub(crate) fn nodes(&self) -> &[[Ball; 3]] {
        &self.nodes
    }

    pub(crate) fn disk(&mut self, rho: i64, work: &mut Work) -> Checked<Option<&OnDisk>> {
        if let Some(index) = self.disks.iter().position(|(at, _)| *at == rho) {
            return Ok(self.disks[index].1.as_ref());
        }
        let radius = ellipse_radius(&self.half, &Rational::from_i64(rho));
        let disk = Disk::new(&radius, work)?;
        let found = match &self.model {
            None => {
                let middle = work.rational(&self.centre)?;
                let one = work.rational(&Rational::one())?;
                let zero = work.rational(&Rational::zero())?;
                let models = [
                    disk.affine(middle, one),
                    disk.constant(zero.clone()),
                    disk.constant(zero),
                ];
                Some((disk, models))
            }
            Some(model) => match model.rest(&radius, work.dec)? {
                Some(rest) => {
                    let free = disk.affine(model.free()[0].clone(), model.free()[1].clone());
                    let solved = disk.truncate(model.coefficients(), &rest, work)?;
                    let rate = disk.constant(model.free()[1].clone());
                    Some((disk, [free, solved, rate]))
                }
                None => None,
            },
        };
        self.disks.push((rho, found));
        Ok(self.disks.last().expect("just pushed").1.as_ref())
    }
}

/// What a panel's error bound came to.
pub(crate) enum Settled {
    /// Within what the panel allows.
    Within(Vec<Rational>),
    /// Closed, but larger than the panel allows.
    Over(Vec<Rational>),
    /// No ellipse closed.
    Open,
}

/// Each output's error bound for a panel of half-width `half`, times
/// `scale`. The program's inputs over the panel come from `inputs` for one
/// of `parts` equal parts of the panel's other side, which it reads as a
/// range: a bound over the whole range can be wide where one over its parts
/// is not, at a fraction of the cost of a shorter panel.
///
/// The ellipse `rho = 4` comes first. Where it closes but its bound is
/// over, larger ones can still be within; where it does not close, the
/// smaller 3 and 2 are tried, and then four parts of the other side.
#[allow(clippy::too_many_arguments)]
fn settle(
    program: &Program,
    half: &Rational,
    scale: &Rational,
    points: usize,
    allowed: &[Rational],
    parted: bool,
    work: &mut Work,
    mut inputs: impl FnMut(i64, u32, u32, &mut Work) -> Checked<Option<(Disk, Vec<Model>)>>,
) -> Checked<Settled> {
    let mut found = Settled::Open;
    let mut attempt = |rho: i64, parts: u32, work: &mut Work| -> Checked<Option<Vec<Rational>>> {
        let mut largest: Vec<Rational> = Vec::new();
        for part in 0..parts {
            let Some((disk, models)) = inputs(rho, part, parts, work)? else {
                return Ok(None);
            };
            let Some(bounds) = shorter_on_split(program.disk_bounds(&models, &disk, work))? else {
                return Ok(None);
            };
            largest = if largest.is_empty() {
                bounds
            } else {
                largest
                    .into_iter()
                    .zip(bounds)
                    .map(|(a, b)| a.max(b))
                    .collect()
            };
        }
        let rho = Rational::from_i64(rho);
        Ok(Some(
            largest
                .iter()
                .map(|modulus| &ellipse_error(half, modulus, &rho, points) * scale)
                .collect(),
        ))
    };
    let within = |errors: &[Rational]| errors.iter().zip(allowed).all(|(e, a)| e <= a);
    for parts in [1, 4].into_iter().take(if parted { 2 } else { 1 }) {
        if let Some(mut errors) = attempt(4, parts, work)? {
            // Over a short panel the integrand stays analytic on far larger
            // ellipses, where the bound falls as rho^-32: double rho while
            // the bound closes and keeps falling.
            let mut rho = 4;
            while !within(&errors) && rho < LARGEST_ELLIPSE {
                rho *= 2;
                let Some(larger) = attempt(rho, parts, work)? else {
                    break;
                };
                if larger.iter().zip(&errors).all(|(new, old)| new >= old) {
                    break;
                }
                errors = larger
                    .into_iter()
                    .zip(errors)
                    .map(|(new, old)| new.min(old))
                    .collect();
            }
            return Ok(if within(&errors) {
                Settled::Within(errors)
            } else {
                Settled::Over(errors)
            });
        }
        for rho in [3, 2] {
            if let Some(errors) = attempt(rho, parts, work)? {
                if within(&errors) {
                    return Ok(Settled::Within(errors));
                }
                found = Settled::Over(errors);
                break;
            }
        }
        if !matches!(found, Settled::Open) {
            return Ok(found);
        }
    }
    Ok(found)
}

/// Each output's allowed width on a panel of the given area: the
/// relative share of the largest node value, with a floor from the largest
/// output so an output that vanishes on the panel still settles, the
/// absolute share, and a floor from the working precision. The width counts
/// the quadrature's own radius too: the nodes read the section's model,
/// whose rest shrinks only on a shorter panel.
pub(crate) fn allowed(
    sizes: &[Rational],
    area: &Rational,
    level: u32,
    work: &Work,
) -> Vec<Rational> {
    let [relative, absolute] = tolerance(level, work);
    let largest = sizes.iter().max().cloned().unwrap_or_else(Rational::zero);
    let floor = largest.mul_pow2(-24);
    let rounding = Rational::one().mul_pow2(24 - i64::from(work.precision));
    sizes
        .iter()
        .map(|size| {
            let size = size.clone().max(floor.clone());
            &(&(&(&relative + &rounding) * &size) + &absolute) * area
        })
        .collect()
}

/// Whether each error, with its quadrature's radius, is within its share.
pub(crate) fn fits(errors: &[Rational], quadratures: &[Ball], allowed: &[Rational]) -> bool {
    errors
        .iter()
        .zip(quadratures)
        .zip(allowed)
        .all(|((error, quadrature), allowed)| &(error + &quadrature.rad()) <= allowed)
}

pub(crate) fn size(value: &Ball) -> Rational {
    value.lo().abs().max(value.hi().abs())
}

/// A quadrature with its error added, marking a panel whose error, not its
/// rounding, sets its width.
pub(crate) fn with_error(quadrature: &Ball, error: &Rational, work: &mut Work) -> Checked<Ball> {
    let error = work.interval(&-error.clone(), error)?;
    if error.rad() > quadrature.rad() {
        work.quadrature_dominates = true;
    }
    work.add(quadrature, &error)
}

/// One panel of a program over `(a0, a1, a2)` along a path, or `None`
/// where it must be shorter.
pub(crate) fn panel(
    program: &Program,
    along: &mut Along,
    level: u32,
    rule: &GaussRule,
    work: &mut Work,
) -> Checked<Option<Vec<Ball>>> {
    let zero = work.rational(&Rational::zero())?;
    let mut sums = vec![zero; program.outputs.len()];
    let mut sizes = vec![Rational::zero(); program.outputs.len()];
    for (node, (_, weight)) in along.nodes.iter().zip(&rule.points) {
        let input: Vec<[Ball; 1]> = node.iter().map(|value| [value.clone()]).collect();
        let Some(values) = shorter_on_split(program.evaluate(&input, Coefficients::All, work))?
        else {
            return Ok(None);
        };
        for ((sum, largest), [value]) in sums.iter_mut().zip(&mut sizes).zip(values) {
            *largest = largest.clone().max(size(&value));
            let term = work.mul(&value, weight)?;
            *sum = work.add(sum, &term)?;
        }
    }
    let half = along.half.clone();
    let points = rule.points.len();
    let half_ball = work.rational(&half)?;
    let mut quadratures = Vec::with_capacity(sums.len());
    for sum in &sums {
        quadratures.push(work.mul(sum, &half_ball)?);
    }
    let allowed = allowed(&sizes, &half.mul_pow2(1), level, work);
    let one = Rational::one();
    let settled = settle(
        program,
        &half,
        &one,
        points,
        &allowed,
        false,
        work,
        |rho, _, _, work| {
            Ok(along
                .disk(rho, work)?
                .map(|(disk, models)| (disk.clone(), models.to_vec())))
        },
    )?;
    let Settled::Within(errors) = settled else {
        return Ok(None);
    };
    if !fits(&errors, &quadratures, &allowed) {
        return Ok(None);
    }
    let mut values = Vec::with_capacity(sums.len());
    for (quadrature, error) in quadratures.iter().zip(&errors) {
        values.push(with_error(quadrature, error, work)?);
    }
    Ok(Some(values))
}

/// Which side of a two-way panel must halve: the side whose error is too
/// large, or the wider one where a bound does not close.
pub(crate) enum Halve {
    Along,
    Across,
    Wider,
}

/// One panel of a program over `(a0, a1, a2, tau)`, a path panel times
/// `tau` in `[tau0, tau1]`: the product of the two Gauss rules. Its error
/// along the path is the rule's error for the inner sums, bounded through
/// the integrand on the path's disk for every `tau` in the panel; across,
/// the rule's error for each point of the path, bounded on a disk round the
/// `tau` panel for every point of the path panel.
pub(crate) fn panel_2d(
    program: &Program,
    along: &mut Along,
    tau: &[Rational; 2],
    level: u32,
    rule: &GaussRule,
    work: &mut Work,
) -> Checked<Result<Vec<Ball>, Halve>> {
    let middle = (&tau[0] + &tau[1]).mul_pow2(-1);
    let half = (&tau[1] - &tau[0]).mul_pow2(-1);
    let half_ball = work.rational(&half)?;
    let centre = work.rational(&middle)?;
    let mut taus = Vec::with_capacity(rule.points.len());
    for (point, weight) in &rule.points {
        let offset = work.mul(&half_ball, point)?;
        taus.push((work.add(&centre, &offset)?, weight));
    }
    let zero = work.rational(&Rational::zero())?;
    let mut sums = vec![zero; program.outputs.len()];
    let mut sizes = vec![Rational::zero(); program.outputs.len()];
    let tau_values: Vec<Ball> = taus.iter().map(|(tau, _)| tau.clone()).collect();
    for (node, (_, weight)) in along.nodes.iter().zip(&rule.points) {
        let mut input = node.to_vec();
        input.push(centre.clone());
        let Some(rows) = shorter_on_split(program.evaluate_varying(&input, 3, &tau_values, work))?
        else {
            return Ok(Err(Halve::Wider));
        };
        for (values, (_, tau_weight)) in rows.into_iter().zip(&taus) {
            let weight = work.mul(weight, tau_weight)?;
            for ((sum, largest), value) in sums.iter_mut().zip(&mut sizes).zip(values) {
                *largest = largest.clone().max(size(&value));
                let term = work.mul(&value, &weight)?;
                *sum = work.add(sum, &term)?;
            }
        }
    }
    let points = rule.points.len();
    let area = (&along.half * &half).mul_pow2(2);
    let area_ball = work.rational(&(&along.half * &half))?;
    let mut quadratures = Vec::with_capacity(sums.len());
    for sum in &sums {
        quadratures.push(work.mul(sum, &area_ball)?);
    }
    let allowed: Vec<Rational> = allowed(&sizes, &area, level, work)
        .into_iter()
        .map(|allowed| allowed.mul_pow2(-1))
        .collect();
    // Along: the inner sums are at most twice the reach's half-width times
    // the integrand's bound on the whole tau panel.
    let along_half = along.half.clone();
    let along_scale = half.mul_pow2(1);
    let along_settled = settle(
        program,
        &along_half,
        &along_scale,
        points,
        &allowed,
        true,
        work,
        |rho, part, parts, work| {
            let range = part_range(tau, part, parts);
            let range = work.interval(&range[0], &range[1])?;
            Ok(along.disk(rho, work)?.map(|(disk, models)| {
                let mut inputs = models.to_vec();
                inputs.push(disk.constant(range));
                (disk.clone(), inputs)
            }))
        },
    )?;
    // Across: at each point of the path the inner error, over twice the
    // path's half-width.
    let across_scale = along.half.mul_pow2(1);
    let across_settled = settle(
        program,
        &half,
        &across_scale,
        points,
        &allowed,
        true,
        work,
        |rho, part, parts, work| {
            let ranges = along.ranges_part(part, parts, work)?;
            let disk = Disk::new(&ellipse_radius(&half, &Rational::from_i64(rho)), work)?;
            let one = work.rational(&Rational::one())?;
            let mut inputs: Vec<Model> = ranges
                .into_iter()
                .map(|range| disk.constant(range))
                .collect();
            inputs.push(disk.affine(centre.clone(), one));
            Ok(Some((disk, inputs)))
        },
    )?;
    let (along_errors, across_errors) = match (along_settled, across_settled) {
        (Settled::Within(along), Settled::Within(across)) => {
            let total: Vec<Rational> = along.iter().zip(&across).map(|(a, b)| a + b).collect();
            let doubled: Vec<Rational> = allowed.iter().map(|a| a.mul_pow2(1)).collect();
            if !fits(&total, &quadratures, &doubled) {
                return Ok(Err(Halve::Along));
            }
            (along, across)
        }
        (Settled::Open, _) | (_, Settled::Open) => return Ok(Err(Halve::Wider)),
        (Settled::Over(_), Settled::Within(_)) => return Ok(Err(Halve::Along)),
        (Settled::Within(_), Settled::Over(_)) => return Ok(Err(Halve::Across)),
        (Settled::Over(along), Settled::Over(across)) => {
            let worse = along.iter().zip(&across).any(|(a, b)| a > b);
            return Ok(Err(if worse { Halve::Along } else { Halve::Across }));
        }
    };
    let mut values = Vec::with_capacity(sums.len());
    for ((quadrature, along_error), across_error) in
        quadratures.iter().zip(&along_errors).zip(&across_errors)
    {
        values.push(with_error(quadrature, &(along_error + across_error), work)?);
    }
    Ok(Ok(values))
}

/// The integral of a section-piece program over the whole piece at a
/// level of [`tolerance`], or for `None` of a program over its own parameter
/// in `[0, 1]`. Panels halve wherever the model or the disk bound does not
/// settle the panel.
pub(crate) fn arc(
    program: &Program,
    piece: Option<&SectionTracePiece>,
    level: u32,
    work: &mut Work,
) -> Checked<Vec<Ball>> {
    precise(work, |work| arc_at(program, piece, level, work))
}

fn arc_at(
    program: &Program,
    piece: Option<&SectionTracePiece>,
    level: u32,
    work: &mut Work,
) -> Checked<Vec<Ball>> {
    let rule = work.wide_gauss_rule()?;
    let zero = work.rational(&Rational::zero())?;
    let mut sums = vec![zero; program.outputs.len()];
    let mut pending = vec![([Rational::zero(), Rational::one()], 0u32)];
    while let Some((t, split)) = pending.pop() {
        work.dec.check_deadline()?;
        let found = match Along::new(piece, &t, &rule, work)? {
            Some(mut along) => panel(program, &mut along, level, &rule, work)?,
            None => None,
        };
        match found {
            Some(values) => {
                for (sum, value) in sums.iter_mut().zip(values) {
                    *sum = work.add(sum, &value)?;
                }
            }
            None if split < SPLITS => {
                let middle = (&t[0] + &t[1]).mul_pow2(-1);
                pending.push(([middle.clone(), t[1].clone()], split + 1));
                pending.push(([t[0].clone(), middle], split + 1));
            }
            None => return Err(Stop::Split),
        }
    }
    Ok(sums)
}

/// The inputs `(free, solved, rate)` at offset `s` from the model's centre.
pub(crate) fn node_input(
    model: &SectionModel,
    offset: &Ball,
    rest: &Ball,
    work: &mut Work,
) -> Checked<[Ball; 3]> {
    let [value, rate] = model.free();
    let along = work.mul(rate, offset)?;
    let free = work.add(value, &along)?;
    let coefficients = model.coefficients();
    let mut solved = coefficients
        .last()
        .expect("a model has coefficients")
        .clone();
    for coefficient in coefficients.iter().rev().skip(1) {
        let product = work.mul(&solved, offset)?;
        solved = work.add(&product, coefficient)?;
    }
    let solved = work.add(&solved, rest)?;
    Ok([free, solved, rate.clone()])
}

#[cfg(test)]
mod tests;
