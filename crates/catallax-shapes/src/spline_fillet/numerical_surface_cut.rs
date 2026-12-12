//! Selected transverse neighbour cuts using the existing surface marcher.
//! As in OCCT IntWalk and SMLib's Hermite 3D/UV checks, retain both native
//! curves and check their compositions. This is not a complete branch census.

use super::*;
use crate::{SplineSupport, Surface};
use catallax_numbers::{NumericalCheck, NumericalSample};

/// One numerical graph across a fillet, with a native curve on both surfaces.
/// Face-domain clipping is separate from these untrimmed carrier equations.
#[derive(Clone, Debug)]
pub struct NumericalSurfaceCut {
    curve: BSplineCurve,
    parameters: [BSplineCurve; 2],
    tau_ends: [Rational; 2],
    sampled_error_mm: Rational,
    check: NumericalCheck,
}

impl NumericalSurfaceCut {
    /// World curve from the first fillet contact rail to the second.
    pub fn curve(&self) -> &BSplineCurve {
        &self.curve
    }
    /// Native curves at the world curve's parameter: `[fillet, neighbour]`.
    pub fn parameters(&self) -> &[BSplineCurve; 2] {
        &self.parameters
    }
    /// Longitudinal fillet parameters at the first and second contact rails.
    pub fn tau_ends(&self) -> &[Rational; 2] {
        &self.tau_ends
    }
    /// Largest checked 3D/native composition residual, not a Hausdorff bound.
    pub fn sampled_error_mm(&self) -> &Rational {
        &self.sampled_error_mm
    }
    /// The finite sample locations and their enclosed composition residuals.
    pub fn check(&self) -> &NumericalCheck {
        &self.check
    }
}

fn native_curve(
    nodes: &[NumericalSpineNode],
    side: usize,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let (knots, controls) = carrier::hermite(nodes, |i| &nodes[i].parameters[side], &[]);
    let weights = vec![Real::one(); controls.len()];
    let points = controls
        .into_iter()
        .map(|[u, v]| Point3::new(u.into(), v.into(), Real::zero()))
        .collect();
    BSplineCurve::new(3, knots, points, weights, dec)
}

fn composition_error(a: &[Ball; 3], b: &[Ball; 3]) -> Rational {
    (0..3).fold(Rational::zero(), |sum, i| {
        sum + (&a[i].lo() - &b[i].hi())
            .abs()
            .max((&a[i].hi() - &b[i].lo()).abs())
    })
}

/// The stations in the other order, for a spine marched from the range's
/// end: station `tau` of the march is at `1 - tau` across the strip.
fn turned(nodes: &[NumericalSpineNode]) -> Vec<NumericalSpineNode> {
    nodes
        .iter()
        .rev()
        .map(|node| NumericalSpineNode {
            tau: &Rational::one() - &node.tau,
            ..node.clone()
        })
        .collect()
}

impl NumericalSplineFillet {
    /// Intersects a neighbour as one selected graph `tau(s)` across the strip.
    /// `seed` gives longitudinal fillet tau and both neighbour parameters at
    /// the first rail. All regular support adapters use the same zero-offset
    /// intersection equations. Tangencies, missing charts and failed solves
    /// retain their typed causes; no exact intersection certificate is required.
    pub fn surface_cut(
        &self,
        neighbour: Surface,
        seed: [Rational; 3],
        dec: &mut Decider,
    ) -> Result<NumericalSurfaceCut, Refusal> {
        self.cut_from(neighbour, seed, None, dec)
    }

    /// Cuts a cylinder already identified as tangent to a strip support at
    /// this end. Beyond a corner run, a planar strip on an affine guide can
    /// use a translated section when the end seed identifies a crossing in
    /// the fitted domain. If the regular march fails, retry from a touching rail.
    pub fn tangent_cylinder_cut(
        &self,
        cylinder: crate::Cylinder,
        mut seed: [Rational; 3],
        dec: &mut Decider,
    ) -> Result<NumericalSurfaceCut, Refusal> {
        let problem = &self.spine().problem;
        if (seed[0].is_zero() || seed[0] == Rational::one())
            && problem
                .law
                .as_ref()
                .is_some_and(NumericalRadiusLaw::has_corner)
            && problem
                .supports
                .iter()
                .all(NumericalFilletSupport::is_plane)
            && problem.morph(&seed[0]) == 0.0
            && matches!(&problem.guide, SpineGuide::Curve(guide) if affine_guide(guide))
        {
            match self.translated_cut(cylinder.clone(), &mut seed, dec) {
                Err(refusal) if refusal.code == "fillet.numerical-spine" => {}
                other => return other,
            }
        }
        let neighbour = Surface::Cylinder(cylinder);
        let refused = match self.surface_cut(neighbour.clone(), seed.clone(), dec) {
            Err(refusal) if refusal.code == "fillet.numerical-spine" => refusal,
            other => return other,
        };
        for from_end in [false, true] {
            match self.cut_from(neighbour.clone(), seed.clone(), Some(from_end), dec) {
                Err(refusal) if refusal.code == "fillet.numerical-spine" => {}
                other => return other,
            }
        }
        Err(refused)
    }

    /// Outside the setback a straight round translates its circular
    /// section. Intersect those lines with the wall directly: at tangency
    /// the two roots coincide and the offset Newton equations lose rank.
    /// Check every proposal against the actual strip and cylinder below.
    fn translated_cut(
        &self,
        wall: crate::Cylinder,
        seed: &mut [Rational; 3],
        dec: &mut Decider,
    ) -> Result<NumericalSurfaceCut, Refusal> {
        let strip = self.surface().source();
        let scalar = |x: &Real, dec: &mut Decider| -> Result<f64, Refusal> {
            Ok(dec.enclose_budgeted_at(x, 128)?.mid().to_f64_nearest())
        };
        let origin = [
            scalar(&wall.origin.x, dec)?,
            scalar(&wall.origin.y, dec)?,
            scalar(&wall.origin.z, dec)?,
        ];
        let axis = [
            scalar(&wall.axis.x, dec)?,
            scalar(&wall.axis.y, dec)?,
            scalar(&wall.axis.z, dec)?,
        ];
        let radius_sq = scalar(&wall.radius_sq, dec)?;
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let radial = |v: [f64; 3]| -> [f64; 3] {
            let along = dot(v, axis) / dot(axis, axis);
            std::array::from_fn(|i| v[i] - axis[i] * along)
        };
        let neighbour = Surface::Cylinder(wall);
        let period = Ball::pi(128).mid().mul_pow2(1);
        let to_world = |xyz: &[Ball; 3]| xyz.each_ref().map(|x| x.mid().to_f64_nearest());
        let seed_xyz = to_world(&neighbour.evaluate(
            &Ball::from_rational(&seed[1], 128),
            &Ball::from_rational(&seed[2], 128),
            dec,
        )?);
        let roots = |v: &Rational, dec: &mut Decider| {
            let jet = strip.jet_box([&seed[0], &seed[0]], [v, v], 128, dec)?;
            let base = to_world(&jet.value);
            let direction = to_world(&jet.first[0]);
            let p = radial(std::array::from_fn(|i| base[i] - origin[i]));
            let d = radial(direction);
            let (a, b, c) = (dot(d, d), dot(p, d), dot(p, p) - radius_sq);
            let roundoff = 64.0 * f64::EPSILON * radius_sq;
            let at_seed = (v.is_zero() || v == &Rational::one())
                && c.abs() <= roundoff
                && b * b <= a * roundoff;
            let (middle, half) = if at_seed {
                (0.0, 0.0)
            } else {
                (-b / a, (b * b - a * c).sqrt() / a)
            };
            if !middle.is_finite() || !half.is_finite() || a <= 0.0 {
                return Err(bad("the translated section has no real cylinder crossing"));
            }
            Ok((base, direction, middle, half, at_seed))
        };
        let one = Rational::one();
        let zero = Rational::zero();
        let rails = [roots(&zero, dec)?, roots(&one, dec)?];
        let limit = self.spine().tolerance_mm().to_f64_nearest();
        let rail = usize::from(rails[0].3 * norm(rails[0].1) <= limit);
        let (base, direction, middle, half, _) = rails[rail];
        let speed = norm(direction);
        let [lo, hi] = strip.domain()[0];
        let in_domain = |u: &Rational| lo <= u && u <= hi;
        let offset = dot(
            std::array::from_fn(|i| seed_xyz[i] - (base[i] + middle * direction[i])),
            direction,
        ) / speed;
        let toward = if half * speed > limit && offset.abs() > limit {
            offset.signum()
        } else {
            let touches = rails.iter().any(|(base, _, _, _, at_seed)| {
                *at_seed && norm(radial(std::array::from_fn(|i| seed_xyz[i] - base[i]))) <= limit
            });
            let below = &seed[0] + &rational(middle - half)?;
            let above = &seed[0] + &rational(middle + half)?;
            match (
                touches,
                half * speed > limit,
                [in_domain(&below), in_domain(&above)],
            ) {
                (true, true, [false, true]) => 1.0,
                (true, true, [true, false]) => -1.0,
                _ => {
                    return Err(bad(
                        "the seed does not select a translated cylinder crossing",
                    ));
                }
            }
        };
        let on_wall = |u: &Rational, v: &Rational, dec: &mut Decider| {
            let xyz = strip.evaluate_box([u, u], [v, v], 128, dec)?;
            let mut uv = neighbour
                .parameters_of(&xyz, dec)?
                .ok_or_else(|| bad("no parameters on the tangent wall"))?
                .map(|x| x.mid());
            let turns = ((&seed[1] - &uv[0]).to_f64_nearest() / std::f64::consts::TAU).round();
            uv[0] = &uv[0] + &(&period * &rational(turns)?);
            Ok::<_, Refusal>((xyz.map(|c| c.mid()), uv))
        };
        // The angle can point to a root outside the finite strip. In that
        // case seed the ordinary march at the only remaining rail crossing;
        // Newton cannot reach it by stepping through the end of the chart.
        let (_, _, centre, span, _) = rails[0];
        let first = &seed[0] + &rational(centre + toward * span)?;
        if !in_domain(&first) {
            let other = &seed[0] + &rational(centre - toward * span)?;
            if in_domain(&other) {
                let (_, [angle, height]) = on_wall(&other, &zero, dec)?;
                *seed = [other, angle, height];
            }
            return Err(bad("the seeded rail crossing is outside the strip"));
        }
        let node = |v: &Rational, dec: &mut Decider| -> Result<NumericalSpineNode, Refusal> {
            let (_, _, middle, half, _) = if v.is_zero() {
                rails[0]
            } else if v == &one {
                rails[1]
            } else {
                roots(v, dec)?
            };
            let root = middle + toward * half;
            let u = &seed[0] + &rational(root)?;
            if !in_domain(&u) {
                return Err(bad("the seeded crossing is outside the translated strip"));
            }
            if self.spine().problem.morph(&u) != 0.0 {
                return Err(bad("the tangent cut reaches the corner transition"));
            }
            let (centre, uv) = on_wall(&u, v, dec)?;
            Ok(NumericalSpineNode {
                tau: v.clone(),
                centre,
                parameters: [[u, v.clone()], uv],
                charts: [0, 0],
            })
        };
        let nodes = (0..=16)
            .map(|i| node(&Rational::from_ratio(i, 16).unwrap(), dec))
            .collect::<Result<Vec<_>, _>>()?;
        let curve = centre_fit(&nodes, dec)?;
        let surfaces = [
            Surface::BSpline(SplineSupport::RationalAtlas(self.surface().clone())),
            neighbour.clone(),
        ];
        self.checked_cut(
            &surfaces,
            nodes,
            curve,
            false,
            |_, _, v, _, dec| node(v, dec),
            dec,
        )
    }

    /// [`Self::surface_cut`] by the ordinary march, or with `touching` from
    /// the rail that touches the neighbour: the first, or with `true` the
    /// second.
    fn cut_from(
        &self,
        neighbour: Surface,
        seed: [Rational; 3],
        touching: Option<bool>,
        dec: &mut Decider,
    ) -> Result<NumericalSurfaceCut, Refusal> {
        let fillet = Surface::BSpline(SplineSupport::RationalAtlas(self.surface().clone()));
        let surfaces = [fillet, neighbour];
        let supports = [
            NumericalFilletSupport::new(surfaces[0].clone(), Rational::zero(), dec)?,
            NumericalFilletSupport::new(surfaces[1].clone(), Rational::zero(), dec)?,
        ];
        let range = [Rational::zero(), Rational::one()];
        let tolerance = self.spine().tolerance_mm().mul_pow2(-1);
        let spine = match touching {
            None => NumericalFilletSpine::trace(supports, 1, range, seed, tolerance, dec)?,
            Some(from_end) => {
                // The cut runs from the touching rail into the strip.
                let [low, high] = self.surface().source().domain()[0];
                let middle = (low + high).mul_pow2(-1);
                NumericalFilletSpine::trace_touching(
                    supports, 1, range, seed, tolerance, from_end, middle, dec,
                )?
            }
        };
        // The curves run from the first rail to the second, whichever way
        // the spine was marched.
        self.checked_cut(
            &surfaces,
            spine.nodes,
            spine.centre_curve,
            touching == Some(true),
            |index, first, t, guess, dec| spine.problem.solve_in_span(index, first, t, guess, dec),
            dec,
        )
    }

    fn checked_cut(
        &self,
        surfaces: &[Surface; 2],
        mut march: Vec<NumericalSpineNode>,
        mut fitted: BSplineCurve,
        turn: bool,
        insert: impl Fn(
            usize,
            &NumericalSpineNode,
            &Rational,
            [f64; 4],
            &mut Decider,
        ) -> Result<NumericalSpineNode, Refusal>,
        dec: &mut Decider,
    ) -> Result<NumericalSurfaceCut, Refusal> {
        let limit = self.spine().tolerance_mm().mul_pow2(-2);
        for depth in 0..=MAX_DEPTH {
            let across_strip = if turn {
                let nodes = turned(&march);
                let centre = centre_fit(&nodes, dec)?;
                Some((nodes, centre))
            } else {
                None
            };
            let (nodes, centre) = match &across_strip {
                Some((nodes, centre)) => (nodes.as_slice(), centre),
                None => (march.as_slice(), &fitted),
            };
            let parameters = [native_curve(nodes, 0, dec)?, native_curve(nodes, 1, dec)?];
            let mut upper = Rational::zero();
            let mut samples = Vec::with_capacity((nodes.len() - 1) * 8 + 1);
            let mut refine = Vec::new();
            for (index, pair) in nodes.windows(2).enumerate() {
                let mut misses = false;
                for j in 0..=8 {
                    if index != 0 && j == 0 {
                        continue;
                    }
                    dec.charge_work(1)?;
                    let share = Rational::from_ratio(j, 8).expect("nonzero denominator");
                    let across = &pair[0].tau + &((&pair[1].tau - &pair[0].tau) * share);
                    let point = centre.evaluate_box([&across, &across], 128, dec)?;
                    let mut error = Rational::zero();
                    for side in 0..2 {
                        let uv = parameters[side].evaluate_box([&across, &across], 128, dec)?;
                        let composed = surfaces[side].evaluate(&uv[0], &uv[1], dec)?;
                        error = error.max(composition_error(&point, &composed));
                    }
                    misses |= error > limit;
                    upper = upper.max(error.clone());
                    samples.push(NumericalSample {
                        parameters: vec![across],
                        distance_upper_mm: error,
                    });
                }
                if misses {
                    refine.push(index);
                }
            }
            if upper <= limit {
                let tau_ends = [
                    nodes[0].parameters[0][0].clone(),
                    nodes.last().expect("marched nodes").parameters[0][0].clone(),
                ];
                return Ok(NumericalSurfaceCut {
                    tau_ends,
                    curve: match across_strip {
                        Some((_, centre)) => centre,
                        None => fitted,
                    },
                    parameters,
                    sampled_error_mm: upper,
                    check: NumericalCheck::Samples {
                        name: "fillet.neighbour.world-and-both-native-curves".into(),
                        scope: "selected transverse neighbour cut".into(),
                        samples,
                    },
                });
            }
            if depth == MAX_DEPTH || march.len() + refine.len() > MAX_NODES || refine.is_empty() {
                return Err(bad(format!(
                    "neighbour cut reaches sampled world/native residual {upper} mm against {limit} mm"
                )));
            }
            // Spans of the march, last first, so that each insertion leaves
            // the earlier indices as they are.
            let spans = march.len() - 1;
            if turn {
                refine = refine
                    .into_iter()
                    .rev()
                    .map(|index| spans - 1 - index)
                    .collect();
            }
            for index in refine.into_iter().rev() {
                let a = &march[index];
                let b = &march[index + 1];
                let across = (&a.tau + &b.tau).mul_pow2(-1);
                let seed = std::array::from_fn(|i| {
                    (&a.parameters[i / 2][i % 2] + &b.parameters[i / 2][i % 2])
                        .mul_pow2(-1)
                        .to_f64_nearest()
                });
                let node = insert(index, &march[0], &across, seed, dec)?;
                march.insert(index + 1, node);
            }
            fitted = centre_fit(&march, dec)?;
        }
        unreachable!("last refinement level returns its measured refusal")
    }
}

fn affine_guide(guide: &BSplineCurve) -> bool {
    let degree = guide.degree();
    let weight = guide.weights().next().expect("curve weights");
    let Some(start) = guide.control(0).rational_components() else {
        return false;
    };
    let Some(end) = guide
        .control(guide.control_count() - 1)
        .rational_components()
    else {
        return false;
    };
    let [lo, hi] = guide.domain().map(Rational::to_f64_nearest);
    let displacement: [f64; 3] = std::array::from_fn(|i| (end[i] - start[i]).to_f64_nearest());
    let length = norm(displacement);
    if !(lo < hi && length.is_finite() && length > 0.0) {
        return false;
    }
    let roundoff = 64.0 * f64::EPSILON * length;
    guide
        .controls()
        .zip(guide.weights())
        .enumerate()
        .all(|(i, (point, w))| {
            w.same_definition(weight)
                && point.rational_components().is_some_and(|xyz| {
                    let share = guide.knots()[i + 1..=i + degree]
                        .iter()
                        .map(|u| (u.to_f64_nearest() - lo) / (hi - lo))
                        .sum::<f64>()
                        / degree as f64;
                    (0..3).all(|axis| {
                        let actual = (xyz[axis] - start[axis]).to_f64_nearest();
                        (actual - displacement[axis] * share).abs() <= roundoff
                    })
                })
        })
}
