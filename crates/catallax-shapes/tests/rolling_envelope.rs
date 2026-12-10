//! P5 housing junction: between its plane-to-edge transitions the junction
//! ball rests on a countersink mouth edge. Both the authored radius 2 and the
//! edited radius 2.5 are covered.

use catallax_numbers::{Ball, Decider, Outcome, Rational, Real, Sign};
use catallax_shapes::{
    GeomStore, Point3, Pose, ROLLING_ENVELOPE_TARGET_NM, RollingEnvelope,
    RollingEnvelopeDefinition, Rotation, Side, Surface, Vector3,
};

fn q(text: &str) -> Real {
    Rational::parse(text).unwrap().into()
}
fn v(x: i64, y: i64, z: i64) -> Vector3 {
    Vector3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z))
}
fn p(x: Real, y: Real, z: Real) -> Point3 {
    Point3::new(x, y, z)
}
fn definition(
    radius: &str,
    body: &str,
    dec: &mut Decider,
) -> Result<RollingEnvelopeDefinition, catallax_numbers::Refusal> {
    RollingEnvelopeDefinition::new(
        p(q("0"), q("5"), q("0")),
        v(0, 1, 0),
        v(1, 0, 0),
        q(body),
        q("4"),
        q("17"),
        q(radius),
        [q("1"), q("1")],
        dec,
    )
}
fn fit(radius: &str, dec: &mut Decider) -> RollingEnvelope {
    RollingEnvelope::fit(definition(radius, "12", dec).unwrap(), dec).unwrap()
}

#[test]
fn p5_envelopes_meet_the_kernel_target() {
    let target = Rational::from_ratio(ROLLING_ENVELOPE_TARGET_NM, 1_000_000).unwrap();
    for radius in ["2", "2.5"] {
        let mut dec = Decider::default();
        let envelope = fit(radius, &mut dec);
        assert!(envelope.bound().upper <= target);
        assert_eq!(envelope.carrier().degrees(), [8, 2]);
        assert_eq!(
            envelope.carrier().control_count(),
            [8 * envelope.span_count() + 1, 3]
        );
        println!(
            "radius {radius}: {} spans, bound {} nm",
            envelope.span_count(),
            (envelope.bound().upper.clone() * Rational::from_i64(1_000_000)).to_f64_nearest()
        );
    }
}

#[test]
fn boundaries_are_exact_on_their_supports() {
    let mut dec = Decider::default();
    let envelope = fit("2", &mut dec);
    let def = envelope.definition().clone();
    for sign in [Sign::Negative, Sign::Positive] {
        for corner in def.corners(sign) {
            assert!(envelope.on_boundary(&corner, &mut dec).unwrap());
            assert_eq!(envelope.side_at(&corner, &mut dec).unwrap(), Sign::Zero);
        }
    }
    // The mouth foot of the middle station and the rail point represented there.
    let mouth_foot = p(q("13"), q("5"), q("0"));
    assert!(envelope.on_boundary(&mouth_foot, &mut dec).unwrap());
    let middle = envelope.span_count() / 2 * 6;
    let rail = envelope.carrier().controls()[middle * 3].clone();
    assert!(envelope.on_boundary(&rail, &mut dec).unwrap());
    // Off the represented rail height, still on the cylinder: not a boundary.
    let above = p(rail.x.clone(), &rail.y + &q("0.001"), rail.z.clone());
    assert!(!envelope.on_boundary(&above, &mut dec).unwrap());
    // A meridian point halfway round its quarter arc, with its exact normal.
    let [foot, _] = def.corners(Sign::Positive);
    let scale = &q("14") / &q("12");
    let centre = p(&foot.x * &scale, q("7"), &foot.z * &scale);
    let half = &q("2") / &Real::from_i64(2).sqrt();
    let radial = centre.minus(&foot).scaled(&(&Real::one() / &q("2")));
    let point = centre
        .plus(&radial.scaled(&(-&half)))
        .plus(&v(0, -1, 0).scaled(&half));
    assert!(envelope.on_boundary(&point, &mut dec).unwrap());
    let normal = envelope.normal_at(&point, &mut dec).unwrap();
    let residual = normal.cross(&centre.minus(&point)).norm_squared();
    assert!(matches!(dec.sign(&residual), Outcome::ProvenCoincident(_)));
    assert!(envelope.normal_at(&mouth_foot, &mut dec).is_err());
}

#[test]
fn sector_moments_enclose_the_independent_quadrature() {
    // Independent double-precision quadrature of the sphere contacts, orders
    // 24 to 192; per-mouth added volume, and envelope area, in the design report.
    let width = Rational::from_ratio(1, 10_000_000).unwrap();
    for (radius, volume, area) in [
        ("2", 2.7663756712568, 10.4708859085411),
        ("2.5", 4.4384692937995, 14.3088003990685),
    ] {
        let dec = Decider::default();
        let moments = definition(radius, "12", &mut Decider::default())
            .unwrap()
            .contact_moments(&width, &dec)
            .unwrap();
        for (ball, expected) in [(&moments.volume, volume), (&moments.envelope_area, area)] {
            assert!(
                (ball.mid().to_f64_nearest() - expected).abs() < 1e-7,
                "{radius}: {} against {expected}",
                ball.mid().to_f64_nearest()
            );
            assert!(ball.rad() * Rational::from_i64(2) <= width);
        }
    }
}

#[test]
fn band_moments_use_the_requested_precision_across_rigid_copies() {
    let mut dec = Decider::default();
    let envelope = fit("2", &mut dec);
    let copy = envelope.transformed(&Pose::identity());
    let width = Rational::one();
    for (carrier, bits) in [(&envelope, 64), (&copy, 128), (&envelope, 64)] {
        let dec = Decider::new(catallax_numbers::BudgetPolicy {
            max_precision_bits: bits,
            ..*dec.policy()
        });
        let moments = carrier.contact_band_moments(&width, &dec).unwrap();
        assert_eq!(moments.volume.precision(), bits);
    }
}

#[test]
fn scaled_p5_sector_does_not_refine_band_area_for_inertia() {
    let mut dec = Decider::default();
    let scale = q("1/1024");
    let definition = RollingEnvelopeDefinition::new(
        Point3::origin(),
        v(0, 1, 0),
        v(1, 0, 0),
        &q("12") * &scale,
        &q("4") * &scale,
        &q("17") * &scale,
        &q("2") * &scale,
        [q("1"), q("1")],
        &mut dec,
    )
    .unwrap();
    let envelope = RollingEnvelope::fit(definition, &mut dec).unwrap();
    let tiny = Rational::one().mul_pow2(-1024);
    assert_eq!(
        envelope.contact_band_moments(&tiny, &dec).unwrap_err().code,
        "numbers.geometric-gap-unproven"
    );
    assert_eq!(
        envelope.contact_moments(&tiny, &dec).unwrap_err().code,
        "numbers.geometric-gap-unproven"
    );
    for invalid in [Rational::zero(), Rational::from_i64(-1)] {
        for code in [
            envelope
                .contact_band_moments(&invalid, &dec)
                .unwrap_err()
                .code,
            envelope.contact_moments(&invalid, &dec).unwrap_err().code,
            envelope
                .definition()
                .contact_moments(&invalid, &dec)
                .unwrap_err()
                .code,
        ] {
            assert_eq!(code, "shapes.rolling-envelope");
        }
    }

    let coarse = envelope.contact_moments(&Rational::one(), &dec).unwrap();
    let required = coarse
        .volume
        .rad()
        .mul_pow2(1)
        .max(coarse.axial_moment.rad().mul_pow2(-2))
        .max(coarse.radial_moment.rad().mul_pow2(-2));
    let area_width = coarse.envelope_area.rad().mul_pow2(1);
    assert!(required < area_width);
    let width = (&required + &area_width).mul_pow2(-1);

    let band = envelope.contact_band_moments(&width, &dec).unwrap();
    assert!(band.volume.rad().mul_pow2(1) <= width);
    assert!(band.axial_moment.rad().mul_pow2(-2) <= width);
    assert!(band.radial_moment.rad().mul_pow2(-2) <= width);
    assert!(band.envelope_area.rad().mul_pow2(1) > width);
}

// The sector's added material as columns over the mouth plane, in double
// precision. A ball of radius `ball` touching the cylinder of radius `body`
// sits on the plane, or on the mouth circle of radius `mouth` at `offset`
// along `toward` where its foot would fall into the mouth. Each column rises
// from the plane to the lowest ball above it, and stands only off the mouth.
struct Columns {
    body: f64,
    ball: f64,
    mouth: f64,
    offset: f64,
}

impl Columns {
    // A ball centre at angle `t` round the axis: along `toward`, along
    // `across`, and its height.
    fn centre(&self, t: f64) -> [f64; 3] {
        let big = self.body + self.ball;
        let (x, z) = (big * t.cos(), big * t.sin());
        let gap = self.mouth - (x - self.offset).hypot(z);
        let height = if gap > 0.0 {
            (self.ball * self.ball - gap * gap).sqrt()
        } else {
            self.ball
        };
        [x, z, height]
    }
    fn height(&self, x: f64, z: f64) -> f64 {
        if (x - self.offset).hypot(z) < self.mouth {
            return 0.0;
        }
        let below = |t: f64| {
            let [cx, cz, h] = self.centre(t);
            let left = self.ball * self.ball - (x - cx).powi(2) - (z - cz).powi(2);
            (left > 0.0).then(|| h - left.sqrt())
        };
        let angle = z.atan2(x);
        let reach = 1.5 * (self.ball / (self.body + self.ball)).asin();
        const SAMPLES: usize = 64;
        let mut best: Option<(f64, f64)> = None;
        for i in 0..=SAMPLES {
            let t = angle - reach + 2.0 * reach * i as f64 / SAMPLES as f64;
            if let Some(h) = below(t)
                && best.is_none_or(|(_, low)| h < low)
            {
                best = Some((t, h));
            }
        }
        let Some((mut t, mut low)) = best else {
            return 0.0;
        };
        let mut step = 2.0 * reach / SAMPLES as f64;
        for _ in 0..30 {
            step /= 2.0;
            for candidate in [t - step, t + step] {
                if let Some(h) = below(candidate)
                    && h < low
                {
                    (t, low) = (candidate, h);
                }
            }
        }
        low.max(0.0)
    }
    // Over the sector of half-angle `half`: the volume, then the integrals of
    // h^2, h x, x^2 and z^2, by midpoint columns doubled across `toward`.
    fn sector(&self, half: f64) -> [f64; 5] {
        const ANGLES: usize = 600;
        const RADII: usize = 600;
        let (turn, width) = (half / ANGLES as f64, self.ball / RADII as f64);
        let mut sums = [0.0; 5];
        for a in 0..ANGLES {
            let angle = (a as f64 + 0.5) * turn;
            for r in 0..RADII {
                let radial = self.body + (r as f64 + 0.5) * width;
                let (x, z) = (radial * angle.cos(), radial * angle.sin());
                let h = self.height(x, z);
                let size = 2.0 * radial * width * turn;
                for (sum, value) in
                    sums.iter_mut()
                        .zip([h, h * h * h / 3.0, h * h * x / 2.0, h * x * x, h * z * z])
                {
                    *sum += size * value;
                }
            }
        }
        sums
    }
}

#[test]
fn sector_second_moments_resolve_a_large_ball_centre_radius() {
    let mut dec = Decider::default();
    let centre = 1_i64 << 40;
    let definition = RollingEnvelopeDefinition::new(
        Point3::origin(),
        v(0, 1, 0),
        v(1, 0, 0),
        Real::from_i64(centre - 2),
        Real::from_i64(4),
        Real::from_i64(centre + 3),
        Real::from_i64(2),
        [Real::one(), Real::one()],
        &mut dec,
    )
    .unwrap();
    let moments = definition
        .contact_second_moments_with_work(&Rational::zero(), 18_500_000, &dec)
        .unwrap();
    for diagonal in [moments.axial, moments.toward, moments.across] {
        assert!(diagonal.lo() > Rational::zero(), "{diagonal:?}");
    }
}

#[test]
fn sector_second_moments_retry_an_inconclusive_startup_probe() {
    let d = Real::from(Rational::one().mul_pow2(-80));
    let root = (&q("2") + &d).sqrt();
    let offset = &q("17") + &(&d / &(&q("4") * &(&root - &q("2").sqrt())));
    let mut dec = Decider::default();
    let definition = RollingEnvelopeDefinition::new(
        Point3::origin(),
        v(0, 1, 0),
        v(1, 0, 0),
        q("12"),
        q("4"),
        offset,
        q("2"),
        [Real::one(), Real::one()],
        &mut dec,
    )
    .unwrap();
    let moments = definition
        .contact_second_moments_with_work(&Rational::zero(), 18_500_000, &dec)
        .unwrap();
    assert!(moments.axial.lo() > Rational::zero());
}

#[test]
fn sector_second_moments_match_columns_over_the_mouth_plane() {
    let columns = Columns {
        body: 12.0,
        ball: 2.0,
        mouth: 4.0,
        offset: 17.0,
    };
    let dec = Decider::default();
    let definition = definition("2", "12", &mut Decider::default()).unwrap();
    let width = Rational::from_ratio(1, 10_000_000).unwrap();
    let moments = definition.contact_moments(&width, &dec).unwrap();
    let width = Rational::from_ratio(1, 10_000).unwrap();
    let second = definition
        .contact_second_moments_with_work(&width, dec.policy().max_work, &dec)
        .unwrap();
    let zero = Rational::zero();
    assert_eq!(
        definition
            .contact_second_moments_with_work(&(-&width), dec.policy().max_work, &dec)
            .unwrap_err()
            .code,
        "shapes.rolling-envelope"
    );
    let coarse = definition
        .contact_second_moments_with_work(&zero, 10_000_000, &dec)
        .unwrap();
    assert_eq!(coarse.axial.precision(), 64);
    assert_eq!(
        definition
            .contact_second_moments_with_work(&zero, 4_194_304, &dec)
            .unwrap_err()
            .code,
        "measure.budget-exhausted"
    );
    for (coarse, refined) in [
        (&coarse.axial, &second.axial),
        (&coarse.mixed, &second.mixed),
        (&coarse.toward, &second.toward),
        (&coarse.across, &second.across),
    ] {
        assert!(coarse.lo() <= refined.hi() && refined.lo() <= coarse.hi());
    }

    let [below, above] = [18_400_000, 18_500_000].map(|work| {
        definition
            .contact_second_moments_with_work(&zero, work, &dec)
            .unwrap()
    });
    for (below, above) in [
        (&below.axial, &above.axial),
        (&below.mixed, &above.mixed),
        (&below.toward, &above.toward),
        (&below.across, &above.across),
    ] {
        assert!(above.rad() <= below.rad(), "{below:?}, {above:?}");
    }

    let half = moments.half_angle.mid().to_f64_nearest();
    let [volume, found @ ..] = columns.sector(half);
    // The columns first reproduce the independent quadrature's volume.
    assert!((volume - 2.7663756712568).abs() < 2e-3, "{volume}");
    for (ball, expected) in [&second.axial, &second.mixed, &second.toward, &second.across]
        .into_iter()
        .zip(found)
    {
        assert!(ball.rad() * Rational::from_i64(2) <= width);
        let value = ball.mid().to_f64_nearest();
        assert!(
            (value - expected).abs() < 1e-3 * expected.abs().max(1.0),
            "{value} against {expected}"
        );
    }
    // The untouched section's closed forms against the same columns, which
    // there stand under the torus: per radian, the integrals of rho^3, h rho^2
    // and h^2 rho.
    let section = definition.section_second(&dec).unwrap();
    const STEPS: usize = 200_000;
    let step = columns.ball / STEPS as f64;
    let mut sums = [0.0; 3];
    for i in 0..STEPS {
        let u = (i as f64 + 0.5) * step;
        let rho = columns.body + columns.ball - u;
        let h = columns.ball - (columns.ball * columns.ball - u * u).sqrt();
        sums[0] += rho.powi(3) * h * step;
        sums[1] += rho * rho * h * h / 2.0 * step;
        sums[2] += rho * h.powi(3) / 3.0 * step;
    }
    for (ball, expected) in [&section.radial, &section.mixed, &section.axial]
        .into_iter()
        .zip(sums)
    {
        let value = ball.mid().to_f64_nearest();
        assert!(
            (value - expected).abs() < 1e-6 * expected,
            "{value} against {expected}"
        );
        assert!(ball.rad() < Rational::from_ratio(1, 1_000_000_000_000).unwrap());
    }
}

#[test]
fn an_irrational_contact_law_keeps_exact_boundaries() {
    // t^2 is irrational here, so no row collapses to a rational leaf; the same
    // rows and proofs still have to hold.
    let mut dec = Decider::default();
    let offset = q("288").sqrt();
    let definition = RollingEnvelopeDefinition::new(
        p(q("0"), q("5"), q("0")),
        v(0, 1, 0),
        v(1, 0, 0),
        q("12"),
        q("4"),
        offset,
        q("2"),
        [q("1"), q("1")],
        &mut dec,
    )
    .unwrap();
    let envelope = RollingEnvelope::fit(definition.clone(), &mut dec).unwrap();
    let target = Rational::from_ratio(ROLLING_ENVELOPE_TARGET_NM, 1_000_000).unwrap();
    assert!(envelope.bound().upper <= target);
    for sign in [Sign::Negative, Sign::Positive] {
        for corner in definition.corners(sign) {
            assert!(envelope.on_boundary(&corner, &mut dec).unwrap());
        }
    }
}

#[test]
fn side_follows_the_ball_and_refuses_off_the_chart() {
    for radius in ["2", "2.5"] {
        let mut dec = Decider::default();
        let envelope = fit(radius, &mut dec);
        let r = q(radius);
        let height = (&(&q("2") * &r) - &q("1")).sqrt();
        let centre = p(&q("12") + &r, &q("5") + &height, q("0"));
        assert_eq!(envelope.side_at(&centre, &mut dec).unwrap(), Sign::Positive);
        // Added material near the corner, under the face.
        let corner = p(q("12.2"), q("5.2"), q("0"));
        assert_eq!(envelope.side_at(&corner, &mut dec).unwrap(), Sign::Negative);
        let refusal = envelope
            .side_at(&p(q("0"), q("50"), q("0")), &mut dec)
            .unwrap_err();
        assert_eq!(refusal.code, "shapes.bspline-domain");

        let mut geom = GeomStore::new();
        let id = geom.add_surface(Surface::BSpline(envelope.clone().into()));
        assert!(matches!(
            geom.side_of(id, &centre, &mut dec),
            Outcome::Proven(Side::Front)
        ));
        let cover = envelope
            .parameters_of_box(
                &[0, 1, 2].map(|_| Ball::from_rational(&Rational::zero(), 64)),
                &dec,
            )
            .unwrap();
        assert!(cover.is_none());
    }
}

#[test]
fn patterned_copy_keeps_its_certificate() {
    let mut dec = Decider::default();
    let envelope = fit("2", &mut dec);
    // A quarter turn about the housing axis, as the circular hole pattern applies.
    let rotation = Rotation::from_quaternion(
        Rational::one(),
        Rational::zero(),
        Rational::one(),
        Rational::zero(),
    )
    .unwrap();
    let pose = Pose::new(rotation, Vector3::zero(), &mut dec).unwrap();
    let copy = envelope.transformed(&pose);
    assert_eq!(copy.bound().upper, envelope.bound().upper);
    for sign in [Sign::Negative, Sign::Positive] {
        for corner in copy.definition().corners(sign) {
            assert!(copy.on_boundary(&corner, &mut dec).unwrap());
        }
    }
    let r = q("2");
    let height = (&(&q("2") * &r) - &q("1")).sqrt();
    let centre = pose.apply_point(&p(q("14"), &q("5") + &height, q("0")));
    assert_eq!(copy.side_at(&centre, &mut dec).unwrap(), Sign::Positive);
    let mut geom = GeomStore::new();
    let a = geom.add_surface(Surface::BSpline(envelope.into()));
    let b = geom.add_surface(Surface::BSpline(copy.into()));
    assert!(!geom.surface(a).shares_definition_nodes(geom.surface(b)));
}

#[test]
fn other_contact_regimes_refuse() {
    let mut dec = Decider::default();
    for (radius, body, detail) in [
        // Beyond 2 + sqrt(2) the ball would roll onto the countersink cone.
        ("3.5", "12", "second face"),
        // The ball centre path no longer reaches the mouth's near side.
        ("5", "12", "near side"),
        // A mouth that crosses the cylinder is a different junction.
        ("2", "14", "outside the cylinder"),
    ] {
        let refusal = definition(radius, body, &mut dec).unwrap_err();
        assert_eq!(refusal.code, "shapes.rolling-envelope");
        assert!(refusal.detail.contains(detail), "{}", refusal.detail);
    }
}

// Independent float check, not a certificate: every sampled carrier point is
// within the proved bound of the exact envelope, with rows on their supports.
#[test]
fn sampled_carrier_points_lie_on_the_exact_envelope() {
    for (radius, r) in [("2", 2.0f64), ("2.5", 2.5)] {
        let mut dec = Decider::default();
        let envelope = fit(radius, &mut dec);
        let bound = envelope.bound().upper.to_f64_nearest();
        let b = 12.0 + r;
        let spine = |theta: f64| {
            let rho = (b * b - 34.0 * b * theta.cos() + 289.0).sqrt();
            let h = (r * r - (4.0 - rho).powi(2)).max(0.0).sqrt();
            [b * theta.cos(), 5.0 + h, b * theta.sin()]
        };
        let c0 = (b * b + 273.0) / (34.0 * b);
        let limit = c0.acos();
        let distance = |x: [f64; 3]| {
            let g = |t: f64| {
                let c = spine(t);
                let e = 1e-7;
                let (lo, hi) = (spine(t - e), spine(t + e));
                (0..3).map(|i| (x[i] - c[i]) * (hi[i] - lo[i])).sum::<f64>()
            };
            let (mut lo, mut hi) = (-limit, limit);
            assert!(g(lo) * g(hi) <= 0.0, "no foot station");
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if g(lo) * g(mid) <= 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            let c = spine(0.5 * (lo + hi));
            ((0..3).map(|i| (x[i] - c[i]).powi(2)).sum::<f64>().sqrt() - r).abs()
        };
        let mut worst = 0.0f64;
        for i in 1..40 {
            for j in 0..=10 {
                let u = Rational::from_ratio(i - 20, 20).unwrap();
                let w = Rational::from_ratio(j, 10).unwrap();
                let value = envelope
                    .carrier()
                    .evaluate(
                        &Ball::from_rational(&u, 128),
                        &Ball::from_rational(&w, 128),
                        &dec,
                    )
                    .unwrap()
                    .map(|c| c.mid().to_f64_nearest());
                worst = worst.max(distance(value));
                if j == 0 {
                    let radial = (value[0].powi(2) + value[2].powi(2)).sqrt();
                    assert!((radial - 12.0).abs() < 1e-12);
                }
                if j == 10 {
                    let radial = ((value[0] - 17.0).powi(2) + value[2].powi(2)).sqrt();
                    assert!((radial - 4.0).abs() < 1e-12 && (value[1] - 5.0).abs() < 1e-12);
                }
            }
        }
        assert!(
            worst <= bound + 1e-12,
            "sampled {worst} exceeds bound {bound}"
        );
    }
}

#[test]
fn the_display_grid_bound_follows_the_carrier() {
    let tolerance = Rational::from_ratio(1, 200).unwrap();
    for (radius, cells) in [("2", 1024), ("2.5", 2048)] {
        let mut dec = Decider::default();
        let envelope = fit(radius, &mut dec);
        let grid = envelope.display_grid(&tolerance, 1 << 20, &dec).unwrap();
        assert!(grid.chord <= tolerance);
        assert!((grid.columns - 1) * (grid.rows - 1) <= cells, "{radius}");

        let carrier = envelope.carrier();
        let mut knots = carrier.knots()[0].to_vec();
        knots.dedup();
        let per_span = (grid.columns - 1) / (knots.len() - 1);
        // Halved knot intervals in u, with a half step for a cell's centre.
        let u = |half_column: usize| {
            let (span, step) = (half_column / (2 * per_span), half_column % (2 * per_span));
            let width = &knots[(span + 1).min(knots.len() - 1)] - &knots[span];
            &knots[span]
                + &(&width * &Rational::from_ratio(step as i64, 2 * per_span as i64).unwrap())
        };
        let v = |half_row: usize| {
            Rational::from_ratio(half_row as i64, 2 * (grid.rows as i64 - 1)).unwrap()
        };
        let at = |column: usize, row: usize| -> [f64; 3] {
            grid.points[column * grid.rows + row]
                .each_ref()
                .map(|x| x.mid().to_f64_nearest())
        };
        let carrier_at = |half_column: usize, half_row: usize| -> [f64; 3] {
            carrier
                .evaluate(
                    &Ball::from_rational(&u(half_column), 128),
                    &Ball::from_rational(&v(half_row), 128),
                    &dec,
                )
                .unwrap()
                .map(|x| x.mid().to_f64_nearest())
        };
        let l1 = |a: [f64; 3], c: [f64; 3]| (0..3).map(|i| (a[i] - c[i]).abs()).sum::<f64>();
        let mut worst = 0.0f64;
        for column in (0..grid.columns - 1).step_by(3) {
            for row in (0..grid.rows - 1).step_by(3) {
                let corners = [
                    at(column, row),
                    at(column + 1, row),
                    at(column, row + 1),
                    at(column + 1, row + 1),
                ];
                if column == 0 {
                    assert!(l1(corners[0], carrier_at(0, 2 * row)) < 1e-9);
                }
                let centre =
                    std::array::from_fn(|i| corners.iter().map(|c| c[i]).sum::<f64>() / 4.0);
                worst = worst.max(l1(centre, carrier_at(2 * column + 1, 2 * row + 1)));
            }
        }
        let chord = grid.chord.to_f64_nearest();
        assert!(
            worst <= chord,
            "{radius}: sampled {worst} over bound {chord}"
        );
        assert!(
            4.0 * worst >= chord,
            "{radius}: bound {chord} over sampled {worst}"
        );
    }
}

#[test]
fn patterned_holes_reuse_one_fit() {
    let mut dec = Decider::default();
    let envelope = fit("2", &mut dec);
    for toward in [v(0, 0, 1), v(-1, 0, 0), v(0, 0, -1)] {
        let definition = RollingEnvelopeDefinition::new(
            p(q("0"), q("5"), q("0")),
            v(0, 1, 0),
            toward,
            q("12"),
            q("4"),
            q("17"),
            q("2"),
            [q("1"), q("1")],
            &mut dec,
        )
        .unwrap();
        let copy = envelope.reframed(definition.clone(), &mut dec).unwrap();
        for sign in [Sign::Negative, Sign::Positive] {
            for corner in definition.corners(sign) {
                assert!(copy.on_boundary(&corner, &mut dec).unwrap());
            }
        }
    }
    let other = definition("2.5", "12", &mut dec).unwrap();
    let refusal = envelope.reframed(other, &mut dec).unwrap_err();
    assert_eq!(refusal.code, "shapes.rolling-envelope");
}
