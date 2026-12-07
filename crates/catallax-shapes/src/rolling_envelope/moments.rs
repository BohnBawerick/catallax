//! Material added by the junction blend, on the exact definition.
//!
//! With the ball centre C(s), unit contact directions a (to the cylinder) and c
//! (to the mouth edge), and b the unit vector of the contact plane orthogonal to
//! a, the envelope is S = C + r (cos p a + sin p b) for p in [0, alpha]. The
//! contact plane is orthogonal to C', so with T = C'/|C'| the area element is
//! A r dp ds for A = |C'| + r (cos p a'.T + sin p b'.T). Above the mouth plane
//! the sector's meridian walls and the cylinder have no axial normal, so the
//! divergence theorem turns each moment into one integral over S. Each integral
//! over p is a closed form, leaving one over s, enclosed panel by panel. About a
//! panel's midpoint with half-width w, the Taylor terms give 2 w c0 + 2/3 w^3 c2.
//! The mean of c3 cancels by symmetry, so the third-order tail adds only the
//! width of c3 over the panel times w^4/2.

use std::{cell::RefCell, collections::BTreeMap};

use super::*;

/// What one mouth sector adds relative to the unfilleted body, enclosed on the
/// exact definition, independent of the fitted carrier.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct ContactMoments {
    /// Half the sector's angle at the cylinder axis.
    pub half_angle: Ball,
    /// Added material, in mm^3.
    pub volume: Ball,
    /// First moment of that material along the axis, from the mouth plane.
    pub axial_moment: Ball,
    /// First moment along `toward`, from the cylinder axis. Its moment along
    /// `across` is zero by the definition's mirror symmetry.
    pub radial_moment: Ball,
    /// Area of the exact envelope.
    pub envelope_area: Ball,
    /// Plane area the envelope covers.
    pub plane_area: Ball,
    /// Cylinder area the envelope covers.
    pub cylinder_area: Ball,
    /// Upper bound on the integral of the envelope's non-tube principal
    /// curvature magnitude over its area.
    pub turning: Rational,
}

/// Volume and first moments of a sector, with the band bounds for carrier slack.
#[derive(Clone, Debug)]
pub struct ContactBandMoments {
    /// Half the sector's angle at the cylinder axis.
    pub half_angle: Ball,
    /// Added material.
    pub volume: Ball,
    /// First moment along the axis, from the mouth plane.
    pub axial_moment: Ball,
    /// First moment along `toward`, from the cylinder axis.
    pub radial_moment: Ball,
    /// Area bound of the exact envelope.
    pub envelope_area: Ball,
    /// Upper bound on the integral of non-tube principal curvature magnitude.
    pub turning: Rational,
}

impl From<&ContactMoments> for ContactBandMoments {
    fn from(moments: &ContactMoments) -> Self {
        Self {
            half_angle: moments.half_angle.clone(),
            volume: moments.volume.clone(),
            axial_moment: moments.axial_moment.clone(),
            radial_moment: moments.radial_moment.clone(),
            envelope_area: moments.envelope_area.clone(),
            turning: moments.turning.clone(),
        }
    }
}

/// Per-radian constants of the untouched circular section between the plane,
/// the cylinder and the ball.
#[derive(Clone, Debug)]
pub struct JunctionSection {
    /// Added material.
    pub volume: Ball,
    /// First moment along the axis, from the plane.
    pub axial_moment: Ball,
    /// First moment along the radial direction, from the axis.
    pub radial_moment: Ball,
    /// Added torus area minus the plane and cylinder area it covers.
    pub area_change: Ball,
}

/// Second moments of what one mouth sector adds, enclosed on the exact
/// definition, about the cylinder axis at the mouth plane. Products with
/// `across` are zero by the definition's mirror symmetry.
#[derive(Clone, Debug)]
pub struct SectorSecondMoments {
    /// Integral of the squared height above the mouth plane.
    pub axial: Ball,
    /// Integral of height times distance along `toward`.
    pub mixed: Ball,
    /// Integral of the squared distance along `toward`.
    pub toward: Ball,
    /// Integral of the squared distance along `across`.
    pub across: Ball,
}

/// Per-radian second moments of the untouched circular section, with
/// distances from the cylinder axis and heights above the plane.
#[derive(Clone, Debug)]
pub struct SectionSecondMoments {
    /// Integral of the squared distance from the axis.
    pub radial: Ball,
    /// Integral of height times distance from the axis.
    pub mixed: Ball,
    /// Integral of the squared height.
    pub axial: Ball,
}

// A trigonometric polynomial in p with jet coefficients: cos^i sin^j terms.
struct Trig(BTreeMap<(usize, usize), Jet>);

impl Trig {
    fn term(i: usize, j: usize, value: Jet) -> Self {
        Self(BTreeMap::from([((i, j), value)]))
    }
    fn add(&mut self, key: (usize, usize), value: Jet) {
        match self.0.get_mut(&key) {
            Some(sum) => *sum = sum.add(&value),
            None => {
                self.0.insert(key, value);
            }
        }
    }
    fn mul(&self, other: &Self) -> Self {
        let mut out = Self(BTreeMap::new());
        for ((i, j), a) in &self.0 {
            for ((k, l), c) in &other.0 {
                out.add((i + k, j + l), a.mul(c));
            }
        }
        out
    }
    fn plus(mut self, other: Self) -> Self {
        for (key, value) in other.0 {
            self.add(key, value);
        }
        self
    }
}

// Integrals of cos^i sin^j over [0, alpha], by the reduction formulas.
struct Powers<'a> {
    alpha: &'a Jet,
    sin: &'a Jet,
    cos: &'a Jet,
    one: Jet,
    known: RefCell<BTreeMap<(usize, usize), Jet>>,
}

impl Powers<'_> {
    fn power(base: &Jet, exponent: usize, one: &Jet) -> Jet {
        (0..exponent).fold(one.clone(), |product, _| product.mul(base))
    }
    fn integral(&self, i: usize, j: usize, k: &Constants) -> Jet {
        if let Some(known) = self.known.borrow().get(&(i, j)) {
            return known.clone();
        }
        let value = self.reduced(i, j, k);
        self.known.borrow_mut().insert((i, j), value.clone());
        value
    }
    fn reduced(&self, i: usize, j: usize, k: &Constants) -> Jet {
        let bits = k.one.precision();
        let ratio = |a: usize, c: usize| {
            b(
                &Rational::from_ratio(a as i64, c as i64).expect("nonzero"),
                bits,
            )
        };
        match (i, j) {
            (0, 0) => self.alpha.clone(),
            (1, 0) => self.sin.clone(),
            (0, 1) => self.one.sub(self.cos),
            (1, 1) => self.sin.square().scale(&ratio(1, 2)),
            (_, j) if j >= 2 => {
                // int c^i s^j = (-s^(j-1) c^(i+1) + (j-1) int c^i s^(j-2)) / (i+j)
                let boundary = Self::power(self.sin, j - 1, &self.one)
                    .mul(&Self::power(self.cos, i + 1, &self.one))
                    .neg();
                boundary
                    .add(&self.integral(i, j - 2, k).scale(&ratio(j - 1, 1)))
                    .scale(&ratio(1, i + j))
            }
            (i, j) => {
                // int c^i s^j = (c^(i-1) s^(j+1) + (i-1) int c^(i-2) s^j) / (i+j)
                let boundary = Self::power(self.cos, i - 1, &self.one).mul(&Self::power(
                    self.sin,
                    j + 1,
                    &self.one,
                ));
                boundary
                    .add(&self.integral(i - 2, j, k).scale(&ratio(i - 1, 1)))
                    .scale(&ratio(1, i + j))
            }
        }
    }
    fn total(&self, trig: &Trig, k: &Constants) -> Jet {
        trig.0.iter().fold(
            Jet::constant(b(&Rational::zero(), k.one.precision())),
            |sum, ((i, j), c)| sum.add(&c.mul(&self.integral(*i, *j, k))),
        )
    }
}

fn shifted(f: &Jet) -> Jet {
    let bits = f.0[0].precision();
    Jet(std::array::from_fn(|i| {
        if i == 4 {
            b(&Rational::zero(), bits)
        } else {
            &f.0[i + 1] * &b(&q(i as i64 + 1), bits)
        }
    }))
}
fn dot3(a: &[Jet; 3], c: &[Jet; 3]) -> Jet {
    a[0].mul(&c[0]).add(&a[1].mul(&c[1])).add(&a[2].mul(&c[2]))
}

// The sector at one chart parameter: the contact angle with its sine and
// cosine, and the section polynomials in p that every density is built from.
// The envelope point's height above the mouth plane, its distance along
// `toward` and along `across`, the area element A and the axial part of the
// outward normal times it, with the contact rays' turning along the path.
struct Slice {
    alpha: Jet,
    sine: Jet,
    cosine: Jet,
    area: Trig,
    height: Trig,
    radial: Trig,
    across: Option<Trig>,
    lifted: Trig,
    turn_a: Jet,
    turn_b: Jet,
    station_height: Jet,
}

impl Slice {
    fn at<const SECOND: bool>(k: &Constants, s: &Jet) -> Result<Self, Refusal> {
        let station = station_jets(k, s)?;
        let zero = Jet::constant(b(&Rational::zero(), k.one.precision()));
        let r = &k.radius;
        let centre = [
            station.cx.clone(),
            station.height.clone(),
            station.cz.clone(),
        ];
        let a = [station.cos.neg(), zero.clone(), station.sin.neg()];
        let r_inv = k
            .one
            .checked_div(r)
            .ok_or_else(|| unresolved("ball radius is not separated from zero"))?;
        let c = [
            station.rx.sub(&centre[0]).scale(&r_inv),
            centre[1].neg().scale(&r_inv),
            station.rz.sub(&centre[2]).scale(&r_inv),
        ];
        let cosine = dot3(&a, &c);
        let sine = Jet::constant(k.one.clone()).sub(&cosine.square()).sqrt()?;
        let inverse = sine.reciprocal()?;
        let frame: [Jet; 3] = std::array::from_fn(|i| c[i].sub(&cosine.mul(&a[i])).mul(&inverse));
        let velocity: [Jet; 3] = std::array::from_fn(|i| shifted(&centre[i]));
        let speed = dot3(&velocity, &velocity).sqrt()?;
        let unit_inverse = speed.reciprocal()?;
        let tangent: [Jet; 3] = std::array::from_fn(|i| velocity[i].mul(&unit_inverse));
        let turn_a = dot3(&a.clone().map(|x| shifted(&x)), &tangent);
        let turn_b = dot3(&frame.clone().map(|x| shifted(&x)), &tangent);
        // cos(alpha) = cosine gives alpha' = -cosine' / sin(alpha); its value needs
        // the arctangent, and higher coefficients integrate that derivative.
        let rate = shifted(&cosine).neg().mul(&inverse);
        let value = Ball::atan2(&sine.0[0], &cosine.0[0])
            .ok_or_else(|| unresolved("contact angle is not separated from zero"))?;
        let alpha = Jet(std::array::from_fn(|i| {
            if i == 0 {
                value.clone()
            } else {
                &rate.0[i - 1]
                    * &b(
                        &Rational::from_ratio(1, i as i64).expect("nonzero"),
                        k.one.precision(),
                    )
            }
        }));
        let drop = frame[1].neg().scale(r);
        let term = Trig::term;
        let area = term(0, 0, speed.clone())
            .plus(term(1, 0, turn_a.scale(r)))
            .plus(term(0, 1, turn_b.scale(r)));
        let height = term(0, 0, station.height.clone()).plus(term(0, 1, drop.neg()));
        let radial = term(0, 0, station.cx.clone())
            .plus(term(1, 0, a[0].scale(r)))
            .plus(term(0, 1, frame[0].scale(r)));
        let across = SECOND.then(|| {
            term(0, 0, station.cz.clone())
                .plus(term(1, 0, a[2].scale(r)))
                .plus(term(0, 1, frame[2].scale(r)))
        });
        let lifted = term(0, 1, drop).mul(&area);
        Ok(Self {
            alpha,
            sine,
            cosine,
            area,
            height,
            radial,
            across,
            lifted,
            turn_a,
            turn_b,
            station_height: station.height,
        })
    }

    fn powers(&self, k: &Constants) -> Powers<'_> {
        Powers {
            alpha: &self.alpha,
            sin: &self.sine,
            cos: &self.cosine,
            one: Jet::constant(k.one.clone()),
            known: RefCell::new(BTreeMap::new()),
        }
    }
}

// Six densities over the chart parameter, valid through their third Taylor
// coefficient: volume, axial and radial moment, envelope, plane, cylinder area.
// With them, a bound on the density of the curvature integral: the curvature is
// (cos p a'.T + sin p b'.T) / A against the area element A r dp ds.
fn densities<const N: usize>(
    k: &Constants,
    body: Option<&Ball>,
    s: &Jet,
    dec: &Decider,
) -> Result<([Jet; N], Rational), Refusal> {
    let slice = Slice::at::<false>(k, s)?;
    let powers = slice.powers(k);
    let (lifted, height) = (&slice.lifted, &slice.height);
    let half = b(&Rational::from_ratio(1, 2).unwrap(), k.one.precision());
    let volume = powers.total(&lifted.mul(height), k);
    let axial = powers
        .total(&lifted.mul(height).mul(height), k)
        .scale(&half);
    let moment = powers.total(&lifted.mul(height).mul(&slice.radial), k);
    let envelope = powers.total(&slice.area, k).scale(&k.radius);
    let strips = if let Some(body) = body {
        let plane = powers.total(lifted, k);
        // Cylinder strip: body * height * d(theta)/ds, theta = 2 atan(t s).
        let u = s.scale(&k.t);
        let dtheta =
            Jet::constant(&k.two * &k.t).div(&Jet::constant(k.one.clone()).add(&u.square()))?;
        Some([plane, slice.station_height.mul(&dtheta).scale(body)])
    } else {
        None
    };
    dec.check_deadline()?;
    let turning = (magnitude(&slice.turn_a.0[0]) + magnitude(&slice.turn_b.0[0]))
        * magnitude(&slice.alpha.0[0])
        * magnitude(&k.radius);
    let mut values = [volume, axial, moment, envelope]
        .into_iter()
        .chain(strips.into_iter().flatten());
    Ok((
        std::array::from_fn(|_| values.next().expect("sector density")),
        turning,
    ))
}

// Four second-moment densities over the chart parameter, by the same
// divergence argument with the axial fields h^3 / 3, h^2 x / 2, h x^2 and
// h z^2: the squared height, height times distance along `toward`, and the
// squared distances along `toward` and `across`.
fn second_densities(k: &Constants, s: &Jet, dec: &Decider) -> Result<[Jet; 4], Refusal> {
    let slice = Slice::at::<true>(k, s)?;
    let powers = slice.powers(k);
    let (lifted, height, radial, across) = (
        &slice.lifted,
        &slice.height,
        &slice.radial,
        slice.across.as_ref().unwrap(),
    );
    let ratio = |n: i64| b(&Rational::from_ratio(1, n).unwrap(), k.one.precision());
    let rise = lifted.mul(height);
    let axial = powers
        .total(&rise.mul(height).mul(height), k)
        .scale(&ratio(3));
    let mixed = powers
        .total(&rise.mul(height).mul(radial), k)
        .scale(&ratio(2));
    let toward = powers.total(&rise.mul(radial).mul(radial), k);
    let sideways = powers.total(&rise.mul(across).mul(across), k);
    dec.check_deadline()?;
    Ok([axial, mixed, toward, sideways])
}

impl RollingEnvelope {
    /// The definition's sector moments, shared by every rigid copy of this fit.
    pub fn contact_moments(
        &self,
        width: &Rational,
        dec: &Decider,
    ) -> Result<Arc<ContactMoments>, Refusal> {
        cached_moments(&self.data.net.moments, width, || {
            self.data.definition.contact_moments(width, dec)
        })
    }

    /// Encloses volume and first moments, with the band bounds for carrier slack.
    pub fn contact_band_moments(
        &self,
        width: &Rational,
        dec: &Decider,
    ) -> Result<Arc<ContactBandMoments>, Refusal> {
        cached_moments(&self.data.net.band_moments, width, || {
            let (half_angle, [volume, axial_moment, radial_moment, envelope_area], turning) =
                self.data.definition.integrate_contact::<4>(width, dec)?;
            Ok(ContactBandMoments {
                half_angle,
                volume,
                axial_moment,
                radial_moment,
                envelope_area,
                turning,
            })
        })
    }
}

fn cached_moments<T>(
    cache: &ContactCache<T>,
    width: &Rational,
    compute: impl FnOnce() -> Result<T, Refusal>,
) -> Result<Arc<T>, Refusal> {
    if !catallax_numbers::shared_caches() {
        // A worker leaves the shared cache unfilled for the writer.
        return Ok(Arc::new(compute()?));
    }
    let mut known = cache.lock().expect("no panic holds this lock");
    #[cfg(feature = "work-span")]
    let span_owner = std::ptr::from_ref(cache) as usize as u64;
    if let Some((key, moments)) = known.as_ref()
        && key == width
    {
        // A hit skips the moments' charge, so it waits for the fill.
        #[cfg(feature = "work-span")]
        catallax_numbers::work_span::read_at("shared cache: envelope moments", span_owner, 0);
        return Ok(moments.clone());
    }
    let moments = Arc::new(compute()?);
    *known = Some((width.clone(), moments.clone()));
    #[cfg(feature = "work-span")]
    catallax_numbers::work_span::write_at("shared cache: envelope moments", span_owner, 0);
    Ok(moments)
}

impl RollingEnvelopeDefinition {
    /// Encloses one sector's moments with volume and area widths at most
    /// `width` and first-moment widths at most eight times that. The integrals
    /// are even in the chart parameter, so only its upper half is summed.
    pub fn contact_moments(
        &self,
        width: &Rational,
        dec: &Decider,
    ) -> Result<ContactMoments, Refusal> {
        let (
            half_angle,
            [
                volume,
                axial_moment,
                radial_moment,
                envelope_area,
                plane_area,
                cylinder_area,
            ],
            turning,
        ) = self.integrate_contact::<6>(width, dec)?;
        Ok(ContactMoments {
            half_angle,
            volume,
            axial_moment,
            radial_moment,
            envelope_area,
            plane_area,
            cylinder_area,
            turning,
        })
    }

    fn integrate_contact<const N: usize>(
        &self,
        width: &Rational,
        dec: &Decider,
    ) -> Result<(Ball, [Ball; N], Rational), Refusal> {
        let bits = 128.min(dec.policy().max_precision_bits);
        let k = Constants::new(self, bits, dec)?;
        let body = (N == 6)
            .then(|| dec.enclose_at(&self.body, bits))
            .transpose()?;
        let twelfth = b(&Rational::from_ratio(1, 12).unwrap(), bits);
        let limits: [Rational; N] = std::array::from_fn(|i| {
            if (1..=2).contains(&i) {
                width.mul_pow2(3)
            } else {
                width.clone()
            }
        });
        let mut panels = 64i64;
        loop {
            dec.check_deadline()?;
            let h = q(1) / q(panels);
            let hb = b(&h, bits);
            let curvature = &(&hb * &(&hb * &hb)) * &twelfth;
            let half = &h * &Rational::from_ratio(1, 2).unwrap();
            let tail =
                &(&(&half * &half) * &(&half * &half)) * &Rational::from_ratio(1, 2).unwrap();
            let mut sums: [Ball; N] = std::array::from_fn(|_| b(&Rational::zero(), bits));
            let mut turning = Rational::zero();
            for panel in 0..panels {
                dec.check_deadline()?;
                let lo = &h * &q(panel);
                let hi = &lo + &h;
                let middle = (&lo + &hi) * Rational::from_ratio(1, 2).unwrap();
                let point = Jet::linear(b(&middle, bits), k.one.clone());
                let whole = Jet::linear(b(&lo, bits).hull(&b(&hi, bits)), k.one.clone());
                let (at, _) = densities::<N>(&k, body.as_ref(), &point, dec)?;
                let (over, density) = densities::<N>(&k, body.as_ref(), &whole, dec)?;
                turning = turning + (&h * &density).mul_pow2(1);
                for (sum, (mid, full)) in sums.iter_mut().zip(at.iter().zip(&over)) {
                    let extent = &full.0[3].rad() * &tail;
                    let rest = b(&(-&extent), bits).hull(&b(&extent, bits));
                    let panel = &(&(&hb * &mid.0[0]) + &(&curvature * &mid.0[2])) + &rest;
                    *sum = &*sum + &(&k.two * &panel);
                }
            }
            // Each halving of a panel gains a factor of sixteen.
            let mut ratio = sums
                .iter()
                .zip(&limits)
                .map(|(sum, limit)| sum.rad().mul_pow2(1) / limit.clone())
                .max()
                .expect("sector moments");
            if ratio <= Rational::one() {
                let t = dec.enclose_at(&self.transition().t, bits)?;
                let half_angle = &k.two * &t.atan_checked(dec)?;
                return Ok((half_angle, sums, turning));
            }
            while ratio > Rational::one() {
                ratio = ratio.mul_pow2(-4);
                panels *= 2;
            }
            if panels > 1 << 16 {
                return Err(unresolved(
                    "envelope moments do not reach the requested width",
                ));
            }
        }
    }

    /// Exact per-radian section constants, for the ring's untouched arcs.
    pub fn section(&self, dec: &Decider) -> Result<JunctionSection, Refusal> {
        let ([volume, axial_moment, radial_moment], area_change) =
            self.section_values(true, dec)?;
        Ok(JunctionSection {
            volume,
            axial_moment,
            radial_moment,
            area_change: area_change.expect("requested section area"),
        })
    }

    /// Per-radian volume and axial and radial first moments of the untouched section.
    pub fn section_volume_moments(&self, dec: &Decider) -> Result<[Ball; 3], Refusal> {
        Ok(self.section_values(false, dec)?.0)
    }

    fn section_values(
        &self,
        area: bool,
        dec: &Decider,
    ) -> Result<([Ball; 3], Option<Ball>), Refusal> {
        let bits = 128.min(dec.policy().max_precision_bits);
        let r = dec.enclose_at(&self.radius, bits)?;
        let body = dec.enclose_at(&self.body, bits)?;
        let big = &r + &body;
        let pi = Ball::pi_checked(bits, dec)?;
        let ratio = |a: i64, c: i64| b(&Rational::from_ratio(a, c).expect("nonzero"), bits);
        let r2 = r.square();
        let r3 = &r2 * &r;
        let r4 = r2.square();
        let quarter = &pi * &ratio(1, 4);
        // With u = R - rho and w = sqrt(r^2 - u^2), the section's height is
        // r - w; int w = pi r^2/4, int u w = r^3/3, int u^2 w = pi r^4/16.
        let volume = &(&big * &(&r2 * &(&ratio(1, 1) - &quarter))) - &(&r3 * &ratio(1, 6));
        let radial_moment = &(&r
            * &(&(&(&big.square() * &r) - &(&big * &r2)) + &(&r3 * &ratio(1, 3))))
            - &(&(&(&big.square() * &(&quarter * &r2)) - &(&(&big * &r3) * &ratio(2, 3)))
                + &(&(&pi * &r4) * &ratio(1, 16)));
        let axial_moment = &(&(&(&(&r2 * &ratio(2, 1)) * &(&(&big * &r) - &(&r2 * &ratio(1, 2))))
            - &(&(&big * &r3) * &ratio(1, 3)))
            + &(&(&r4 * &ratio(1, 4))
                - &(&(&r * &ratio(2, 1))
                    * &(&(&big * &(&quarter * &r2)) - &(&r3 * &ratio(1, 3))))))
            * &ratio(1, 2);
        let area_change = area.then(|| {
            let torus = &r * &(&(&(&big * &pi) * &ratio(1, 2)) - &r);
            let plane = &(&big.square() - &body.square()) * &ratio(1, 2);
            let cylinder = &body * &r;
            &(&torus - &plane) - &cylinder
        });
        Ok(([volume, axial_moment, radial_moment], area_change))
    }

    /// Refines the sector's second moments toward `width` within the work
    /// allowance and 4096-panel cap. A zero width refines up to either limit.
    /// Negative widths are invalid.
    /// The integrals are even in the chart parameter, as in
    /// [`Self::contact_moments`].
    pub fn contact_second_moments_with_work(
        &self,
        width: &Rational,
        work: u64,
        dec: &Decider,
    ) -> Result<SectorSecondMoments, Refusal> {
        if width < &Rational::zero() {
            return Err(refusal("sector second-moment width must be nonnegative"));
        }
        const FIRST_PANELS: i64 = 64;
        const MOST_PANELS: i64 = 1 << 12;
        let panel_cost = |bits: u32| {
            let jet_cost = u64::from(bits.div_ceil(64)).pow(2);
            let guard_bits = bits + 96;
            let guard_cost = u64::from(guard_bits.div_ceil(64)).pow(2);
            let jet_product_ops = 30;
            let jet_add_ops = 5;
            let terms = 21;
            let term_products = 151;
            let jet_ops =
                (jet_product_ops + jet_add_ops) * (80 + term_products + 4 * terms + terms * 8);
            let angle_ops = 2 * 64 + (4 + 6) * 4 * u64::from(guard_bits + 2).div_ceil(2);
            2 * (jet_ops * jet_cost + angle_ops * guard_cost) + 36 * jet_cost
        };
        let max_bits = 128.min(dec.policy().max_precision_bits);
        let mut bits = max_bits.min(64);
        let pass_cost = |panels: i64, bits| (panels as u64 + 1) * panel_cost(bits);
        let mut remaining = work.min(dec.policy().max_work);
        let mut panels = FIRST_PANELS;
        if bits == 0 || remaining < pass_cost(panels, bits) {
            return Err(Refusal::new(
                "measure.budget-exhausted",
                "sector second moments have no enclosure within the work allowance",
            ));
        }
        let precision_failure = |error: &Refusal| {
            matches!(
                error.code,
                catallax_numbers::GEOMETRIC_GAP_UNPROVEN
                    | "numbers.sqrt-not-separated"
                    | "numbers.divisor-not-separated"
            )
        };
        if bits < max_bits && pass_cost(panels, max_bits) <= remaining {
            let probe = || {
                let centre = dec.enclose_at(&(&self.body + &self.radius), bits)?;
                let offset = dec.enclose_at(&self.offset, bits)?;
                let nearest = &(&centre.square() + &offset.square())
                    - &(&(&b(&q(2), bits) * &offset) * &centre);
                Ok(nearest.lo() <= Rational::zero())
            };
            match probe() {
                Ok(false) => {}
                Ok(true) => bits = max_bits,
                Err(error) if precision_failure(&error) => bits = max_bits,
                Err(error) => return Err(error),
            }
        }
        let integrate = |panels: i64, bits: u32| -> Result<[Ball; 4], Refusal> {
            dec.check_deadline()?;
            let k = Constants::new(self, bits, dec)?;
            let twelfth = b(&Rational::from_ratio(1, 12).unwrap(), bits);
            let h = q(1) / q(panels);
            let hb = b(&h, bits);
            let curvature = &(&hb * &(&hb * &hb)) * &twelfth;
            let half = &h * &Rational::from_ratio(1, 2).unwrap();
            let tail =
                &(&(&half * &half) * &(&half * &half)) * &Rational::from_ratio(1, 2).unwrap();
            let mut sums: [Ball; 4] = std::array::from_fn(|_| b(&Rational::zero(), bits));
            for panel in 0..panels {
                dec.check_deadline()?;
                let lo = &h * &q(panel);
                let hi = &lo + &h;
                let middle = (&lo + &hi) * Rational::from_ratio(1, 2).unwrap();
                let point = Jet::linear(b(&middle, bits), k.one.clone());
                let whole = Jet::linear(b(&lo, bits).hull(&b(&hi, bits)), k.one.clone());
                let at = second_densities(&k, &point, dec)?;
                let over = second_densities(&k, &whole, dec)?;
                for (sum, (mid, full)) in sums.iter_mut().zip(at.iter().zip(&over)) {
                    let extent = &full.0[3].rad() * &tail;
                    let rest = b(&(-&extent), bits).hull(&b(&extent, bits));
                    let panel = &(&(&hb * &mid.0[0]) + &(&curvature * &mid.0[2])) + &rest;
                    *sum = &*sum + &(&k.two * &panel);
                }
            }
            Ok(sums)
        };
        let reached = |sum: &Ball| sum.rad().mul_pow2(1) <= *width;
        let mut best: Option<[Ball; 4]> = None;
        loop {
            let cost = pass_cost(panels, bits);
            if cost > remaining {
                break;
            }
            remaining -= cost;
            match integrate(panels, bits) {
                Ok(candidate) => {
                    let mut stalled = false;
                    if let Some(best) = &mut best {
                        for (best, candidate) in best.iter_mut().zip(candidate) {
                            if candidate.rad() < best.rad() {
                                *best = candidate;
                            } else {
                                stalled |= !reached(best);
                            }
                        }
                    } else {
                        best = Some(candidate);
                    }
                    if best.as_ref().is_some_and(|sums| sums.iter().all(reached)) {
                        break;
                    }
                    if panels < MOST_PANELS && (!stalled || bits == max_bits) {
                        panels *= 2;
                        continue;
                    }
                    if bits == max_bits {
                        break;
                    }
                }
                Err(error) if precision_failure(&error) => {
                    if bits == max_bits || pass_cost(panels, max_bits) > remaining {
                        if best.is_none() {
                            return Err(error);
                        }
                        break;
                    }
                }
                Err(error) => return Err(error),
            }
            bits = max_bits;
        }
        let [axial, mixed, toward, across] = best.expect("the first pass fits the work allowance");
        Ok(SectorSecondMoments {
            axial,
            mixed,
            toward,
            across,
        })
    }

    /// Exact per-radian second moments of the section, for the ring's
    /// untouched arcs.
    pub fn section_second(&self, dec: &Decider) -> Result<SectionSecondMoments, Refusal> {
        let bits = 128.min(dec.policy().max_precision_bits);
        let r = dec.enclose_at(&self.radius, bits)?;
        let body = dec.enclose_at(&self.body, bits)?;
        let big = &r + &body;
        let pi = Ball::pi_checked(bits, dec)?;
        let ratio = |a: i64, c: i64| b(&Rational::from_ratio(a, c).expect("nonzero"), bits);
        let power = |n: usize| (0..n).fold(ratio(1, 1), |value, _| &value * &r);
        // With u = R - rho and w = sqrt(r^2 - u^2), the section's height is
        // r - w over u from 0 to r. These are the integrals of u^n and of
        // u^n w there.
        let plain = |n: usize| &power(n + 1) * &ratio(1, n as i64 + 1);
        let root = |n: usize| match n {
            0 => &(&pi * &ratio(1, 4)) * &power(2),
            1 => &power(3) * &ratio(1, 3),
            2 => &(&pi * &ratio(1, 16)) * &power(4),
            3 => &power(5) * &ratio(2, 15),
            _ => unreachable!("the section needs powers up to three"),
        };
        // The coefficients of (R - u)^d in powers of u.
        let expanded = |d: usize| -> Vec<Ball> {
            let mut coefficients = vec![ratio(1, 1)];
            for _ in 0..d {
                let mut next = vec![ratio(0, 1); coefficients.len() + 1];
                for (n, c) in coefficients.iter().enumerate() {
                    next[n] = &next[n] + &(c * &big);
                    next[n + 1] = &next[n + 1] - c;
                }
                coefficients = next;
            }
            coefficients
        };
        let sum = |d: usize, term: &dyn Fn(usize) -> Ball| {
            expanded(d)
                .iter()
                .enumerate()
                .fold(ratio(0, 1), |total, (n, c)| &total + &(c * &term(n)))
        };
        // (r - w) = r - w, (r - w)^2 = 2 r^2 - u^2 - 2 r w and
        // (r - w)^3 = 4 r^3 - 3 r u^2 - (4 r^2 - u^2) w.
        let radial = sum(3, &|n| &(&r * &plain(n)) - &root(n));
        let mixed = &sum(2, &|n| {
            &(&(&ratio(2, 1) * &power(2)) * &plain(n))
                - &(&plain(n + 2) + &(&(&ratio(2, 1) * &r) * &root(n)))
        }) * &ratio(1, 2);
        let axial = &sum(1, &|n| {
            &(&(&(&ratio(4, 1) * &power(3)) * &plain(n)) - &(&(&ratio(3, 1) * &r) * &plain(n + 2)))
                - &(&(&(&ratio(4, 1) * &power(2)) * &root(n)) - &root(n + 2))
        }) * &ratio(1, 3);
        Ok(SectionSecondMoments {
            radial,
            mixed,
            axial,
        })
    }
}
