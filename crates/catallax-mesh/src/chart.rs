//! Dyadic turns make translated periodic chart copies bit-identical.

use std::{
    borrow::Cow,
    cell::{OnceCell, RefCell},
    collections::BTreeMap,
};

use catallax_numbers::{Ball, Decider, Interval, Rational, Real, Refusal};
use catallax_shapes::{BoundaryRow, SplineSupport, Surface, Vector3};
use catallax_topology::{EdgeId, FaceId, LinearFilletBand, Model};

use crate::{MeshOptions, failure};

mod fixed;
mod spline;
pub(crate) use fixed::FixedTrim;
use spline::SplineNormals;
pub(crate) use spline::{CollarBridge, NormalProof, RailSample, RailSpan, SplineChart};

pub(crate) const BITS: u32 = 128;
pub(crate) type Uv = [f64; 2];

#[derive(Clone, Copy)]
pub(crate) struct Trim {
    pub(crate) ends: [Uv; 2],
    pub(crate) fixed: (usize, f64),
}

pub(crate) fn q(x: f64) -> Rational {
    Rational::from_f64_exact(x).expect("finite mesh coordinate")
}

pub(crate) fn midpoint(b: &Ball) -> f64 {
    b.mid().to_f64_nearest()
}

pub(crate) fn position(b: &[Ball; 3]) -> Result<[f64; 3], Refusal> {
    let p = b.each_ref().map(midpoint);
    if p.iter().all(|x| x.is_finite()) {
        Ok(p.map(|x| if x == 0.0 { 0.0 } else { x }))
    } else {
        Err(failure("geometry exceeds finite binary64 coordinates"))
    }
}

pub(crate) fn residual(p: &[f64; 3], b: &[Ball; 3]) -> Rational {
    (0..3).fold(Rational::zero(), |sum, i| {
        sum + (q(p[i]) - b[i].lo()).abs().max((q(p[i]) - b[i].hi()).abs())
    })
}

fn unit(v: &Vector3, dec: &Decider) -> Result<[f64; 3], Refusal> {
    if let Some(v) = v.rational_components() {
        let norm = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        let length = Ball::from_rational(&norm, BITS)
            .sqrt()
            .expect("nonzero definition axis");
        return Ok(v.map(|x| midpoint(&Ball::from_rational(x, BITS).checked_div(&length).unwrap())));
    }
    let length = v.norm_squared().sqrt();
    Ok([
        midpoint(&dec.enclose_at(&(&v.x / &length), BITS)?),
        midpoint(&dec.enclose_at(&(&v.y / &length), BITS)?),
        midpoint(&dec.enclose_at(&(&v.z / &length), BITS)?),
    ])
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// A chart uses turns for angles, and millimetres for linear parameters.
pub(crate) struct Chart {
    pub(crate) surface: Surface,
    pub(crate) periodic: [bool; 2],
    pub(crate) normal_scale: Rational,
    /// A sphere sector of three great-circle arcs under an angular target. This
    /// selects boundary sampling and seeding only; every proof still applies.
    pub(crate) great_circle_sector: bool,
    /// Enclosed inward normals of the hemispheres that meet in a proved convex
    /// corner. These select grid seeds only; every proof still applies.
    pub(crate) corner_planes: Option<[[Interval; 3]; 3]>,
    pub(crate) chord_goal: Option<Rational>,
    pub(crate) fixed: Option<FixedTrim>,
    sampling: Sampling,
    trims: BTreeMap<EdgeId, Trim>,
    centers: [Option<f64>; 2],
    /// Border samples on a chart line, with the parameter that line keeps.
    pub(crate) settled: BTreeMap<usize, [Option<f64>; 2]>,
    hessian: OnceCell<[Rational; 3]>,
    filtered_hessian: OnceCell<[Interval; 3]>,
    guards: RefCell<BTreeMap<([u64; 4], Rational), bool>>,
}

enum Sampling {
    Analytic(Box<Analytic>),
    Spline(SplineChart),
}

struct Analytic {
    origin: [f64; 3],
    frame: [[f64; 3]; 3],
    turn: Option<Ball>,
    evaluator: crate::evaluate::Evaluator,
    ellipse_radii: Option<[f64; 2]>,
}

impl Chart {
    pub(crate) fn new(surface: &Surface, dec: &Decider) -> Result<Self, Refusal> {
        // An outer torus sheet shares the ring torus's chart, normal and
        // second-derivative bounds. Its trimmed faces keep `major + minor cos v`
        // positive, where that chart's outward normal is the sheet's.
        let sheet;
        let surface = match surface {
            Surface::TorusSheet(s) => {
                sheet = Surface::Torus(catallax_shapes::Torus {
                    center: s.center.clone(),
                    axis: s.axis.clone(),
                    major: s.major.clone(),
                    minor: s.minor.clone(),
                    ref_dir: s.ref_dir.clone(),
                });
                &sheet
            }
            _ => surface,
        };
        let (origin, axis, reference, periodic) = match surface {
            Surface::Plane(s) => (&s.origin, &s.normal, &s.ref_dir, [false, false]),
            Surface::Cylinder(s) => (&s.origin, &s.axis, &s.ref_dir, [true, false]),
            Surface::Cone(s) => (&s.apex, &s.axis, &s.ref_dir, [true, false]),
            Surface::Sphere(s) => (&s.center, &s.axis, &s.ref_dir, [true, false]),
            Surface::Torus(s) => (&s.center, &s.axis, &s.ref_dir, [true, true]),
            Surface::EllipticCylinder(s) => (&s.origin, &s.axis, &s.major_dir, [true, false]),
            _ => return Err(failure("unknown analytic surface definition")),
        };
        let scalar = |value: &Real| -> Result<f64, Refusal> {
            if let Some(value) = value.rational_ref() {
                Ok(value.to_f64_nearest())
            } else {
                Ok(midpoint(&dec.enclose_at(value, BITS)?))
            }
        };
        let origin = [scalar(&origin.x)?, scalar(&origin.y)?, scalar(&origin.z)?];
        if !origin.iter().all(|v| v.is_finite()) {
            return Err(failure("surface origin exceeds binary64"));
        }
        let (axes, normal_scale) = if let Surface::EllipticCylinder(s) = surface {
            let major = dec.enclose_at(&s.major_sq.sqrt(), BITS)?;
            let minor = dec.enclose_at(&s.minor_sq.sqrt(), BITS)?;
            let axes = [midpoint(&major), midpoint(&minor)];
            if axes.iter().any(|x| !x.is_finite() || *x <= 0.0) || minor.lo() <= Rational::zero() {
                return Err(failure("ellipse axes exceed display coordinate precision"));
            }
            (Some(axes), major.hi() / minor.lo())
        } else {
            (None, Rational::one())
        };
        let turn = if matches!(surface, Surface::Plane(_)) {
            None
        } else {
            Some(Ball::pi_checked(BITS, dec)? * Ball::from_rational(&Rational::from_i64(2), BITS))
        };
        Ok(Self {
            surface: surface.clone(),
            periodic,
            centers: [None; 2],
            settled: BTreeMap::new(),
            hessian: OnceCell::new(),
            filtered_hessian: OnceCell::new(),
            guards: RefCell::new(BTreeMap::new()),
            normal_scale,
            great_circle_sector: false,
            corner_planes: None,
            chord_goal: None,
            fixed: None,
            trims: BTreeMap::new(),
            sampling: Sampling::Analytic(Box::new(Analytic {
                ellipse_radii: axes,
                origin,
                turn,
                evaluator: crate::evaluate::Evaluator::new(surface, dec)?,
                frame: [
                    unit(reference, dec)?,
                    unit(&axis.cross(reference), dec)?,
                    unit(axis, dec)?,
                ],
            })),
        })
    }

    pub(crate) fn from_spline(
        model: &Model,
        face: FaceId,
        support: &SplineSupport,
        options: &MeshOptions,
        spans: crate::Spans,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if matches!(
            support,
            SplineSupport::EllipticOffset(_)
                | SplineSupport::RollingSaddle(_)
                | SplineSupport::RollingSphere(_)
        ) {
            // The band chart and both rails enclose the same algebraic controls.
            catallax_numbers::reuse_operation_enclosures();
        }
        let periodic = support
            .param_kinds()
            .map(|kind| kind == catallax_shapes::ParamKind::PeriodicFinite);
        let mut trims = BTreeMap::new();
        let mut normal_station = None;
        if let SplineSupport::LinearFillet(fillet) = support {
            // The arc tangent vanishes by a single station factor. The
            // one-sided normal has the direction at the opposite station.
            normal_station = (0..2)
                .find(|&end| fillet.zero_end(end))
                .map(|end| (1 - end) as f64);
            let band = LinearFilletBand::of_face(model, face, dec)?
                .ok_or_else(|| failure("linear band has no checked trim"))?;
            for (edge, row, _, forward) in band.rows() {
                let fixed = match row {
                    BoundaryRow::Rail => (0, 0.0),
                    BoundaryRow::Mouth => (0, 1.0),
                    BoundaryRow::Negative => (1, 0.0),
                    BoundaryRow::Positive => (1, 1.0),
                };
                let mut ends: [Uv; 2] = [[0.0; 2], [1.0; 2]];
                ends.iter_mut().for_each(|uv| uv[fixed.0] = fixed.1);
                if !forward {
                    ends.reverse();
                }
                trims.insert(edge, Trim { ends, fixed });
            }
        }
        let split_spans = matches!(
            support,
            SplineSupport::RollingPipe(_) | SplineSupport::ObliqueDraft(_)
        );
        let join_scale = if split_spans {
            // Its exact four-quarter construction doubles each denominator
            // factor per quarter. Each factor contributes degree two in u.
            let degree = Self::carrier(support).degrees()[0] as i32;
            [Interval::point(libm::ldexp(1.0, 2 * degree)), None]
        } else if matches!(
            support,
            SplineSupport::RollingSaddle(_) | SplineSupport::RollingSphere(_)
        ) {
            [
                Some(spline::checked_join_scale(Self::carrier(support), dec)?),
                None,
            ]
        } else {
            [None; 2]
        };
        // A cut can keep the logical trim without the producer's cell body.
        // Mesh that trim once in source UV, using every atlas cell for error
        // bounds. A join has one UV and one mesh index, not two sampled sides.
        let spline = if let SplineSupport::RationalAtlas(atlas) = support
            && atlas.charts().len() > 1
        {
            SplineChart::atlas(atlas, periodic, dec)?
        } else {
            SplineChart::new(
                Self::carrier(support),
                periodic,
                join_scale,
                split_spans
                    || (spans == crate::Spans::LocalPatches
                        && matches!(support, SplineSupport::RationalPatch(_))),
                normal_station,
                match support {
                    SplineSupport::BezierExtrusion(_)
                    | SplineSupport::RationalAtlas(_)
                    | SplineSupport::RationalPatch(_)
                    | SplineSupport::SplineFillet(_) => SplineNormals::Patch,
                    SplineSupport::RollingSaddle(_) => SplineNormals::Saddle,
                    SplineSupport::RollingMitre(_) => SplineNormals::Mitre,
                    SplineSupport::RollingPipe(pipe) => SplineNormals::Pipe(pipe),
                    _ => SplineNormals::Carrier,
                },
                dec,
            )?
        };
        let fixed = FixedTrim::new(model, face, support, &spline, options, dec)?;
        Ok(Self {
            surface: Surface::BSpline(support.clone()),
            periodic,
            centers: [None; 2],
            settled: BTreeMap::new(),
            hessian: OnceCell::new(),
            filtered_hessian: OnceCell::new(),
            guards: RefCell::new(BTreeMap::new()),
            normal_scale: Rational::one(),
            great_circle_sector: false,
            corner_planes: None,
            chord_goal: None,
            fixed,
            trims,
            sampling: Sampling::Spline(spline),
        })
    }

    pub(crate) fn trim(&self, edge: EdgeId) -> Option<Trim> {
        self.trims
            .get(&edge)
            .or_else(|| self.fixed.as_ref()?.rows.get(&edge))
            .copied()
    }

    pub(crate) fn collapsed_station(&self) -> Option<f64> {
        let Surface::BSpline(SplineSupport::LinearFillet(fillet)) = &self.surface else {
            return None;
        };
        (0..2)
            .find(|&end| fillet.zero_end(end))
            .map(|end| end as f64)
    }

    pub(crate) fn carrier(support: &SplineSupport) -> &catallax_shapes::BSplineSurface {
        match support {
            SplineSupport::RationalAtlas(atlas) if atlas.charts().len() == 1 => {
                atlas.charts()[0].patch().carrier()
            }
            _ => support.carrier(),
        }
    }

    fn analytic(&self) -> &Analytic {
        let Sampling::Analytic(analytic) = &self.sampling else {
            unreachable!("analytic chart used only for analytic operations");
        };
        analytic
    }

    pub(crate) fn spline(&self) -> Option<&SplineChart> {
        match &self.sampling {
            Sampling::Spline(chart) => Some(chart),
            Sampling::Analytic(_) => None,
        }
    }

    /// Takes back [`Self::restrict`].
    pub(crate) fn release(&mut self) {
        if matches!(self.surface, Surface::Torus(_)) {
            self.periodic = [true, true];
            self.centers = [None; 2];
        }
    }

    pub(crate) fn restrict(&mut self, dimension: usize, center: f64) {
        self.periodic[dimension] = false;
        self.centers[dimension] = Some(center);
    }

    /// Where a border sample lies in the chart.
    pub(crate) fn place(&self, sample: usize, p: [f64; 3]) -> Uv {
        let mut uv = self.whole(p);
        if let Some(settled) = self.settled.get(&sample) {
            for (value, settled) in uv.iter_mut().zip(settled) {
                *value = settled.unwrap_or(*value);
            }
        }
        self.centered(uv)
    }

    pub(crate) fn project(&self, p: [f64; 3]) -> Uv {
        self.centered(self.whole(p))
    }

    fn centered(&self, mut uv: Uv) -> Uv {
        for (value, center) in uv.iter_mut().zip(self.centers) {
            if let Some(center) = center {
                *value += libm::round(center - *value);
            }
        }
        uv
    }

    /// Whether a parameter counts turns rather than millimetres.
    pub(crate) fn angular(&self, axis: usize) -> bool {
        axis == 0 && !matches!(self.surface, Surface::Plane(_))
            || matches!(self.surface, Surface::Sphere(_) | Surface::Torus(_))
    }

    /// How far rounding can take the parameters of these points from those of
    /// the exact points they stand for.
    pub(crate) fn rounding(&self, points: impl Iterator<Item = [f64; 3]>) -> Uv {
        let analytic = self.analytic();
        let mut size = analytic
            .origin
            .into_iter()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut arm = f64::INFINITY;
        for p in points {
            size = p.into_iter().fold(size, |m, x| m.max(x.abs()));
            let d = std::array::from_fn(|i| p[i] - analytic.origin[i]);
            arm = arm.min(libm::hypot(
                dot(d, analytic.frame[0]),
                dot(d, analytic.frame[1]),
            ));
        }
        // Three products of a difference, each within a rounding of its
        // terms, on coordinates within half a rounding of the exact point.
        let length = 8.0 * f64::EPSILON * size;
        let turn = |arm: f64| {
            if arm > length {
                length / (std::f64::consts::TAU * arm) + 1.0 / (1_u64 << 48) as f64
            } else {
                0.0
            }
        };
        let around = match (&self.surface, analytic.ellipse_radii) {
            (_, Some([_, minor])) => turn(minor),
            _ => turn(arm),
        };
        let across = match &self.surface {
            Surface::Sphere(s) => turn(s.radius.to_f64()),
            Surface::Torus(s) => turn(s.minor.to_f64()),
            _ => length,
        };
        [around, across]
    }

    /// The chart's own parameters of a point, before any restriction.
    pub(crate) fn whole(&self, p: [f64; 3]) -> Uv {
        let analytic = self.analytic();
        let d = std::array::from_fn(|i| p[i] - analytic.origin[i]);
        let [x, y, z] = analytic.frame.map(|axis| dot(d, axis));
        if matches!(self.surface, Surface::Plane(_)) {
            return [x, y];
        }
        let angle = |y, x| {
            let t = libm::atan2(y, x) / std::f64::consts::TAU;
            // Leave enough mantissa bits for exact translations by -2..=2.
            quantize_turn(t)
        };
        let u = if let Some([major, minor]) = analytic.ellipse_radii {
            angle(y / minor, x / major)
        } else {
            angle(y, x)
        };
        let v = match &self.surface {
            Surface::Sphere(_) => angle(z, libm::sqrt(x * x + y * y)),
            Surface::Torus(s) => angle(z, libm::sqrt(x * x + y * y) - s.major.to_f64()),
            _ => z,
        };
        [u, v]
    }

    /// The ends of a border's chord in the chart. A pole has no longitude of its
    /// own, so a chord that ends there comes to it along the longitude of its other
    /// end.
    pub(crate) fn chord(&self, a: [f64; 3], b: [f64; 3]) -> [Uv; 2] {
        let [from, to] = [self.project(a), self.project(b)];
        match [self.pole_at(a), self.pole_at(b)] {
            [Some(v), None] => [[to[0], v], to],
            [None, Some(v)] => [from, [from[0], v]],
            _ => [from, align(to, from, self.periodic)],
        }
    }

    /// The height of the pole that a point is, to a file's last digits.
    fn pole_at(&self, p: [f64; 3]) -> Option<f64> {
        const DIGITS_MM: f64 = 1e-10;
        let pole = match self.surface {
            Surface::Sphere(_) => 0.25,
            Surface::Cone(_) => 0.0,
            _ => return None,
        };
        let analytic = self.analytic();
        let d = std::array::from_fn(|i| p[i] - analytic.origin[i]);
        let [x, y, z] = analytic.frame.map(|axis| dot(d, axis));
        (libm::hypot(x, y) <= DIGITS_MM).then(|| libm::copysign(pole, z))
    }

    /// Whether every longitude denotes one point at this height: a pole of a
    /// sphere or the apex of a cone.
    pub(crate) fn pole(&self, v: f64) -> bool {
        match self.surface {
            Surface::Sphere(_) => v.abs().to_bits() == 0.25_f64.to_bits(),
            Surface::Cone(_) => v == 0.0,
            _ => false,
        }
    }

    pub(crate) fn canonical(&self, mut uv: Uv) -> Uv {
        for (x, periodic) in uv.iter_mut().zip(self.periodic) {
            if periodic {
                *x -= libm::floor(*x);
            }
            if *x == 0.0 {
                *x = 0.0;
            }
        }
        if self.pole(uv[1]) {
            uv[0] = 0.0;
        }
        if let Some(fixed) = &self.fixed
            && fixed.apex
            && Some(&uv[0]) == fixed.axes[0].last()
        {
            uv[1] = fixed.axes[1][0];
        }
        uv
    }

    pub(crate) fn evaluate(&self, uv: Uv, dec: &Decider) -> Result<[Ball; 3], Refusal> {
        let mut parameters = uv.map(|x| Ball::from_rational(&q(x), BITS));
        if let Some(turn) = &self.analytic().turn {
            parameters[0] = &parameters[0] * turn;
            if matches!(self.surface, Surface::Sphere(_) | Surface::Torus(_)) {
                parameters[1] = &parameters[1] * turn;
            }
        }
        self.surface.evaluate(&parameters[0], &parameters[1], dec)
    }

    pub(crate) fn filtered_normal(&self, uv: Uv) -> Option<([Interval; 3], Interval)> {
        self.analytic().evaluator.normal(&self.surface, uv)
    }

    /// Whether the outward interval filter puts this point outside a proved
    /// convex corner. An undecided point stays a candidate, so rounding can only
    /// keep a needless seed. `finish` still labels and certifies whatever remains.
    pub(crate) fn outside_corner(&self, uv: Uv, dec: &Decider) -> Result<bool, Refusal> {
        let Some(planes) = &self.corner_planes else {
            return Ok(false);
        };
        dec.check_deadline()?;
        let Some((normal, _)) = self.filtered_normal(self.canonical(uv)) else {
            return Ok(false);
        };
        Ok(planes.iter().any(|plane| {
            let product = plane[0] * normal[0] + plane[1] * normal[1] + plane[2] * normal[2];
            product.hi() < 0.0
        }))
    }

    /// Rounded definition samples for an explicitly unproved preview.
    pub(crate) fn preview_position(&self, uv: Uv, dec: &Decider) -> Result<[f64; 3], Refusal> {
        dec.check_deadline()?;
        if let Some(values) = self.analytic().evaluator.evaluate(&self.surface, uv) {
            return Ok(values.map(|value| value.mid()));
        }
        position(&self.evaluate(uv, dec)?)
    }

    pub(crate) fn sample(
        &self,
        uv: Uv,
        boundary: Option<[f64; 3]>,
        tolerance: &Rational,
        dec: &Decider,
    ) -> Result<([f64; 3], Rational), Refusal> {
        dec.check_deadline()?;
        if let Some(values) = self.analytic().evaluator.evaluate(&self.surface, uv) {
            let position = boundary.unwrap_or_else(|| values.map(|v| v.mid()));
            let deltas = std::array::from_fn::<_, 3, _>(|i| {
                catallax_numbers::Interval::point(position[i]).unwrap() - values[i]
            });
            let error = deltas
                .iter()
                .all(catallax_numbers::Interval::is_finite)
                .then(|| {
                    deltas.iter().fold(Rational::zero(), |sum, delta| {
                        sum + q(delta.lo().abs().max(delta.hi().abs()))
                    })
                });
            if let Some(error) = error
                && error <= tolerance.mul_pow2(-4)
            {
                return Ok((position, error));
            }
        }
        let balls = self.evaluate(uv, dec)?;
        let position = match boundary {
            Some(position) => position,
            None => position(&balls)?,
        };
        let error = residual(&position, &balls);
        Ok((position, error))
    }

    /// Euclidean upper bounds on S_uu, S_uv and S_vv in this chart.
    pub(crate) fn hessian(
        &self,
        vmax: f64,
        dec: &Decider,
    ) -> Result<Cow<'_, [Rational; 3]>, Refusal> {
        if self.hessian.get().is_none() {
            let bounds = self.build_hessian(1.0, dec)?;
            let _ = self.hessian.set(bounds);
        }
        let bounds = self.hessian.get().unwrap();
        if matches!(self.surface, Surface::Cone(_)) {
            Ok(Cow::Owned([
                &bounds[0] * &q(vmax.abs()),
                bounds[1].clone(),
                bounds[2].clone(),
            ]))
        } else {
            Ok(Cow::Borrowed(bounds))
        }
    }

    fn build_hessian(&self, vmax: f64, dec: &Decider) -> Result<[Rational; 3], Refusal> {
        if matches!(self.surface, Surface::Plane(_)) {
            return Ok(std::array::from_fn(|_| Rational::zero()));
        }
        let tau = self.analytic().turn.as_ref().unwrap().hi();
        let tau2 = &tau * &tau;
        let zero = Rational::zero();
        let upper = |value: &Real| -> Result<Rational, Refusal> {
            if let Some(value) = value.rational_ref() {
                return Ok(value.clone());
            }
            Ok(dec.enclose_at(value, BITS)?.hi())
        };
        Ok(match &self.surface {
            Surface::Plane(_) => [zero.clone(), zero.clone(), zero],
            Surface::Cylinder(s) => [&upper(&s.radius())? * &tau2, zero.clone(), zero],
            Surface::EllipticCylinder(s) => {
                [&upper(&s.major_sq.sqrt())? * &tau2, zero.clone(), zero]
            }
            Surface::Cone(s) => {
                let slope = upper(&s.slope)?;
                [&(&slope * &q(vmax.abs())) * &tau2, &slope * &tau, zero]
            }
            Surface::Sphere(s) => {
                let radius = upper(&s.radius)?;
                std::array::from_fn(|_| &radius * &tau2)
            }
            Surface::Torus(s) => {
                let minor = &upper(&s.minor)? * &tau2;
                [
                    &upper(&(&s.major + &s.minor))? * &tau2,
                    minor.clone(),
                    minor,
                ]
            }
            _ => unreachable!(),
        })
    }

    /// Decides the existing edge UV guard, with exact fallback at the threshold.
    pub(crate) fn edge_chord_within(
        &self,
        uvs: &[Uv; 3],
        tolerance: &Rational,
        dec: &Decider,
    ) -> Result<bool, Refusal> {
        let ranges: [[f64; 2]; 2] = std::array::from_fn(|i| {
            [
                uvs.iter().map(|uv| uv[i]).fold(f64::INFINITY, f64::min),
                uvs.iter().map(|uv| uv[i]).fold(f64::NEG_INFINITY, f64::max),
            ]
        });
        let vmax = ranges[1][0].abs().max(ranges[1][1].abs());
        let hessian = self.hessian(vmax, dec)?;
        let filtered = if matches!(self.surface, Surface::Cone(_)) {
            hessian.each_ref().map(Interval::from_rational)
        } else {
            *self
                .filtered_hessian
                .get_or_init(|| hessian.each_ref().map(Interval::from_rational))
        };
        let bound = filtered_chord_bound(uvs, &filtered);
        let limit = Interval::from_rational(tolerance);
        if bound.is_finite() {
            if bound.hi() <= limit.lo() {
                return Ok(true);
            }
            if bound.lo() > limit.hi() {
                return Ok(false);
            }
        }
        // The face owns the immutable definition. Binary64 endpoint bits and
        // the exact threshold identify every remaining input, including cone height.
        let [u, v] = ranges.map(key);
        let cache_key = ([u[0], u[1], v[0], v[1]], tolerance.clone());
        if let Some(&result) = self.guards.borrow().get(&cache_key) {
            return Ok(result);
        }
        let result = chord_bound(uvs, &hessian) <= *tolerance;
        self.guards.borrow_mut().insert(cache_key, result);
        Ok(result)
    }
}

pub(crate) fn align(mut b: Uv, a: Uv, periodic: [bool; 2]) -> Uv {
    for i in 0..2 {
        if periodic[i] {
            b[i] += libm::round(a[i] - b[i]);
        }
    }
    b
}

pub(crate) fn quantize_turn(turn: f64) -> f64 {
    const SAMPLES_PER_TURN: f64 = (1_u64 << 48) as f64;
    libm::round(turn * SAMPLES_PER_TURN) / SAMPLES_PER_TURN
}

pub(crate) fn filtered_chord_bound(uvs: &[Uv], hessian: &[Interval; 3]) -> Interval {
    let [u, v] = std::array::from_fn::<_, 2, _>(|i| {
        let lo = uvs.iter().map(|uv| uv[i]).fold(f64::INFINITY, f64::min);
        let hi = uvs.iter().map(|uv| uv[i]).fold(f64::NEG_INFINITY, f64::max);
        Interval::point(hi).unwrap() - Interval::point(lo).unwrap()
    });
    catallax_shapes::tessellation::chord_bound_interval([u, v], hessian)
}

/// Taylor's theorem bounds interpolation error by half a Hessian-weighted
/// variance. Each parameter variance is at most its squared range / 4;
/// Cauchy-Schwarz bounds the mixed term. Endpoint residuals interpolate convexly.
pub(crate) fn chord_bound(uvs: &[Uv], hessian: &[Rational; 3]) -> Rational {
    let span: [Rational; 2] = std::array::from_fn(|i| {
        let lo = uvs.iter().map(|uv| uv[i]).fold(f64::INFINITY, f64::min);
        let hi = uvs.iter().map(|uv| uv[i]).fold(f64::NEG_INFINITY, f64::max);
        q(hi) - q(lo)
    });
    catallax_shapes::tessellation::chord_bound(span.each_ref(), hessian)
}

/// Strict UV orientation; an inconclusive filter retains the rational predicate.
pub(crate) fn positive_turn(a: Uv, b: Uv, c: Uv) -> bool {
    let [p, q, r] = [a, b, c].map(|uv| uv.map(|x| Interval::point(x).unwrap()));
    let determinant = (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]);
    if determinant.is_finite() {
        if determinant.lo() > 0.0 {
            return true;
        }
        if determinant.hi() <= 0.0 {
            return false;
        }
    }
    let [p, q, r] = [a, b, c].map(|uv| uv.map(self::q));
    (&q[0] - &p[0]) * (&r[1] - &p[1]) - (&q[1] - &p[1]) * (&r[0] - &p[0]) > Rational::zero()
}

pub(crate) fn key(uv: Uv) -> [u64; 2] {
    uv.map(|value| if value == 0.0 { 0 } else { value.to_bits() })
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{Cone, Point3};

    /// A corner a file's rounding beside a cone's point has some longitude by
    /// chance. Its rulings still come to it along their own.
    #[test]
    fn a_chord_to_a_cones_point_keeps_the_longitude_of_its_other_end() {
        let axis = |x: i64, y: i64, z: i64| Vector3::new(x.into(), y.into(), z.into());
        let cone = Surface::Cone(Cone {
            apex: Point3::origin(),
            axis: axis(0, 0, 1),
            slope: 1.into(),
            ref_dir: axis(1, 0, 0),
        });
        let chart = Chart::new(&cone, &Decider::default()).unwrap();
        let tip = [6e-12, 3e-12, 7e-12];
        for base in [[2.0, 0.0, 2.0], [-1.2, 1.6, 2.0]] {
            let [from, to] = chart.chord(base, tip);
            assert_eq!([from[0], 0.0].map(f64::to_bits), to.map(f64::to_bits));
            assert_eq!(chart.chord(tip, base), [to, from]);
        }
    }
}
