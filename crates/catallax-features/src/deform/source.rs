//! The geometry a warp reads: every surface and curve a numerical definition
//! can hold, as a binary64 copy that proposes fits and as interval power
//! series that enclose it for the proof.
//!
//! The analytic charts are written out from `Surface::evaluate`:
//! `origin + c1 e1 + c2 e2 + c3 e3` in the frame of the reference
//! direction, the axis crossed with it and the axis, with the coefficients
//! each kind gives. A spline is read through de Boor's recurrence on its
//! exact knots, one polynomial piece at a time.

use super::jet::{I, Jet, Jet3, Shape, is_zero, one, point, rational, zero};
use super::{BITS, V, add, scale};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal};
use catallax_shapes::binary64::{Frame, Net, Round, Strand, Tube};
use catallax_shapes::{BSplineCurve, BSplineSurface, Curve, Plane, Point3, Surface, Vector3};

/// A vector as the binary64 value that proposes and the intervals that hold it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Pair3 {
    pub mid: V,
    pub bound: [I; 3],
}

impl Pair3 {
    fn of(balls: &[Ball; 3]) -> Self {
        Self {
            mid: balls.each_ref().map(|b| b.mid().to_f64_nearest()),
            bound: balls.each_ref().map(Ball::to_interval),
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Pair {
    mid: f64,
    bound: I,
}

fn enclose(value: &Real, dec: &Decider) -> Result<Ball, Refusal> {
    dec.enclose_at(value, BITS)
}

fn pair(value: &Real, dec: &Decider) -> Result<Pair, Refusal> {
    let ball = enclose(value, dec)?;
    Ok(Pair {
        mid: ball.mid().to_f64_nearest(),
        bound: ball.to_interval(),
    })
}

fn point_balls(p: &Point3, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        enclose(&p.x, dec)?,
        enclose(&p.y, dec)?,
        enclose(&p.z, dec)?,
    ])
}

fn unit(v: &Vector3, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    let length = v.norm_squared().sqrt();
    Ok([
        enclose(&(&v.x / &length), dec)?,
        enclose(&(&v.y / &length), dec)?,
        enclose(&(&v.z / &length), dec)?,
    ])
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ChartKind {
    /// `[u, v, 0]`.
    Plane,
    /// `[a cos u, b sin u, v]`: a circular cylinder has `a = b`.
    Cylinder,
    /// `[a v cos u, a v sin u, v]`.
    Cone,
    /// `[a cos v cos u, a cos v sin u, a sin v]`.
    Sphere,
    /// `[(a + b cos v) cos u, (a + b cos v) sin u, b sin v]`.
    Torus,
}

/// An analytic chart.
#[derive(Clone, Debug)]
pub(super) struct Chart {
    kind: ChartKind,
    origin: Pair3,
    frame: [Pair3; 3],
    scalars: [Pair; 2],
}

impl Chart {
    /// The chart of an analytic surface, or `None` for a spline.
    fn new(surface: &Surface, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        if let Surface::Plane(_) = surface {
            // The plane's own evaluator, as the first build read it, so a
            // planar face keeps the samples it had.
            let at = Ball::from_rational(&Rational::zero(), BITS);
            let origin = Pair3::of(&surface.evaluate(&at, &at, dec)?);
            let [x, y] = surface.derivatives(&at, &at, dec)?;
            let none = Pair3 {
                mid: [0.0; 3],
                bound: [zero(); 3],
            };
            let unused = Pair {
                mid: 0.0,
                bound: zero(),
            };
            return Ok(Some(Self {
                kind: ChartKind::Plane,
                origin,
                frame: [Pair3::of(&x), Pair3::of(&y), none],
                scalars: [unused; 2],
            }));
        }
        let (kind, origin, axis, reference, scalars) = match surface {
            Surface::Cylinder(s) => {
                let radius = s.radius();
                (
                    ChartKind::Cylinder,
                    &s.origin,
                    &s.axis,
                    &s.ref_dir,
                    [radius.clone(), radius],
                )
            }
            Surface::EllipticCylinder(s) => (
                ChartKind::Cylinder,
                &s.origin,
                &s.axis,
                &s.major_dir,
                [s.major_sq.sqrt(), s.minor_sq.sqrt()],
            ),
            Surface::Cone(s) => (
                ChartKind::Cone,
                &s.apex,
                &s.axis,
                &s.ref_dir,
                [s.slope.clone(), s.slope.clone()],
            ),
            Surface::Sphere(s) => (
                ChartKind::Sphere,
                &s.center,
                &s.axis,
                &s.ref_dir,
                [s.radius.clone(), s.radius.clone()],
            ),
            Surface::Torus(s) => (
                ChartKind::Torus,
                &s.center,
                &s.axis,
                &s.ref_dir,
                [s.major.clone(), s.minor.clone()],
            ),
            Surface::TorusSheet(s) => (
                ChartKind::Torus,
                &s.center,
                &s.axis,
                &s.ref_dir,
                [s.major.clone(), s.minor.clone()],
            ),
            _ => return Ok(None),
        };
        dec.charge_work(16)?;
        Ok(Some(Self {
            kind,
            origin: Pair3::of(&point_balls(origin, dec)?),
            frame: [
                Pair3::of(&unit(reference, dec)?),
                Pair3::of(&unit(&axis.cross(reference), dec)?),
                Pair3::of(&unit(axis, dec)?),
            ],
            scalars: [pair(&scalars[0], dec)?, pair(&scalars[1], dec)?],
        }))
    }

    fn point(&self, [u, v]: [f64; 2]) -> V {
        let [a, b] = self.scalars.map(|k| k.mid);
        let round = match self.kind {
            ChartKind::Plane => Round::Plane,
            ChartKind::Cylinder => Round::EllipticCylinder([a, b]),
            ChartKind::Cone => Round::Cone { r: 0.0, slope: a },
            ChartKind::Sphere => Round::Sphere(a),
            ChartKind::Torus => Round::Torus {
                major: a,
                minor: b,
                tube: Tube::Whole,
            },
        };
        let [x, y, z] = [0, 1, 2].map(|i| self.frame[i].mid);
        let frame = Frame {
            o: self.origin.mid,
            x,
            y,
            z,
        };
        round.jet(&frame, [u, v]).p
    }

    fn jet(&self, u: &Jet, v: &Jet) -> Jet3 {
        let [a, b] = self.scalars.map(|k| k.bound);
        let c: Jet3 = match self.kind {
            ChartKind::Plane => [u.clone(), v.clone(), Jet::constant(u.shape(), zero())],
            ChartKind::Cylinder => {
                let (sin, cos) = u.sin_cos();
                [cos.scale(a), sin.scale(b), v.clone()]
            }
            ChartKind::Cone => {
                let (sin, cos) = u.sin_cos();
                let radial = v.scale(a);
                [radial.mul(&cos), radial.mul(&sin), v.clone()]
            }
            ChartKind::Sphere => {
                let (sin, cos) = u.sin_cos();
                let (sin_v, cos_v) = v.sin_cos();
                let radial = cos_v.scale(a);
                [radial.mul(&cos), radial.mul(&sin), sin_v.scale(a)]
            }
            ChartKind::Torus => {
                let (sin, cos) = u.sin_cos();
                let (sin_v, cos_v) = v.sin_cos();
                let radial = cos_v.scale(b).offset(a);
                [radial.mul(&cos), radial.mul(&sin), sin_v.scale(b)]
            }
        };
        std::array::from_fn(|i| {
            c[0].scale(self.frame[0].bound[i])
                .add(&c[1].scale(self.frame[1].bound[i]))
                .add(&c[2].scale(self.frame[2].bound[i]))
                .offset(self.origin.bound[i])
        })
    }

    /// The plane coordinates of a point, for a plane chart: its frame is
    /// orthonormal, so these are the chart's own u and v.
    fn plane_coordinates(&self, p: V) -> [f64; 2] {
        let d = super::sub(p, self.origin.mid);
        [
            super::dot(d, self.frame[0].mid),
            super::dot(d, self.frame[1].mid),
        ]
    }
}

/// How smooth a spline source is across one of its interior knots, which
/// decides the knot the fit gets there.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Join {
    /// C2 or better: a single knot.
    Smooth,
    /// C1: a double knot, and the first derivative interpolated.
    Hermite,
    /// C0: separate pieces.
    Break,
}

fn join(degree: usize, multiplicity: usize) -> Join {
    match degree.saturating_sub(multiplicity) {
        0 => Join::Break,
        1 => Join::Hermite,
        _ => Join::Smooth,
    }
}

/// The distinct knots strictly inside `range`, each with its join.
fn breaks(degree: usize, knots: &[Rational], range: [&Rational; 2]) -> Vec<(Rational, Join)> {
    let mut out: Vec<(Rational, usize)> = Vec::new();
    for knot in knots {
        if knot <= range[0] || knot >= range[1] {
            continue;
        }
        match out.last_mut() {
            Some((last, count)) if last == knot => *count += 1,
            _ => out.push((knot.clone(), 1)),
        }
    }
    out.into_iter()
        .map(|(knot, count)| (knot, join(degree, count)))
        .collect()
}

/// The index `k` of the nonempty span `knots[k] <= at < knots[k + 1]`, or
/// the last one for the end of the domain.
fn span(degree: usize, count: usize, knots: &[Rational], at: f64) -> usize {
    let at = Rational::from_f64_exact(at).unwrap_or_else(Rational::zero);
    let mut index = degree;
    while index + 1 < count && knots[index + 1] <= at {
        catallax_numbers::tick();
        index += 1;
    }
    index
}

/// One polynomial piece of a spline in homogeneous coordinates, about a
/// centre: entry `i * dims[1] + j` holds the coefficients of `a^i b^j`.
type Piece = Vec<[I; 4]>;

/// `before + (alpha[0] + alpha[1] x) (current - before)`, where `x` is the
/// increment along `axis`. The difference is one degree under the piece's
/// own along that axis, so the product stays inside `dims`.
fn blend(before: &Piece, current: &Piece, alpha: [I; 2], axis: usize, dims: [usize; 2]) -> Piece {
    let mut out = before.clone();
    for i in 0..dims[0] {
        for j in 0..dims[1] {
            let at = i * dims[1] + j;
            let raised = if axis == 0 {
                (i + 1 < dims[0]).then(|| at + dims[1])
            } else {
                (j + 1 < dims[1]).then(|| at + 1)
            };
            for c in 0..4 {
                let step = current[at][c] - before[at][c];
                if is_zero(&step) {
                    continue;
                }
                out[at][c] = out[at][c] + alpha[0] * step;
                if let Some(raised) = raised {
                    out[raised][c] = out[raised][c] + alpha[1] * step;
                }
            }
        }
    }
    out
}

/// De Boor's recurrence at span `k` along one axis, on polynomials about
/// `centre`: `d` holds the `degree + 1` controls of the span. The parameter
/// is `centre` plus the increment, so nothing wide enters: the result is
/// the span's own polynomial, with only rounding in its coefficients.
fn de_boor(
    degree: usize,
    knots: &[I],
    k: usize,
    centre: f64,
    axis: usize,
    dims: [usize; 2],
    mut d: Vec<Piece>,
) -> Piece {
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            let low = knots[j + k - degree];
            let high = knots[j + 1 + k - r];
            let inverse = one() / (high - low);
            let alpha = [(point(centre) - low) * inverse, inverse];
            d[j] = blend(&d[j - 1], &d[j], alpha, axis, dims);
        }
    }
    d.pop().expect("a span has a control")
}

fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |value, i| value * (n - i) as f64 / (i + 1) as f64)
}

/// The series of a polynomial piece at seeds other than its centre: the
/// Taylor shift `a = (seed - centre) + a'`. Over a cell the coefficients
/// spread by the cell's width times the next derivative, which is as tight
/// as an interval of that width allows; de Boor's recurrence on a wide
/// parameter loses the cancellation between neighbouring controls.
fn shifted(
    piece: &Piece,
    dims: [usize; 2],
    centre: [f64; 2],
    shape: Shape,
    seeds: [I; 2],
) -> [Jet; 4] {
    let powers = |delta: I, count: usize| {
        let mut out = vec![one(); count];
        for i in 1..count {
            out[i] = out[i - 1] * delta;
        }
        out
    };
    let du = powers(seeds[0] - point(centre[0]), dims[0]);
    let dv = powers(seeds[1] - point(centre[1]), dims[1]);
    std::array::from_fn(|c| {
        Jet::from_coefficients(shape, |k, l| {
            let mut sum = zero();
            for i in k..dims[0] {
                for j in l..dims[1] {
                    let term = piece[i * dims[1] + j][c];
                    if is_zero(&term) {
                        continue;
                    }
                    let count = point(binomial(i, k) * binomial(j, l));
                    sum = sum + term * count * du[i - k] * dv[j - l];
                }
            }
            sum
        })
    })
}

/// The point of homogeneous series, or `None` where the weight is not
/// known to keep off zero.
fn project(rational: bool, [x, y, z, w]: [Jet; 4]) -> Option<Jet3> {
    if !rational {
        return Some([x, y, z]);
    }
    let inverse = w.recip()?;
    Some([x.mul(&inverse), y.mul(&inverse), z.mul(&inverse)])
}

fn constant(dims: [usize; 2], control: [I; 4]) -> Piece {
    let mut piece = vec![[zero(); 4]; dims[0] * dims[1]];
    piece[0] = control;
    piece
}

/// A tensor-product spline as intervals: homogeneous controls, u-major.
#[derive(Debug)]
pub(super) struct SplineSurface {
    degrees: [usize; 2],
    knots: [Vec<Rational>; 2],
    bounds: [Vec<I>; 2],
    count: [usize; 2],
    controls: Vec<[I; 4]>,
    rational: bool,
}

impl SplineSurface {
    fn of(source: &BSplineSurface, dec: &mut Decider) -> Result<Self, Refusal> {
        let unit = Rational::one();
        let mut rational_weights = false;
        let mut controls = Vec::with_capacity(source.controls().len());
        dec.charge_work(4 * source.controls().len() as u64)?;
        for (p, w) in source.controls().iter().zip(source.weights()) {
            rational_weights |= w.rational_ref() != Some(&unit);
            let w = enclose(w, dec)?.to_interval();
            let [x, y, z] = point_balls(p, dec)?.each_ref().map(Ball::to_interval);
            controls.push([x * w, y * w, z * w, w]);
        }
        let knots = source.knots().map(<[Rational]>::to_vec);
        Ok(Self {
            degrees: source.degrees(),
            bounds: knots
                .each_ref()
                .map(|row| row.iter().map(rational).collect()),
            knots,
            count: source.control_count(),
            controls,
            rational: rational_weights,
        })
    }

    /// A fitted bicubic from its knots and its rows of controls.
    pub(super) fn fitted(knots: [Vec<Rational>; 2], controls: &[Vec<V>]) -> Self {
        let count = [controls.len(), controls[0].len()];
        Self {
            degrees: std::array::from_fn(|axis| knots[axis].len() - count[axis] - 1),
            bounds: knots
                .each_ref()
                .map(|row| row.iter().map(rational).collect()),
            knots,
            count,
            controls: controls
                .iter()
                .flatten()
                .map(|p| [point(p[0]), point(p[1]), point(p[2]), one()])
                .collect(),
            rational: false,
        }
    }

    /// The series of the piece that holds `at`, at the seeds of the two
    /// variables `u` and `v`, or `None` where the weight is not known to
    /// keep off zero.
    pub(super) fn jet(&self, u: &Jet, v: &Jet, at: [f64; 2]) -> Option<Jet3> {
        let [p, q] = self.degrees;
        let dims = [p + 1, q + 1];
        let ku = span(p, self.count[0], &self.knots[0], at[0]);
        let kv = span(q, self.count[1], &self.knots[1], at[1]);
        let mut columns = Vec::with_capacity(q + 1);
        for j in 0..=q {
            let rows = (0..=p)
                .map(|i| {
                    constant(
                        dims,
                        self.controls[(ku - p + i) * self.count[1] + (kv - q + j)],
                    )
                })
                .collect();
            columns.push(de_boor(p, &self.bounds[0], ku, at[0], 0, dims, rows));
        }
        let piece = de_boor(q, &self.bounds[1], kv, at[1], 1, dims, columns);
        let seeds = [u.coefficient(0, 0), v.coefficient(0, 0)];
        project(self.rational, shifted(&piece, dims, at, u.shape(), seeds))
    }
}

/// A spline curve as intervals: homogeneous controls.
#[derive(Debug)]
pub(super) struct SplineCurve {
    degree: usize,
    knots: Vec<Rational>,
    bounds: Vec<I>,
    controls: Vec<[I; 4]>,
    rational: bool,
}

impl SplineCurve {
    pub(super) fn of(source: &BSplineCurve, dec: &mut Decider) -> Result<Self, Refusal> {
        let unit = Rational::one();
        let mut rational_weights = false;
        let mut controls = Vec::with_capacity(source.control_count());
        dec.charge_work(4 * source.control_count() as u64)?;
        for (p, w) in source.controls().zip(source.weights()) {
            rational_weights |= w.rational_ref() != Some(&unit);
            let w = enclose(w, dec)?.to_interval();
            let [x, y, z] = point_balls(p, dec)?.each_ref().map(Ball::to_interval);
            controls.push([x * w, y * w, z * w, w]);
        }
        Ok(Self {
            degree: source.degree(),
            knots: source.knots().to_vec(),
            bounds: source.knots().iter().map(rational).collect(),
            controls,
            rational: rational_weights,
        })
    }

    /// The distinct knots strictly inside a parameter range.
    pub(super) fn knots_inside(&self, range: [&Rational; 2]) -> Vec<Rational> {
        breaks(self.degree, &self.knots, range)
            .into_iter()
            .map(|(knot, _)| knot)
            .collect()
    }

    /// A fitted spline from its knots and controls.
    pub(super) fn fitted(knots: Vec<Rational>, controls: &[V]) -> Self {
        Self {
            degree: knots.len() - controls.len() - 1,
            bounds: knots.iter().map(rational).collect(),
            knots,
            controls: controls
                .iter()
                .map(|p| [point(p[0]), point(p[1]), point(p[2]), one()])
                .collect(),
            rational: false,
        }
    }

    /// The series of the piece that holds `at`, at the seed of the
    /// variable `t`.
    pub(super) fn jet(&self, t: &Jet, at: f64) -> Option<Jet3> {
        let dims = [self.degree + 1, 1];
        let k = span(self.degree, self.controls.len(), &self.knots, at);
        let d = (0..=self.degree)
            .map(|i| constant(dims, self.controls[k - self.degree + i]))
            .collect();
        let piece = de_boor(self.degree, &self.bounds, k, at, 0, dims, d);
        let seeds = [t.coefficient(0, 0), zero()];
        project(
            self.rational,
            shifted(&piece, dims, [at, 0.0], t.shape(), seeds),
        )
    }
}

/// A source face's surface.
pub(super) enum SurfaceSource {
    Chart(Box<Chart>),
    Spline {
        bounds: Box<SplineSurface>,
        copy: Box<Net>,
    },
}

impl SurfaceSource {
    pub(super) fn new(surface: &Surface, dec: &mut Decider) -> Result<Self, Refusal> {
        if let Some(chart) = Chart::new(surface, dec)? {
            return Ok(Self::Chart(Box::new(chart)));
        }
        let Surface::BSpline(support) = surface else {
            return Err(Refusal::new(
                "deform.unsupported-face",
                "the surface has neither an analytic chart nor a spline carrier",
            ));
        };
        let carrier = support.carrier();
        Ok(Self::Spline {
            bounds: Box::new(SplineSurface::of(carrier, dec)?),
            copy: Box::new(Net::read(carrier, dec)?),
        })
    }

    pub(super) fn is_plane(&self) -> bool {
        matches!(self, Self::Chart(chart) if chart.kind == ChartKind::Plane)
    }

    /// Whether the surface is an analytic chart, with no knots.
    pub(super) fn is_chart(&self) -> bool {
        matches!(self, Self::Chart(_))
    }

    /// The series of an analytic chart along a curve in its parameters,
    /// given as the series `u` and `v` of the curve's own variable.
    /// `None` for a spline, whose pieces a curve can cross.
    pub(super) fn along(&self, u: &Jet, v: &Jet) -> Option<Jet3> {
        match self {
            Self::Chart(chart) => Some(chart.jet(u, v)),
            Self::Spline { .. } => None,
        }
    }

    /// The plane coordinates of a point on a planar source.
    pub(super) fn plane_coordinates(&self, p: V) -> Option<[f64; 2]> {
        match self {
            Self::Chart(chart) if chart.kind == ChartKind::Plane => {
                Some(chart.plane_coordinates(p))
            }
            _ => None,
        }
    }

    /// The exact parameter domain of a spline source.
    pub(super) fn domain(&self) -> Option<[[Rational; 2]; 2]> {
        let Self::Spline { bounds, .. } = self else {
            return None;
        };
        Some(std::array::from_fn(|axis| {
            let knots = &bounds.knots[axis];
            [
                knots[bounds.degrees[axis]].clone(),
                knots[bounds.count[axis]].clone(),
            ]
        }))
    }

    /// The source's knots strictly inside a range of one parameter.
    pub(super) fn breaks(&self, axis: usize, range: [&Rational; 2]) -> Vec<(Rational, Join)> {
        match self {
            Self::Chart(_) => Vec::new(),
            Self::Spline { bounds, .. } => breaks(bounds.degrees[axis], &bounds.knots[axis], range),
        }
    }

    pub(super) fn point(&self, uv: [f64; 2]) -> V {
        match self {
            Self::Chart(chart) => chart.point(uv),
            Self::Spline { copy, .. } => copy.point(uv),
        }
    }

    /// The series of the source at `u` and `v`; `at` names the polynomial
    /// piece of a spline.
    pub(super) fn jet(&self, u: &Jet, v: &Jet, at: [f64; 2]) -> Option<Jet3> {
        match self {
            Self::Chart(chart) => Some(chart.jet(u, v)),
            Self::Spline { bounds, .. } => bounds.jet(u, v, at),
        }
    }
}

/// A source edge's curve.
pub(super) enum CurveSource {
    Line {
        origin: Pair3,
        dir: Pair3,
    },
    /// A circle or an ellipse.
    Round {
        center: [I; 3],
        /// The two radius vectors, a quarter turn apart.
        x: [I; 3],
        y: [I; 3],
        /// The three in binary64.
        copy: [V; 3],
    },
    Spline {
        bounds: SplineCurve,
        copy: Strand,
    },
}

impl CurveSource {
    /// The source of a retained edge curve, or `None` for a kind a
    /// numerical definition does not hold.
    pub(super) fn new(curve: &Curve, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        Ok(Some(match curve {
            Curve::Line(line) => {
                let dir = [
                    enclose(&line.dir.x, dec)?,
                    enclose(&line.dir.y, dec)?,
                    enclose(&line.dir.z, dec)?,
                ];
                Self::Line {
                    origin: Pair3::of(&point_balls(&line.origin, dec)?),
                    dir: Pair3::of(&dir),
                }
            }
            Curve::Circle(circle) => Self::round(
                [&circle.normal, &circle.ref_dir],
                &circle.center,
                [&circle.radius_sq; 2],
                dec,
            )?,
            Curve::Ellipse(ellipse) => Self::round(
                [&ellipse.normal, &ellipse.major_dir],
                &ellipse.center,
                [&ellipse.major_sq, &ellipse.minor_sq],
                dec,
            )?,
            Curve::BSpline(spline) => Self::Spline {
                bounds: SplineCurve::of(spline, dec)?,
                copy: Strand::read(spline, dec)?,
            },
            _ => return Ok(None),
        }))
    }

    /// A circle or an ellipse by its normal and first direction and the squares of its
    /// halves. Its frame is the frame of its plane, as the embedding reads it.
    fn round(
        [normal, first]: [&Vector3; 2],
        center: &Point3,
        squares: [&Real; 2],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let plane = Surface::Plane(Plane {
            origin: center.clone(),
            normal: normal.clone(),
            ref_dir: first.clone(),
        });
        let at = Ball::from_rational(&Rational::zero(), BITS);
        let [x, y] = plane.derivatives(&at, &at, dec)?;
        let [a, b] = squares.map(|square| enclose(&square.sqrt(), dec));
        let (a, b) = (a?.to_interval(), b?.to_interval());
        let center = point_balls(center, dec)?.each_ref().map(Ball::to_interval);
        let x = x.each_ref().map(|part| part.to_interval() * a);
        let y = y.each_ref().map(|part| part.to_interval() * b);
        let copy = [center, x, y].map(|part| part.map(|x| 0.5 * (x.lo() + x.hi())));
        Ok(Self::Round { center, x, y, copy })
    }

    pub(super) fn is_line(&self) -> bool {
        matches!(self, Self::Line { .. })
    }

    /// The degree of the fit of this curve's warp: quintic for a circle
    /// or an ellipse, which follows a turn in an eighth of the spans a cubic needs, and
    /// cubic for a line and for a spline, as in the first build. Faces stay
    /// cubic: the chart admission and the STEP writer cost about forty times
    /// more for a quintic cell, which is more than the cells it saves.
    pub(super) fn fit_degree(&self) -> usize {
        match self {
            Self::Round { .. } => 5,
            _ => 3,
        }
    }

    /// The source's knots strictly inside a parameter range.
    pub(super) fn breaks(&self, range: [&Rational; 2]) -> Vec<(Rational, Join)> {
        match self {
            Self::Spline { bounds, .. } => breaks(bounds.degree, &bounds.knots, range),
            _ => Vec::new(),
        }
    }

    pub(super) fn point(&self, t: f64) -> V {
        match self {
            Self::Line { origin, dir } => add(origin.mid, scale(dir.mid, t)),
            Self::Round {
                copy: [center, x, y],
                ..
            } => {
                let (sin, cos) = libm::sincos(t);
                add(*center, add(scale(*x, cos), scale(*y, sin)))
            }
            Self::Spline { copy, .. } => copy.point(t),
        }
    }

    pub(super) fn jet(&self, t: &Jet, at: f64) -> Option<Jet3> {
        match self {
            Self::Line { origin, dir } => Some(std::array::from_fn(|i| {
                t.scale(dir.bound[i]).offset(origin.bound[i])
            })),
            Self::Round { center, x, y, .. } => {
                let (sin, cos) = t.sin_cos();
                Some(std::array::from_fn(|i| {
                    cos.scale(x[i]).add(&sin.scale(y[i])).offset(center[i])
                }))
            }
            Self::Spline { bounds, .. } => bounds.jet(t, at),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deform::jet::{between, point};
    use catallax_shapes::{
        Circle, Cone, Cylinder, Ellipse, EllipticCylinder, Sphere, Torus, TorusSheet,
    };

    fn real(value: f64) -> Real {
        Rational::from_f64_exact(value).unwrap().into()
    }

    fn ball(value: f64) -> Ball {
        Ball::from_rational(&Rational::from_f64_exact(value).unwrap(), BITS)
    }

    /// The interval is tight and holds the ball's middle.
    fn holds(found: I, want: &Ball) -> bool {
        let want = want.mid().to_f64_nearest();
        found.lo() <= want + 1e-12 && want - 1e-12 <= found.hi() && found.width() <= 1e-9
    }

    /// Every analytic chart is written out here from the kernel's
    /// evaluator. This holds each against it: the binary64 point, and the
    /// value and both first derivatives of the series.
    #[test]
    fn every_chart_agrees_with_the_kernels_evaluator() {
        let dec = &mut Decider::default();
        let at = |x: f64, y: f64, z: f64| Point3::new(real(x), real(y), real(z));
        let along = |x: f64, y: f64, z: f64| Vector3::new(real(x), real(y), real(z));
        // An oblique frame whose directions are not unit: the axis and the
        // reference are orthogonal and three long.
        let axis = || along(1.0, 2.0, 2.0);
        let reference = || along(2.0, -2.0, 1.0);
        let origin = || at(1.5, -2.0, 0.75);
        let surfaces = [
            Surface::Plane(Plane {
                origin: origin(),
                normal: axis(),
                ref_dir: reference(),
            }),
            Surface::Cylinder(Cylinder {
                origin: origin(),
                axis: axis(),
                radius_sq: real(6.25),
                ref_dir: reference(),
            }),
            Surface::EllipticCylinder(EllipticCylinder {
                origin: origin(),
                axis: axis(),
                major_dir: reference(),
                major_sq: real(9.0),
                minor_sq: real(4.0),
            }),
            Surface::Cone(Cone {
                apex: origin(),
                axis: axis(),
                slope: real(0.5),
                ref_dir: reference(),
            }),
            Surface::Sphere(Sphere {
                center: origin(),
                radius: real(4.0),
                axis: axis(),
                ref_dir: reference(),
            }),
            Surface::Torus(Torus {
                center: origin(),
                axis: axis(),
                major: real(5.0),
                minor: real(1.5),
                ref_dir: reference(),
            }),
            Surface::TorusSheet(TorusSheet {
                center: origin(),
                axis: axis(),
                major: real(1.0),
                minor: real(3.0),
                ref_dir: reference(),
            }),
        ];
        let shape = Shape { u: 1, v: 1 };
        for surface in &surfaces {
            let source = SurfaceSource::new(surface, dec).unwrap();
            for uv in [[0.3, 0.7], [2.1, 0.4], [-1.2, 1.1], [5.0, 0.25]] {
                let (u, v) = (ball(uv[0]), ball(uv[1]));
                let want = surface.evaluate(&u, &v, dec).unwrap();
                let [du, dv] = surface.derivatives(&u, &v, dec).unwrap();
                let found = source.point(uv);
                let jet = source
                    .jet(
                        &Jet::variable(shape, 0, point(uv[0])),
                        &Jet::variable(shape, 1, point(uv[1])),
                        uv,
                    )
                    .unwrap();
                for c in 0..3 {
                    let value = want[c].mid().to_f64_nearest();
                    assert!(
                        (found[c] - value).abs() <= 1e-12,
                        "{:?} at {uv:?}",
                        surface.kind()
                    );
                    assert!(
                        holds(jet[c].coefficient(0, 0), &want[c]),
                        "{:?}",
                        surface.kind()
                    );
                    assert!(
                        holds(jet[c].coefficient(1, 0), &du[c]),
                        "{:?} du",
                        surface.kind()
                    );
                    assert!(
                        holds(jet[c].coefficient(0, 1), &dv[c]),
                        "{:?} dv",
                        surface.kind()
                    );
                }
            }
        }
    }

    /// A rational spline piece read at its centre agrees with the kernel's
    /// evaluator, and read over a cell it holds the series at every point
    /// of the cell.
    #[test]
    fn a_spline_piece_is_enclosed_over_a_cell() {
        let dec = &mut Decider::default();
        let knots = |values: &[i64]| {
            values
                .iter()
                .map(|k| Rational::from_i64(*k))
                .collect::<Vec<_>>()
        };
        let count = [4, 5];
        let mut controls = Vec::new();
        let mut weights = Vec::new();
        for i in 0..count[0] {
            for j in 0..count[1] {
                let (x, y) = (i as f64, j as f64);
                controls.push(Point3::new(
                    real(2.0 * x + 0.25 * y * y),
                    real(1.5 * y - 0.125 * x * x),
                    real(0.5 * x * y - 0.75 * x),
                ));
                weights.push(real(1.0 + 0.125 * ((i + 2 * j) % 3) as f64));
            }
        }
        let surface = BSplineSurface::new(
            [2, 3],
            [
                knots(&[0, 0, 0, 1, 2, 2, 2]),
                knots(&[0, 0, 0, 0, 1, 2, 2, 2, 2]),
            ],
            count,
            controls,
            weights,
            dec,
        )
        .unwrap();
        let bounds = SplineSurface::of(&surface, dec).unwrap();
        let shape = Shape { u: 2, v: 2 };
        let seeded = |u: I, v: I, piece: [f64; 2]| {
            bounds
                .jet(
                    &Jet::variable(shape, 0, u),
                    &Jet::variable(shape, 1, v),
                    piece,
                )
                .unwrap()
        };
        for cell in [[[0.0, 0.5], [1.0, 1.5]], [[1.25, 2.0], [0.0, 0.75]]] {
            let piece = [
                cell[0][0] / 2.0 + cell[0][1] / 2.0,
                cell[1][0] / 2.0 + cell[1][1] / 2.0,
            ];
            let over = seeded(
                between(cell[0][0], cell[0][1]),
                between(cell[1][0], cell[1][1]),
                piece,
            );
            for (s, t) in [(0.0, 0.0), (0.3, 0.9), (1.0, 0.45), (0.5, 0.5)] {
                let uv = [
                    cell[0][0] + s * (cell[0][1] - cell[0][0]),
                    cell[1][0] + t * (cell[1][1] - cell[1][0]),
                ];
                let here = seeded(point(uv[0]), point(uv[1]), piece);
                let want = surface.evaluate(&ball(uv[0]), &ball(uv[1]), dec).unwrap();
                let [du, dv] = surface
                    .derivatives(&ball(uv[0]), &ball(uv[1]), dec)
                    .unwrap();
                for c in 0..3 {
                    assert!(
                        holds(here[c].coefficient(0, 0), &want[c]),
                        "value at {uv:?}"
                    );
                    assert!(holds(here[c].coefficient(1, 0), &du[c]), "du at {uv:?}");
                    assert!(holds(here[c].coefficient(0, 1), &dv[c]), "dv at {uv:?}");
                    for i in 0..=2 {
                        for j in 0..=2 {
                            let (wide, tight) =
                                (over[c].coefficient(i, j), here[c].coefficient(i, j));
                            assert!(
                                wide.lo() <= tight.lo() && tight.hi() <= wide.hi(),
                                "{i} {j} at {uv:?}: {wide:?} does not hold {tight:?}"
                            );
                        }
                    }
                }
            }
        }
    }

    /// A circle and an ellipse on a frame that is not unit, against the kernel's evaluator.
    #[test]
    fn a_round_curve_agrees_with_the_kernels_evaluator() {
        let dec = &mut Decider::default();
        let center = Point3::new(real(1.5), real(-2.0), real(0.75));
        let along = |x: f64, y: f64, z: f64| Vector3::new(real(x), real(y), real(z));
        let (normal, first) = (along(1.0, 2.0, 2.0), along(2.0, -2.0, 1.0));
        let circle = Circle::new(
            center.clone(),
            normal.clone(),
            real(6.25),
            first.clone(),
            dec,
        );
        let ellipse = Ellipse::new(center, normal, first, real(9.0), real(2.25), dec);
        for curve in [
            Curve::Circle(circle.unwrap()),
            Curve::Ellipse(ellipse.unwrap()),
        ] {
            let source = CurveSource::new(&curve, dec).unwrap().unwrap();
            for t in [0.0, 0.7, 2.9, 5.5] {
                let want = curve.evaluate(&ball(t), dec).unwrap().unwrap();
                let found = source.point(t);
                let jet = source.jet(&Jet::variable(Shape { u: 1, v: 1 }, 0, point(t)), t);
                let jet = jet.unwrap();
                for i in 0..3 {
                    assert!((found[i] - want[i].mid().to_f64_nearest()).abs() <= 1e-12);
                    assert!(holds(jet[i].coefficient(0, 0), &want[i]), "{t} {i}");
                }
            }
        }
    }
}
