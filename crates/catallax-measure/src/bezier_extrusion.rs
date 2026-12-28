//! Walls over polynomial spans, with exact integration along the extrusion.
//!
//! Green's theorem turns an integral over the wall's chart into one along its
//! rails, each of the integral from the profile's own plane up to that rail.

use crate::integrate::{Builder, Expr, Polynomial, Program};
use crate::planar::{self, real_components as components, real_direction as direction};
use crate::surface::Property;
use catallax_numbers::{Decider, Outcome, Rational, Real, Refusal, StrictSign};
use catallax_shapes::{Curve, Point3, RPoint3, Vector3};
use catallax_topology::{BezierExtrusionWall, FaceId, Model, Sense};

type Vector<'a> = [Expr<'a>; 3];

fn evaluate<'a>(mut controls: Vec<Vector<'a>>, u: Expr<'a>, one: Expr<'a>) -> Vector<'a> {
    for count in (1..controls.len()).rev() {
        for i in 0..count {
            controls[i] =
                std::array::from_fn(|j| (one - u) * controls[i][j] + u * controls[i + 1][j]);
        }
    }
    controls[0]
}

/// A wall cut into the strips under its rails. Every property of a body asks
/// for the same strips, so a request reads them once.
pub(crate) struct Wall {
    strips: Vec<Strip>,
    sense: Sense,
    /// The wall seen from the last anchor asked about.
    seen: Option<(RPoint3, Vec<Option<Fields>>)>,
}

/// The wall under one rail, from the profile's plane, and how it counts.
struct Strip {
    controls: Vec<Point3>,
    /// The profile's parameters at its two ends, in increasing order.
    range: [Real; 2],
    height: Real,
    direction: Vector3,
    sign: i64,
}

impl Strip {
    fn is_whole(&self) -> bool {
        let [from, to] = self.range.each_ref().map(Real::rational_ref);
        from.is_some_and(Rational::is_zero) && to == Some(&Rational::one())
    }

    /// The same strip over the whole profile.
    fn whole(&self) -> Self {
        Self {
            controls: self.controls.clone(),
            range: [Real::zero(), Real::one()],
            height: self.height.clone(),
            direction: self.direction.clone(),
            sign: self.sign,
        }
    }

    /// The profile's parameter, and its speed, as the strip's own part of the
    /// profile is run through once.
    fn run<'a>(&self, k: &'a Builder) -> (Expr<'a>, Expr<'a>) {
        if self.is_whole() {
            return (k.input(0), k.k(1));
        }
        let [from, to] = self.range.each_ref().map(|end| k.exact(end));
        (from + (to - from) * k.input(0), to - from)
    }

    /// The change between the strip's ends of the integral of a polynomial in
    /// the profile's parameter, lowest power first.
    fn change(&self, row: &[Rational]) -> Real {
        let [from, to] = self.range.each_ref().map(|end| {
            row.iter()
                .enumerate()
                .rev()
                .fold(Real::zero(), |sum, (power, value)| {
                    &(sum + Real::from(value / &Rational::from_i64(power as i64 + 1))) * end
                })
        });
        to - from
    }
}

/// A strip with rational controls: the curve from the anchor, the displacement
/// over the strip's height, their outward product, and the product of that with
/// the point itself, along the span.
///
/// The outward product is square to the displacement. So its product with a
/// point is the same at every height, and the integral across the strip of any
/// power of a coordinate times it is known before the span is run through.
struct Fields {
    curve: [Polynomial; 3],
    displacement: [Rational; 3],
    normal: [Polynomial; 3],
    flux: Polynomial,
}

impl Fields {
    fn new(strip: &Strip, anchor: &RPoint3, sense: Sense) -> Option<Self> {
        let height = strip.height.rational_ref()?;
        let displacement = strip.direction.as_rational()?;
        let displacement = planar::direction(&displacement).map(|x| x * height);
        let controls: Vec<RPoint3> = strip
            .controls
            .iter()
            .map(Point3::as_rational)
            .collect::<Option<_>>()?;
        let anchor = planar::components(anchor);
        let curve: [Polynomial; 3] = std::array::from_fn(|i| {
            Polynomial::bernstein(
                controls
                    .iter()
                    .map(|p| planar::components(p)[i] - anchor[i])
                    .collect(),
            )
        });
        let tangent = curve.each_ref().map(Polynomial::derivative);
        let outward = Rational::from_i64(if sense == Sense::Same {
            strip.sign
        } else {
            -strip.sign
        });
        let normal = std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            tangent[j]
                .scale(&(&displacement[k] * &outward))
                .add(&tangent[k].scale(&-(&displacement[j] * &outward)))
        });
        let flux = curve
            .iter()
            .zip(&normal)
            .fold(Polynomial::default(), |sum, (p, n)| sum.add(&p.mul(n)));
        Some(Self {
            curve,
            displacement,
            normal,
            flux,
        })
    }

    /// The mean over the strip's height of the product of two coordinates.
    fn mean_product(&self, i: usize, j: usize) -> Polynomial {
        let half = Rational::from_ratio(1, 2).unwrap();
        let third = Rational::from_ratio(1, 3).unwrap();
        let [p, q] = [i, j].map(|axis| (&self.curve[axis], &self.displacement[axis]));
        p.0.mul(q.0)
            .add(&p.0.scale(&(q.1 * &half)))
            .add(&q.0.scale(&(p.1 * &half)))
            .add(&Polynomial::constant(&(p.1 * q.1) * &third))
    }

    fn integrands(&self, property: Property) -> Vec<Polynomial> {
        let part = |over: i64| Rational::from_ratio(1, over).unwrap();
        match property {
            Property::Volume => vec![self.flux.scale(&part(3))],
            Property::Centroid => std::iter::once(self.flux.scale(&part(3)))
                .chain((0..3).map(|i| self.mean_product(i, i).mul(&self.normal[i]).scale(&part(2))))
                .collect(),
            Property::SecondMoment(i, j) => {
                vec![self.mean_product(i, j).mul(&self.flux).scale(&part(5))]
            }
            Property::Area | Property::FaceCentroid => {
                unreachable!("the length of a normal is no polynomial")
            }
        }
    }
}

impl Wall {
    pub(crate) fn new(model: &Model, face: FaceId, dec: &mut Decider) -> Result<Self, Refusal> {
        Ok(Self {
            strips: strips(model, face, dec)?,
            sense: model.face(face).sense,
            seen: None,
        })
    }

    /// Volumes and moments are polynomials along a span with rational controls,
    /// so each strip counts its antiderivative's change between its ends.
    fn exact(&mut self, anchor: &RPoint3, property: Property) -> Option<Vec<Real>> {
        if !matches!(&self.seen, Some((at, _)) if at == anchor) {
            let fields = self
                .strips
                .iter()
                .map(|strip| Fields::new(strip, anchor, self.sense))
                .collect();
            self.seen = Some((anchor.clone(), fields));
        }
        let (_, fields) = self.seen.as_ref().expect("just seen");
        let count = if property == Property::Centroid { 4 } else { 1 };
        let mut totals = vec![Real::zero(); count];
        for (strip, fields) in self.strips.iter().zip(fields) {
            for (total, integrand) in totals.iter_mut().zip(fields.as_ref()?.integrands(property)) {
                let change = if strip.is_whole() {
                    let (numerator, denominator) = integrand.unit_integral();
                    Rational::new(numerator, denominator)
                        .expect("a positive denominator")
                        .into()
                } else {
                    strip.change(&integrand.into_row())
                };
                *total = &*total + &change;
            }
        }
        Some(totals)
    }
}

fn strips(model: &Model, face: FaceId, dec: &mut Decider) -> Result<Vec<Strip>, Refusal> {
    let unsupported = |detail| Refusal::new("measure.unsupported-surface", detail);
    let wall = BezierExtrusionWall::of_face(model, face, dec)?.ok_or_else(|| {
        unsupported("a Bezier integral needs a wall bounded by rails and generators")
    })?;
    // A face with the wall's own normal runs counterclockwise in its chart.
    let turn = if model.face(face).sense == Sense::Same {
        1
    } else {
        -1
    };
    let mut strips = Vec::new();
    for step in wall.loops().iter().flatten() {
        if step.along != 0 || is_zero(&step.fixed, dec)? {
            continue;
        }
        let not_a_rail = || unsupported("a wall's rail lost its polynomial curve");
        let Curve::BSpline(rail) = model.geom().curve(model.edge(step.edge).curve) else {
            return Err(not_a_rail());
        };
        let (_, forward) = wall
            .support()
            .section_parameter(rail, dec)?
            .ok_or_else(not_a_rail)?;
        let mut ends = Vec::with_capacity(2);
        for (share, vertex) in [&step.from, &step.to].into_iter().zip(step.ends) {
            ends.push(match share.rational_ref() {
                Some(end) if end.is_zero() || *end == Rational::one() => share.clone(),
                _ => {
                    let point = model.geom().position(model.vertex(vertex).point);
                    let at = rail
                        .parameter_on(&point, dec)?
                        .ok_or_else(|| unsupported("a rail does not hold its own vertex"))?;
                    if forward {
                        at.value().clone()
                    } else {
                        &Real::one() - at.value()
                    }
                }
            });
        }
        let sign = match dec.sign(&(&step.to - &step.from)) {
            Outcome::Proven(StrictSign::Positive) => -turn,
            Outcome::Proven(StrictSign::Negative) => {
                ends.reverse();
                turn
            }
            Outcome::ProvenCoincident(_) => continue,
            Outcome::NotExact(error) => return Err(Refusal::from(error)),
            Outcome::Refused(error) => return Err(error),
        };
        strips.push(Strip {
            controls: wall.support().controls().to_vec(),
            range: ends.try_into().expect("two ends"),
            height: step.fixed.clone(),
            direction: wall.support().direction().clone(),
            sign,
        });
    }
    Ok(strips)
}

fn is_zero(value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
    if let Some(value) = value.rational_ref() {
        return Ok(value.is_zero());
    }
    match dec.sign(value) {
        Outcome::Proven(_) => Ok(false),
        Outcome::ProvenCoincident(_) => Ok(true),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

/// A wall's integrals: exact rationals, or a program along the span.
pub(crate) enum Integral {
    Exact(Vec<Rational>),
    Band(crate::pipe::Band),
}

pub(crate) fn prepare(wall: &mut Wall, anchor: &RPoint3, property: Property) -> Integral {
    if property == Property::Area {
        return Integral::Band(area(&wall.strips));
    }
    if property != Property::FaceCentroid
        && let Some(totals) = wall.exact(anchor, property)
    {
        if let Some(values) = totals.iter().map(Real::as_rational).collect() {
            return Integral::Exact(values);
        }
        let k = Builder::default();
        let outputs: Vec<_> = totals.iter().map(|value| k.exact(value)).collect();
        return Integral::Band(crate::pipe::Band::parameter(k.finish(&outputs)));
    }
    let program = forms(&wall.strips, anchor, property, wall.sense);
    Integral::Band(crate::pipe::Band::parameter(program))
}

/// The square of the surface element's length. Its root is the area density,
/// the same at every height.
fn element_squared<'a>(k: &'a Builder, strip: &Strip) -> Expr<'a> {
    let (_, _, normal) = frame(k, strip);
    normal.iter().fold(k.k(0), |sum, x| sum + x.square())
}

fn area(strips: &[Strip]) -> crate::pipe::Band {
    // A quartic at most under each root, so short roots are all that is left
    // to integrate.
    let quartics: Option<Vec<_>> = strips
        .iter()
        .map(|strip| {
            let k = Builder::default();
            let square = element_squared(&k, &strip.whole());
            k.finish(&[square]).unit_polynomials()
        })
        .collect();
    let k = Builder::default();
    let Some(quartics) = quartics else {
        let total = strips.iter().fold(k.k(0), |sum, strip| {
            sum + k.k(strip.sign) * element_squared(&k, strip).sqrt()
        });
        return crate::pipe::Band::parameter(k.finish(&[total]));
    };
    let total = strips
        .iter()
        .zip(&quartics)
        .fold(k.k(0), |sum, (strip, rows)| {
            let (u, speed) = strip.run(&k);
            let square = rows[0]
                .iter()
                .rev()
                .fold(k.k(0), |sum, value| sum * u + k.r(value.clone()));
            sum + k.k(strip.sign) * speed * square.sqrt()
        });
    crate::pipe::Band::analytic(k.finish(&[total]))
}

/// The curve from the anchor's origin at zero height, the displacement over
/// the strip's height and their outward product, along the span.
fn frame<'a>(k: &'a Builder, strip: &Strip) -> (Vector<'a>, Vector<'a>, Vector<'a>) {
    let one = k.k(1);
    let (u, speed) = strip.run(k);
    let controls: Vec<Vector> = strip
        .controls
        .iter()
        .map(|p| components(p).map(|x| k.exact(x)))
        .collect();
    let degree = k.k((controls.len() - 1) as i64) * speed;
    let tangent = evaluate(
        controls
            .windows(2)
            .map(|p| std::array::from_fn(|i| degree * (p[1][i] - p[0][i])))
            .collect(),
        u,
        one,
    );
    let curve = evaluate(controls, u, one);
    let height = k.exact(&strip.height);
    let displacement: Vector = direction(&strip.direction).map(|x| height * k.exact(x));
    let normal: Vector = [
        tangent[1] * displacement[2] - tangent[2] * displacement[1],
        tangent[2] * displacement[0] - tangent[0] * displacement[2],
        tangent[0] * displacement[1] - tangent[1] * displacement[0],
    ];
    (curve, displacement, normal)
}

fn forms(strips: &[Strip], anchor: &RPoint3, property: Property, sense: Sense) -> Program {
    let k = Builder::default();
    let zero = k.k(0);
    let one = k.k(1);
    let two = k.k(2);
    let anchor = components(&anchor.to_real()).map(|x| k.exact(x));
    let orientation = k.k(if sense == Sense::Same { 1 } else { -1 });
    // Every flux and moment has axial degree at most three, where Simpson's
    // rule is exact with rational heights and weights.
    let nodes = [zero, one / two, one];
    let weights = [k.k(1) / k.k(6), k.k(2) / k.k(3), k.k(1) / k.k(6)];
    let mut outputs = [zero; 4];
    for strip in strips {
        let (base, displacement, normal) = frame(&k, strip);
        let base: Vector = std::array::from_fn(|i| base[i] - anchor[i]);
        let area = if property == Property::FaceCentroid {
            element_squared(&k, strip).sqrt()
        } else {
            zero
        };
        for (v, weight) in nodes.into_iter().zip(weights) {
            let weight = k.k(strip.sign) * weight;
            let p: Vector = std::array::from_fn(|i| base[i] + v * displacement[i]);
            let flux = p.iter().zip(normal).fold(zero, |sum, (p, n)| sum + *p * n) * orientation;
            let values = match property {
                Property::Volume => [flux / k.k(3), zero, zero, zero],
                Property::Area => unreachable!("area has its own program"),
                Property::Centroid => std::array::from_fn(|i| {
                    if i == 0 {
                        flux / k.k(3)
                    } else {
                        p[i - 1].square() * normal[i - 1] * orientation / two
                    }
                }),
                Property::FaceCentroid => {
                    std::array::from_fn(|i| if i == 0 { area } else { p[i - 1] * area })
                }
                Property::SecondMoment(i, j) => [p[i] * p[j] * flux / k.k(5), zero, zero, zero],
            };
            for (sum, value) in outputs.iter_mut().zip(values) {
                *sum = *sum + weight * value;
            }
        }
    }
    let count = if matches!(property, Property::Centroid | Property::FaceCentroid) {
        4
    } else {
        1
    };
    k.finish(&outputs[..count])
}
