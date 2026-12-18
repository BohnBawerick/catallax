//! Signed offsets used by numerical rolling-ball continuation.

use super::*;
use crate::{SplineSupport, Surface};

/// An atlas support's charts. Each chart's exact polynomial support is
/// built the first time a contact lands in it: a cut across a long fitted
/// strip touches two or three of its many charts.
#[derive(Debug)]
struct Charts {
    atlas: RationalAtlas,
    side: Sign,
    // The start and width of the cover along each axis the atlas closes
    // round: a contact past one end is the same point a whole period back.
    periods: [Option<(Rational, Rational)>; 2],
    built: Vec<std::sync::OnceLock<Support>>,
    // The same supports for run-ahead workers. Building one is charged, so a
    // worker must not fill `built` for the writer; it fills this cell instead.
    ahead: Vec<std::sync::OnceLock<Support>>,
}

impl Charts {
    fn domain(&self, index: usize) -> &[[Rational; 2]; 2] {
        self.atlas.charts()[index].patch().domain()
    }

    fn len(&self) -> usize {
        self.built.len()
    }

    /// `at` moved by whole periods into the cover along each closed axis.
    fn wrapped64(&self, mut at: [f64; 2]) -> [f64; 2] {
        for (axis, period) in self.periods.iter().enumerate() {
            if let Some((lo, width)) = period {
                let (lo, width) = (lo.to_f64_nearest(), width.to_f64_nearest());
                if at[axis] < lo || at[axis] > lo + width {
                    at[axis] -= ((at[axis] - lo) / width).floor() * width;
                }
            }
        }
        at
    }

    /// [`Self::wrapped64`] in exact arithmetic.
    fn wrapped(&self, at: &[Rational; 2]) -> [Rational; 2] {
        let mut at = at.clone();
        for (axis, period) in self.periods.iter().enumerate() {
            if let Some((lo, width)) = period
                && (at[axis] < *lo || at[axis] > lo + width)
            {
                let turns = Rational::from_integer((&(&at[axis] - lo) / width).floor());
                at[axis] = &at[axis] - &(width * &turns);
            }
        }
        at
    }

    fn get(&self, index: usize, dec: &mut Decider) -> Result<&Support, Refusal> {
        let cells = if catallax_numbers::shared_caches() {
            &self.built
        } else {
            &self.ahead
        };
        if let Some(support) = cells[index].get() {
            return Ok(support);
        }
        let support = Support::new(self.atlas.charts()[index].patch(), self.side, dec)?;
        Ok(cells[index].get_or_init(|| support))
    }
}

#[derive(Debug)]
enum Geometry {
    Atlas(Charts),
    Native {
        surface: Surface,
        proposal: Option<super::analytic::Analytic64>,
    },
}

/// A support's native parameterization and signed rolling-ball distance.
/// Binary64 values propose contacts. Interval evaluations check accepted ones.
#[derive(Debug)]
pub struct NumericalFilletSupport {
    geometry: Geometry,
    pub(super) distance: Rational,
    distance64: f64,
}

pub(super) struct Contact {
    pub(super) chart: usize,
    pub(super) point: [Ball; 3],
    pub(super) normal: [Ball; 3],
}

impl NumericalFilletSupport {
    pub(super) fn atlas(&self) -> Option<&RationalAtlas> {
        match &self.geometry {
            Geometry::Atlas(charts) => Some(&charts.atlas),
            Geometry::Native { .. } => None,
        }
    }

    /// Retains the surface's native parameters. A negative distance places the
    /// ball opposite `S_u cross S_v`; zero traces the unoffset sharp guide.
    pub fn new(
        surface: Surface,
        signed_distance: Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let distance64 = signed_distance.to_f64_nearest();
        if !distance64.is_finite() || (!signed_distance.is_zero() && distance64 == 0.0) {
            return Err(bad("support offset distance is outside binary64 range"));
        }
        if let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = &surface {
            return Ok(Self::from_atlas(atlas, signed_distance));
        }
        // An extrusion's carrier is one rational chart in the extrusion's own
        // parameters.
        if let Surface::BSpline(SplineSupport::BezierExtrusion(extrusion)) = &surface {
            let atlas = extrusion.atlas(dec)?.ok_or_else(|| {
                bad("an extrusion support's carrier is not one joined atlas face")
            })?;
            return Ok(Self::from_atlas(&atlas, signed_distance));
        }
        Ok(Self {
            geometry: Geometry::Native {
                proposal: super::analytic::Analytic64::new(&surface, dec)?,
                surface,
            },
            distance: signed_distance,
            distance64,
        })
    }

    /// The axis along which this support's atlas closes, with the cover's
    /// start and end along it: a contact a whole period on is the same point.
    pub fn closed_axis(&self) -> Option<(usize, [Rational; 2])> {
        let Geometry::Atlas(charts) = &self.geometry else {
            return None;
        };
        charts
            .periods
            .iter()
            .enumerate()
            .find_map(|(axis, period)| {
                period
                    .as_ref()
                    .map(|(lo, width)| (axis, [lo.clone(), lo + width]))
            })
    }

    /// The last contact of a strip walked once round, `last`, set exactly to
    /// the first, `first`, or along a closed axis to the first a whole number
    /// of periods on. `None` on a native support, whose periods are not
    /// rational: its last contact stays as walked.
    pub(super) fn closing_contact(
        &self,
        first: &[Rational; 2],
        last: &[Rational; 2],
    ) -> Option<[Rational; 2]> {
        let Geometry::Atlas(charts) = &self.geometry else {
            return None;
        };
        let half = Rational::from_ratio(1, 2).expect("one half");
        Some(std::array::from_fn(|axis| match &charts.periods[axis] {
            Some((_, width)) => {
                let turns = Rational::from_integer(
                    (&(&(&last[axis] - &first[axis]) / width) + &half).floor(),
                );
                &first[axis] + &(&turns * width)
            }
            None => first[axis].clone(),
        }))
    }

    pub(super) fn is_plane(&self) -> bool {
        matches!(
            self.geometry,
            Geometry::Native {
                surface: Surface::Plane(_),
                ..
            }
        )
    }

    pub(super) fn from_atlas(atlas: &RationalAtlas, distance: Rational) -> Self {
        let side = if distance.sign() == Sign::Negative {
            Sign::Negative
        } else {
            Sign::Positive
        };
        let cells = || {
            atlas
                .charts()
                .iter()
                .map(|_| std::sync::OnceLock::new())
                .collect()
        };
        let periods = std::array::from_fn(|axis| {
            let closed = [atlas.periodic_u(), atlas.periodic_v()][axis];
            closed.then(|| {
                let domains = atlas
                    .charts()
                    .iter()
                    .map(|chart| &chart.patch().domain()[axis]);
                let lo = domains
                    .clone()
                    .map(|range| &range[0])
                    .min()
                    .expect("a chart")
                    .clone();
                let hi = domains
                    .map(|range| &range[1])
                    .max()
                    .expect("a chart")
                    .clone();
                let width = &hi - &lo;
                (lo, width)
            })
        });
        let charts = Charts {
            built: cells(),
            ahead: cells(),
            atlas: atlas.clone(),
            side,
            periods,
        };
        Self {
            geometry: Geometry::Atlas(charts),
            distance64: distance.to_f64_nearest(),
            distance,
        }
    }

    fn chart(charts: &Charts, at: [f64; 2]) -> Result<usize, Refusal> {
        (0..charts.len())
            .find(|index| {
                let domain = charts.domain(*index);
                (0..2).all(|i| {
                    at[i] >= domain[i][0].to_f64_nearest() && at[i] <= domain[i][1].to_f64_nearest()
                })
            })
            .ok_or_else(|| bad("contact parameters leave the retained atlas cover"))
    }

    pub(super) fn contact_f64(
        &self,
        at: [f64; 2],
        dec: &mut Decider,
    ) -> Result<([f64; 3], [f64; 3]), Refusal> {
        match &self.geometry {
            Geometry::Atlas(charts) => {
                let at = charts.wrapped64(at);
                let chart = charts.get(Self::chart(charts, at)?, dec)?;
                dec.charge_work(chart.evaluation_work())?;
                Ok(chart.contact_f64(at))
            }
            Geometry::Native {
                proposal: Some(proposal),
                ..
            } => {
                dec.charge_work(64)?;
                proposal.contact(at)
            }
            Geometry::Native {
                surface,
                proposal: None,
            } => {
                let parameters = [rational(at[0])?, rational(at[1])?];
                let (point, normal) = native_contact(surface, &parameters, 64, dec)?;
                Ok((
                    point.each_ref().map(|value| value.mid().to_f64_nearest()),
                    normal.each_ref().map(|value| value.mid().to_f64_nearest()),
                ))
            }
        }
    }

    pub(super) fn centre(&self, at: [f64; 2], dec: &mut Decider) -> Result<[f64; 3], Refusal> {
        let (point, normal) = self.contact_f64(at, dec)?;
        let d = self.distance64;
        let centre = std::array::from_fn(|i| point[i] + d * normal[i]);
        if centre.iter().all(|v| v.is_finite()) {
            Ok(centre)
        } else {
            Err(bad("non-finite offset evaluation"))
        }
    }

    /// The ball's centre at `scale` times this support's signed distance. A
    /// radius law scales both supports' offsets alike at each station.
    pub(super) fn centre_scaled(
        &self,
        at: [f64; 2],
        scale: f64,
        dec: &mut Decider,
    ) -> Result<[f64; 3], Refusal> {
        let (point, normal) = self.contact_f64(at, dec)?;
        let d = self.distance64 * scale;
        let centre = std::array::from_fn(|i| point[i] + d * normal[i]);
        if centre.iter().all(|v| v.is_finite()) {
            Ok(centre)
        } else {
            Err(bad("non-finite offset evaluation"))
        }
    }

    /// The second derivative, at `at`, of the curve on this support through
    /// it with unit initial velocity `direction` whose native parameters run
    /// in a straight line (SMLib's `SmSurface::ComputeHigherOrderDerivs`).
    /// A plane's is zero. Central differences of binary64 contacts propose it;
    /// it carries no geometric authority.
    pub(super) fn line_acceleration(
        &self,
        at: [f64; 2],
        direction: [f64; 3],
        dec: &mut Decider,
    ) -> Result<[f64; 3], Refusal> {
        let point = |p: [f64; 2], dec: &mut Decider| -> Result<[f64; 3], Refusal> {
            self.contact_f64(p, dec).map(|(point, _)| point)
        };
        let partial = |axis: usize, dec: &mut Decider| -> Result<[f64; 3], Refusal> {
            let step = 2f64.powi(-17) * at[axis].abs().max(1.0);
            let mut up = at;
            let mut down = at;
            up[axis] += step;
            down[axis] -= step;
            let (a, b) = (point(up, dec)?, point(down, dec)?);
            Ok(std::array::from_fn(|i| (a[i] - b[i]) / (2.0 * step)))
        };
        let su = partial(0, dec)?;
        let sv = partial(1, dec)?;
        let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
        // The parameter direction whose image is `direction`, by least squares
        // on the tangent plane.
        let (a, b, c) = (dot(su, su), dot(su, sv), dot(sv, sv));
        let (p, q) = (dot(su, direction), dot(sv, direction));
        let determinant = a * c - b * b;
        if !determinant.is_finite() || determinant <= 1e-300 {
            return Err(bad(
                "support has a singular native parameterization at a contact",
            ));
        }
        let line = [(c * p - b * q) / determinant, (a * q - b * p) / determinant];
        let centre = point(at, dec)?;
        let second = |h: f64, dec: &mut Decider| -> Result<[f64; 3], Refusal> {
            let up = point([at[0] + h * line[0], at[1] + h * line[1]], dec)?;
            let down = point([at[0] - h * line[0], at[1] - h * line[1]], dec)?;
            Ok(std::array::from_fn(|i| {
                (up[i] - 2.0 * centre[i] + down[i]) / (h * h)
            }))
        };
        // Richardson's step removes the fourth-order term of the difference.
        let h = 2f64.powi(-7);
        let coarse = second(h, dec)?;
        let fine = second(h / 2.0, dec)?;
        let result: [f64; 3] = std::array::from_fn(|i| (4.0 * fine[i] - coarse[i]) / 3.0);
        if result.iter().all(|v| v.is_finite()) {
            Ok(result)
        } else {
            Err(bad("non-finite support second derivative"))
        }
    }

    pub(super) fn contact(
        &self,
        at: &[Rational; 2],
        dec: &mut Decider,
    ) -> Result<Contact, Refusal> {
        match &self.geometry {
            Geometry::Atlas(charts) => {
                let at = &charts.wrapped(at);
                // The binary64 search compares rounded chart bounds. A bound
                // need not be dyadic, so a contact within rounding of a shared
                // bound can lie exactly in the neighbouring chart; the exact
                // comparison then picks that chart. Rounding to nearest is
                // monotone, so the binary64 search finds some chart whenever
                // one holds the exact contact.
                let inside = |index: usize| {
                    let domain = charts.domain(index);
                    (0..2).all(|i| at[i] >= domain[i][0] && at[i] <= domain[i][1])
                };
                let index = match Self::chart(charts, at.each_ref().map(Rational::to_f64_nearest))?
                {
                    found if inside(found) => found,
                    _ => (0..charts.len())
                        .find(|index| inside(*index))
                        .ok_or_else(|| bad("rounded contact leaves its selected chart"))?,
                };
                let chart = charts.get(index, dec)?;
                let mut meter = Meter::default();
                let contact = chart.contact(
                    &at.each_ref().map(|t| Jet::constant(ball(t), 0)),
                    &mut meter,
                )?;
                meter.charge(dec)?;
                Ok(Contact {
                    chart: index,
                    point: contact
                        .point
                        .map(|jet| jet.0.into_iter().next().expect("order zero")),
                    normal: contact
                        .unit
                        .map(|jet| jet.0.into_iter().next().expect("order zero")),
                })
            }
            Geometry::Native { surface, .. } => {
                let (point, normal) = native_contact(surface, at, 128, dec)?;
                Ok(Contact {
                    chart: 0,
                    point,
                    normal,
                })
            }
        }
    }

    pub(super) fn checked(
        &self,
        at: &[Rational; 2],
        dec: &mut Decider,
    ) -> Result<(usize, [Ball; 3]), Refusal> {
        let contact = self.contact(at, dec)?;
        dec.charge_work(6)?;
        let distance = Ball::from_rational(&self.distance, contact.point[0].precision());
        Ok((
            contact.chart,
            std::array::from_fn(|i| &contact.point[i] + &(&distance * &contact.normal[i])),
        ))
    }
}

impl NumericalFilletSupport {
    /// [`Self::checked`] at `scale` times the signed distance.
    pub(super) fn checked_scaled(
        &self,
        at: &[Rational; 2],
        scale: &Rational,
        dec: &mut Decider,
    ) -> Result<(usize, [Ball; 3]), Refusal> {
        let contact = self.contact(at, dec)?;
        dec.charge_work(6)?;
        let distance = Ball::from_rational(&(&self.distance * scale), contact.point[0].precision());
        Ok((
            contact.chart,
            std::array::from_fn(|i| &contact.point[i] + &(&distance * &contact.normal[i])),
        ))
    }
}

fn native_contact(
    surface: &Surface,
    at: &[Rational; 2],
    precision: u32,
    dec: &mut Decider,
) -> Result<([Ball; 3], [Ball; 3]), Refusal> {
    if matches!(surface, Surface::Cone(_)) && at[1].sign() != Sign::Positive {
        return Err(bad(
            "rolling-ball contact leaves the cone's positive-height chart",
        ));
    }
    let parameters = at
        .each_ref()
        .map(|value| Ball::from_rational(value, precision));
    let point = surface.evaluate(&parameters[0], &parameters[1], dec)?;
    let [du, dv] = surface.derivatives(&parameters[0], &parameters[1], dec)?;
    dec.charge_work(32)?;
    let cross: [Ball; 3] = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &(&du[j] * &dv[k]) - &(&du[k] * &dv[j])
    });
    let square = &(&cross[0].square() + &cross[1].square()) + &cross[2].square();
    if square.lo().sign() != Sign::Positive {
        return Err(bad(
            "rolling-ball contact has an unresolved or singular native normal",
        ));
    }
    let inverse_length = square
        .sqrt()
        .and_then(|length| length.recip())
        .ok_or_else(|| bad("rolling-ball contact normal cannot be normalized"))?;
    Ok((point, cross.map(|value| &value * &inverse_length)))
}
