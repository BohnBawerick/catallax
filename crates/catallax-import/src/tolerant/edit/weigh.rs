//! An edited or opened solid as the weigher takes it.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use super::close::VOLUME_WITHIN;
use catallax_measure::weigh::{self, Boundary, Carrier, Measured, Path, RoundSkin, Way, Weight};
use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::Jet;

use super::geom::{Curve, Surface, Uv, V};
use super::outline::Shape;
use super::solid::Solid;

/// A surface that is no plane and no round one: a spline, or a turned curve.
struct Skin<'a> {
    surface: &'a Surface,
    ways: [Way; 2],
}

impl<'a> Skin<'a> {
    fn new(surface: &'a Surface) -> Self {
        let shape = Shape::of(surface);
        let limits = match surface {
            Surface::Patch(patch) => patch.domain(),
            Surface::Revolution { range, .. } => [[0.0, TAU], *range],
            _ => unreachable!("every other surface has a formula"),
        };
        let breaks = match surface {
            Surface::Patch(patch) => patch.knots.clone(),
            Surface::Revolution { curve, range, .. } => {
                [vec![FRAC_PI_2, PI, PI + FRAC_PI_2], breaks(curve, *range)]
            }
            _ => unreachable!("every other surface has a formula"),
        };
        let mut breaks = breaks.into_iter();
        let ways = std::array::from_fn(|i| Way {
            limits: Some(limits[i]),
            closes: shape.periods[i].is_some(),
            points: shape
                .poles
                .iter()
                .filter(|(_, axis, _)| *axis == i)
                .map(|(.., value)| *value)
                .collect(),
            breaks: breaks.next().unwrap_or_default(),
        });
        Self { surface, ways }
    }
}

impl Carrier for Skin<'_> {
    fn ways(&self) -> [Way; 2] {
        self.ways.clone()
    }
    fn jet(&self, uv: Uv) -> Jet {
        self.surface.jet(uv)
    }
    fn jets(&self, across: usize, at: f64, places: &[f64], each: &mut dyn FnMut(Jet)) {
        self.surface.jets(across, at, places, each);
    }
    fn foot(&self, p: V, near: Option<Uv>) -> Uv {
        match near {
            Some(near) => self.surface.foot_from(p, near).uv,
            None => self.surface.foot(p, None).uv,
        }
    }
    fn nearest(&self, p: V, near: Uv) -> Uv {
        self.surface.foot_after(p, Some(near)).uv
    }
}

/// The refusal of a closed solid without a volume above zero.
pub(crate) const NO_VOLUME: &str = "tolerant.no-volume";

struct Along<'a>(&'a Curve);

impl Path for Along<'_> {
    fn at(&self, t: f64) -> [V; 2] {
        let (p, d) = self.0.at(t);
        [p, d]
    }
}

/// The parameters of a curve where it may bend otherwise before than after, or where
/// a stretch gets long for one rule.
fn breaks(curve: &Curve, range: [f64; 2]) -> Vec<f64> {
    match curve {
        Curve::Line { .. } => Vec::new(),
        Curve::Spline(s) => s.breaks(range),
        _ => {
            let parts = ((range[1] - range[0]) / FRAC_PI_2)
                .ceil()
                .clamp(1.0, 4096.0) as u32;
            let step = (range[1] - range[0]) / f64::from(parts);
            (1..parts).map(|k| range[0] + step * f64::from(k)).collect()
        }
    }
}

/// The weighing of a working solid.
pub(crate) trait Weighs {
    /// What the solid weighs, over its own faces and with the tolerances it stores.
    fn weigh(&self, within: f64, dec: &mut Decider) -> Result<Weight, Refusal>;
    /// Refuses a closed solid that holds no volume, or less than none.
    fn check_volume(&self, dec: &mut Decider) -> Result<(), Refusal>;
    /// The solid's faces and edges as the weigher takes them.
    fn boundary(&self) -> Boundary<'_>;
}

impl Weighs for Solid {
    /// What the solid weighs, over its own faces and with the tolerances it stores.
    fn weigh(&self, within: f64, dec: &mut Decider) -> Result<Weight, Refusal> {
        if let Some(why) = &self.unsure {
            return Err(Refusal::new("measure.side-not-sure", why.clone()));
        }
        let (near, home) = self.at_home();
        let mut weight = weigh::weigh(&near.boundary(), within, dec)?;
        weight.move_by(home);
        Ok(weight)
    }

    /// Refuses a closed solid that holds no volume, or less than none: its faces look
    /// into it, so it is not the solid that it is given out for, whatever made it so.
    ///
    /// It is weighed coarsely, and the work is given back: a look at a finished result is
    /// to lose no step. That work is bounded, and small beside what made the result. A
    /// solid that takes more, or that cannot be weighed, is not judged.
    fn check_volume(&self, dec: &mut Decider) -> Result<(), Refusal> {
        const WORK: u64 = catallax_topology::numerical::DEFAULT_WORK / 20;
        let mut found: Option<Result<Measured, Refusal>> = None;
        let _ = catallax_numbers::refund_on_refusal(|| {
            let (weighed, ran_out) = catallax_numbers::shared_attempt(WORK, || {
                weigh::volume(&self.at_home().0.boundary(), VOLUME_WITHIN, dec)
            });
            found = ran_out.is_none().then_some(weighed);
            Err::<(), ()>(())
        });
        match found {
            Some(Ok(volume)) if volume.value <= 0.0 => Err(Refusal::new(
                NO_VOLUME,
                format!(
                    "the result holds {:.6} cubic millimetres: its faces look into it, so it \
                     is not a solid",
                    volume.value
                ),
            )),
            Some(Err(refusal)) if refusal.code == "numbers.deadline" => Err(refusal),
            _ => Ok(()),
        }
    }

    fn boundary(&self) -> Boundary<'_> {
        let mut out = Boundary::default();
        for edge in self.edges() {
            out.edges.push(weigh::Edge {
                path: Box::new(Along(&edge.curve)),
                range: edge.range,
                breaks: breaks(&edge.curve, edge.range),
                tolerance: edge.tol,
            });
        }
        for face in self.faces() {
            let surface: Box<dyn Carrier + '_> = match face.surface.formula() {
                Some((frame, round)) => Box::new(RoundSkin { frame, round }),
                None => Box::new(Skin::new(&face.surface)),
            };
            out.faces.push(weigh::Face {
                surface,
                same: face.same,
                loops_tell: false,
                loops: face
                    .loops
                    .iter()
                    .map(|row| {
                        row.iter()
                            .map(|used| weigh::Use {
                                edge: used.edge,
                                forward: used.forward,
                            })
                            .collect()
                    })
                    .collect(),
                tolerance: face.tol.max(face.moved),
            });
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::drill::{DrillBand, solid};
    use crate::tolerant::edit::gate;

    /// A rod with every face turned over holds less than nothing. It is refused where it
    /// is asked, and where any result is written.
    #[test]
    fn a_rod_that_looks_into_itself_is_no_solid() {
        let dec = &mut Decider::default();
        let band = DrillBand {
            depth: [0.0, 10.0],
            radius: [3.0; 2],
            wall: Vec::new(),
            end: Vec::new(),
        };
        let mut rod = solid([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], &[band]).expect("a rod");
        rod.check_volume(dec).unwrap();
        gate::written(&rod, dec).unwrap();
        for face in rod.faces_mut() {
            face.turn_over();
        }
        assert_eq!(rod.check_volume(dec).unwrap_err().code, NO_VOLUME);
        assert!(gate::written(&rod, dec).is_err());
    }
}
