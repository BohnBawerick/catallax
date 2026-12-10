//! Volume, area, centroid and second moments of a blend with rolling-envelope,
//! rolling-saddle or sphere-band faces. Second moments cover envelopes and
//! through-ring saddles; a saddle loop or a sphere band refuses them.
//!
//! The engine has no chart for a fitted carrier or for a cylinder trimmed by its
//! rail. The blend changes its unfilleted base only inside one ring about the
//! cylinder axis, so each property is the base's plus what the ring adds: the
//! exact section over the ring's untouched angle and one exact sector per mouth.
//! A saddle's change is one set of integrals round its ring, in `crate::saddle`,
//! and a sphere band's in `crate::saddle::sphere`.
//!
//! Volume and centroid enclose both the exact definition and the fitted carrier.
//! A homotopy from envelope to carrier moves each point at most U and keeps the
//! boundary rows on their neighbouring surfaces, so any point between the two
//! bodies lies within U of the exact envelope. A point of that tube reaches the
//! envelope along a normal or at its boundary. With principal curvatures 1/r and
//! k, the normal part is at most `2 U (1 + U / r) (A + U K)` for envelope area A
//! and K, the integral of |k| over it. The boundary part is at most `pi U^2 P`
//! for boundary length P: half-tubes around its curves and four corner balls,
//! given U far below every curve radius.
//!
//! A position bound says nothing about a carrier's area, so the area needs its
//! own argument. Where every fitted face is a rolling envelope that keeps its
//! whole chart, the represented area encloses both the definition's and the
//! carriers': each carrier's area is enclosed directly, and the faces it
//! borders change only by the strip its rail moves along the cylinder.
//! Elsewhere the area is the exact definition's, and every represented answer
//! that states it says so with an [`AREA_OF_DEFINITION`] mark, so no area
//! overstates what its enclosure covers.

use catallax_numbers::{
    Answer, Answered, Ball, BoundKind, Decider, Mark, MarkLog, Outcome, Rational, Real, Refusal,
};
use catallax_shapes::{
    BSplineSurface, Curve, RPoint3, RollingEnvelope, RollingSaddle, RollingSphere, SaddleRing,
    SplineSupport, Surface, Vector3,
};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, saddle_added};
use std::sync::{Condvar, Mutex, atomic::AtomicUsize};

use crate::saddle::PAIRS;
use crate::{Accuracy, Enclosure, VolumeAreaCentroid, engine, product, surface};

const BITS: u32 = 128;
// Most cells for one carrier's area enclosure. A rolling envelope's area
// element is not separated from zero along its mouth row, so cells there are
// enclosed coarsely between zero and their largest element. That bound and the
// rail strips dominate the represented area on P5 whatever the cell grid: at
// 32 bits, one cell per carrier gives the same seven represented-area widths
// as sixteen (186, 226, 361, 44, 174, 6446 and 185 mm²; the requested accuracy
// is not reached at either, so the answer carries the accuracy mark with the
// width it did reach). One cell keeps the carrier stage at its floor: a
// hosted 2-core runner gives the writer one helper, so carriers are enclosed
// one at a time, and every extra cell there only adds work to the test's
// ten-minute limit without narrowing the answer.
/// The cap on attempted area cells per carrier. It is the width that decides
/// whether a carrier can be enclosed: a fitted carrier whose mouth row keeps
/// the enclosure wider than the requested target refuses
/// `shapes.area-cell-budget` and the blend answers with the definition's area
/// and its `measure.area-of-definition` mark instead of a coarse bound.
const CARRIER_CELLS: usize = 1 << 6;
/// Refinement headroom over a carrier's initial one-cell-per-span-pair grid.
/// Main's `certified_area` refuses `shapes.area-cell-budget` when the initial
/// grid alone exceeds the cap, so the cap is at least the grid times this.
const CARRIER_REFINEMENTS: usize = 8;
// The carrier areas are enclosed at 32 bits, not at the answer's [`BITS`]:
// the ball arithmetic's rounding there is relative 2^-32, about 2e-6 on a
// carrier of some thousand square millimetres, far below the enclosure's
// geometric width, and small mantissas make a stage that otherwise dominates
// the answer's time four times cheaper. [`crate::entity::gap`] bounds its
// boxes below the answer's precision for the same reason.
const CARRIER_BITS: u32 = 64;

/// What a measured enclosure has to contain.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Scope {
    /// The exact definition alone.
    Definition,
    /// The definition and the fitted carrier.
    Represented,
}

/// Code of the mark on a fitted blend's area: the enclosure contains the exact
/// definition's area only. Its bound is the worst fitted carrier's distance to
/// the definition; the carriers' own area is not bounded.
pub const AREA_OF_DEFINITION: &str = "measure.area-of-definition";

pub(crate) struct Junction<'a> {
    base: BodyId,
    envelopes: Vec<&'a RollingEnvelope>,
    // The face of each envelope, in the same order.
    envelope_faces: Vec<FaceId>,
    // Each with whether its pocket adds material.
    saddles: Vec<(&'a RollingSaddle, bool)>,
    spheres: Vec<(&'a RollingSphere, bool)>,
}

// What the ring adds, in world coordinates.
pub(crate) struct Ring {
    volume: Ball,
    area: Ball,
    moment: [Ball; 3],
    // Largest volume between the exact envelopes and their carriers, and the
    // first moment it can carry along each axis.
    tube: Rational,
    moment_slack: [Rational; 3],
    envelope_areas: Vec<Ball>,
    envelope_moments: Vec<[Ball; 4]>,
    envelope_tube: Rational,
    saddle_transfers: Vec<SaddleTransfer>,
    local: Option<LocalMoments>,
}

struct LocalMoments {
    anchor: RPoint3,
    first: [Ball; 3],
    slack: [Rational; 3],
}

impl LocalMoments {
    fn new(center: &[Enclosure; 3], volume: &Enclosure) -> Self {
        let [x, y, z] = center
            .each_ref()
            .map(|axis| (&axis.lo + &axis.hi).mul_pow2(-1));
        let anchor = RPoint3::new(x, y, z);
        let coordinates = [&anchor.x, &anchor.y, &anchor.z];
        let first = std::array::from_fn(|i| {
            let offset = Enclosure {
                lo: &center[i].lo - coordinates[i],
                hi: &center[i].hi - coordinates[i],
            };
            ball(&product(&offset, volume))
        });
        Self {
            anchor,
            first,
            slack: std::array::from_fn(|_| Rational::zero()),
        }
    }
}

impl Ring {
    pub(crate) fn inertia_center(
        &self,
        volume: &Enclosure,
    ) -> Result<(&RPoint3, [Enclosure; 3]), Refusal> {
        let local = self
            .local
            .as_ref()
            .ok_or_else(|| refused("a blend base is a nonempty solid"))?;
        let volume = ball(volume);
        let mut center = Vec::with_capacity(3);
        for (moment, slack) in local.first.iter().zip(&local.slack) {
            let first = Enclosure {
                lo: &moment.lo() - slack,
                hi: &moment.hi() + slack,
            };
            let quotient = ball(&first).checked_div(&volume).ok_or_else(|| {
                Refusal::new(
                    "measure.centroid-not-separated",
                    "public volume enclosure includes zero after exhausting its budget",
                )
            })?;
            center.push(Enclosure::from_ball(&quotient));
        }
        Ok((&local.anchor, center.try_into().expect("three coordinates")))
    }
}

type SaddleTransfer = Option<(Rational, [[Rational; 2]; 3])>;

struct Measured {
    properties: VolumeAreaCentroid,
    marks: MarkLog,
    covered: bool,
    ring: Ring,
}

fn exact(value: &Rational) -> Ball {
    Ball::from_rational(value, BITS)
}

fn zero_ball() -> Ball {
    exact(&Rational::zero())
}

fn ball(value: &Enclosure) -> Ball {
    exact(&value.lo).hull(&exact(&value.hi))
}

fn coordinates(v: &Vector3, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_at(&v.x, BITS)?,
        dec.enclose_at(&v.y, BITS)?,
        dec.enclose_at(&v.z, BITS)?,
    ])
}

/// Refuses unless `a` and `c` are proven equal. An undecided difference keeps
/// its decision.
fn same_ring(a: &Real, c: &Real, dec: &mut Decider) -> Result<(), Refusal> {
    match dec.sign(&(a - c)) {
        Outcome::ProvenCoincident(_) => Ok(()),
        Outcome::Refused(refusal) => Err(refusal),
        other => {
            Err(refused("rolling envelopes do not share one fillet ring").keeping_undecided(other))
        }
    }
}

fn refused(detail: &'static str) -> Refusal {
    Refusal::new("measure.unsupported-surface", detail)
}

fn fitted_rail(model: &Model, edge: EdgeId) -> bool {
    matches!(
        model.geom().curve(model.edge(edge).curve),
        Curve::BSpline(_)
    ) && model.coedges_of_edge(edge).into_iter().any(|coedge| {
        model.owner_of_coedge(coedge).is_some_and(|(_, face)| {
            matches!(
                model.geom().surface(model.face(face).surface),
                Surface::BSpline(
                    SplineSupport::RollingEnvelope(_)
                        | SplineSupport::RollingSaddle(_)
                        | SplineSupport::RollingSphere(_)
                )
            )
        })
    })
}

/// A fitted rail has no certified arc integral, so a face it trims refuses
/// before the engine spends its allowance on the trace.
pub(crate) fn refuse_fitted_face(model: &Model, face: FaceId) -> Result<(), Refusal> {
    let railed = model.face(face).loops.iter().any(|boundary| {
        matches!(model.loop_(*boundary), Loop::Coedges(coedges) if coedges
            .iter()
            .any(|coedge| fitted_rail(model, model.coedge(*coedge).edge)))
    });
    if railed {
        return Err(refused(
            "a face trimmed by a fitted rail has no single-face measure",
        ));
    }
    Ok(())
}

/// The same refusal for the rail itself.
pub(crate) fn refuse_fitted_edge(model: &Model, edge: EdgeId) -> Result<(), Refusal> {
    if fitted_rail(model, edge) {
        return Err(refused("a fitted rail has no certified arc integral"));
    }
    Ok(())
}

/// The body's junction, when any face is a rolling envelope. Such a body with
/// no recorded base keeps the typed refusal.
pub(crate) fn of(model: &Model, body: BodyId) -> Result<Option<Junction<'_>>, Refusal> {
    let (envelopes, envelope_faces): (Vec<&RollingEnvelope>, Vec<FaceId>) = model
        .faces_of_body(body)
        .into_iter()
        .filter_map(
            |face| match model.geom().surface(model.face(face).surface) {
                Surface::BSpline(SplineSupport::RollingEnvelope(envelope)) => {
                    Some((envelope, face))
                }
                _ => None,
            },
        )
        .unzip();
    let mut saddles = Vec::new();
    let mut spheres = Vec::new();
    for face in model.faces_of_body(body) {
        match model.geom().surface(model.face(face).surface) {
            Surface::BSpline(SplineSupport::RollingSaddle(saddle)) => {
                saddles.push((saddle, saddle_added(model, face)?));
            }
            Surface::BSpline(SplineSupport::RollingSphere(band)) => {
                spheres.push((band, saddle_added(model, face)?));
            }
            _ => {}
        }
    }
    if envelopes.is_empty() && saddles.is_empty() && spheres.is_empty() {
        return Ok(None);
    }
    let base = model
        .blend_base(body)
        .ok_or_else(|| refused("this fitted blend has no recorded unfilleted base"))?;
    if model.blend_base(base).is_some() {
        return Err(refused("a fitted blend's base is itself a fitted blend"));
    }
    Ok(Some(Junction {
        base,
        envelopes,
        envelope_faces,
        saddles,
        spheres,
    }))
}

impl Junction<'_> {
    fn ring<const AREA: bool>(
        &self,
        width: &Rational,
        moments: bool,
        local: Option<LocalMoments>,
        dec: &mut Decider,
    ) -> Result<Ring, Refusal> {
        let retain_transfers = local.is_some();
        let mut ring = if self.envelopes.is_empty() {
            Ring {
                volume: zero_ball(),
                area: zero_ball(),
                moment: std::array::from_fn(|_| zero_ball()),
                tube: Rational::zero(),
                moment_slack: std::array::from_fn(|_| Rational::zero()),
                envelope_areas: Vec::new(),
                envelope_moments: Vec::new(),
                envelope_tube: Rational::zero(),
                saddle_transfers: Vec::new(),
                local,
            }
        } else {
            self.envelope_ring::<AREA>(width, local, dec)?
        };
        let mut changes: Vec<(catallax_shapes::SaddleLaw, crate::saddle::Change)> = Vec::new();
        for (saddle, added) in &self.saddles {
            let mut reused = None;
            for (source, change) in &changes {
                if let Some(change) = change.reflected(source, saddle, dec)? {
                    reused = Some(change);
                    break;
                }
            }
            let change = match reused {
                Some(change) => change,
                None => {
                    let change = crate::saddle::change(
                        saddle,
                        width,
                        moments,
                        AREA,
                        ring.local.as_ref().map(|local| &local.anchor),
                        dec,
                    )?;
                    if changes.len() < 32
                        && matches!(
                            saddle.definition().law().ring,
                            catallax_shapes::SaddleRing::Crossing { .. }
                        )
                    {
                        changes.push((saddle.definition().law(), change.clone()));
                    }
                    change
                }
            };
            let sign = exact(&Rational::from_i64(if *added { 1 } else { -1 }));
            ring.volume = &ring.volume + &(&change.pocket * &sign);
            if AREA {
                ring.area = &ring.area + &change.area;
            }
            let tube = saddle_tube(saddle, &change, dec)?;
            let bound = saddle.bound().upper.clone();
            let mut ranges = (retain_transfers && !tube.is_zero())
                .then(|| std::array::from_fn(|_| [Rational::zero(), Rational::zero()]));
            if let Some(moment) = &change.moment {
                for (i, part) in moment.iter().enumerate() {
                    ring.moment[i] = &ring.moment[i] + &(part * &sign);
                    if !tube.is_zero() {
                        let [[low, _], [_, high]] = saddle.range(i, &bound, dec)?;
                        let far = low.abs().max(high.abs()) + bound.clone();
                        ring.moment_slack[i] = &ring.moment_slack[i] + &(far * tube.clone());
                        if let Some(ranges) = &mut ranges {
                            ranges[i] = [low, high];
                        }
                    }
                }
            }
            if let (Some(local), Some(moment)) = (&mut ring.local, &change.anchored_moment) {
                let anchor = [&local.anchor.x, &local.anchor.y, &local.anchor.z];
                for i in 0..3 {
                    local.first[i] = &local.first[i] + &(&moment[i] * &sign);
                    if let Some(ranges) = &ranges {
                        let [low, high] = &ranges[i];
                        let far =
                            (low - anchor[i]).abs().max((high - anchor[i]).abs()) + bound.clone();
                        local.slack[i] = &local.slack[i] + &(&far * &tube);
                    }
                }
            }
            if retain_transfers {
                ring.saddle_transfers
                    .push(ranges.map(|ranges| (tube.clone(), ranges)));
            }
            ring.tube = ring.tube + tube;
        }
        let mut measured: Vec<(
            &catallax_shapes::RollingSphereDefinition,
            crate::saddle::Change,
        )> = Vec::new();
        for (band, added) in &self.spheres {
            let mut reused = None;
            for (source, change) in &measured {
                if let Some(change) = crate::saddle::sphere::reflected(change, source, band, dec)? {
                    reused = Some(change);
                    break;
                }
            }
            let change = match reused {
                Some(change) => change,
                None => {
                    let change = crate::saddle::sphere::change(band, width, moments, dec)?;
                    measured.push((band.definition(), change.clone()));
                    change
                }
            };
            let sign = exact(&Rational::from_i64(if *added { 1 } else { -1 }));
            ring.volume = &ring.volume + &(&change.pocket * &sign);
            ring.area = &ring.area + &change.area;
            let bound = band.bound().upper.clone();
            let tube = tube(&bound, band.definition().radius(), &change, dec)?;
            if let Some(moment) = &change.moment {
                for (i, part) in moment.iter().enumerate() {
                    ring.moment[i] = &ring.moment[i] + &(part * &sign);
                    if !tube.is_zero() {
                        let [[low, _], [_, high]] = band.range(i, &bound, dec)?;
                        let far = low.abs().max(high.abs()) + bound.clone();
                        ring.moment_slack[i] = &ring.moment_slack[i] + &(far * tube.clone());
                    }
                }
            }
            ring.tube = ring.tube + tube;
        }
        Ok(ring)
    }

    fn envelope_ring<const AREA: bool>(
        &self,
        width: &Rational,
        mut local: Option<LocalMoments>,
        dec: &mut Decider,
    ) -> Result<Ring, Refusal> {
        let retain_transfers = local.is_some();
        let first = self.envelopes[0].definition();
        let ([section_volume, section_axial, section_radial], section_area) = if AREA {
            let section = first.section(dec)?;
            (
                [section.volume, section.axial_moment, section.radial_moment],
                Some(section.area_change),
            )
        } else {
            (first.section_volume_moments(dec)?, None)
        };
        let pi = Ball::pi_checked(BITS, dec)?;
        let two = exact(&Rational::from_i64(2));
        let origin = coordinates(
            &first.origin().minus(&catallax_shapes::Point3::origin()),
            dec,
        )?;
        let axis = coordinates(first.axis(), dec)?;
        let mut angle = &two * &pi;
        let mut volume = zero_ball();
        let mut area = zero_ball();
        let mut axial = zero_ball();
        let mut radial: [Ball; 3] = std::array::from_fn(|_| zero_ball());
        let mut tube = Rational::zero();
        let mut envelope_areas = Vec::new();
        let mut envelope_moments = Vec::new();
        for envelope in &self.envelopes {
            let definition = envelope.definition();
            for (a, c) in [
                (&definition.origin().x, &first.origin().x),
                (&definition.origin().y, &first.origin().y),
                (&definition.origin().z, &first.origin().z),
                (&definition.axis().x, &first.axis().x),
                (&definition.axis().y, &first.axis().y),
                (&definition.axis().z, &first.axis().z),
                (definition.body(), first.body()),
                (definition.radius(), first.radius()),
            ] {
                same_ring(a, c, dec)?;
            }
            let full;
            let band;
            let ([half, sector_volume, sector_axial, sector_radial], band_area, turning) = if AREA {
                #[cfg(test)]
                area_observations::record(2);
                full = envelope.contact_moments(width, dec)?;
                area = &(&area + &full.envelope_area) - &(&full.plane_area + &full.cylinder_area);
                envelope_areas.push(full.envelope_area.clone());
                (
                    [
                        &full.half_angle,
                        &full.volume,
                        &full.axial_moment,
                        &full.radial_moment,
                    ],
                    &full.envelope_area,
                    &full.turning,
                )
            } else {
                band = envelope.contact_band_moments(width, dec)?;
                (
                    [
                        &band.half_angle,
                        &band.volume,
                        &band.axial_moment,
                        &band.radial_moment,
                    ],
                    &band.envelope_area,
                    &band.turning,
                )
            };
            angle = &angle - &(&two * half);
            volume = &volume + sector_volume;
            axial = &axial + sector_axial;
            let toward = coordinates(definition.toward(), dec)?;
            let sine = half.sin();
            let arm = sector_radial - &(&(&two * &section_radial) * &sine);
            for i in 0..3 {
                radial[i] = &radial[i] + &(&toward[i] * &arm);
            }
            tube = tube + transfer(envelope, band_area, turning, dec)?;
            if retain_transfers {
                envelope_moments
                    .push([half, sector_volume, sector_axial, sector_radial].map(Ball::clone));
            }
        }
        let volume = &volume + &(&section_volume * &angle);
        if let Some(section_area) = section_area {
            area = &area + &(&section_area * &angle);
        }
        let axial = &axial + &(&section_axial * &angle);
        let moment =
            std::array::from_fn(|i| &(&(&origin[i] * &volume) + &(&axis[i] * &axial)) + &radial[i]);
        let reach = {
            let radius = dec.enclose_at(first.radius(), BITS)?.hi();
            let mouth = dec.enclose_at(first.mouth(), BITS)?.hi();
            let offset = dec.enclose_at(first.offset(), BITS)?.hi();
            offset + mouth + radius.mul_pow2(1)
        };
        let moment_slack = std::array::from_fn(|i| {
            let far = origin[i].lo().abs().max(origin[i].hi().abs());
            (far + reach.clone()) * tube.clone()
        });
        if let Some(local) = &mut local {
            let offset = coordinates(&first.origin().minus(&local.anchor.to_real()), dec)?;
            for i in 0..3 {
                let moment = &(&(&offset[i] * &volume) + &(&axis[i] * &axial)) + &radial[i];
                local.first[i] = &local.first[i] + &moment;
                let far = offset[i].lo().abs().max(offset[i].hi().abs()) + reach.clone();
                local.slack[i] = &far * &tube;
            }
        }
        Ok(Ring {
            volume,
            area,
            moment,
            envelope_tube: if retain_transfers {
                tube.clone()
            } else {
                Rational::zero()
            },
            tube,
            moment_slack,
            envelope_areas,
            envelope_moments,
            saddle_transfers: Vec::new(),
            local,
        })
    }

    pub(crate) fn scalar(
        &self,
        model: &Model,
        accuracy: &Accuracy,
        property: surface::Property,
        traces: &mut engine::TraceCache,
        dec: &mut Decider,
    ) -> Answered<Enclosure> {
        let base = traces.with_native_conics(!self.saddles.is_empty(), |traces| {
            crate::scalar(model, self.base, accuracy, property, traces, dec)
        })?;
        let width = self.sector_width(&base.value, accuracy, Scope::Represented);
        let ring = self.ring::<true>(&width, false, None, dec)?;
        let mut represented = None;
        let value = if property == surface::Property::Area {
            let definition = add(&base.value, &ring.area, &Rational::zero());
            represented = self.represented_area(model, &ring, accuracy, &definition, dec)?;
            represented.clone().unwrap_or(definition)
        } else {
            add(&base.value, &ring.volume, &ring.tube)
        };
        let mut marks = base.marks;
        accuracy.mark(
            &mut marks,
            &[&value],
            if property == surface::Property::Area {
                "area"
            } else {
                "volume"
            },
        );
        if property == surface::Property::Area && represented.is_none() {
            self.mark_area_scope(&mut marks);
        }
        Ok(Answer::with_marks(value, marks))
    }

    pub(crate) fn properties(
        &self,
        model: &Model,
        accuracy: &Accuracy,
        scope: Scope,
        traces: &mut engine::TraceCache,
        dec: &mut Decider,
    ) -> Answered<VolumeAreaCentroid> {
        self.properties_with_ring(model, accuracy, scope, false, traces, dec)
            .map(|(answer, _)| answer)
    }

    pub(crate) fn properties_with_ring(
        &self,
        model: &Model,
        accuracy: &Accuracy,
        scope: Scope,
        retain_transfers: bool,
        traces: &mut engine::TraceCache,
        dec: &mut Decider,
    ) -> Result<(Answer<VolumeAreaCentroid>, Ring), Refusal> {
        let Measured {
            properties,
            mut marks,
            covered,
            ring,
        } = self.measured(model, accuracy, scope, retain_transfers, traces, dec)?;
        let centroid = properties
            .centroid
            .as_ref()
            .expect("a blend has a centroid");
        accuracy.mark(&mut marks, &[&properties.volume], "volume");
        accuracy.mark(&mut marks, &[&properties.area], "area");
        if scope == Scope::Represented && !covered {
            self.mark_area_scope(&mut marks);
        }
        accuracy.mark(&mut marks, &centroid.each_ref(), "centroid");
        Ok((Answer::with_marks(properties, marks), ring))
    }

    /// The centre of gravity alone, with the same stated bound as in
    /// [`Self::properties`].
    pub(crate) fn centroid(
        &self,
        model: &Model,
        accuracy: &Accuracy,
        traces: &mut engine::TraceCache,
        dec: &mut Decider,
    ) -> Answered<[Enclosure; 3]> {
        let Measured {
            properties,
            mut marks,
            ..
        } = self.measured(model, accuracy, Scope::Represented, false, traces, dec)?;
        let centroid = properties.centroid.expect("a blend has a centroid");
        accuracy.mark(&mut marks, &centroid.each_ref(), "centroid");
        Ok(Answer::with_marks(centroid, marks))
    }

    // Volume, area and centroid, with the base's marks.
    fn measured(
        &self,
        model: &Model,
        accuracy: &Accuracy,
        scope: Scope,
        retain_transfers: bool,
        traces: &mut engine::TraceCache,
        dec: &mut Decider,
    ) -> Result<Measured, Refusal> {
        let base = traces.with_native_conics(!self.saddles.is_empty(), |traces| {
            crate::base_properties(model, self.base, accuracy, traces, dec)
        })?;
        let width = self.sector_width(&base.value.volume, accuracy, scope);
        let local = base
            .value
            .centroid
            .as_ref()
            .filter(|_| retain_transfers)
            .map(|center| LocalMoments::new(center, &base.value.volume));
        let mut ring = self.ring::<true>(&width, true, local, dec)?;
        if scope == Scope::Definition {
            ring.tube = Rational::zero();
            ring.moment_slack = std::array::from_fn(|_| Rational::zero());
        }
        let volume = add(&base.value.volume, &ring.volume, &ring.tube);
        let area = add(&base.value.area, &ring.area, &Rational::zero());
        let represented = if scope == Scope::Represented {
            self.represented_area(model, &ring, accuracy, &area, dec)?
        } else {
            None
        };
        let area = represented.clone().unwrap_or(area);
        let centroid = Self::center(
            base.value.centroid.as_ref(),
            &base.value.volume,
            &volume,
            &ring,
        )?;
        Ok(Measured {
            properties: VolumeAreaCentroid {
                volume,
                area,
                centroid: Some(centroid),
            },
            marks: base.marks,
            covered: represented.is_some(),
            ring,
        })
    }

    pub(crate) fn volume_for_inertia(
        &self,
        model: &Model,
        accuracy: &Accuracy,
        traces: &mut engine::TraceCache,
        dec: &mut Decider,
    ) -> Result<(Enclosure, Ring), Refusal> {
        let (base, center) = traces.with_native_conics(!self.saddles.is_empty(), |traces| {
            let base = crate::scalar(
                model,
                self.base,
                accuracy,
                surface::Property::Volume,
                traces,
                dec,
            )?
            .value;
            let center = crate::base_centroid(model, self.base, accuracy, &base, traces, dec)?;
            Ok::<_, Refusal>((base, center))
        })?;
        let width = self.sector_width(&base, accuracy, Scope::Represented);
        let local = center
            .as_ref()
            .map(|center| LocalMoments::new(center, &base));
        let ring = self.ring::<false>(&width, true, local, dec)?;
        let volume = add(&base, &ring.volume, &ring.tube);
        Ok((volume, ring))
    }

    fn center(
        center: Option<&[Enclosure; 3]>,
        base_volume: &Enclosure,
        volume: &Enclosure,
        ring: &Ring,
    ) -> Result<[Enclosure; 3], Refusal> {
        let center = center.ok_or_else(|| refused("a blend base is a nonempty solid"))?;
        let mut centroid = Vec::with_capacity(3);
        for (i, center) in center.iter().enumerate() {
            let moment = add(
                &product(center, base_volume),
                &ring.moment[i],
                &ring.moment_slack[i],
            );
            let quotient = ball(&moment).checked_div(&ball(volume)).ok_or_else(|| {
                Refusal::new(
                    "measure.centroid-not-separated",
                    "public volume enclosure includes zero after exhausting its budget",
                )
            })?;
            centroid.push(Enclosure::from_ball(&quotient));
        }
        Ok(centroid.try_into().expect("three coordinates"))
    }
}

// A symmetric 3 by 3 matrix of second moments, and of the slack each takes.
type Matrix = [[Ball; 3]; 3];
type Slack = [[Rational; 3]; 3];

// What the envelopes' ring adds to the second moments, and its reach along each axis.
struct EnvelopeSecond {
    moments: Matrix,
    far: [Rational; 3],
}

// A symmetric 3 by 3 matrix of zeros.
fn zero_matrix(zero: &Ball) -> Matrix {
    std::array::from_fn(|_| std::array::from_fn(|_| zero.clone()))
}

// Adds `value` times `a_i c_j + c_i a_j` to every entry.
fn add_symmetric(matrix: &mut Matrix, a: &[Ball; 3], c: &[Ball; 3], value: &Ball) {
    for (i, j) in PAIRS {
        let both = &(&a[i] * &c[j]) + &(&c[i] * &a[j]);
        matrix[i][j] = &matrix[i][j] + &(&both * value);
    }
}

impl Junction<'_> {
    /// Refuses, before any work, a blend whose ring has no second moments: a
    /// saddle loop or a sphere band.
    pub(crate) fn refuse_second_moments(&self) -> Result<(), Refusal> {
        if !self.spheres.is_empty() {
            return Err(refused("second moments of a sphere band are not covered"));
        }
        if self
            .saddles
            .iter()
            .any(|(saddle, _)| !matches!(saddle.definition().law().ring, SaddleRing::Through))
        {
            return Err(refused("second moments of a saddle loop are not covered"));
        }
        Ok(())
    }

    /// Raw second moments about `anchor`, enclosing both the exact definition's
    /// and the fitted carriers'. The base's come from the engine at `accuracy`,
    /// and the ring adds what each change adds. A carrier's tube holds at most
    /// its volume bound, each point within its band's reach, so it moves an
    /// entry by at most that volume times the two coordinates' largest
    /// distances from `anchor`. `volume` is the body's volume enclosure.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn second_moments(
        &self,
        model: &Model,
        accuracy: &Accuracy,
        volume: &Enclosure,
        measured_ring: &Ring,
        anchor: &RPoint3,
        traces: &mut engine::TraceCache,
        dec: &mut Decider,
    ) -> Result<[[Enclosure; 3]; 3], Refusal> {
        let faces = crate::solid_faces(model, self.base)?;
        let mut base: [[Enclosure; 3]; 3] =
            std::array::from_fn(|_| std::array::from_fn(|_| Enclosure::exact(Rational::zero())));
        let total_work = dec.policy().max_work;
        let base_work = total_work / 2;
        let ring_work = total_work - base_work;
        for (i, j) in PAIRS {
            let mut answer = traces.with_native_conics(!self.saddles.is_empty(), |traces| {
                engine::measure_with_work(
                    model,
                    &faces,
                    anchor,
                    accuracy,
                    surface::Property::SecondMoment(i, j),
                    base_work / PAIRS.len() as u64,
                    traces,
                    dec,
                )
            })?;
            base[i][j] = answer.value.remove(0);
        }
        let second_width = self.second_width(&base, volume, accuracy);
        let (ring, slack) =
            self.second_ring(measured_ring, &second_width, anchor, ring_work, dec)?;
        for (i, j) in PAIRS {
            base[i][j] = add(&base[i][j], &ring[i][j], &slack[i][j]);
        }
        Ok(base)
    }

    // The ring's share of a second moment's width. Below the carriers' own
    // displacement, times the body's mean squared distance from its anchor, a
    // narrower ring integral would not narrow the answer.
    fn second_width(
        &self,
        base: &[[Enclosure; 3]; 3],
        volume: &Enclosure,
        accuracy: &Accuracy,
    ) -> Rational {
        let least = Rational::from_ratio(1, 1 << 40).expect("nonzero");
        let trace = [&base[0][0], &base[1][1], &base[2][2]]
            .into_iter()
            .fold(Rational::zero(), |sum, entry| sum + entry.lo.abs());
        let requested = (&accuracy.relative * &trace)
            .max(accuracy.absolute.clone())
            .mul_pow2(-6);
        let spread = if volume.lo > Rational::zero() {
            &trace / &volume.lo
        } else {
            Rational::one()
        };
        requested.max(self.worst_fit() * spread).max(least)
    }

    // The ring's raw second moments about `anchor`, with each entry's tube slack.
    fn second_ring(
        &self,
        measured_ring: &Ring,
        second_width: &Rational,
        origin: &RPoint3,
        work: u64,
        dec: &mut Decider,
    ) -> Result<(Matrix, Slack), Refusal> {
        let bits = BITS.min(dec.policy().max_precision_bits);
        if bits == 0 {
            return Err(tensor_budget());
        }
        let cost = u64::from(bits.div_ceil(64)).pow(2);
        let envelope_count = self.envelopes.len() as u64;
        let envelope_ops = if envelope_count == 0 {
            0
        } else {
            let series_ops = 2 * (u64::from(bits) + 40) * 4;
            let section_ops = 3 * series_ops + 2 * 256;
            let mouth_ops = 2 * series_ops + 32 + 6 * 6;
            (section_ops + envelope_count * mouth_ops) * u64::from((bits + 64).div_ceil(64)).pow(2)
        };
        let saddle_ops = 2 * PAIRS.len() as u64 * self.saddles.len() as u64 * cost;
        let work = work
            .checked_sub(envelope_ops + saddle_ops)
            .ok_or_else(tensor_budget)?;
        let share = work / (self.saddles.len() + usize::from(envelope_count != 0)) as u64;
        let point = [&origin.x, &origin.y, &origin.z];
        let anchor = point.map(|value| Ball::from_rational(value, bits));
        let anchor = &anchor;
        let zero = Ball::from_rational(&Rational::zero(), bits);
        let mut ring = zero_matrix(&zero);
        let mut slack: Slack = std::array::from_fn(|_| std::array::from_fn(|_| Rational::zero()));
        let mut spend = |tube: &Rational, far: &[Rational; 3]| {
            for (i, j) in PAIRS {
                slack[i][j] = &slack[i][j] + &(tube * &(&far[i] * &far[j]));
            }
        };
        if !self.envelopes.is_empty() {
            let EnvelopeSecond { moments, far } = self.envelope_second(
                &measured_ring.envelope_moments,
                second_width,
                anchor,
                share,
                dec,
            )?;
            ring = moments;
            spend(&measured_ring.envelope_tube, &far);
        }
        for ((saddle, added), transfer) in self.saddles.iter().zip(&measured_ring.saddle_transfers)
        {
            let second = crate::saddle::second_moments(
                &saddle.definition().law(),
                second_width,
                origin,
                share,
                dec,
            )?;
            let sign = Ball::from_rational(&Rational::from_i64(if *added { 1 } else { -1 }), bits);
            for (entry, (i, j)) in second.iter().zip(PAIRS) {
                ring[i][j] = &ring[i][j] + &(entry * &sign);
            }
            if let Some((tube, ranges)) = transfer {
                let bound = &saddle.bound().upper;
                let far = std::array::from_fn(|i| {
                    let [low, high] = &ranges[i];
                    let distance = (low - point[i]).abs().max((high - point[i]).abs());
                    &distance + bound
                });
                spend(tube, &far);
            }
        }
        Ok((ring, slack))
    }

    // What the envelopes' ring adds to the raw second moments about `anchor`,
    // with its tube volume and the largest distance from `anchor` along each
    // axis that a point of the ring reaches. About the ring's origin O on the
    // axis n, at the mouth plane, the untouched section turns through the
    // whole circle less each sector: the integral of e over the untouched
    // angle is -2 sin(h) t per sector of half-angle h about t, and that of
    // e e^T is pi (I - n n^T) less (h + sin(h) cos(h)) t t^T and
    // (h - sin(h) cos(h)) a a^T per sector, for `a` its `across`.
    fn envelope_second(
        &self,
        envelope_moments: &[[Ball; 4]],
        second_width: &Rational,
        anchor: &[Ball; 3],
        work: u64,
        dec: &mut Decider,
    ) -> Result<EnvelopeSecond, Refusal> {
        let bits = anchor[0].precision();
        let exact = |value: &Rational| Ball::from_rational(value, bits);
        let zero_ball = || exact(&Rational::zero());
        let coordinates = |v: &Vector3| -> Result<[Ball; 3], Refusal> {
            Ok([
                dec.enclose_at(&v.x, bits)?,
                dec.enclose_at(&v.y, bits)?,
                dec.enclose_at(&v.z, bits)?,
            ])
        };
        let first = self.envelopes[0].definition();
        let [section_volume, section_axial, section_radial] = first.section_volume_moments(dec)?;
        let section_second = first.section_second(dec)?;
        let pi = Ball::pi_checked(bits, dec)?;
        let two = exact(&Rational::from_i64(2));
        let origin = coordinates(&first.origin().minus(&catallax_shapes::Point3::origin()))?;
        let axis = coordinates(first.axis())?;
        let mut angle = &two * &pi;
        let mut volume = zero_ball();
        let mut axial = zero_ball();
        let mut axial_second = zero_ball();
        let mut radial: [Ball; 3] = std::array::from_fn(|_| zero_ball());
        let mut leaning: [Ball; 3] = std::array::from_fn(|_| zero_ball());
        let mut plane = zero_matrix(&zero_ball());
        // A sector's second moments are in its own frame, so a rigid copy with
        // the same shape constants, such as a patterned mouth, reuses them.
        let shape = |d: &'_ catallax_shapes::RollingEnvelopeDefinition| {
            [
                d.body().clone(),
                d.mouth().clone(),
                d.offset().clone(),
                d.radius().clone(),
            ]
        };
        let mut unique: Vec<([Real; 4], &catallax_shapes::RollingEnvelopeDefinition)> = Vec::new();
        let mut sectors = Vec::with_capacity(self.envelopes.len());
        for envelope in &self.envelopes {
            let definition = envelope.definition();
            let constants = shape(definition);
            let known = unique.iter().position(|(source, _)| {
                source
                    .iter()
                    .zip(&constants)
                    .all(|(a, c)| a.same_definition(c))
            });
            sectors.push(known.unwrap_or_else(|| {
                let index = unique.len();
                unique.push((constants, definition));
                index
            }));
        }
        let share = work / unique.len() as u64;
        let measured = unique
            .into_iter()
            .map(|(_, definition)| {
                definition.contact_second_moments_with_work(second_width, share, dec)
            })
            .collect::<Result<Vec<_>, _>>()?;
        for ((envelope, [half, sector_volume, sector_axial, sector_radial]), sector) in
            self.envelopes.iter().zip(envelope_moments).zip(sectors)
        {
            let definition = envelope.definition();
            let sector = &measured[sector];
            let half = &half.with_precision(bits);
            angle = &angle - &(&two * half);
            volume = &volume + &sector_volume.with_precision(bits);
            axial = &axial + &sector_axial.with_precision(bits);
            axial_second = &axial_second + &sector.axial;
            let toward = coordinates(definition.toward())?;
            let across = coordinates(definition.across())?;
            let (sine, cosine) = (half.sin(), half.cos());
            let arm = &sector_radial.with_precision(bits) - &(&(&two * &section_radial) * &sine);
            let lean = &sector.mixed - &(&(&two * &section_second.mixed) * &sine);
            let double = &sine * &cosine;
            let along = &sector.toward - &(&section_second.radial * &(half + &double));
            let sideways = &sector.across - &(&section_second.radial * &(half - &double));
            for i in 0..3 {
                radial[i] = &radial[i] + &(&toward[i] * &arm);
                leaning[i] = &leaning[i] + &(&toward[i] * &lean);
            }
            for (i, j) in PAIRS {
                let entry = &(&(&toward[i] * &toward[j]) * &along)
                    + &(&(&across[i] * &across[j]) * &sideways);
                plane[i][j] = &plane[i][j] + &entry;
            }
        }
        let volume = &volume + &(&section_volume * &angle);
        let axial = &axial + &(&section_axial * &angle);
        let axial_second = &axial_second + &(&section_second.axial * &angle);
        // First and second moments about O.
        let first_moment: [Ball; 3] = std::array::from_fn(|i| &(&axis[i] * &axial) + &radial[i]);
        let mut second = plane;
        add_symmetric(&mut second, &axis, &leaning, &exact(&Rational::one()));
        for (i, j) in PAIRS {
            let flat = if i == j {
                &exact(&Rational::one()) - &(&axis[i] * &axis[j])
            } else {
                &zero_ball() - &(&axis[i] * &axis[j])
            };
            let entry = &(&(&axis[i] * &axis[j]) * &axial_second)
                + &(&(&pi * &flat) * &section_second.radial);
            second[i][j] = &second[i][j] + &entry;
        }
        // About the anchor, with d = O - anchor: S + d m^T + m d^T + V d d^T.
        let d: [Ball; 3] = std::array::from_fn(|i| &origin[i] - &anchor[i]);
        add_symmetric(&mut second, &d, &first_moment, &exact(&Rational::one()));
        for (i, j) in PAIRS {
            second[i][j] = &second[i][j] + &(&(&d[i] * &d[j]) * &volume);
        }
        let reach = {
            let radius = dec.enclose_at(first.radius(), bits)?.hi();
            let mouth = dec.enclose_at(first.mouth(), bits)?.hi();
            let offset = dec.enclose_at(first.offset(), bits)?.hi();
            offset + mouth + radius.mul_pow2(1)
        };
        let far = std::array::from_fn(|i| d[i].lo().abs().max(d[i].hi().abs()) + reach.clone());
        Ok(EnvelopeSecond {
            moments: second,
            far,
        })
    }
}

fn tensor_budget() -> Refusal {
    Refusal::new(
        "measure.budget-exhausted",
        "the fitted tensor ran out of work",
    )
}

fn add(base: &Enclosure, ring: &Ball, slack: &Rational) -> Enclosure {
    Enclosure {
        lo: &(&base.lo + &ring.lo()) - slack,
        hi: &(&base.hi + &ring.hi()) + slack,
    }
}

impl Junction<'_> {
    // The area enclosure that holds both the exact definition and the fitted
    // carriers, or `None` where the carriers' area is not covered yet: a
    // saddle or sphere band, or an envelope face that is not its whole patch.
    // Each envelope face is its whole carrier patch, whose area is enclosed
    // directly. Its mouth row stays on the mouth circle, so the neighbouring
    // mouth face is unchanged; its rail row moves only along the cylinder
    // axis, by at most the fit bound U, so the cylinder face changes by at
    // most U times the rail's angular length, below 2 pi body.
    fn represented_area(
        &self,
        model: &Model,
        ring: &Ring,
        accuracy: &Accuracy,
        definition: &Enclosure,
        dec: &mut Decider,
    ) -> Result<Option<Enclosure>, Refusal> {
        if !self.saddles.is_empty()
            || !self.spheres.is_empty()
            || ring.envelope_areas.len() != self.envelopes.len()
        {
            return Ok(None);
        }
        #[cfg(test)]
        area_observations::record(1);
        for &face in &self.envelope_faces {
            if !catallax_topology::envelope_retains_chart(model, face, dec)? {
                return Ok(None);
            }
        }
        let count = Rational::from_i64(2 * self.envelopes.len().max(1) as i64);
        let target =
            (&accuracy.relative * &definition.lo.abs()).max(accuracy.absolute.clone()) / count;
        let pi = Ball::pi_checked(BITS, dec)?;
        let mut change = zero_ball();
        let mut strips = Rational::zero();
        // A carrier area that cannot meet the requested width inside its cell
        // allowance is not answered coarsely: the carriers stay uncovered and
        // the answer carries `measure.area-of-definition`, which names the
        // gap. Any other refusal is the caller's.
        let carriers = match self.carrier_areas(&target, dec) {
            Ok(carriers) => carriers,
            Err(refusal) if refusal.code == "shapes.area-cell-budget" => return Ok(None),
            Err(refusal) => return Err(refusal),
        };
        for ((envelope, band_area), carrier) in self
            .envelopes
            .iter()
            .zip(&ring.envelope_areas)
            .zip(carriers)
        {
            change = &change + &(&carrier - band_area);
            let body = dec
                .enclose_at(envelope.definition().body(), BITS)?
                .hi()
                .abs();
            let length = (&exact(&Rational::from_i64(2)) * &pi).hi() * body;
            strips = strips + length * envelope.bound().upper.clone();
        }
        let represented = add(definition, &change, &strips);
        Ok(Some(Enclosure {
            lo: definition.lo.clone().min(represented.lo),
            hi: definition.hi.clone().max(represented.hi),
        }))
    }

    // One carrier's area enclosure, one per envelope, in the envelopes' order,
    // with the request's own work accounting.
    fn carrier_areas(&self, target: &Rational, dec: &mut Decider) -> Result<Vec<Ball>, Refusal> {
        carrier_areas_of(
            self.envelopes.iter().map(|envelope| envelope.carrier()),
            target,
            dec,
        )
    }

    // The worst measured distance of a fitted carrier to its definition.
    fn worst_fit(&self) -> Rational {
        self.envelopes
            .iter()
            .map(|envelope| envelope.bound())
            .chain(self.saddles.iter().map(|(saddle, _)| saddle.bound()))
            .chain(self.spheres.iter().map(|(band, _)| band.bound()))
            .fold(Rational::zero(), |worst, bound| {
                worst.max(bound.upper.clone())
            })
    }

    // States that a represented area encloses the exact definition only.
    fn mark_area_scope(&self, marks: &mut MarkLog) {
        marks.push(Mark::new(
            AREA_OF_DEFINITION,
            BoundKind::Distance,
            self.worst_fit(),
            "the area encloses the exact definition only; the fitted carriers lie within this \
             distance of it and their own area is not bounded",
        ));
    }

    // A sector shares the requested width with its neighbours. A represented
    // answer needs no more than the carrier's own displacement allows.
    fn sector_width(&self, magnitude: &Enclosure, accuracy: &Accuracy, scope: Scope) -> Rational {
        let least = Rational::from_ratio(1, 1 << 40).expect("nonzero");
        let requested = (&accuracy.relative * &magnitude.lo.abs())
            .max(accuracy.absolute.clone())
            .mul_pow2(-6);
        let width = if scope == Scope::Definition {
            requested
        } else {
            requested.max(self.worst_fit())
        };
        width.max(least)
    }
}

// One area enclosure per carrier, in the carriers' order. A carrier's
// enclosure is a pure function of the carrier, the width and the precision, so
// every value is the same on any number of threads and the sum in
// `represented_area` keeps the carriers' order. Helpers take the carriers as
// they come and each records its whole computation; the writer adopts their
// records in order, so the request's allowance, refusals and work count stay
// those of one thread. A carrier whose record cannot be adopted, whose
// helper unwound, and every carrier when no helper spawned, is computed on
// the writer.
fn carrier_areas_of<'a>(
    carriers: impl IntoIterator<Item = &'a BSplineSurface>,
    target: &Rational,
    dec: &mut Decider,
) -> Result<Vec<Ball>, Refusal> {
    let carriers: Vec<&BSplineSurface> = carriers.into_iter().collect();
    let evaluate = |carrier: &BSplineSurface, worker: &mut Decider| {
        let initial = carrier.spans(0).count() * carrier.spans(1).count();
        let cells = initial
            .saturating_mul(CARRIER_REFINEMENTS)
            .max(CARRIER_CELLS);
        carrier.certified_area(target, cells, CARRIER_BITS, worker)
    };
    let Some(helpers) = (carriers.len() > 1)
        .then(|| catallax_numbers::Helpers::new(dec))
        .flatten()
    else {
        return carriers
            .iter()
            .map(|carrier| evaluate(carrier, dec))
            .collect();
    };
    let board = Board {
        slots: Mutex::new((0..carriers.len()).map(|_| Slot::Open).collect()),
        changed: Condvar::new(),
        next: AtomicUsize::new(0),
    };
    std::thread::scope(|scope| {
        struct Stop<'h>(&'h catallax_numbers::Helpers);
        impl Drop for Stop<'_> {
            fn drop(&mut self) {
                self.0.stop();
            }
        }
        let _stop = Stop(&helpers);
        let mut started = 0;
        for _ in 0..helpers.count().min(carriers.len()) {
            let spawned = std::thread::Builder::new()
                .name("catallax-carrier-area".into())
                .stack_size(helpers.stack_size())
                .spawn_scoped(scope, || {
                    helpers.run(|worker| explore(&carriers, &board, &helpers, &evaluate, worker));
                });
            if spawned.is_err() {
                break;
            }
            started += 1;
        }
        let mut areas = Vec::with_capacity(carriers.len());
        for (index, carrier) in carriers.iter().enumerate() {
            let area = if started == 0 {
                evaluate(carrier, dec)
            } else {
                take(&board, index, dec, |dec| evaluate(carrier, dec))
            };
            areas.push(area?);
        }
        Ok(areas)
    })
}

// A carrier's place in the in-order board: free, taken by one thread, done
// with its area and the charges the helper recorded for the writer to adopt,
// or failed before it could record anything, its evaluation having unwound.
enum Slot {
    Open,
    Taken,
    Done(
        Box<Result<Ball, Refusal>>,
        Option<catallax_numbers::Charges>,
    ),
    Failed,
}

// One lock guards every slot. The writer waits on `changed` for slot after
// slot, and a condition variable must always be used with the same mutex:
// macOS panics on a second one.
struct Board {
    slots: Mutex<Vec<Slot>>,
    changed: Condvar,
    next: AtomicUsize,
}

fn locked<T>(mutex: &Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    mutex
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

// Settles a taken slot when its helper leaves, whether it returns or unwinds:
// a slot left taken would be waited for forever.
struct Settle<'a> {
    board: &'a Board,
    index: usize,
}

impl Drop for Settle<'_> {
    fn drop(&mut self) {
        let mut slots = locked(&self.board.slots);
        if matches!(slots[self.index], Slot::Taken) {
            slots[self.index] = Slot::Failed;
        }
        drop(slots);
        self.board.changed.notify_all();
    }
}

// Takes an open carrier, or the next one, and records its whole computation.
fn explore<F>(
    carriers: &[&BSplineSurface],
    board: &Board,
    helpers: &catallax_numbers::Helpers,
    evaluate: &F,
    worker: &mut Decider,
) where
    F: Fn(&BSplineSurface, &mut Decider) -> Result<Ball, Refusal>,
{
    loop {
        if helpers.stopped() {
            return;
        }
        let index = board
            .next
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let Some(carrier) = carriers.get(index) else {
            return;
        };
        {
            let mut slots = locked(&board.slots);
            if !matches!(slots[index], Slot::Open) {
                continue;
            }
            slots[index] = Slot::Taken;
        }
        // The slot is settled on every path out, a panic included. A helper's
        // unwind stops at the board: the writer computes that carrier itself,
        // as it does for a record it cannot adopt.
        let settle = Settle { board, index };
        let recorded = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            catallax_numbers::record(|| evaluate(carrier, &mut *worker))
        }));
        if let Ok((value, charges)) = recorded {
            locked(&board.slots)[index] = Slot::Done(Box::new(value), charges);
        }
        drop(settle);
    }
}

// The writer's area for one carrier: the helper's record adopted in order, or
// the carrier computed here when no record can be adopted or the helper
// failed before recording one.
fn take<F>(board: &Board, index: usize, dec: &mut Decider, evaluate: F) -> Result<Ball, Refusal>
where
    F: FnOnce(&mut Decider) -> Result<Ball, Refusal>,
{
    let mut slots = locked(&board.slots);
    loop {
        if matches!(slots[index], Slot::Failed) {
            drop(slots);
            return evaluate(dec);
        }
        if let Slot::Done(..) = slots[index] {
            break;
        }
        slots = board
            .changed
            .wait(slots)
            .unwrap_or_else(std::sync::PoisonError::into_inner);
    }
    let Slot::Done(value, charges) = std::mem::replace(&mut slots[index], Slot::Taken) else {
        unreachable!("the wait stops only at a done slot")
    };
    drop(slots);
    if let Some(charges) = charges
        && charges.adopt(dec)
    {
        return *value;
    }
    evaluate(dec)
}

// The tube bound of the module note. The boundary length P is at most
// 2 pi (body + mouth) + 8 r: the rail turns less than once about the cylinder
// and climbs r on each side, the mouth row is part of one circle, and each
// meridian is a quarter of the tube circle.
fn transfer(
    envelope: &RollingEnvelope,
    band_area: &Ball,
    turning: &Rational,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let definition = envelope.definition();
    let upper = envelope.bound().upper.clone();
    let radius = dec.enclose_at(definition.radius(), BITS)?;
    if upper.mul_pow2(8) > radius.lo() {
        return Err(refused(
            "a carrier's bound is too wide for the tube transfer",
        ));
    }
    let body = dec.enclose_at(definition.body(), BITS)?.hi();
    let mouth = dec.enclose_at(definition.mouth(), BITS)?.hi();
    let pi = Ball::pi_checked(BITS, dec)?.hi();
    let length = pi.mul_pow2(1) * (body + mouth) + radius.hi().mul_pow2(3);
    let normal = (&upper * &(&band_area.hi() + &(&upper * turning))).mul_pow2(1)
        * (Rational::one() + &upper / &radius.lo());
    Ok(normal + pi * (&upper * &upper) * length)
}

// The same bound for a saddle, whose rails are all its boundary.
fn saddle_tube(
    saddle: &RollingSaddle,
    change: &crate::saddle::Change,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    tube(
        &saddle.bound().upper,
        saddle.definition().radius(),
        change,
        dec,
    )
}

// The tube bound of a ring band with carrier bound `upper` and ball `radius`.
fn tube(
    upper: &Rational,
    radius: &Real,
    change: &crate::saddle::Change,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let upper = upper.clone();
    if upper.is_zero() {
        dec.check_deadline()?;
        return Ok(Rational::zero());
    }
    let radius = dec.enclose_at(radius, BITS)?;
    if upper.mul_pow2(8) > radius.lo() {
        return Err(refused(
            "a carrier's bound is too wide for the tube transfer",
        ));
    }
    let pi = Ball::pi_checked(BITS, dec)?.hi();
    let normal = (&upper * &(&change.band.hi() + &(&upper * &change.turning.hi()))).mul_pow2(1)
        * (Rational::one() + &upper / &radius.lo());
    Ok(normal + pi * (&upper * &upper) * change.length.hi())
}

#[cfg(test)]
pub(crate) mod area_observations {
    use catallax_numbers::Decider;
    use catallax_recipe::Recipe;
    use std::cell::Cell;

    thread_local! {
        static AREAS: Cell<[bool; 3]> = const { Cell::new([false; 3]) };
    }

    pub(crate) fn record(area: usize) {
        let mut observed = AREAS.get();
        observed[area] = true;
        AREAS.set(observed);
    }

    #[test]
    fn standalone_inertia_skips_p5_area_certification() {
        let recipe = Recipe::parse(include_str!(
            "../../catallax-features/tests/fixtures/p5-later-cuts/k12-far-disjoint.json"
        ))
        .unwrap();
        let app =
            catallax_app::build_incremental_without_display(&recipe, None, &mut Decider::default())
                .unwrap();
        let body = app.checkpoint.built();
        let accuracy = crate::Accuracy {
            relative: super::Rational::from_ratio(1, 1_000_000).unwrap(),
            absolute: super::Rational::from_ratio(1, 1_000).unwrap(),
        };
        AREAS.set([false; 3]);
        let standalone =
            crate::inertia(&body.model, body.result, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
        assert!(!AREAS.get().into_iter().any(|visited| visited));
        assert!(standalone.is_some());

        let grouped =
            crate::mass_properties(&body.model, body.result, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
        assert!(AREAS.get().into_iter().all(|visited| visited));
        assert!(grouped.inertia.is_some());
    }
}

/// A starved decision must reach the caller with its code and bound intact.
/// See docs/NOT-EXACT-INVENTORY.md.
#[cfg(test)]
mod undecided_evidence {
    use super::*;
    use catallax_numbers::{BudgetPolicy, NotExact};

    fn starved() -> Decider {
        Decider::new(BudgetPolicy {
            max_precision_bits: 64,
            max_work: 0,
        })
    }

    fn undecided(value: &Real) -> NotExact {
        match starved().sign(value) {
            Outcome::NotExact(decision) => decision,
            other => panic!("an empty allowance must stop undecided: {other:?}"),
        }
    }

    #[test]
    fn an_undecided_ring_coordinate_keeps_its_decision() {
        let [a, c] = [Real::from(2).sqrt(), Real::from(1)];
        let decision = undecided(&(&a - &c));
        let refusal = same_ring(&a, &c, &mut starved()).unwrap_err();
        assert_eq!(refusal.code, "measure.unsupported-surface");
        assert_eq!(refusal.undecided(), Some(&decision));
    }
}

/// The tests here set the process's thread count, so they share one lock.
#[cfg(test)]
static THREAD_COUNT_LOCK: Mutex<()> = Mutex::new(());

/// Carrier areas are request work, so the request's allowance and refusals do
/// not depend on how many threads enclose them.
#[cfg(test)]
mod carrier_area_accounting {
    use super::*;
    use catallax_numbers::{set_threads, with_operation_budget};
    use catallax_shapes::Point3;
    use std::num::NonZeroUsize;

    // A quarter cylinder of radius 2 over height 3: a cheap carrier whose net
    // construction and cells still charge the enclosing request.
    pub(super) fn carrier(dec: &mut Decider) -> BSplineSurface {
        let zero = Real::zero();
        let radius = Real::from_i64(2);
        let length = Real::from_i64(3);
        let half = Real::from_i64(2).sqrt() / Real::from_i64(2);
        let arc = |z: &Real| {
            (
                [
                    Point3::new(radius.clone(), zero.clone(), z.clone()),
                    Point3::new(radius.clone(), radius.clone(), z.clone()),
                    Point3::new(zero.clone(), radius.clone(), z.clone()),
                ],
                [Real::one(), half.clone(), Real::one()],
            )
        };
        let (bottom, weights) = arc(&zero);
        let (top, _) = arc(&length);
        let mut controls = Vec::new();
        let mut all_weights = Vec::new();
        for i in 0..3 {
            controls.extend([bottom[i].clone(), top[i].clone()]);
            all_weights.extend([weights[i].clone(), weights[i].clone()]);
        }
        let knots = |degree: usize| {
            let mut knots = vec![Rational::zero(); degree + 1];
            knots.extend(vec![Rational::one(); degree + 1]);
            knots
        };
        BSplineSurface::new(
            [2, 1],
            [knots(2), knots(1)],
            [3, 2],
            controls,
            all_weights,
            dec,
        )
        .unwrap()
    }

    #[test]
    fn carrier_work_is_charged_whatever_the_thread_count() {
        let _threads = super::THREAD_COUNT_LOCK
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        struct Restore;
        impl Drop for Restore {
            fn drop(&mut self) {
                set_threads(None);
            }
        }
        let _restore = Restore;
        let mut setup = Decider::default();
        let first = carrier(&mut setup);
        let second = carrier(&mut setup);
        let carriers = [&first, &second];
        // This carrier's enclosure stalls near 1.84 whatever the cell count
        // (its higher derivatives dominate the remainder bound), so the width
        // is the one these calls can actually meet; main's `certified_area`
        // refuses rather than returning a coarser bound.
        let target = Rational::from_ratio(2, 1).unwrap();

        // A successful request charges the carriers' work, whatever threads
        // the kernel may run their cells on.
        set_threads(Some(NonZeroUsize::new(1).unwrap()));
        let (answer, serial) = with_operation_budget(1_000_000_000, || {
            carrier_areas_of(carriers.iter().copied(), &target, &mut Decider::default())
        });
        assert!(answer.is_ok());
        assert!(serial.used > 0);
        assert!(!serial.exhausted);
        for threads in [2, 4] {
            set_threads(Some(NonZeroUsize::new(threads).unwrap()));
            let (answer, work) = with_operation_budget(1_000_000_000, || {
                carrier_areas_of(carriers.iter().copied(), &target, &mut Decider::default())
            });
            assert!(answer.is_ok(), "{threads} threads");
            assert!(work.used > 0, "{threads} threads charged no carrier work");
            assert_eq!(work.used, serial.used, "{threads} threads charge");
            assert_eq!(work.exhausted, serial.exhausted, "{threads} threads");
        }

        // An allowance too small for the carriers' net construction refuses
        // the same way, after the same charge, at every thread count.
        let limit = 128;
        assert!(limit < serial.used);
        set_threads(Some(NonZeroUsize::new(1).unwrap()));
        let (serial_answer, serial_work) = with_operation_budget(limit, || {
            carrier_areas_of(carriers.iter().copied(), &target, &mut Decider::default())
        });
        assert!(serial_work.exhausted, "{serial_work:?}");
        let serial_refusal = match serial_answer {
            Ok(areas) => panic!("a net-construction allowance enclosed {areas:?}"),
            Err(refusal) => refusal,
        };
        for threads in [2, 4] {
            set_threads(Some(NonZeroUsize::new(threads).unwrap()));
            let (answer, work) = with_operation_budget(limit, || {
                carrier_areas_of(carriers.iter().copied(), &target, &mut Decider::default())
            });
            assert_eq!(work.used, serial_work.used, "{threads} threads");
            assert_eq!(work.exhausted, serial_work.exhausted, "{threads} threads");
            match answer {
                Ok(areas) => panic!("{threads} threads enclosed {areas:?} uncharged"),
                Err(refusal) => assert_eq!(refusal.code, serial_refusal.code, "{threads} threads"),
            }
        }
    }
}

/// A helper's evaluation may unwind. The board must then settle that carrier
/// so the writer neither waits for it forever nor loses its work accounting:
/// the writer computes the carrier itself, as it does for a record it cannot
/// adopt.
#[cfg(test)]
mod carrier_unwind {
    use super::carrier_area_accounting::carrier;
    use super::*;
    use catallax_numbers::{Helpers, set_threads};
    use std::num::NonZeroUsize;
    use std::sync::mpsc;
    use std::time::Duration;

    fn scene() -> (Vec<Ball>, bool) {
        let mut setup = Decider::default();
        let first = carrier(&mut setup);
        let second = carrier(&mut setup);
        let carriers = [&first, &second];
        // This carrier's enclosure stalls near 1.84 whatever the cell count
        // (its higher derivatives dominate the remainder bound), so the width
        // is the one these calls can actually meet; main's `certified_area`
        // refuses rather than returning a coarser bound.
        let target = Rational::from_ratio(2, 1).unwrap();
        let evaluate = |carrier: &BSplineSurface, worker: &mut Decider| {
            if std::thread::current().name() == Some("carrier-unwind-helper") {
                panic!("injected carrier evaluation panic");
            }
            carrier.certified_area(&target, CARRIER_CELLS, CARRIER_BITS, worker)
        };
        let mut dec = Decider::default();
        let helpers = Helpers::new(&dec).expect("two threads run helpers");
        let board = Board {
            slots: Mutex::new((0..carriers.len()).map(|_| Slot::Open).collect()),
            changed: Condvar::new(),
            next: AtomicUsize::new(0),
        };
        std::thread::scope(|scope| {
            let helper = std::thread::Builder::new()
                .name("carrier-unwind-helper".into())
                .stack_size(helpers.stack_size())
                .spawn_scoped(scope, || {
                    helpers.run(|worker| explore(&carriers, &board, &helpers, &evaluate, worker));
                })
                .expect("helper thread");
            let areas: Vec<_> = (0..carriers.len())
                .map(|index| {
                    take(&board, index, &mut dec, |dec| {
                        evaluate(carriers[index], dec)
                    })
                })
                .collect();
            let joined = helper.join().is_ok();
            let areas: Vec<Ball> = areas
                .into_iter()
                .map(|area| area.expect("the writer's own evaluation encloses the carrier"))
                .collect();
            // The writer computes each carrier exactly as a serial request
            // would: the helpers' work is not lost and no ball changes.
            let direct: Vec<Ball> = carriers
                .iter()
                .map(|carrier| {
                    carrier
                        .certified_area(&target, CARRIER_CELLS, CARRIER_BITS, &mut dec)
                        .unwrap()
                })
                .collect();
            for (index, (area, direct)) in areas.iter().zip(&direct).enumerate() {
                assert_eq!(
                    (area.lo(), area.hi()),
                    (direct.lo(), direct.hi()),
                    "carrier {index}"
                );
            }
            (areas, joined)
        })
    }

    // One helper takes both carriers and is slow on each, so the writer
    // waits on the board for the first carrier and then for the second.
    // Both waits must use the one lock the condition variable has seen:
    // macOS panics on another.
    #[test]
    fn the_writer_waits_for_carrier_after_carrier_on_one_lock() {
        let _threads = super::THREAD_COUNT_LOCK
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        struct Restore;
        impl Drop for Restore {
            fn drop(&mut self) {
                set_threads(None);
            }
        }
        let _restore = Restore;
        set_threads(Some(NonZeroUsize::new(2).unwrap()));
        let mut setup = Decider::default();
        let first = carrier(&mut setup);
        let second = carrier(&mut setup);
        let carriers = [&first, &second];
        let target = Rational::from_ratio(2, 1).unwrap();
        let evaluate = |carrier: &BSplineSurface, worker: &mut Decider| {
            if std::thread::current().name() == Some("carrier-slow-helper") {
                std::thread::sleep(Duration::from_millis(50));
            }
            carrier.certified_area(&target, CARRIER_CELLS, CARRIER_BITS, worker)
        };
        let mut dec = Decider::default();
        let helpers = Helpers::new(&dec).expect("two threads run helpers");
        let board = Board {
            slots: Mutex::new((0..carriers.len()).map(|_| Slot::Open).collect()),
            changed: Condvar::new(),
            next: AtomicUsize::new(0),
        };
        let areas: Vec<Ball> = std::thread::scope(|scope| {
            std::thread::Builder::new()
                .name("carrier-slow-helper".into())
                .stack_size(helpers.stack_size())
                .spawn_scoped(scope, || {
                    helpers.run(|worker| explore(&carriers, &board, &helpers, &evaluate, worker));
                })
                .expect("helper thread");
            (0..carriers.len())
                .map(|index| {
                    take(&board, index, &mut dec, |dec| {
                        evaluate(carriers[index], dec)
                    })
                    .expect("the carrier's area is enclosed")
                })
                .collect()
        });
        assert_eq!(areas.len(), 2);
    }

    #[test]
    fn a_panicking_carrier_helper_leaves_the_writer_a_terminal_outcome() {
        let _threads = super::THREAD_COUNT_LOCK
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        struct Restore;
        impl Drop for Restore {
            fn drop(&mut self) {
                set_threads(None);
            }
        }
        let _restore = Restore;
        set_threads(Some(NonZeroUsize::new(2).unwrap()));

        let (done, finished) = mpsc::channel();
        let scene = std::thread::spawn(move || {
            let outcome = scene();
            let _ = done.send((outcome.0.clone(), outcome.1));
            outcome
        });
        let (areas, joined) = match finished.recv_timeout(Duration::from_secs(20)) {
            Ok(outcome) => outcome,
            Err(mpsc::RecvTimeoutError::Timeout) => {
                panic!("a panicking carrier helper left the writer waiting")
            }
            Err(mpsc::RecvTimeoutError::Disconnected) => match scene.join() {
                Ok(_) => unreachable!("the scene sends its outcome before it returns"),
                Err(panic) => std::panic::resume_unwind(panic),
            },
        };
        scene.join().unwrap();

        // The helper's unwind stopped at the board: every carrier is settled,
        // the helper joined cleanly, and the writer computed each area itself.
        assert!(joined, "the helper panicked out of its board");
        assert_eq!(areas.len(), 2);
    }
}
