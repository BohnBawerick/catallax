//! Piece 6 of catallax: measurement.
//!
//! Body mass properties, face centroids and areas, edge arc lengths and midpoints,
//! straight edge-pair distances and angles, face and edge pair distances, centre
//! distances and angles, and axis-aligned bounds, as proven enclosures from
//! exact definitions.
//!
//! The contract is `docs/pieces/06-measurement.md`.
//!
//! Planar rational boundaries use exact polynomial integration. Closed circles
//! and polynomial forms on rationally framed line, circle and ellipse arcs use
//! exact antiderivatives. Other arcs use piece 4's certified traces and degree-19
//! Taylor quadrature with a degree-20 whole-panel remainder.
//! Distance-feature queries also reduce exact rational construction constants
//! and use algebraic trim endpoints. Certified meridian/parallel torus
//! rectangles use product antiderivatives, including long-arc and complement
//! corrections. Uncovered finite curved distance trims retain a typed refusal.
//! Straight cone generators ending at the apex have identically zero boundary
//! integrands; their exact zero avoids a removable radial-frame singularity.
//!
//! Every face uses the divergence fields `p / 3` for volume and
//! `p_i^2 e_i / 2` for first moments, in one translated frame per body.
//! Spherical harmonics reduce sphere moments to polynomial boundary integrals;
//! an area gauge supplies the pole term. Torus integration lifts the tube angle
//! around each loop and includes the noncontractible-loop correction.
//! Whole-surface lift bounds retain both the empty and full endpoints, including
//! a closed surface represented with coincident seam boundaries.
//!
//! Ball operations share a fresh deterministic budget for each property.
//! Integral subdivision and precision refine independently. Only the wide panels
//! along a trace are halved, so that one sharp bend does not spend the allowance of the
//! whole boundary. The last certified
//! integral enclosure survives exhaustion, with a width mark for each unmet property.
//! Independent spline contributions can run on separate threads. Each attempt
//! admits their work and adds their enclosures in the original face order.
//! Bounds refinement refuses exhausted work. Body centroids require nonzero volume;
//! face centroids require nonzero area.
//!
//! `cargo bench -p catallax-measure --bench speed` reports wall time, enclosure widths
//! and public Decider statistics. `CATALLAX_MEASURE_BENCH_QUICK=1` selects default
//! accuracy; `CATALLAX_MEASURE_BENCH_CASE=cylinder` selects a case by name.

use catallax_numbers::{
    Answer, Answered, Ball, BoundKind, Decider, Mark, MarkLog, Rational, Real, Refusal, Sign,
};
use catallax_shapes::{Isometry, Point3, Vector3};
use catallax_topology::{BodyId, BodyKind, FaceId, Model, made_from};

mod bezier_extrusion;
mod bounds;
/// Certified minimum distances between trimmed analytic faces and points.
pub mod distance;
mod edge;
mod engine;
mod entity;
mod fitted;
pub use bounds::BoundingBox;
mod integrate;
mod junction;
pub use junction::AREA_OF_DEFINITION;
mod linear_fillet;
mod mitre;
mod offset_prism;
mod pair;
mod pipe;
mod planar;
mod rational_patch;
mod ring;
mod saddle;
mod surface;
mod torus;
mod trimmed_patch;
/// The weight of any closed solid over its real faces, with a stated error.
pub mod weigh;

pub use fitted::MEASURED_MARK;

pub use entity::{PairEntity, PairRequest};
pub use offset_prism::{
    elliptic_offset_prism_mass_properties, elliptic_offset_prism_volume_area_centroid,
};
pub use pair::EdgePairRequest;

/// A proven enclosure `[lo, hi]` with exact rational ends.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct Enclosure {
    /// Lower end.
    pub lo: Rational,
    /// Upper end.
    pub hi: Rational,
}

impl Enclosure {
    /// `hi - lo`.
    pub fn width(&self) -> Rational {
        &self.hi - &self.lo
    }

    /// Whether `value` lies in the enclosure.
    pub fn contains(&self, value: &Rational) -> bool {
        self.lo <= *value && *value <= self.hi
    }

    /// Whether `lo == hi`.
    pub fn is_exact(&self) -> bool {
        self.lo == self.hi
    }

    fn exact(value: Rational) -> Self {
        Self {
            lo: value.clone(),
            hi: value,
        }
    }

    fn from_ball(value: &Ball) -> Self {
        Self {
            lo: value.lo(),
            hi: value.hi(),
        }
    }
}

/// Requested width: at most `max(relative * |value|, absolute)`.
///
/// A centre of mass is one vector and an inertia one tensor. Each coordinate and entry
/// is asked for against the size of the whole, since one of them may be zero: the
/// distance of the centre from the origin with the size of the solid, and the largest
/// entry of the tensor. A turn of the solid then changes nothing.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct Accuracy {
    /// Relative part.
    pub relative: Rational,
    /// Absolute part, in model units of the quantity.
    pub absolute: Rational,
}

impl Default for Accuracy {
    fn default() -> Self {
        Self {
            relative: Rational::parse("1e-12").unwrap(),
            absolute: Rational::parse("1e-30").unwrap(),
        }
    }
}

impl Accuracy {
    fn validate(&self) {
        assert!(
            self.relative.sign() != Sign::Negative && self.absolute.sign() != Sign::Negative,
            "negative measurement accuracy"
        );
    }

    /// How wide an enclosure may be to be as accurate as asked.
    pub fn allowed_width(&self, enclosure: &Enclosure) -> Rational {
        let magnitude = if enclosure.lo.sign() == enclosure.hi.sign() {
            enclosure.lo.abs().min(enclosure.hi.abs())
        } else {
            Rational::zero()
        };
        (&self.relative * &magnitude).max(self.absolute.clone())
    }

    /// The same request for numbers that are parts of one quantity of this size: the
    /// coordinates of a vector, or the entries of a tensor. One of them may be zero,
    /// and no width is small against zero. It is as accurate as the whole is.
    fn of_size(&self, size: &Rational) -> Self {
        Self {
            relative: self.relative.clone(),
            absolute: (&self.relative * size).max(self.absolute.clone()),
        }
    }

    /// What is asked of a centre of mass: against its distance from the origin and the
    /// size of its solid.
    pub fn of_centre(&self, centre: &[Enclosure; 3], volume: &Enclosure) -> Self {
        let far = centre
            .iter()
            .map(least_size)
            .max()
            .expect("three coordinates");
        self.of_size(&(far + length_within(volume)))
    }

    /// What is asked of an inertia tensor: against its largest entry, which is on the
    /// diagonal.
    pub fn of_tensor(&self, tensor: &InertiaTensor) -> Self {
        let most = (0..3).map(|i| least_size(&tensor[i][i])).max();
        self.of_size(&most.expect("three entries"))
    }

    fn reached(&self, enclosure: &Enclosure) -> bool {
        enclosure.width() <= self.allowed_width(enclosure)
    }

    fn mark(&self, marks: &mut MarkLog, values: &[&Enclosure], property: &str) {
        if values.iter().any(|value| !self.reached(value)) {
            let width = values.iter().map(|value| value.width()).max().unwrap();
            marks.push(Mark::new(
                "measure.accuracy-not-reached",
                BoundKind::Value,
                width,
                format!("{property} width exceeds the requested accuracy"),
            ));
        }
    }
}

/// The least size that an enclosed number may have.
fn least_size(value: &Enclosure) -> Rational {
    if value.lo.sign() == value.hi.sign() {
        value.lo.abs().min(value.hi.abs())
    } else {
        Rational::zero()
    }
}

/// A length no longer than a solid of this volume is wide: a power of two whose cube is
/// no more than the volume.
fn length_within(volume: &Enclosure) -> Rational {
    let least = least_size(volume);
    let power = (least.to_f64_nearest().log2() / 3.0).floor();
    if !power.is_finite() {
        return Rational::zero();
    }
    // Rounding may have led one too high.
    let power = power as i64;
    let length = Rational::one().mul_pow2(power);
    if &(&length * &length) * &length <= least {
        length
    } else {
        length.mul_pow2(-1)
    }
}

/// Mass properties of a body.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct MassProperties {
    /// Volume.
    pub volume: Enclosure,
    /// Surface area.
    pub area: Enclosure,
    /// Centre of mass; `None` exactly when the body is `Empty`.
    pub centroid: Option<[Enclosure; 3]>,
    /// Unit-density inertia about the centroid, in model axes. `None` for `Empty`.
    pub inertia: Option<InertiaTensor>,
}

impl MassProperties {
    /// Whether the centre and the tensor are as accurate as asked.
    fn reached(&self, accuracy: &Accuracy) -> bool {
        let centre = self.centroid.iter().all(|centre| {
            let asked = accuracy.of_centre(centre, &self.volume);
            centre.iter().all(|value| asked.reached(value))
        });
        centre
            && self.inertia.iter().all(|tensor| {
                let asked = accuracy.of_tensor(tensor);
                tensor.iter().flatten().all(|value| asked.reached(value))
            })
    }

    /// The same body after a rigid motion: the volume and area stay, the centre
    /// moves with it and the inertia tensor turns. No face is read again.
    pub fn moved(&self, map: &Isometry, dec: &Decider) -> Result<Self, Refusal> {
        Ok(Self {
            volume: self.volume.clone(),
            area: self.area.clone(),
            centroid: self
                .centroid
                .as_ref()
                .map(|centre| {
                    moved_centre(centre, map, &(widest(centre) * Rational::from_i64(4)), dec)
                })
                .transpose()?,
            inertia: self
                .inertia
                .as_ref()
                .map(|tensor| {
                    let limit = widest(tensor.iter().flatten()) * Rational::from_i64(TURNED_SHARE);
                    moved_tensor(tensor, map, &limit, dec)
                })
                .transpose()?,
        })
    }
}

/// The most bits that a root in a turn is read to.
const TURN_BITS: u32 = 256;

/// What a turn makes of measured values that are none larger than `largest`, with
/// its roots read only as sharply as a width of `limit` needs. What such a root
/// costs grows fast with its precision. Any precision encloses the right values, a
/// low one only wider.
fn turned<T>(
    map: &Isometry,
    largest: &Rational,
    limit: &Rational,
    dec: &Decider,
    turn: impl Fn(&[[Enclosure; 3]; 3], &[Enclosure; 3]) -> T,
    widest: impl Fn(&T) -> Rational,
) -> Result<T, Refusal> {
    // A sum of nine products, each with two rounded factors.
    const GUARD: u64 = 8;
    let most = TURN_BITS.min(dec.policy().max_precision_bits);
    let mut bits = if limit.is_zero() {
        most
    } else {
        let ratio = largest / limit;
        let above = ratio.numerator().bit_length() + GUARD;
        let bits = above.saturating_sub(ratio.denominator().bit_length());
        u32::try_from(bits).unwrap_or(most).max(64).min(most)
    };
    let [a, b, c] = map.matrix();
    let t = &map.translation;
    loop {
        let read = |[x, y, z]: [&Real; 3]| -> Result<[Enclosure; 3], Refusal> {
            let one = |value: &Real| -> Result<Enclosure, Refusal> {
                Ok(match value.rational_ref() {
                    Some(value) => Enclosure::exact(value.clone()),
                    None => Enclosure::from_ball(&dec.enclose_at(value, bits)?),
                })
            };
            Ok([one(x)?, one(y)?, one(z)?])
        };
        let rows = [
            read(a.each_ref())?,
            read(b.each_ref())?,
            read(c.each_ref())?,
        ];
        let found = turn(&rows, &read([&t.x, &t.y, &t.z])?);
        if bits == most || widest(&found) <= *limit {
            return Ok(found);
        }
        bits = bits.saturating_mul(2).min(most);
    }
}

/// The largest size among values.
fn largest<'a>(values: impl IntoIterator<Item = &'a Enclosure>) -> Rational {
    values
        .into_iter()
        .map(|value| value.lo.abs().max(value.hi.abs()))
        .max()
        .unwrap_or_else(Rational::zero)
}

fn widest<'a>(values: impl IntoIterator<Item = &'a Enclosure>) -> Rational {
    values
        .into_iter()
        .map(Enclosure::width)
        .max()
        .unwrap_or_else(Rational::zero)
}

fn moved_centre(
    centre: &[Enclosure; 3],
    map: &Isometry,
    limit: &Rational,
    dec: &Decider,
) -> Result<[Enclosure; 3], Refusal> {
    turned(
        map,
        &largest(centre),
        limit,
        dec,
        |rows, shift| {
            std::array::from_fn(|i| {
                rows[i]
                    .iter()
                    .zip(centre)
                    .fold(shift[i].clone(), |total, (a, x)| {
                        sum(&total, &product(a, x))
                    })
            })
        },
        |moved: &[Enclosure; 3]| widest(moved),
    )
}

/// A turn leaves every multiple of the unit tensor as it is. So the middle one of
/// the three moments is taken off first and put back after, exactly. What is
/// turned then is only how the moments differ, and a body that is round about an
/// axis stays so.
fn moved_tensor(
    tensor: &InertiaTensor,
    map: &Isometry,
    limit: &Rational,
    dec: &Decider,
) -> Result<InertiaTensor, Refusal> {
    let mut middle = [0, 1, 2].map(|i| (&tensor[i][i].lo + &tensor[i][i].hi).mul_pow2(-1));
    middle.sort();
    let shared = Enclosure::exact(middle[1].clone());
    let apart: InertiaTensor = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                difference(&tensor[i][j], &shared)
            } else {
                tensor[i][j].clone()
            }
        })
    });
    turned(
        map,
        &largest(apart.iter().flatten()),
        limit,
        dec,
        |rows, _| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    // The tensor is symmetric, and so is what is stated.
                    let (i, j) = (i.min(j), i.max(j));
                    let start = if i == j {
                        shared.clone()
                    } else {
                        Enclosure::exact(Rational::zero())
                    };
                    (0..9).fold(start, |total, at| {
                        let (k, l) = (at / 3, at % 3);
                        let turned = product(&rows[i][k], &rows[j][l]);
                        sum(&total, &product(&turned, &apart[k][l]))
                    })
                })
            })
        },
        |moved: &InertiaTensor| widest(moved.iter().flatten()),
    )
}

/// The body that a turned copy was made from, and the motion. Every measure of a
/// whole body asks here: a motion changes no volume and no area, and takes the
/// centre and the tensor with it. The copy's own numbers are long fractions or
/// roots and say nothing more. Nothing for any other body, and for a fitted blend,
/// whose measures belong to its definition.
fn source_of(model: &Model, body: BodyId) -> Result<Option<(BodyId, Isometry)>, Refusal> {
    let (source, map) = made_from(model, body);
    if source == body || junction::of(model, source)?.is_some() {
        return Ok(None);
    }
    // A turn by an angle puts the same few roots into every coordinate.
    catallax_numbers::reuse_operation_enclosures();
    Ok(Some((source, map)))
}

/// How much finer a source is measured than its turned copy was asked for. An
/// entry of a turned tensor sums nine products, each as wide as an entry.
const TURNED_SHARE: i64 = 16;

/// The accuracy that a source is measured to for its turned copy.
fn finer(accuracy: &Accuracy) -> Accuracy {
    let share = Rational::from_i64(TURNED_SHARE);
    Accuracy {
        relative: &accuracy.relative / &share,
        absolute: &accuracy.absolute / &share,
    }
}

/// The centre of a turned copy, and its source's. The motion may take the solid to the
/// origin, so the source's centre is asked for against the size of the solid alone.
fn moved_centroid(
    model: &Model,
    (source, map): &(BodyId, Isometry),
    accuracy: &Accuracy,
    volume: &Enclosure,
    traces: &mut engine::TraceCache,
    dec: &mut Decider,
) -> Result<(Answer<[Enclosure; 3]>, [Enclosure; 3]), Refusal> {
    let faces = solid_faces(model, *source)?;
    let anchor = engine::anchor(model, &faces);
    let asked = Accuracy {
        relative: Rational::zero(),
        absolute: accuracy.of_size(&length_within(volume)).absolute,
    };
    let answer = engine::measure(
        model,
        &faces,
        &anchor,
        &finer(&asked),
        surface::Property::Centroid,
        traces,
        dec,
    )?;
    let own: [Enclosure; 3] = answer.value.try_into().expect("three coordinates");
    centre_says_something(model, *source, volume, &own, dec)?;
    let moved = moved_centre(&own, map, &asked.absolute, dec)?;
    let mut marks = MarkLog::default();
    let reached = accuracy.of_centre(&moved, volume);
    reached.mark(&mut marks, &moved.each_ref(), "centroid");
    Ok((Answer::with_marks(moved, marks), own))
}

/// The tensor of a turned copy, from its source's volume and centre.
fn moved_inertia(
    model: &Model,
    (source, map): &(BodyId, Isometry),
    accuracy: &Accuracy,
    volume: &Enclosure,
    centre: &[Enclosure; 3],
    traces: &mut engine::TraceCache,
    dec: &mut Decider,
) -> Answered<InertiaTensor> {
    let own = inertia_from_centroid(
        model,
        *source,
        &finer(accuracy),
        volume,
        Some(centre),
        None,
        traces,
        dec,
    )?
    .value
    .expect("a body with a centre has a tensor");
    // A turn keeps the sum of the three moments, so the largest is never less than a
    // third of what it was.
    let limit = &accuracy.of_tensor(&own).absolute / &Rational::from_i64(3);
    let moved = moved_tensor(&own, map, &limit, dec)?;
    let mut marks = MarkLog::default();
    let values: Vec<&Enclosure> = moved.iter().flatten().collect();
    accuracy
        .of_tensor(&moved)
        .mark(&mut marks, &values, "inertia");
    Ok(Answer::with_marks(moved, marks))
}

/// The three original properties, without requesting second-moment integration.
#[derive(Clone, PartialEq, Eq, Hash, Debug)]
pub struct VolumeAreaCentroid {
    /// Volume.
    pub volume: Enclosure,
    /// Surface area.
    pub area: Enclosure,
    /// Centre of mass; `None` exactly for an empty body.
    pub centroid: Option<[Enclosure; 3]>,
}

/// Volume, area, centre of mass and centroidal unit-density inertia.
pub fn mass_properties(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<MassProperties> {
    require_solid(model, body)?;
    if let Some(fitted) = fitted::of(model, body, accuracy, dec)? {
        return fitted.whole();
    }
    // A turn by an angle puts the same few roots into every coordinate.
    catallax_numbers::reuse_operation_enclosures();
    let mut traces = engine::TraceCache::grouped();
    if let Some(source) = source_of(model, body)? {
        let (base, centre) = moved_base(model, &source, accuracy, &mut traces, dec)?;
        let mut marks = base.marks;
        let mut inertia = None;
        if let Some(centre) = &centre {
            let volume = &base.value.volume;
            let tensor = moved_inertia(model, &source, accuracy, volume, centre, &mut traces, dec)?;
            marks.extend(&tensor.marks);
            inertia = Some(tensor.value);
        }
        let VolumeAreaCentroid {
            volume,
            area,
            centroid,
        } = base.value;
        return Ok(Answer::with_marks(
            MassProperties {
                volume,
                area,
                centroid,
                inertia,
            },
            marks,
        ));
    }
    let junction = junction::of(model, body)?;
    let (base, ring) = if let Some(junction) = &junction {
        junction.refuse_second_moments()?;
        accuracy.validate();
        let (base, ring) = junction.properties_with_ring(
            model,
            accuracy,
            junction::Scope::Represented,
            true,
            &mut traces,
            dec,
        )?;
        (base, Some(ring))
    } else {
        (
            base_properties(model, body, accuracy, &mut traces, dec)?,
            None,
        )
    };
    let inertia = inertia_from_centroid(
        model,
        body,
        accuracy,
        &base.value.volume,
        base.value.centroid.as_ref(),
        junction.as_ref().zip(ring.as_ref()),
        &mut traces,
        dec,
    )?;
    let mut marks = base.marks;
    marks.extend(&inertia.marks);
    Ok(Answer::with_marks(
        MassProperties {
            volume: base.value.volume,
            area: base.value.area,
            centroid: base.value.centroid,
            inertia: inertia.value,
        },
        marks,
    ))
}

/// Each mass property by itself, proven or with the reason it is not.
///
/// The centroid is asked only where the volume is proven, and the inertia only
/// where the centroid is: otherwise each has the refusal of the one it needs.
#[derive(Clone, Debug)]
pub struct PropertiesInTurn {
    /// Volume.
    pub volume: Answered<Enclosure>,
    /// Surface area.
    pub area: Answered<Enclosure>,
    /// Centre of mass; `None` exactly for an empty body.
    pub centroid: Answered<Option<[Enclosure; 3]>>,
    /// Unit-density inertia about the centroid. `None` for an empty body.
    pub inertia: Answered<Option<InertiaTensor>>,
}

/// Asks for the mass properties one after another, the volume first, each with
/// at most `each` units of the request's work.
///
/// [`mass_properties`] answers all of them or refuses. The properties of one
/// body can differ in cost by a hundred times: where a round stands on a spline
/// wall the volume is a few line integrals, and each of the six second moments
/// a long one. A request for all of them then spends its whole allowance on
/// the last, and its refusal takes the volume with it. Here a property that
/// runs out of its share refuses alone with [`catallax_numbers::ATTEMPT_CAP`],
/// gives its work back, and leaves the others as they were proven. The share
/// is a number of work units, so the answer is the same on every machine.
///
/// An error is a body that has no mass properties at all.
pub fn properties_in_turn(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    each: u64,
    dec: &mut Decider,
) -> Result<PropertiesInTurn, Refusal> {
    fn capped<T>(each: u64, run: impl FnOnce() -> Result<T, Refusal>) -> Result<T, Refusal> {
        catallax_numbers::capped_attempt(|| {
            catallax_numbers::cap_attempt(each);
            run()
        })
    }
    require_solid(model, body)?;
    accuracy.validate();
    let volume = capped(each, || volume(model, body, accuracy, dec));
    let area = capped(each, || area(model, body, accuracy, dec));
    let centroid = match &volume {
        Err(refusal) => Err(refusal.clone()),
        Ok(_) => capped(each, || centroid(model, body, accuracy, dec)),
    };
    let inertia = match &centroid {
        Err(refusal) => Err(refusal.clone()),
        Ok(_) => capped(each, || inertia(model, body, accuracy, dec)),
    };
    Ok(PropertiesInTurn {
        volume,
        area,
        centroid,
        inertia,
    })
}

/// Requests volume, area and centroid without requesting inertia. Each property
/// retains its own budget; edge traces and failed sphere-gauge attempts are shared.
pub fn volume_area_centroid(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<VolumeAreaCentroid> {
    require_solid(model, body)?;
    if let Some(fitted) = fitted::of(model, body, accuracy, dec)? {
        return fitted.base();
    }
    base_properties(
        model,
        body,
        accuracy,
        &mut engine::TraceCache::grouped(),
        dec,
    )
}

/// Properties of a retained sweep fit. Complete patch faces can reduce
/// the travel integral when the homogeneous weight is independent of travel.
pub fn swept_volume_area_centroid(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<VolumeAreaCentroid> {
    require_solid(model, body)?;
    if let Some(fitted) = fitted::of(model, body, accuracy, dec)? {
        return fitted.base();
    }
    let mut traces = engine::TraceCache::grouped();
    traces.fitted_patches = true;
    base_properties(model, body, accuracy, &mut traces, dec)
}

fn base_properties(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    traces: &mut engine::TraceCache,
    dec: &mut Decider,
) -> Answered<VolumeAreaCentroid> {
    require_solid(model, body)?;
    accuracy.validate();
    if let Some(source) = source_of(model, body)? {
        return moved_base(model, &source, accuracy, traces, dec).map(|(answer, _)| answer);
    }
    if let Some(junction) = junction::of(model, body)? {
        return junction.properties(model, accuracy, junction::Scope::Represented, traces, dec);
    }
    let volume = scalar(
        model,
        body,
        accuracy,
        surface::Property::Volume,
        traces,
        dec,
    )?;
    let area = scalar(model, body, accuracy, surface::Property::Area, traces, dec)?;
    let mut marks = volume.marks;
    marks.extend(&area.marks);
    let centroid = base_centroid(model, body, accuracy, &volume.value, traces, dec)?;
    if let Some(values) = &centroid {
        let asked = accuracy.of_centre(values, &volume.value);
        asked.mark(&mut marks, &values.each_ref(), "centroid");
    }
    Ok(Answer::with_marks(
        VolumeAreaCentroid {
            volume: volume.value,
            area: area.value,
            centroid,
        },
        marks,
    ))
}

/// Volume, area and centre of a turned copy, and its source's centre.
#[allow(clippy::type_complexity)]
fn moved_base(
    model: &Model,
    source: &(BodyId, Isometry),
    accuracy: &Accuracy,
    traces: &mut engine::TraceCache,
    dec: &mut Decider,
) -> Result<(Answer<VolumeAreaCentroid>, Option<[Enclosure; 3]>), Refusal> {
    accuracy.validate();
    let body = source.0;
    let mut own = |property, traces: &mut engine::TraceCache| {
        scalar(model, body, accuracy, property, traces, dec)
    };
    let volume = own(surface::Property::Volume, traces)?;
    let area = own(surface::Property::Area, traces)?;
    let mut marks = volume.marks;
    marks.extend(&area.marks);
    let mut centroid = None;
    let mut centre = None;
    if has_centre(model, body, &volume.value)? {
        let (moved, own) = moved_centroid(model, source, accuracy, &volume.value, traces, dec)?;
        marks.extend(&moved.marks);
        (centroid, centre) = (Some(moved.value), Some(own));
    }
    let value = VolumeAreaCentroid {
        volume: volume.value,
        area: area.value,
        centroid,
    };
    Ok((Answer::with_marks(value, marks), centre))
}

/// Whether a body of this volume has a centre. One whose volume is not known to
/// differ from zero has none that can be stated.
fn has_centre(model: &Model, body: BodyId, volume: &Enclosure) -> Result<bool, Refusal> {
    if model.body(body).kind == BodyKind::Empty {
        return Ok(false);
    }
    if volume.contains(&Rational::zero()) {
        return Err(Refusal::new(
            "measure.centroid-not-separated",
            "public volume enclosure includes zero after exhausting its budget",
        ));
    }
    Ok(true)
}

fn base_centroid(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    volume: &Enclosure,
    traces: &mut engine::TraceCache,
    dec: &mut Decider,
) -> Result<Option<[Enclosure; 3]>, Refusal> {
    if !has_centre(model, body, volume)? {
        return Ok(None);
    }
    let faces = solid_faces(model, body)?;
    let anchor = engine::anchor(model, &faces);
    let answer = engine::measure(
        model,
        &faces,
        &anchor,
        &accuracy.of_size(&length_within(volume)),
        surface::Property::Centroid,
        traces,
        dec,
    )?;
    let centre: [Enclosure; 3] = answer.value.try_into().unwrap();
    centre_says_something(model, body, volume, &centre, dec)?;
    Ok(Some(centre))
}

/// Volume, area and centroid of a fitted blend's exact definition, without the
/// carrier's displacement. Any other body refuses.
pub fn blend_definition_properties(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<VolumeAreaCentroid> {
    require_solid(model, body)?;
    accuracy.validate();
    junction::of(model, body)?
        .ok_or_else(|| {
            Refusal::new(
                "measure.unsupported-surface",
                "this body has no fitted blend definition",
            )
        })?
        .properties(
            model,
            accuracy,
            junction::Scope::Definition,
            &mut engine::TraceCache::grouped(),
            dec,
        )
}

/// Symmetric unit-density inertia tensor, in model axes and model length units
/// to the fifth power. Off-diagonal entries are negative products of inertia.
pub type InertiaTensor = [[Enclosure; 3]; 3];

/// Centre of mass. Empty bodies have no centre.
pub fn centroid(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Option<[Enclosure; 3]>> {
    require_solid(model, body)?;
    if let Some(fitted) = fitted::of(model, body, accuracy, dec)? {
        return fitted.centroid();
    }
    accuracy.validate();
    // A fitted blend's centre is the junction's, which encloses both the exact
    // definition and the fitted carriers, as `volume_area_centroid` states it.
    if let Some(junction) = junction::of(model, body)? {
        return junction
            .centroid(model, accuracy, &mut engine::TraceCache::grouped(), dec)
            .map(|answer| answer.map(Some));
    }
    if model.body(body).kind == BodyKind::Empty {
        return Ok(Answer::exact(None));
    }
    // The solid's size, which a rough volume tells and a motion keeps.
    let source = source_of(model, body)?;
    let still = source.as_ref().map_or(body, |(source, _)| *source);
    let rough = Accuracy {
        relative: Rational::one().mul_pow2(-4),
        absolute: Rational::zero(),
    };
    let traces = &mut engine::TraceCache::grouped();
    let property = surface::Property::Volume;
    let volume = unchecked_scalar(model, still, &rough, property, traces, dec)?.value;
    if let Some(source) = source {
        has_centre(model, still, &volume)?;
        return moved_centroid(model, &source, accuracy, &volume, traces, dec)
            .map(|(answer, _)| answer.map(Some));
    }
    let centre = base_centroid(model, body, accuracy, &volume, traces, dec)?;
    let mut marks = MarkLog::new();
    if let Some(values) = &centre {
        let asked = accuracy.of_centre(values, &volume);
        asked.mark(&mut marks, &values.each_ref(), "centroid");
    }
    Ok(Answer::with_marks(centre, marks))
}

/// Proven unit-density inertia about the centroid. Measurement does not mutate
/// the body. Unsupported bodies retain the ordinary measurement refusal.
///
/// A fitted blend's inertia encloses both its exact definition's and its
/// fitted carriers'. It uses certified volume and centre enclosures.
pub fn inertia(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Option<InertiaTensor>> {
    require_solid(model, body)?;
    if let Some(fitted) = fitted::of(model, body, accuracy, dec)? {
        return fitted.inertia();
    }
    if let Some(junction) = junction::of(model, body)? {
        junction.refuse_second_moments()?;
        accuracy.validate();
        let mut traces = engine::TraceCache::grouped();
        let (volume, ring) = junction.volume_for_inertia(model, accuracy, &mut traces, dec)?;
        return inertia_from_centroid(
            model,
            body,
            accuracy,
            &volume,
            None,
            Some((&junction, &ring)),
            &mut traces,
            dec,
        );
    }
    if let Some(source) = source_of(model, body)? {
        let volume = volume(model, source.0, accuracy, dec)?;
        let Some(centre) = centroid(model, source.0, accuracy, dec)?.value else {
            return Ok(Answer::exact(None));
        };
        let traces = &mut engine::TraceCache::new();
        return moved_inertia(
            model,
            &source,
            accuracy,
            &volume.value,
            &centre,
            traces,
            dec,
        )
        .map(|answer| answer.map(Some));
    }
    let volume = volume(model, body, accuracy, dec)?;
    let center = centroid(model, body, accuracy, dec)?;
    inertia_from_centroid(
        model,
        body,
        accuracy,
        &volume.value,
        center.value.as_ref(),
        None,
        &mut engine::TraceCache::new(),
        dec,
    )
}

#[allow(clippy::too_many_arguments)]
fn inertia_from_centroid(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    volume: &Enclosure,
    center: Option<&[Enclosure; 3]>,
    junction: Option<(&junction::Junction<'_>, &junction::Ring)>,
    traces: &mut engine::TraceCache,
    dec: &mut Decider,
) -> Answered<Option<InertiaTensor>> {
    // No solid of a volume has a smaller inertia than a ball, about 0.15 times the fifth
    // power of the cube root of it. An eighth of the power is less.
    let length = length_within(volume);
    let square = &length * &length;
    let accuracy = &accuracy.of_size(&(&(&square * &square) * &length).mul_pow2(-3));
    let raw_accuracy = Accuracy {
        relative: &accuracy.relative / &Rational::from_i64(4),
        absolute: &accuracy.absolute / &Rational::from_i64(4),
    };
    // A fitted blend's centre is as wide as its carriers' moment slack makes
    // it, which no tighter request narrows, and the engine cannot chart its
    // fitted faces, so it keeps the centre it has.
    if let Some((junction, ring)) = junction {
        let (frame, center) = ring.inertia_center(volume)?;
        return centroidal(accuracy, volume, &center, |offset| {
            let anchor = frame.plus(&offset.minus(&catallax_shapes::RPoint3::origin()));
            junction.second_moments(model, &raw_accuracy, volume, ring, &anchor, traces, dec)
        });
    }
    let Some(center) = center else {
        return Ok(Answer::exact(None));
    };
    let faces = solid_faces(model, body)?;
    // A centroid accurate enough for position need not be accurate enough for
    // inertia: its error is squared and multiplied by volume. Tighten only when
    // that parallel-axis uncertainty could exceed the tensor's absolute floor.
    let volume_magnitude = volume.lo.abs().max(volume.hi.abs());
    let center_width = center.iter().map(Enclosure::width).max().unwrap();
    let correction_bound = &volume_magnitude * &(&center_width * &center_width);
    let refined_center: Option<[Enclosure; 3]> = if !accuracy.absolute.is_zero()
        && correction_bound > &accuracy.absolute / &Rational::from_i64(16)
    {
        let tight = Accuracy {
            relative: Rational::zero(),
            absolute: (&accuracy.absolute
                / &((&volume_magnitude + &Rational::one()) * Rational::from_i64(16)))
                .min(Rational::one()),
        };
        let anchor = engine::anchor(model, &faces);
        match engine::measure(
            model,
            &faces,
            &anchor,
            &tight,
            surface::Property::Centroid,
            traces,
            dec,
        ) {
            Ok(answer) => Some(answer.value.try_into().unwrap()),
            // Keep the already certified centre if refinement cannot start.
            Err(refusal) if refusal.code == "measure.budget-exhausted" => None,
            Err(refusal) => return Err(refusal),
        }
    } else {
        None
    };
    let center = refined_center.as_ref().unwrap_or(center);
    centroidal(accuracy, volume, center, |anchor| {
        let mut moments: InertiaTensor =
            std::array::from_fn(|_| std::array::from_fn(|_| Enclosure::exact(Rational::zero())));
        for (i, j) in saddle::PAIRS {
            let mut answer = engine::measure(
                model,
                &faces,
                anchor,
                &raw_accuracy,
                surface::Property::SecondMoment(i, j),
                traces,
                dec,
            )?;
            moments[i][j] = answer.value.remove(0);
        }
        Ok(moments)
    })
}

// The centroidal tensor from raw second moments about the centre enclosure's
// midpoint, which `raw` measures, by an interval parallel-axis shift.
fn centroidal(
    accuracy: &Accuracy,
    volume: &Enclosure,
    center: &[Enclosure; 3],
    raw: impl FnOnce(&catallax_shapes::RPoint3) -> Result<InertiaTensor, Refusal>,
) -> Answered<Option<InertiaTensor>> {
    // Any point inside the centre's enclosure serves; the shortest one keeps
    // the raw moments' polynomial coefficients small.
    let midpoint = center.each_ref().map(|c| short_dyadic(&c.lo, &c.hi));
    let anchor = catallax_shapes::RPoint3::new(
        midpoint[0].clone(),
        midpoint[1].clone(),
        midpoint[2].clone(),
    );
    let offset: [Enclosure; 3] = std::array::from_fn(|i| Enclosure {
        lo: &center[i].lo - &midpoint[i],
        hi: &center[i].hi - &midpoint[i],
    });
    let mut tensor = raw(&anchor)?;
    for (i, j) in saddle::PAIRS {
        let correction = product(volume, &product(&offset[i], &offset[j]));
        let moment = difference(&tensor[i][j], &correction);
        if i == j {
            tensor[i][i] = moment;
        } else {
            tensor[i][j] = Enclosure {
                lo: -&moment.hi,
                hi: -&moment.lo,
            };
            tensor[j][i] = tensor[i][j].clone();
        }
    }
    let diagonal = std::array::from_fn::<_, 3, _>(|i| tensor[i][i].clone());
    for (i, row) in tensor.iter_mut().enumerate() {
        let a = &diagonal[(i + 1) % 3];
        let b = &diagonal[(i + 2) % 3];
        row[i] = Enclosure {
            lo: &a.lo + &b.lo,
            hi: &a.hi + &b.hi,
        };
    }
    let mut marks = MarkLog::new();
    accuracy.of_tensor(&tensor).mark(
        &mut marks,
        &[
            &tensor[0][0],
            &tensor[1][1],
            &tensor[2][2],
            &tensor[0][1],
            &tensor[0][2],
            &tensor[1][2],
        ],
        "inertia",
    );
    Ok(Answer::with_marks(Some(tensor), marks))
}

/// The point of `[lo, hi]` with the fewest binary fraction digits: zero
/// when the interval holds it, else its first multiple of `2^-k` for the
/// least `k`.
fn short_dyadic(lo: &Rational, hi: &Rational) -> Rational {
    if lo <= &Rational::zero() && &Rational::zero() <= hi {
        return Rational::zero();
    }
    for k in 0..=1024 {
        let candidate = Rational::from_integer(lo.mul_pow2(k).ceil()).mul_pow2(-k);
        if &candidate <= hi {
            return candidate;
        }
    }
    (lo + hi) / Rational::from_i64(2)
}

fn product(a: &Enclosure, b: &Enclosure) -> Enclosure {
    let values = [&a.lo * &b.lo, &a.lo * &b.hi, &a.hi * &b.lo, &a.hi * &b.hi];
    Enclosure {
        lo: values.iter().min().unwrap().clone(),
        hi: values.iter().max().unwrap().clone(),
    }
}

fn sum(a: &Enclosure, b: &Enclosure) -> Enclosure {
    Enclosure {
        lo: &a.lo + &b.lo,
        hi: &a.hi + &b.hi,
    }
}

fn difference(a: &Enclosure, b: &Enclosure) -> Enclosure {
    Enclosure {
        lo: &a.lo - &b.hi,
        hi: &a.hi - &b.lo,
    }
}

/// Volume.
pub fn volume(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    require_solid(model, body)?;
    if let Some(fitted) = fitted::of(model, body, accuracy, dec)? {
        return fitted.volume();
    }
    let body = source_of(model, body)?.map_or(body, |(source, _)| source);
    if let Some(cell) = catallax_topology::DraftedCylinder::of_body(model, body, dec)? {
        accuracy.validate();
        let factor = cell.volume_over_pi();
        let maximum = dec.policy().max_precision_bits;
        if maximum == 0 {
            return Err(Refusal::new(
                "numbers.precision-limit",
                "no volume enclosure precision available",
            ));
        }
        let mut bits = maximum.min(64);
        loop {
            dec.check_deadline()?;
            let value =
                Enclosure::from_ball(&(Ball::pi(bits) * dec.enclose_budgeted_at(&factor, bits)?));
            if accuracy.reached(&value) || bits == maximum {
                let mut marks = MarkLog::default();
                accuracy.mark(&mut marks, &[&value], "volume");
                return Ok(Answer::with_marks(value, marks));
            }
            bits = bits.saturating_mul(2).min(maximum);
        }
    }
    scalar(
        model,
        body,
        accuracy,
        surface::Property::Volume,
        &mut engine::TraceCache::new(),
        dec,
    )
}

/// Surface area.
pub fn area(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    if let Some(fitted) = fitted::of(model, body, accuracy, dec)? {
        return fitted.area();
    }
    let body = source_of(model, body)?.map_or(body, |(source, _)| source);
    scalar(
        model,
        body,
        accuracy,
        surface::Property::Area,
        &mut engine::TraceCache::new(),
        dec,
    )
}

/// Area of one face.
pub fn face_area(
    model: &Model,
    face: FaceId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    accuracy.validate();
    measure_face_area(model, face, accuracy, false, dec)
}

/// Areas of the requested faces, with answers and refusals in input order.
///
/// Each face uses the same accuracy and per-property allowance as [`face_area`].
/// Independent calls can run on the configured kernel threads; any enclosing
/// operation allowance is still charged in input order. Complete rational
/// patches use the same exact span extraction on each worker rather than
/// sharing the charged span and contribution caches used by [`face_area`].
pub fn face_areas(
    model: &Model,
    faces: &[FaceId],
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Vec<Answered<Enclosure>> {
    accuracy.validate();
    let mut answers = Vec::with_capacity(faces.len());
    let _ = catallax_numbers::scoped_in_order(
        faces.len(),
        |index, dec| measure_face_area(model, faces[index], accuracy, true, dec),
        dec,
        |_, answer, _| {
            answers.push(answer);
            std::ops::ControlFlow::<()>::Continue(())
        },
    );
    answers
}

fn measure_face_area(
    model: &Model,
    face: FaceId,
    accuracy: &Accuracy,
    independent_area: bool,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    junction::refuse_fitted_face(model, face)?;
    let single = [face];
    let faces = model.face_chart_cover(face).unwrap_or(&single);
    let anchor = engine::anchor(model, faces);
    let mut traces = engine::TraceCache::new();
    traces.independent_area = independent_area;
    let mut answer = engine::measure(
        model,
        faces,
        &anchor,
        accuracy,
        surface::Property::Area,
        &mut traces,
        dec,
    )?;
    let enclosure = answer.value.remove(0);
    accuracy.mark(&mut answer.marks, &[&enclosure], "face area");
    let answer = Answer::with_marks(enclosure, answer.marks);
    let area = surface::Property::Area;
    says_something(model, Whole::Face(face), accuracy, area, &answer, dec)?;
    Ok(answer)
}

/// Area-weighted centre of one trimmed face, independent of face orientation.
/// Returns no display-derived quantities. A zero-area face has no centre.
pub fn face_centroid(
    model: &Model,
    face: FaceId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<[Enclosure; 3]> {
    accuracy.validate();
    junction::refuse_fitted_face(model, face)?;
    let single = [face];
    let faces = model.face_chart_cover(face).unwrap_or(&single);
    let anchor = engine::anchor(model, faces);
    let answer = engine::measure(
        model,
        faces,
        &anchor,
        accuracy,
        surface::Property::FaceCentroid,
        &mut engine::TraceCache::new(),
        dec,
    )?;
    let values: [Enclosure; 3] = answer.value.try_into().unwrap();
    let error = widest(&values);
    if !values.iter().all(|value| accuracy.reached(value))
        && let Ok(sides) = sides(model, Whole::Face(face), dec)
    {
        within_box(
            "centre",
            &error,
            &sides.into_iter().max().expect("three sides"),
        )?;
    }
    let mut marks = answer.marks;
    accuracy.mark(&mut marks, &values.each_ref(), "face centroid");
    Ok(Answer::with_marks(values, marks))
}

/// Length along the exact trimmed edge.
pub fn edge_length(
    model: &Model,
    edge: catallax_topology::EdgeId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    junction::refuse_fitted_edge(model, edge)?;
    let answer = edge::measure(model, edge, accuracy, false, dec)?;
    Ok(Answer::with_marks(answer.value.0, answer.marks))
}

/// Point halfway along the edge's arc length, not the mean of its endpoints.
/// A closed edge starts at its vertex, or at the carrier seam when vertexless.
pub fn edge_midpoint(
    model: &Model,
    edge: catallax_topology::EdgeId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<[Enclosure; 3]> {
    junction::refuse_fitted_edge(model, edge)?;
    edge::midpoint(model, edge, accuracy, dec)
}

/// Certified scalar for two finite straight edges with exact rational ends.
/// Minimum distance ranges over both closed segments. Midpoint distance joins
/// their native half-arc-length points. The unoriented direction angle is
/// answered only when exact predicates prove the carriers parallel or
/// perpendicular. Rational distances stay exact; irrational roots are outward
/// enclosures. Curved, unbounded, irrationally ended or zero-length edges and
/// oblique angles refuse with typed codes.
pub fn edge_pair(
    model: &Model,
    a: catallax_topology::EdgeId,
    b: catallax_topology::EdgeId,
    request: EdgePairRequest,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    pair::measure(model, a, b, request, accuracy, dec)
}

/// Certified scalar for two faces or edges of one checked body: planes,
/// cylinders, cones, spheres and ring tori, finite straight edges and circles.
///
/// Minimum distance ranges over both closed trimmed entities. Each face, edge
/// and vertex of the two entities is a stratum; the minimum is a stationary
/// pair of some two strata, found from exact closed forms between their axes,
/// centres, core circles and planes and admitted by both exact trims. Entities
/// that share an edge or vertex answer zero; parallel planar faces keep the
/// planar witness search. A pair of strata with no closed form refuses
/// `measure.distance-uncovered` unless their boxes are at least as far apart as
/// the best admitted pair. Faces of one checked body never cross inside, so
/// transversal crossings of a cone with another carrier are not enumerated.
///
/// Centre distance joins axes, centres, straight-edge carriers and supporting
/// planes; a line or plane that meets a plane refuses `measure.centre-domain`.
/// The angle is unoriented and acute between axes and normals, where circles
/// and tori take the normal of their plane; an axis against a normal takes the
/// complement. Squared cosines 0, 1/4, 1/2, 3/4 and 1 answer
/// exactly; a sphere has no direction and refuses `measure.angle-domain`.
///
/// Distances that reduce to rationals stay exact; others are outward
/// enclosures carrying the ordinary accuracy mark when wider than requested.
/// Other carriers refuse `measure.unsupported-surface` and other curves
/// `measure.unsupported-curve`.
pub fn entity_pair(
    model: &Model,
    a: PairEntity,
    b: PairEntity,
    request: PairRequest,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    entity::measure(model, a, b, request, accuracy, dec)
}

/// Certified minimum distance between the closed boundaries of two solids in
/// one model, for any faces and any position.
///
/// One search serves every kind of face. It takes the pair of edge and face
/// pieces with the least bound and halves it until the least open bound meets
/// the distance of two places found on the parts. Everything in it runs in
/// machine intervals, so it charges almost no work. Where the pairs that are
/// left have closed forms, the answer is the exact number.
///
/// The caller must first prove that the boundaries do not cross, for example by
/// a zero overlap volume: a crossing by less than machine rounding would be
/// measured as a distance. [`clear_gap`] needs no such proof. A solid wholly
/// inside another one has a gap too.
///
/// An enclosure wider than `accuracy` carries the
/// `measure.accuracy-not-reached` mark. That happens where the gap is tiny
/// beside the parts' coordinates, and near a face whose edges cannot be placed
/// on its surface. With no place found on both solids the query refuses
/// `measure.distance-uncovered`.
pub fn solid_gap(
    model: &Model,
    a: BodyId,
    b: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    let answer = entity::solids(model, [a, b], false, accuracy, dec)?;
    let gap = answer
        .value
        .expect("only a question about crossing has no gap");
    Ok(Answer::with_marks(gap, answer.marks))
}

/// As [`solid_gap`], for solids of which nothing is known. There is an answer
/// only where the two are proven to share nothing: their boundaries are apart,
/// and every shell of either is outside the other.
pub fn clear_gap(
    model: &Model,
    a: BodyId,
    b: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Option<Enclosure>> {
    entity::solids(model, [a, b], true, accuracy, dec)
}

/// How two solids that are made to fit lie to each other.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum Fit {
    /// They share nothing and are this far apart.
    Apart(Enclosure),
    /// They come near each other, and no place of either boundary is deeper in
    /// the other solid than this, nor is the gap wider. Nor do they have the same
    /// room inside. Zero is exact.
    Touching {
        /// The length proved.
        within: Rational,
        /// How near a place of one boundary is found to the other one.
        near: Rational,
    },
    /// A place of one boundary is deeper in the other solid than the length asked
    /// about, or a place is that deep in both.
    Deep {
        /// The place, or one next to it, in model units.
        at: [Rational; 3],
        /// Both solids hold a ball of this radius about it. Zero says that none
        /// was found.
        room: Rational,
    },
    /// None of these is proved.
    Open {
        /// The gap between the boundaries, where it is bounded.
        gap: Option<Enclosure>,
    },
}

/// Whether two solids touch within a length, from two measures that are
/// bounded for any faces in any position: how deep a place of either boundary
/// lies in the other solid at most, and how far the boundaries are apart at
/// least. They touch where neither is more than `limit`. `loose` says how far a
/// face may be from the one it stands for, and widens the limit where that face
/// meets another.
///
/// A ball in both solids is looked for before anything is measured, since that
/// costs little and settles most pairs that overlap. `meet` is asked next, once
/// the boundaries are known to come that near: whether the two are proved to touch
/// exactly. Then nothing more is measured, and the length is zero. What is done is
/// charged to the request's allowance.
#[allow(clippy::too_many_arguments)]
pub fn fit(
    model: &Model,
    a: BodyId,
    b: BodyId,
    limit: &Rational,
    loose: &dyn Fn(FaceId) -> Rational,
    meet: &mut dyn FnMut(&mut Decider) -> bool,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Fit> {
    entity::fit(model, [a, b], limit, loose, meet, accuracy, dec)
}

/// Proven enclosing box of a body. An empty body has no box.
pub fn bounding_box(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<Option<BoundingBox>> {
    bounds::body(model, body, accuracy, dec)
}

/// Proven enclosing box of a face, independent of the display mesh.
/// Analytic extrema are selected with exact membership in the trimmed face.
pub fn face_bounding_box(
    model: &Model,
    face: FaceId,
    accuracy: &Accuracy,
    dec: &mut Decider,
) -> Answered<BoundingBox> {
    bounds::face(model, face, accuracy, dec)
}

/// Exact reals whose least and greatest enclose `direction . (p - origin)` over
/// a finite face, in any placement, or `None` when the face has no closed form.
/// Only plane, cylinder and cone faces bounded by lines and circles qualify.
pub fn face_heights(
    model: &Model,
    face: FaceId,
    origin: &Point3,
    direction: &Vector3,
    dec: &mut Decider,
) -> Result<Option<Vec<Real>>, Refusal> {
    bounds::face_heights(model, face, origin, direction, dec)
}

/// Exact reals whose least and greatest enclose `direction . (p - origin)` over
/// a finite edge, in any placement, or `None` when the edge has no closed form.
/// Only lines between vertices and circles qualify; an arc counts as its circle.
pub fn edge_heights(
    model: &Model,
    edge: catallax_topology::EdgeId,
    origin: &Point3,
    direction: &Vector3,
    dec: &mut Decider,
) -> Result<Option<Vec<Real>>, Refusal> {
    bounds::edge_heights(model, edge, origin, direction, dec)
}

fn require_solid(model: &Model, body: BodyId) -> Result<(), Refusal> {
    match model.body(body).kind {
        BodyKind::Solid | BodyKind::Empty => Ok(()),
        _ => Err(Refusal::new(
            "measure.not-solid",
            "measurement requires a solid or empty body",
        )),
    }
}

fn body_faces(model: &Model, body: BodyId) -> Result<Vec<FaceId>, Refusal> {
    let body = model
        .chart_expansion(body)
        .filter(|cover| cover.needs_cells())
        .map_or(body, catallax_topology::ChartExpansion::body);
    match model.body(body).kind {
        BodyKind::Solid | BodyKind::Surface | BodyKind::Empty => Ok(model.faces_of_body(body)),
        _ => Err(Refusal::new(
            "measure.unsupported-body",
            "measurement requires a supported boundary representation",
        )),
    }
}

fn solid_faces(model: &Model, body: BodyId) -> Result<Vec<FaceId>, Refusal> {
    require_solid(model, body)?;
    body_faces(model, body)
}

fn scalar(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    property: surface::Property,
    traces: &mut engine::TraceCache,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    let answer = unchecked_scalar(model, body, accuracy, property, traces, dec)?;
    says_something(model, Whole::Body(body), accuracy, property, &answer, dec)?;
    Ok(answer)
}

/// As [`scalar`], for a caller that only asks how large a body is.
fn unchecked_scalar(
    model: &Model,
    body: BodyId,
    accuracy: &Accuracy,
    property: surface::Property,
    traces: &mut engine::TraceCache,
    dec: &mut Decider,
) -> Answered<Enclosure> {
    accuracy.validate();
    let faces = if property == surface::Property::Area {
        body_faces(model, body)?
    } else {
        solid_faces(model, body)?
    };
    if model.body(body).kind != BodyKind::Surface
        && let Some(junction) = junction::of(model, body)?
    {
        return junction.scalar(model, accuracy, property, traces, dec);
    }
    if model.body(body).kind == BodyKind::Empty {
        return Ok(Answer::exact(Enclosure::exact(Rational::zero())));
    }
    let anchor = engine::anchor(model, &faces);
    let mut answer = engine::measure(model, &faces, &anchor, accuracy, property, traces, dec)?;
    let enclosure = answer.value.remove(0);
    accuracy.mark(
        &mut answer.marks,
        &[&enclosure],
        if property == surface::Property::Area {
            "area"
        } else {
            "volume"
        },
    );
    Ok(Answer::with_marks(enclosure, answer.marks))
}

/// What a number is asked of.
#[derive(Clone, Copy)]
enum Whole {
    Body(BodyId),
    Face(FaceId),
}

/// Refuses a volume or an area whose error is larger than the box of its body or
/// face: the box alone tells more than such a number.
fn says_something(
    model: &Model,
    whole: Whole,
    accuracy: &Accuracy,
    property: surface::Property,
    answer: &Answer<Enclosure>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let value = &answer.value;
    // A number that is larger than its error is no larger than what it encloses.
    if accuracy.reached(value) || value.width() <= least_size(value) {
        return Ok(());
    }
    let sides = sides(model, whole, dec)?;
    let [a, b, c] = &sides;
    let (name, limit) = if property == surface::Property::Area {
        ("area", (&(&(a * b) + &(b * c)) + &(c * a)).mul_pow2(1))
    } else {
        ("volume", &(a * b) * c)
    };
    within_box(name, &value.width(), &limit)
}

/// As [`says_something`], for the centre of a solid of this volume: an error longer
/// than the box.
fn centre_says_something(
    model: &Model,
    body: BodyId,
    volume: &Enclosure,
    centre: &[Enclosure; 3],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let error = widest(centre);
    // No solid is narrower than this.
    if error <= length_within(volume) {
        return Ok(());
    }
    let longest = sides(model, Whole::Body(body), dec)?.into_iter().max();
    within_box("centre", &error, &longest.expect("three sides"))
}

fn within_box(name: &str, error: &Rational, limit: &Rational) -> Result<(), Refusal> {
    if error <= limit {
        return Ok(());
    }
    Err(Refusal::new(
        "measure.budget-exhausted",
        format!(
            "no {name} can be given: its error is {:.1e} within the measurement budget, and the whole box allows no more than {:.1e}",
            error.to_f64_nearest(),
            limit.to_f64_nearest()
        ),
    ))
}

/// The sides of the box, to about a thousandth.
fn sides(model: &Model, whole: Whole, dec: &mut Decider) -> Result<[Rational; 3], Refusal> {
    let near = Rational::one().mul_pow2(-10);
    let accuracy = Accuracy {
        relative: near.clone(),
        absolute: near,
    };
    let bounds = match whole {
        Whole::Body(body) => bounding_box(model, body, &accuracy, dec)?.value,
        Whole::Face(face) => Some(face_bounding_box(model, face, &accuracy, dec)?.value),
    }
    .expect("a body with a volume or an area has faces");
    Ok(std::array::from_fn(|i| &bounds.max[i] - &bounds.min[i]))
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod fixtures;
