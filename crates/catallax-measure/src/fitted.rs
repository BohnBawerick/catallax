//! The weights of a solid within a tolerance.
//!
//! The integrals of [`crate::engine`] prove their number for edges that lie on their
//! faces. A stored tolerance says that they need not, and where they do not the proof
//! says nothing: two sewn parts with edges 1e-7 mm off had a volume wrong by one part in
//! a thousand and a width of 1e-12. [`crate::weigh`] weighs the slit between a face and
//! its edge too and states what the tolerances leave open. So every weight of such a
//! solid comes from there, marked as not proved.

use crate::weigh::{Measured, WITHIN, Weight, weigh_body};
use crate::{Accuracy, Enclosure, InertiaTensor, MassProperties, VolumeAreaCentroid};
use catallax_numbers::{Answer, BoundKind, Decider, Mark, MarkLog, Rational, Refusal};
use catallax_shapes::{SplineSupport, Surface};
use catallax_topology::{BodyId, BodyKind, Model};

/// The mark of a weight that is measured and not proved.
pub const MEASURED_MARK: &str = "measure.within-a-tolerance";

/// What a solid within a tolerance weighs.
pub(crate) struct Fitted<'a> {
    weight: Weight,
    accuracy: &'a Accuracy,
}

/// Whether a solid stores a tolerance, or has a face that no proved integral reads: one
/// that is known by its parameters alone, or a part of a surface of several charts. A loft
/// as it was built keeps its charts as faces of their own, and those are read. A cut
/// through it does not keep them.
fn serves(model: &Model, body: BodyId, dec: &mut Decider) -> Result<bool, Refusal> {
    if model.body(body).kind != BodyKind::Solid {
        return Ok(false);
    }
    if model.largest_tolerance(body).is_some() {
        return Ok(true);
    }
    for face in model.faces_of_body(body) {
        match model.geom().surface(model.face(face).surface) {
            Surface::Charted(_) => return Ok(true),
            Surface::BSpline(SplineSupport::RationalAtlas(atlas))
                if model.chart_expansion(body).is_none()
                    && !crate::rational_patch::atlas_is_whole_face(model, face, atlas, dec)? =>
            {
                return Ok(true);
            }
            _ => {}
        }
    }
    Ok(false)
}

/// Weighs a solid within a tolerance. Nothing for any other body.
pub(crate) fn of<'a>(
    model: &Model,
    body: BodyId,
    accuracy: &'a Accuracy,
    dec: &mut Decider,
) -> Result<Option<Fitted<'a>>, Refusal> {
    if !serves(model, body, dec)? {
        return Ok(None);
    }
    accuracy.validate();
    let weight = weigh_body(model, body, WITHIN, dec)?;
    Ok(Some(Fitted { weight, accuracy }))
}

fn enclosed(measured: &Measured) -> Result<Enclosure, Refusal> {
    let exact = |x: f64| {
        Rational::from_f64_exact(x)
            .ok_or_else(|| Refusal::new("measure.not-finite", "a weight is no finite number"))
    };
    let (value, error) = (exact(measured.value)?, exact(measured.error)?);
    Ok(Enclosure {
        lo: &value - &error,
        hi: &value + &error,
    })
}

fn three(measured: &[Measured; 3]) -> Result<[Enclosure; 3], Refusal> {
    let [x, y, z] = measured.each_ref().map(enclosed);
    Ok([x?, y?, z?])
}

impl Fitted<'_> {
    /// One property with its mark, and the accuracy's own where it was not reached.
    fn answer<T>(
        &self,
        value: T,
        property: &str,
        asked: &Accuracy,
        parts: impl Fn(&T) -> Vec<&Enclosure>,
    ) -> Answer<T> {
        let mut marks = MarkLog::new();
        let own = parts(&value);
        asked.mark(&mut marks, &own, property);
        let widest = own.iter().map(|part| part.width()).max();
        marks.push(Mark::new(
            MEASURED_MARK,
            BoundKind::Value,
            widest.expect("a property has a number"),
            format!("the body is within a tolerance: its {property} is measured, with a stated error, and not proved"),
        ));
        Answer::with_marks(value, marks)
    }

    fn one(&self, measured: &Measured, property: &str) -> Result<Answer<Enclosure>, Refusal> {
        let value = enclosed(measured)?;
        Ok(self.answer(value, property, self.accuracy, |own| vec![own]))
    }

    pub(crate) fn volume(&self) -> Result<Answer<Enclosure>, Refusal> {
        self.one(&self.weight.volume, "volume")
    }

    pub(crate) fn area(&self) -> Result<Answer<Enclosure>, Refusal> {
        self.one(&self.weight.area, "area")
    }

    pub(crate) fn centroid(&self) -> Result<Answer<Option<[Enclosure; 3]>>, Refusal> {
        let centre = three(&self.weight.centroid)?;
        let asked = self
            .accuracy
            .of_centre(&centre, &enclosed(&self.weight.volume)?);
        let answer = self.answer(centre, "centroid", &asked, |own| own.iter().collect());
        Ok(answer.map(Some))
    }

    pub(crate) fn inertia(&self) -> Result<Answer<Option<InertiaTensor>>, Refusal> {
        let [x, y, z] = self.weight.inertia.each_ref().map(three);
        let tensor = [x?, y?, z?];
        let asked = self.accuracy.of_tensor(&tensor);
        let answer = self.answer(tensor, "inertia", &asked, |own| {
            own.iter().flatten().collect()
        });
        Ok(answer.map(Some))
    }

    pub(crate) fn base(&self) -> Result<Answer<VolumeAreaCentroid>, Refusal> {
        let (volume, area, centroid) = (self.volume()?, self.area()?, self.centroid()?);
        let mut marks = volume.marks;
        marks.extend(&area.marks);
        marks.extend(&centroid.marks);
        Ok(Answer::with_marks(
            VolumeAreaCentroid {
                volume: volume.value,
                area: area.value,
                centroid: centroid.value,
            },
            marks,
        ))
    }

    pub(crate) fn whole(&self) -> Result<Answer<MassProperties>, Refusal> {
        let (base, inertia) = (self.base()?, self.inertia()?);
        let mut marks = base.marks;
        marks.extend(&inertia.marks);
        let VolumeAreaCentroid {
            volume,
            area,
            centroid,
        } = base.value;
        Ok(Answer::with_marks(
            MassProperties {
                volume,
                area,
                centroid,
                inertia: inertia.value,
            },
            marks,
        ))
    }
}
