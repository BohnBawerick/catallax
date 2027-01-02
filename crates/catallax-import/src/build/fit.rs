//! One fit of a whole solid, so that its surfaces meet exactly.
//!
//! A file holds rounded numbers. Its surfaces then miss the edges and corners
//! they share, and rounded walls that should touch along a line miss each other
//! or cross twice. The relations are what the file means and the last digits are
//! not, so [`fit`] moves all the surfaces together by the least amount that
//! makes every relation hold.
//!
//! Surfaces that already stand to each other as they should, as [`stands`] finds,
//! stay where they are if their numbers are [`plain`]. Others are fitted too,
//! which gives them such numbers, and stay only where the fit has no answer.
//!
//! 1. [`relations`] reads what each edge and corner nearly states.
//! 2. [`directions`] makes every direction an exact one of length 1. What is
//!    left is linear.
//! 3. [`linear`] finds the least change and makes each condition hold exactly,
//!    with [`lift`] for the fractions.
//! 4. [`write`] gives surfaces, edges and corners as exact fractions.
//!
//! Nothing is taken on trust: the caller builds the result as it builds any
//! solid, and that build proves every edge and corner from nothing.

mod directions;
mod lift;
mod linear;
mod relations;
mod stands;
mod write;

pub(crate) use directions::turn;
pub(super) use relations::Written;
pub(super) use stands::{plain, stands};
pub(super) use write::with_unit_seams;

use catallax_numbers::{Decider, Rational, Refusal, Sign};

use crate::exact::{dot, sub};
use crate::{Curve, Face, FaceTolerance, Solid, Surface};

/// The farthest any surface, edge or corner may move, in millimetres: the
/// kernel's near-coincidence limit.
const LIMIT: f64 = 1e-6;
/// The longest number the fit may write, in digits. A longer one makes every
/// later step slow, and the solid is then left as it was written.
const DIGITS: u64 = 2_000;

/// A fitted solid's faces and how far each moved.
pub(crate) struct Fit {
    pub faces: Vec<Face>,
    pub moved: Vec<FaceTolerance>,
}

/// Fits a solid's surfaces, edges and corners to each other. `None` for a
/// solid the fit cannot read, such as one with a spline, and for one that would
/// have to move further than the limit.
pub(crate) fn fit(solid: &Solid, dec: &mut Decider) -> Result<Option<Fit>, Refusal> {
    let Some(mut body) = relations::Body::read(&solid.faces) else {
        return Ok(None);
    };
    dec.charge_work((body.joints.len() + body.walls.len()) as u64)?;
    body.directions.settle();
    let conditions = body.conditions();
    // 64 bits hold 19 digits.
    let limbs = DIGITS / 19;
    let Some(values) = linear::solve(&body.unknowns, &conditions, &body.pins(), limbs, dec)? else {
        return Ok(None);
    };
    let Some(written) = dec.charge_counted(|_| write::write(&body, &values, LIMIT))? else {
        return Ok(None);
    };
    if written.moved.iter().any(|moved| *moved > LIMIT) {
        return Ok(None);
    }
    let feature = feature(&solid.faces);
    let moved = solid
        .faces
        .iter()
        .zip(&written.moved)
        .filter(|(_, moved)| **moved > 0.0)
        .map(|(face, moved)| FaceTolerance {
            solid: solid.name.clone(),
            face: face.name.clone(),
            deviation_lower_mm: "0".into(),
            deviation_upper_mm: decimal(*moved),
            approved_tolerance_mm: "0.000001".into(),
            feature_size_squared_mm2: feature.clone(),
        })
        .collect();
    Ok(Some(Fit {
        faces: written.faces,
        moved,
    }))
}

/// The squared length of the solid's shortest chord or radius.
fn feature(faces: &[Face]) -> String {
    let mut lengths = Vec::new();
    for face in faces {
        match &face.surface {
            Surface::Cylinder(_, r) | Surface::Sphere(_, r) => lengths.push(r * r),
            Surface::Torus(_, major, minor) => lengths.extend([major * major, minor * minor]),
            _ => {}
        }
        for edge in face.loops.iter().flat_map(|bound| &bound.edges) {
            if let Curve::Circle(_, r) = &edge.curve {
                lengths.push(r * r);
            }
            let chord = sub(&edge.end.point, &edge.start.point);
            lengths.push(dot(&chord, &chord));
        }
    }
    lengths
        .into_iter()
        .filter(|length| length.sign() == Sign::Positive)
        .min()
        .unwrap_or_else(Rational::zero)
        .to_string()
}

/// A length rounded up to a decimal.
fn decimal(value: f64) -> String {
    Rational::from_f64_exact(value.next_up())
        .unwrap_or_else(Rational::zero)
        .to_decimal_bounds(6)
        .1
}

#[cfg(test)]
#[path = "../../tests/common/prism.rs"]
mod prism;

#[cfg(test)]
mod tests {
    use catallax_numbers::MarkLog;
    use catallax_topology::Model;

    use super::*;
    use crate::build::{build_solid_exact, check_incidence};

    /// A slot-shaped bar: two flats and the two half rounds they run into,
    /// turned by an angle no decimal holds.
    fn slot() -> Solid {
        let (sin, cos) = 0.3f64.sin_cos();
        let turned = |x: f64, y: f64| [x * cos - y * sin, x * sin + y * cos];
        let outline = [
            (turned(-7.3, -2.1), None),
            (turned(7.3, -2.1), Some((turned(7.3, 0.0), 2.1))),
            (turned(7.3, 2.1), None),
            (turned(-7.3, 2.1), Some((turned(-7.3, 0.0), 2.1))),
        ];
        let source = prism::prism(&outline, 5.0, Some(1.2));
        crate::read_step(&source).unwrap().solids.remove(0)
    }

    fn builds(solid: &Solid) -> bool {
        build_solid_exact(&mut Model::new(), solid, None, &MarkLog::new(), None, true).is_ok()
    }

    #[test]
    fn a_fitted_solid_builds_and_no_longer_does_with_one_number_a_trace_off() {
        let written = slot();
        assert!(check_incidence(&written).is_err());
        assert!(!stands(&written.faces));
        let mut dec = Decider::default();
        let fit = fit(&written, &mut dec).unwrap().expect("the bar has a fit");
        let limit = Rational::parse("0.000001").unwrap();
        assert!(!fit.moved.is_empty());
        for face in &fit.moved {
            let moved = Rational::parse(&face.deviation_upper_mm).unwrap();
            assert!(moved <= limit, "{face:?}");
        }
        let fitted = Solid {
            faces: fit.faces,
            ..written
        };
        assert!(builds(&fitted));
        let trace = Rational::parse("0.000000001").unwrap();
        let mut faults = 0;
        for index in 0..fitted.faces.len() {
            let mut faulty = fitted.clone();
            match &mut faulty.faces[index].surface {
                Surface::Plane(place) => {
                    place.origin =
                        std::array::from_fn(|i| &place.origin[i] + &(&place.axis[i] * &trace));
                }
                Surface::Cylinder(_, radius) => *radius = &*radius + &trace,
                _ => continue,
            }
            assert!(!builds(&faulty), "{}", faulty.faces[index].name);
            faults += 1;
        }
        assert_eq!(faults, 7);
    }
}
