//! Points of curves and surfaces in binary64, worked out in one place.
//!
//! Every reader that needs a point, a slope or a nearest point without a proof
//! asks here: opened files, edits, gap checks, fits and displays. The exact
//! and the enclosing evaluators are elsewhere and are what a proof takes.
//!
//! - **Splines** by the basis functions of Piegl and Tiller, "The NURBS Book",
//!   algorithms A2.1 to A2.3 and A4.3 ([`Net`], [`Strand`]), and heights over a
//!   plane with the rows that fit them ([`Heights`], [`Cells`]).
//! - **Planes, cylinders, cones, balls, rings and elliptic cylinders** by their
//!   charts ([`Round`]), and conics in their own plane ([`Conic`]).
//! - **Nearest points** that no part of the carrier can hide from: closed forms
//!   for the round kinds, and for splines a search that leaves a part out only
//!   when a bound shows that it is farther ([`Nearest`]).
//!
//! Parameters are radians and millimetres, or a spline's own. A curve is a
//! surface that does not change along its second parameter, so one search and
//! one set of sums serve both.

mod basis;
mod bounds;
mod conic;
mod form;
mod heights;
mod nearest;
mod net;
mod round;

pub use basis::{Axis, Knot, Row, bezier, blend, blends, quotients, roundings};
pub use bounds::Bounds;
pub use conic::Conic;
pub use form::{
    CLOSES_MM, CurveFoot, CurveForm, Pole, SurfaceForm, SurfaceSide, heading, next_pole,
    shrunk_normal,
};
pub use heights::{CellRow, Cells, Heights};
pub use nearest::{Climb, Found, Law, Nearest, SetOff, climb, differenced};
pub use net::{Net, Strand};
pub use round::{Frame, Round, Tube, square_to};

/// Vectors of three binary64 numbers.
pub mod vector {
    pub use crate::float_vector::{
        V, add, along, cross, distance, divided_by_length, dot, length, length_libm, scaled, sub,
        unit, unit_above_tiny,
    };
}
use vector::V;

/// A place on a surface. A curve's second number says nothing.
pub type Uv = [f64; 2];

/// The unit roundoff of binary64, 2^-53.
pub const UNIT_ROUNDOFF: f64 = f64::EPSILON / 2.0;

/// A point with its derivatives.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Jet {
    /// The point.
    pub p: V,
    /// By the first and by the second parameter.
    pub d: [V; 2],
    /// Twice by the first, once by each, twice by the second.
    pub dd: [V; 3],
}

/// How the parameters of a surface with these slopes move for a point that moves
/// along it, by least squares. `None` where the slopes go one way or one of them
/// stands still, as at a pole.
pub fn carried_along([du, dv]: [V; 2], way: V) -> Option<Uv> {
    use vector::dot;
    let (a, b, c) = (dot(du, du), dot(du, dv), dot(dv, dv));
    let (e, g) = (dot(way, du), dot(way, dv));
    let size = a * c - b * b;
    (size > 1e-12 * a * c).then(|| [(e * c - g * b) / size, (g * a - e * b) / size])
}
