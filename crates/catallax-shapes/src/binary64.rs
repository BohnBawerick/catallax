//! Points of curves and surfaces in binary64, worked out in one place.
//!
//! Every reader that needs a point, a slope or a nearest point without a proof
//! asks here: opened files, edits, gap checks, fits and displays. The exact
//! and the enclosing evaluators are elsewhere and are what a proof takes.
//!
//! - **Splines** by the basis functions of Piegl and Tiller, "The NURBS Book",
//!   algorithms A2.1 to A2.3 and A4.3 ([`Net`], [`Strand`]).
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
mod conic;
mod nearest;
mod net;
mod round;

pub use basis::{Axis, Knot, MAX_DEGREE, Row, bezier, blend, blends, roundings};
pub use conic::Conic;
pub use nearest::{Climb, Found, Law, Nearest, climb, differenced};
pub use net::{Net, Strand};
pub use round::{Frame, Round, Tube};

/// Vectors of three binary64 numbers.
pub mod vector {
    pub use crate::float_vector::{V, add, along, cross, dot, length, scaled, sub, unit};
}
use vector::V;

/// A place on a surface. A curve's second number says nothing.
pub type Uv = [f64; 2];

/// The unit roundoff of binary64, 2^-53.
pub const UNIT_ROUNDOFF: f64 = f64::EPSILON / 2.0;

/// A point with its derivatives, and what binary64 may have lost in it.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Jet {
    /// The point.
    pub p: V,
    /// By the first and by the second parameter.
    pub d: [V; 2],
    /// Twice by the first, once by each, twice by the second.
    pub dd: [V; 3],
    /// An estimate of the rounding error of each coordinate of the point.
    pub lost: f64,
}
