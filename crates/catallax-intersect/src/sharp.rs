//! Hyperbolas that are as good as the two lines they come close to.

use crate::{CurveForm, math::sign};
use catallax_numbers::{Decider, Rational, Refusal, Sign, StrictSign};
use catallax_shapes::Point3;

/// Where a part of a hyperbola turns, when it keeps within `within` of the two
/// straight lines from there to its ends, with a bound for the square of how far
/// it leaves them. `None` for every other curve and part.
///
/// A plane beside the apex of a cone cuts such a branch: it comes down one line
/// of the cone, turns round its vertex in next to nothing, and goes up another.
/// From its vertex to any point a branch leaves the chord by less than the vertex
/// is from an asymptote, which is `a b / sqrt(a^2 + b^2)` for the semi-axes.
pub fn sharp_corner(
    form: &CurveForm,
    ends: [&Point3; 2],
    within: &Rational,
    dec: &mut Decider,
) -> Result<Option<(Point3, Rational)>, Refusal> {
    let CurveForm::Hyperbola {
        center,
        normal,
        axis_dir,
        transverse_sq,
        conjugate_sq,
        branch,
    } = form
    else {
        return Ok(None);
    };
    let square = within * within;
    if square.is_zero() {
        return Ok(None);
    }
    let bend_sq = &(transverse_sq * conjugate_sq) / &(transverse_sq + conjugate_sq);
    let bend_sq = dec.enclose(&bend_sq, &square.mul_pow2(-4))?.hi();
    if bend_sq > square {
        return Ok(None);
    }
    let across = normal.cross(axis_dir);
    let [a, b] = ends.map(|p| p.minus(center).dot(&across));
    if !matches!(
        (sign(&a, dec)?, sign(&b, dec)?),
        (Sign::Positive, Sign::Negative) | (Sign::Negative, Sign::Positive)
    ) {
        return Ok(None);
    }
    let reach = (transverse_sq / &axis_dir.norm_squared()).sqrt();
    let reach = match branch {
        StrictSign::Positive => reach,
        StrictSign::Negative => -reach,
    };
    Ok(Some((center.plus(&axis_dir.scaled(&reach)), bend_sq)))
}
