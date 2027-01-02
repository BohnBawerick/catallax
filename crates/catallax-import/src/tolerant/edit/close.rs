//! Distances that say how close is the same. Every such number of the editing engine comes
//! here, one by one.

/// How near a pole a point is taken for it, in millimetres.
pub(super) const POLE: f64 = 1e-6;

/// The least sine of the angle between a ball's pole and the edges of a face
/// written on it: 17 degrees.
pub(super) const CLEAR: f64 = 0.3;

/// How close the path of an edge in a face's parameters is held to the face,
/// and so how close two places of the face are that the path takes for one.
pub(super) const CLOSE: f64 = 1e-6;

/// How wide a corner is taken to be at the least: the accuracy the file
/// states, which "write::step" gives as no less.
pub(super) const STATED_CORNER: f64 = 1e-7;

/// What share of a corner's width two curves of a boundary may end apart at
/// it, by the least of the surface's greatest stretches along its two
/// parameters.
///
/// OpenCASCADE 8.0 takes two ends for one place while they are no farther
/// apart in the parameters than twice the corner's tolerance over its bound of
/// the surface's stretch, the lesser of the two parameters' bounds
/// ("ShapeAnalysis_Wire::CheckLacking"). Past that it mends the outline, here
/// with an edge of no length, and then meshed an ellipsoid's face with 500
/// triangles for 146,000, at half its volume: right with the ends 1e-8 of the
/// parameter apart, wrong at 1e-7, where that limit is 6e-8. Its bound was 11
/// times the greatest stretch of a ball and of an ellipsoid written as
/// splines, 5 times that of a spline cone and twice that of a turned dome, so
/// its limit is the corner's width over 5.4 times the stretch at the least.
///
/// It mends so only where the two ends are within twice the corner's
/// tolerance of each other in space ("ShapeAnalysis_Surface::IsDegenerated",
/// as "ShapeFix_Wire::FixLacking" asks it). Farther apart it widens the
/// corner to hold both, which loses nothing: fourteen wall pairs with such
/// corners mesh right. So the share holds two ends that near each other, and
/// of those a curve the writer can move, which it ends where the next
/// begins, to the digit.
const CORNER_SHARE: f64 = 6.0;

/// The same on a cylinder, a cone, a ball or a ring. That reader's bound is
/// the stretch itself there, so its limit is twice the corner's width over the
/// stretch, and the file is held to that. A cylinder whose seam starts at a
/// corner 0.0017 mm off its rim has the seam's curve end 0.0017 of the
/// parameter from the rim's, at a corner 0.0024 wide, and is read right.
const ROUND_SHARE: f64 = 0.5;

/// The share of [`CORNER_SHARE`] or [`ROUND_SHARE`] that a kind of surface has.
pub(super) fn corner_share(round: bool) -> f64 {
    if round { ROUND_SHARE } else { CORNER_SHARE }
}

/// A body whose middle is farther than this from the origin, in millimetres along an axis,
/// is read and weighed from a copy of its file that is brought home. Binary64 holds a
/// hundred metres to a hundred-billionth of a millimetre and three hundred kilometres only
/// to a ten-millionth, which is as large as the tolerances some files state.
pub(crate) const FAR_MM: f64 = 1e5;

/// A run of a trimmed curve this short, as a share of the whole turn, is the
/// whole turn: its two ends name one point, and a file's last digits do not
/// say which side of it they are on.
pub(crate) const ONE_POINT: f64 = 1e-9;
