//! Distances that say how close is the same. Every such number of the editing engine and of
//! the writer of its results is here. Each entry ends with its kind:
//!
//! - a multiple of the floor: an absolute length that stands for rounding or for the
//!   joining distance, a millionth of a millimetre or so. It would grow with a body larger
//!   than ten metres, where rule T1 raises the floor;
//! - a length of the model: an absolute length far above the floor, which says how large a
//!   feature or a gap of a part is taken to be;
//! - a share of a size: a factor on a wall, a radius or a span, or a limit on an angle;
//! - fixed from outside: what a file format or another program sets.

// Meetings of surfaces.

/// The most the two may turn from each other, in radians.
///
/// Kind: a share of a size.
pub(crate) const APART_TURN: f64 = 0.7;

/// How near an edge that two faces share all of a part is to count as at it, in
/// millimetres: nearer than two corners are told apart.
///
/// Kind: a multiple of the floor.
pub(crate) const AT_EDGE: f64 = 10.0 * JOIN;

/// How far the last digits of a sum of products may be off, over the sizes of
/// what is multiplied.
///
/// Kind: a share of a size.
pub(crate) const BOUND_DIGITS: f64 = 1e-13;

/// How far two directions or axes may differ, over the size of the place
/// they are compared in, and count as one.
///
/// Kind: a share of a size.
pub(crate) const SECTION_SAME: f64 = 1e-7;

/// Half the least distance at which two curves that two surfaces share are
/// two curves.
///
/// A surface that goes into another by a depth d, where the two bend from
/// each other by a radius r, shares two curves with it that are
/// 2 sqrt(2 r d) apart: a thousand times d and more for the depths of a
/// touch. Those curves are placed as well as any others, and an edge that
/// passes there goes through the surface twice, at two corners on the two
/// curves. So what decides between a touch and two curves is how far apart
/// the curves are, and not how deep the surfaces go: where the edges get two
/// corners the faces get two curves, in every pair. Under this distance the
/// two would end at corners too close to keep apart, and the surfaces touch.
///
/// Kind: a multiple of the floor.
pub(crate) const SECTION_APART: f64 = 4.0 * CONTACT;

/// The least depth at which one surface goes into another, however well the
/// two are known: half of the least distance a STEP file states its points
/// are good to, and of what OpenCASCADE takes for one place. Faces that are
/// drawn to touch, as a rounded edge and its wall, miss each other by the
/// last digits of their file, far under this.
///
/// Kind: a multiple of the floor.
pub(crate) const KNOWN_TO: f64 = 0.05 * JOIN;

/// Two steps of a curve nearer than this are one.
///
/// Kind: a multiple of the floor.
pub(crate) const ONE_STEP: f64 = 1e-9;

/// The sine of the least angle that surfaces go through each other at. Over a
/// metre two that lean less from each other part by a hundredth of a touch.
///
/// Kind: a share of a size.
pub(crate) const SECTION_LEVEL: f64 = 1e-8;

/// A part that keeps within this is one contact. Between a touch and this, near
/// and clear are both right: where two surfaces are a touch apart and level, no
/// part of them would be told as either.
///
/// Kind: a multiple of the floor.
pub(crate) const SECTION_NEAR: f64 = 1.25 * CONTACT;

/// A part of a surface this small is asked of its middle alone.
///
/// Kind: a multiple of the floor.
pub(crate) const SECTION_LEAST: f64 = 0.25 * CONTACT;

/// How near a side of a part comes to the other surface where the two count
/// as meeting there.
///
/// Kind: a multiple of the floor.
pub(crate) const SECTION_SEEN: f64 = 1e-7;

// The cut.

/// Two entities closer than this are one, on top of their own tolerances.
///
/// How near two places are one, in millimetres.
///
/// Kind: a multiple of the floor.
pub const JOIN: f64 = 1e-6;

/// Two things no farther apart than this over a stretch touch there. A
/// curve that two faces share is kept where it is farther than this from
/// their boundaries, so every stretch is either one contact or has its curve.
///
/// Surfaces that go no deeper into each other than this touch, and share no
/// curve there. Edges that keep within the same distance have one contact, so
/// every pair has a curve or a contact and never both.
///
/// Kind: a multiple of the floor.
pub(crate) const CONTACT: f64 = 2.0 * JOIN;

/// The least sine of the angle between two crossing edges that a corner of them
/// takes in more for. Two that run along each other more than this meet over a
/// stretch, and a corner as long as that would take in others.
///
/// Kind: a share of a size.
pub(crate) const CORNER_LEAN: f64 = 0.5;

/// Surfaces that meet at less than this angle, as a sine, run on into each other
/// where the corners of a body are put at the point their faces meet in.
///
/// Kind: a share of a size.
pub(crate) const CORNER_RUNS_ON: f64 = 0.02;

/// How far a fitted curve may be off its two faces.
///
/// How far a fitted curve or surface may stray, in millimetres.
///
/// How far a fitted strip may stray from its sections, in millimetres.
///
/// Kind: a multiple of the floor.
pub const FIT_STRAY: f64 = 2e-6;

/// How far off a face a strip's border may run where it goes on past a corner,
/// in mm.
///
/// Kind: a length of the model.
pub(crate) const STRIP_SLACK: f64 = ROUND_JOINT;

/// How near a place is to where two faces go on into each other to be of
/// that, in mm: twice what two faces may part by at a smooth edge.
///
/// Kind: a length of the model.
pub(crate) const CUT_BESIDE: f64 = 1e-2;

/// The share of the last fit's error that halving its pieces leaves at most, unless the
/// surface is torn.
///
/// Kind: a share of a size.
pub(crate) const FIT_TORN: f64 = 0.6;

// Hollows.

/// How far the moved faces of two neighbours may part at their edge, in mm.
/// Neighbours that part by less are one skin.
///
/// Kind: a length of the model.
pub(crate) const SKIN_JOINED: f64 = 5e-3;

/// How closely a new curve or pipe follows its definition, in mm.
///
/// Kind: a multiple of the floor.
pub(crate) const HOLLOW_FIT: f64 = 1e-6;

/// Parts of a sheet side by side that are together no larger than this share of the
/// distance are one place. A sheet moved almost as far as its face is round is drawn
/// together there, and a fold in so small a place moves no point by more than a
/// millionth of the distance: by the square of its size over the distance.
///
/// Kind: a share of a size.
pub(crate) const SHEET_PLACE: f64 = 1e-3;

/// How far along the edge the angle is read, in shares of its length.
///
/// Kind: a share of a size.
pub(crate) const ANGLE_BESIDE: f64 = 1e-4;

/// How near a point of a level is to the asked distance, and to a face, when the wall is
/// read both ways, in millimetres.
///
/// Kind: a length of the model.
pub(crate) const HOLLOW_OFF: f64 = 1e-4;

/// How far a line or circle profile may be off the place of a plane, cylinder, cone, ball
/// or ring and still be taken for it, in millimetres.
///
/// Kind: a multiple of the floor.
pub(crate) const PLAIN_OFF: f64 = 1e-9;

/// Directions within this of each other, in radians, are of a curve that goes
/// on one way. A little less than half a turn.
///
/// Kind: a share of a size.
pub(crate) const PROFILE_ONE_WAY: f64 = 2.8;

/// The most that a profile leans from square to the axis at a pole, as a sine, for
/// the surface to be smooth there.
///
/// Kind: a share of a size.
pub(crate) const PROFILE_SMOOTH: f64 = 1e-4;

/// The least that is left of a length along a profile before it counts as
/// turned back.
///
/// Kind: a share of a size.
pub(crate) const PROFILE_LEFT: f64 = 1e-3;

/// The most that a bit turns, in radians, and the most bits.
///
/// Kind: a share of a size.
pub(crate) const PROFILE_TURN: f64 = 0.6;

// Rounds and bevels.

/// The sharpest corner that a run goes on over, in radians. OpenCASCADE carries
/// a strip on over the same.
///
/// Kind: a share of a size.
pub(crate) const RUN_BEND: f64 = 0.1;

/// A contact this near the border of a wall, in mm, is on the wall.
///
/// Kind: a multiple of the floor.
pub(crate) const ON_WALL: f64 = 1e-5;

/// The longest part, as a share of the ball's radius, that is short enough for the ball to
/// be put on the faces beside it.
///
/// Kind: a share of a size.
pub(crate) const ROUND_BRIEF: f64 = 1e-2;

/// How far two strips that go on smoothly may miss each other where they meet,
/// in millimetres: half of what an imported edge may stray. The gap is stored.
///
/// Kind: a length of the model.
pub(crate) const ROUND_JOINT: f64 = 5e-3;

/// Two places no farther apart than this differ by their last digits, in
/// millimetres.
///
/// Kind: a multiple of the floor.
pub(crate) const SHEET_LEVEL: f64 = 1e-8;

/// Two corners of a mitre no farther apart than this are one, in millimetres.
/// The gap is stored.
///
/// Kind: a length of the model.
pub(crate) const MITRE_ONE: f64 = 1e-3;

/// What a fitted curve strays by.
///
/// Kind: a multiple of the floor.
pub(crate) const SHEET_CLOSE: f64 = 4.0 * FIT_STRAY;

/// Two strips whose sections are no farther apart than this where they meet are
/// one strip that goes on, in millimetres.
///
/// Kind: a length of the model.
pub(crate) const STRIP_NEXT: f64 = 2e-5;

/// Two directions that turn from each other by less than this go on smoothly.
///
/// Kind: a share of a size.
pub(crate) const STRIP_SMOOTH: f64 = 2e-3;

/// The least cosine between the ways of a rolling ball's centre at two places that are of
/// one curve.
///
/// Kind: a share of a size.
pub(crate) const ROLL_KEEPS: f64 = 0.7;

/// A centre that goes less than this share of the edge's own way has sections
/// that crowd together.
///
/// Kind: a share of a size.
pub(crate) const CROWDED: f64 = 0.25;

/// A stretch shorter than this share of the ball's radius is short.
///
/// Kind: a share of a size.
pub(crate) const STRIP_SHORT: f64 = 0.1;

/// How near a point of one body is to a face of the other to be on it, in mm.
///
/// Kind: a multiple of the floor.
pub(crate) const WEDGE_ON: f64 = 1e-5;

// Drafts.

/// The sine under which two faces go on into each other at an edge.
///
/// Kind: a share of a size.
pub(crate) const DRAFT_SMOOTH: f64 = 2e-2;

/// How far beside a face its two sides are asked, in mm.
///
/// Kind: a length of the model.
pub(crate) const DRAFT_BESIDE: f64 = 1e-3;

/// How far a point is from a place of a wall at the least to be clear of it.
///
/// Kind: a length of the model.
pub(crate) const DRAFT_CLEAR: f64 = 2e-4;

// Holes.

/// Closer than this, in millimetres, a place is on a face.
///
/// Kind: a multiple of the floor.
pub(crate) const HOLE_ON: f64 = 1e-6;

/// Faces this near one place, in millimetres, meet there: a place is written to
/// three or four decimals.
///
/// Kind: fixed from outside.
pub(crate) const HOLE_NEAR: f64 = 1e-3;

/// The least room, in millimetres, for a tool to start in the open: a height a
/// face is bounded by may be higher than the face.
///
/// Kind: a length of the model.
pub(crate) const HOLE_ROOM: f64 = 1e-3;

/// A line starts this far on from the profile, in mm: a face that the profile
/// lies on is not in front of it.
///
/// Kind: a multiple of the floor.
pub(crate) const UPTO_START: f64 = 1e-5;

// Faces.

/// How far the sheet stands out of the face, and into it.
///
/// Kind: a length of the model.
pub(crate) const MARK_ACROSS: f64 = 0.01;

/// How near a face a point of the curve is to be on it: as near as the gaps
/// that opening a file joins. A path is given in numbers as a person reads them
/// off a part, which on a slanted face are a micrometre or so off it. The cut
/// follows the path square onto the face, so the marks lie on the face.
///
/// Kind: fixed from outside.
pub(crate) const MARK_ON: f64 = 0.01;

/// Two faces whose normals differ by less than this at an edge go on into each
/// other there: the sine of the angle.
///
/// Kind: a share of a size.
pub(crate) const PUSH_SMOOTH: f64 = 4e-3;

/// How many times farther than the move a rounding may slide along what it
/// rests on: the two sides meet at six degrees then. A very large arc that
/// goes on from the face at less is no rounding of it, and the face would leave
/// its place sideways.
///
/// Kind: a share of a size.
pub(crate) const PUSH_SLIDE: f64 = 10.0;

/// How far past the solid the block goes, as a share of the solid's size.
///
/// Kind: a share of a size.
pub(crate) const SPLIT_PAST: f64 = 0.1;

/// How near its axis a turned side is carried on, as a share of how far from it the
/// side ends.
///
/// Kind: a share of a size.
pub(crate) const NEAR_AXIS: f64 = 0.01;

// Charts, outlines and solids.

/// How near a pole a point is taken for it, in millimetres.
///
/// How near a pole or an apex a place counts as at it, in millimetres, as in
/// `Shape::pole_at`. A corner that misses the tip by a rounding has any angle at all.
///
/// Kind: a multiple of the floor.
pub const POLE: f64 = 1e-6;

/// The least sine of the angle between a ball's pole and the edges of a face
/// written on it: 17 degrees.
///
/// Kind: a share of a size.
pub(crate) const CLEAR: f64 = 0.3;

/// How close the path of an edge in a face's parameters is held to the face,
/// and so how close two places of the face are that the path takes for one.
///
/// Kind: a multiple of the floor.
pub const CLOSE: f64 = 1e-6;

/// A run of a trimmed curve this short, as a share of the whole turn, is the
/// whole turn: its two ends name one point, and a file's last digits do not
/// say which side of it they are on.
///
/// Kind: a share of a size.
pub const ONE_POINT: f64 = 1e-9;

/// How many times farther to one side of a path's line than a row's chords
/// may be off, beyond which the row is not read. What lies there cannot
/// cross the path, and could only add that the path is told eight times
/// over, where every reader of a path takes four times for as good as any.
///
/// Kind: a share of a size.
pub(crate) const CHART_CLEAR: f64 = 8.0;

/// How far two chords may leave the piece between two of its stations, in shares of its
/// length, before eight are read.
///
/// Kind: a share of a size.
pub(crate) const CHART_FLAT: f64 = 1e-6;

/// What is left of a curve's distance from itself, in millimetres.
///
/// Kind: a multiple of the floor.
pub(crate) const CHART_LAST: f64 = 1e-9;

/// A curve that moves less than this between two knots, in its own coordinates, has no
/// piece there.
///
/// Kind: a multiple of the floor.
pub(crate) const KNOT_STANDS: f64 = 1e-6;

/// How far a surface may be from the one that a motion along a line or a circle carries
/// along itself and still count as carried along itself.
///
/// Kind: a multiple of the floor.
pub(crate) const RUNS_OFF: f64 = 1e-9;

/// How near the axis a point and the ends of a profile are, in millimetres, for the ends
/// to be one point of the axis.
///
/// Kind: a multiple of the floor.
pub(crate) const FOOT_ONE: f64 = 1e-7;

/// The farthest that a straight edge is moved to clear a hole that touches it, in mm:
/// the rounding of a turned body. A hole that is farther past is refused.
///
/// Kind: a multiple of the floor.
pub(crate) const TUCKED: f64 = 2e-9;

/// Half of what makes the face invalid, far above the last digits of a hole
/// that touches.
///
/// Kind: a multiple of the floor.
pub(crate) const TOUCHING_HOLE_ON: f64 = 5e-11;

/// A hole farther past the line of an edge is beside another part of the
/// face, or is found by its readings.
///
/// Kind: a multiple of the floor.
pub(crate) const OUTLINE_FAR: f64 = 1e-5;

/// How far from the pole an edge still ends at it.
///
/// Kind: a multiple of the floor.
pub(crate) const POLE_END: f64 = 0.1 * POLE;

/// A boundary that turns back this near the line, in turns, touches it as far as
/// its readings tell: they miss the place it turns at by up to half of this.
///
/// Kind: a share of a size.
pub(crate) const TURN_BESIDE: f64 = 1e-4;

/// How far from a pole the line meets a boundary, against its own length. A shorter
/// piece of seam leaves the pole along the boundary, and a line that meets one at the
/// pole itself is a boundary of its own that touches the other there.
///
/// Kind: a share of a size.
pub(crate) const POLE_SHARE: f64 = 0.01;

/// How far the line keeps from the boundaries, against its own length.
///
/// Kind: a share of a size.
pub(crate) const LINE_APART: f64 = 0.01;

/// The least sine of the angle between the line and an edge at the corner. Two paths
/// that leave a corner side by side meet again beside it.
///
/// Kind: a share of a size.
pub(crate) const LINE_ACROSS: f64 = 0.05;

/// An edge farther off its faces than this is loose where another leaves a
/// corner along it: a fitted curve is not.
///
/// Kind: a multiple of the floor.
pub(crate) const LOOSE_EDGE: f64 = 10.0 * JOIN;

/// How far a cell may bend from its chord, over its length.
///
/// Kind: a share of a size.
pub(crate) const CELL_BEND: f64 = 0.02;

/// A face narrower than this, in millimetres, has no width: a micrometre. Were it marked
/// wrongly, the boundary would stay open by its area, which goes into what a weight states.
///
/// Kind: a length of the model.
pub(crate) const NO_WIDTH: f64 = 1e-3;

/// How narrow a face with no width may be, as a share of its body's size: at most a
/// ten-thousandth of it, and never wider than `NO_WIDTH`. Two copies of an edge written to
/// a few digits can weave farther apart than the tolerances stored on them say, but on a
/// large body that weave can be far wider than a thin face, so the share only narrows the
/// old limit and never widens it.
///
/// Kind: a share of a size.
pub(crate) const WIDTH_SHARE: f64 = 1e-4;

/// How near a point of a face is to another face of its shell to lie on it, in
/// millimetres: a hundredth.
///
/// Kind: a length of the model.
pub(crate) const SIDES_NOTHING: f64 = 1e-2;

/// The sine of the angle under which two tangent planes are one.
///
/// Kind: a share of a size.
pub(crate) const ONE_TANGENT: f64 = 1e-3;

/// How far from a seam a path from a point still starts on it.
///
/// Kind: a multiple of the floor.
pub(crate) const PATH_SEAM: f64 = 1e-8;

/// How near a place, in millimetres, a face and its edges are to be at it, where a solid
/// touches itself.
///
/// Kind: a multiple of the floor.
pub(crate) const SELF_TOUCH: f64 = 1e-5;

// The writer and the judge.

/// How wide a corner is taken to be at the least: the accuracy the file
/// states, which "write::step" gives as no less.
///
/// Kind: fixed from outside.
pub const STATED_CORNER: f64 = 1e-7;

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
///
/// Kind: a share of a size.
const CORNER_SHARE: f64 = 6.0;

/// The same on a cylinder, a cone, a ball or a ring. That reader's bound is
/// the stretch itself there, so its limit is twice the corner's width over the
/// stretch, and the file is held to that. A cylinder whose seam starts at a
/// corner 0.0017 mm off its rim has the seam's curve end 0.0017 of the
/// parameter from the rim's, at a corner 0.0024 wide, and is read right.
///
/// Kind: a share of a size.
const ROUND_SHARE: f64 = 0.5;

/// The share of [`CORNER_SHARE`] or [`ROUND_SHARE`] that a kind of surface has.
pub fn corner_share(round: bool) -> f64 {
    if round { ROUND_SHARE } else { CORNER_SHARE }
}

/// A body whose middle is farther than this from the origin, in millimetres along an axis,
/// is read and weighed from a copy of its file that is brought home. Binary64 holds a
/// hundred metres to a hundred-billionth of a millimetre and three hundred kilometres only
/// to a ten-millionth, which is as large as the tolerances some files state.
///
/// Kind: fixed from outside.
pub const FAR_MM: f64 = 1e5;

/// How much more than its widest gap a result may state: its corners have a tenth of room.
///
/// Kind: a share of a size.
pub const STATED_ROOM: f64 = 1.2;

/// How far from a limit of its surface's parameters a seam's curve there may
/// be written. OpenCASCADE 8.0 read a face on a closed spline surface as the
/// rest of that surface where a seam's curve was 1.2e-9 from the limit at one
/// end, and right at 8e-10 (its "Precision::PConfusion" is 1e-9; "ShapeFix_Wire
/// ::FixShifted" moves a curve a turn by where it ends). A seam written as the
/// limit itself is off by the last digits of a number.
///
/// Kind: fixed from outside.
pub const WRITTEN_SEAM_ON: f64 = 1e-10;

/// How far apart in space the places along a way across a surface's
/// parameters may be, where one curve of a boundary ends at a pole and the
/// next starts there: the way is the side of the parameters that is the pole,
/// one point but for the last digits of a number. OpenCASCADE 8.0 took a face
/// for the rest of its surface where a seam stopped 2.5e-7 of its parameter
/// short of the pole, 2.5e-6 mm across, and read it right with that one end
/// set on the pole.
///
/// Kind: a multiple of the floor.
pub const WRITTEN_ONE_POINT: f64 = 1e-9;

/// How near two curves are on each other for that check.
///
/// Kind: a multiple of the floor.
pub const CHECK_ON: f64 = 1e-10;

/// How far apart a line and a circle may start at the corner they leave and
/// still be on each other for that check. A file's digits leave the two ends
/// of a corner that far apart on a part that lies metres from the origin, and
/// a line and a circle that touch there then cross a little way on.
/// OpenCASCADE 8 was measured to take a line and a circle so with their starts
/// up to this far apart. Two circles it rejects from 2e-10 mm.
///
/// Kind: fixed from outside.
pub const CHECK_ON_LINE: f64 = 1e-8;

/// How far its corner reaches: 1.1 times the least tolerance it gives one.
///
/// Kind: fixed from outside.
pub const CHECK_CORNER: f64 = 1.1e-7;

/// How far off the straight way a curve may be up to a crossing it
/// forgives: twice the least tolerance it gives an edge.
///
/// Kind: fixed from outside.
pub const CHECK_STRAIGHT: f64 = 2e-7;

/// How far apart the rules for crossings tell two boundaries.
///
/// Kind: fixed from outside.
pub const CHECK_TOLD: f64 = 1e-3;

/// Each place read is this much farther from the corner than the last.
///
/// Kind: a share of a size.
pub const CHECK_STEP: f64 = 1.03;

/// The widest tolerance that reader gives in repairing.
///
/// Kind: fixed from outside.
pub const CHECK_WIDEST: f64 = 1.0;

/// The sine of half the least angle that places a crossing: 29 degrees.
///
/// Kind: a share of a size.
pub const CROSSING_LEAST: f64 = 0.25;

/// How far from the place where two faces are nearest lines are put through
/// them: beside a contact, and a little way off.
///
/// Kind: a length of the model.
pub const CONTACT_RINGS: [f64; 2] = [1e-3, 0.1];

/// The least tolerance of a vertex or an edge, in millimetres. Exact is no tolerance,
/// and no edge of a binary64 solid is known to be that.
///
/// Kind: a multiple of the floor.
pub const LEAST_TOLERANCE: f64 = 1e-9;

/// How well the numbers of an edge have to say where it runs.
///
/// Kind: a multiple of the floor.
pub const FOLLOWED: f64 = 1e-9;

/// How far beside its axis a turned line can end and still be meant to end on it, in
/// shares of the size of the solid.
///
/// Kind: a share of a size.
pub const BESIDE_AXIS: f64 = 1e-3;

/// How many times further than that an edge of the face goes, if it does not run round
/// the end.
///
/// Kind: a share of a size.
pub const ROUND_END: f64 = 4.0;

/// How closely a finished solid is weighed to see that it holds a volume.
///
/// Kind: a share of a size.
pub const VOLUME_WITHIN: f64 = 1e-2;

/// The farthest that the end of a spline is moved onto its corner, in mm.
///
/// Kind: a multiple of the floor.
pub const WRITTEN_TO: f64 = 1e-7;

/// The sine of the angle within which the end of a spline touches an edge at its corner.
///
/// Kind: a share of a size.
pub const SPLINE_TOUCHING: f64 = 1e-6;

/// How near a path of a STEP file is brought to its edge where halving does it: a reader
/// that mends nothing, as OpenCASCADE's plain one, drops a path 1e-7 mm from its edge.
///
/// Kind: fixed from outside.
pub const PATH_FINER: f64 = 5e-8;

/// How far in space a seam's path may stay from the one beside it at a loose corner.
/// OpenCASCADE reads a plate right with 2.7e-6 mm there, and not a rod with 0.0024 mm.
///
/// Kind: fixed from outside.
pub const SEAM_LOOSE: f64 = 1e-5;

/// A stretch of an edge this short, in millimetres, has no length to speak of.
///
/// Kind: a length of the model.
pub const SHORT_EDGE: f64 = 1e-4;

/// A path that moves no more than this between two nodes, as a share of its
/// parameter's size or of 1, stands still there. It is far above the last
/// digits, which a turn of the path to another round of its surface shifts,
/// and far below what any reader tells apart.
///
/// Kind: a share of a size.
pub const PATH_STILL: f64 = 1e-12;

/// A stretch of a path's parameter this short, as a share of the path's whole
/// range, is a hair: no reader tells its two ends apart.
///
/// Kind: a share of a size.
pub const PATH_HAIR: f64 = 1e-9;
