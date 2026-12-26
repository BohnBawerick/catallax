//! What the nested, trimmed and signed forms of ISO 10303-42 mean, said once.
//!
//! Every reader of a form asks here: the exact charts
//! ([`super::parametric`]), their carriers ([`crate::tolerant::native`]), the
//! binary64 reader ([`crate::tolerant::plain`]) and the passes over them. A
//! rule that only one of them knew would give one file two shapes.
//!
//! - **Depth.** A form may hold another, [`NESTED`] deep. One that holds
//!   itself ends there.
//! - **Direction.** A `TRIMMED_CURVE` with sense `.F.` runs against its
//!   basis, and a `RECTANGULAR_TRIMMED_SURFACE` whose senses differ faces the
//!   other way. Parameters stay those of the basis, so whatever depends on the
//!   direction (an edge's own sense, a face's, the side of an offset) asks
//!   [`ParsedStep::curve_runs_back`] or [`ParsedStep::surface_faces_back`].
//! - **Trims.** An end is a parameter, a point or both ([`trim_end`]). The
//!   run goes from the first to the second the way the sense says, over the
//!   start of a closed curve if it must ([`whole_turns`]).
//! - **Edges.** The vertices of an edge say where it ends, on a trimmed curve
//!   too ([`edge_range`]).
//! - **Values.** A value is refused only where the form has no point for it: a
//!   focal distance of zero, a direction of no length. A negative one and a
//!   cone that does not open have points like any other.
//! - **Copies.** A replica's point is the operator's origin and its scale times
//!   the point, along axes that can mirror ([`moved_axes`]).
//! - **Rings.** A `DEGENERATE_TOROIDAL_SURFACE` is one part of a ring that
//!   crosses its axis ([`ring_tube`]).

use super::*;
use crate::Vec3;
use crate::exact::{cross, dot};
use catallax_numbers::Rational;

/// How many forms one may hold inside each other.
pub(crate) const NESTED: usize = 32;

/// The refusal of a form nested deeper than [`NESTED`].
pub(crate) fn too_deep(id: EntityId) -> ImportRefusal {
    malformed(id, "geometry is nested too deep or holds itself")
}

/// What a form that holds another does with it.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Holds {
    /// The same points at the same parameters.
    Same,
    /// A part of it, at the same parameters. `back` where it runs, or faces,
    /// the other way.
    Part { back: bool },
    /// A copy, moved and scaled.
    Moved,
    /// The points a distance off it.
    Offset,
}
impl Curve {
    /// The curve this one is made from, where it keeps its parameters.
    pub(crate) fn inside(&self) -> Option<(EntityId, Holds)> {
        Some(match self {
            Self::SurfaceCurve(parent, ..) => (*parent, Holds::Same),
            Self::Trimmed(parent, _, same_sense, _) => (*parent, Holds::Part { back: !same_sense }),
            Self::Replica(parent, _) => (*parent, Holds::Moved),
            Self::Offset3d(parent, ..) => (*parent, Holds::Offset),
            _ => return None,
        })
    }
    /// Whether the curve runs against the parameter the readers take: a
    /// parabola's focal distance turns its way with its sign.
    pub(crate) fn runs_back(&self) -> bool {
        matches!(self, Self::Parabola(_, focal) if *focal < Rational::zero())
    }
    /// Why no point of the curve is defined, if none is.
    pub(crate) fn undefined(&self) -> Option<&'static str> {
        match self {
            Self::Parabola(_, focal) if focal.is_zero() => {
                Some("a parabola's focal distance is zero")
            }
            _ => None,
        }
    }
}
impl Surface {
    /// The surface this one is made from, where it keeps its parameters.
    pub(crate) fn inside(&self) -> Option<(EntityId, Holds)> {
        Some(match self {
            Self::CurveBounded(parent, ..) => (*parent, Holds::Same),
            Self::RectangularTrim(parent, _, senses) => (
                *parent,
                Holds::Part {
                    back: senses[0] != senses[1],
                },
            ),
            Self::Replica(parent, _) => (*parent, Holds::Moved),
            Self::Offset(parent, ..) => (*parent, Holds::Offset),
            _ => return None,
        })
    }
}

/// Offsets around a surface that is none ([`ParsedStep::offset_stack`]).
pub(crate) struct OffsetStack {
    /// The surface inside.
    pub basis: EntityId,
    /// How far off it, along its own normal.
    pub distance: Rational,
    /// Whether the outermost faces against the one inside.
    pub back: bool,
    /// The forms passed, the outermost first.
    pub through: Vec<EntityId>,
}

impl ParsedStep {
    /// The curve inside those `through` lets pass, and whether what holds it
    /// runs against it.
    pub(crate) fn curve_inside(
        &self,
        mut id: EntityId,
        through: impl Fn(Holds) -> bool,
        dec: &mut Decider,
    ) -> Result<(Curve, bool), ImportRefusal> {
        let mut back = false;
        for _ in 0..=NESTED {
            let Geometry::Curve(curve) = self.geometry(id, dec)? else {
                return Err(malformed(id, "expected a curve"));
            };
            match curve.inside() {
                Some((parent, holds)) if through(holds) => {
                    back ^= holds == Holds::Part { back: true };
                    id = parent;
                }
                _ => {
                    back ^= curve.runs_back();
                    return Ok((curve, back));
                }
            }
        }
        Err(too_deep(id))
    }
    /// [`Self::curve_inside`] for a surface.
    pub(crate) fn surface_inside(
        &self,
        mut id: EntityId,
        through: impl Fn(Holds) -> bool,
        dec: &mut Decider,
    ) -> Result<(Surface, bool), ImportRefusal> {
        let mut back = false;
        for _ in 0..=NESTED {
            let Geometry::Surface(surface) = self.geometry(id, dec)? else {
                return Err(malformed(id, "expected a surface"));
            };
            match surface.inside() {
                Some((parent, holds)) if through(holds) => {
                    back ^= holds == Holds::Part { back: true };
                    id = parent;
                }
                _ => return Ok((surface, back)),
            }
        }
        Err(too_deep(id))
    }
    /// An `OFFSET_SURFACE` as one offset of a surface that is none. A surface
    /// and its offsets have the same normals (they are parallel surfaces), so a
    /// stack of them is one offset by what they add up to, and costs no more
    /// than one.
    pub(crate) fn offset_stack(
        &self,
        mut id: EntityId,
        dec: &mut Decider,
    ) -> Result<OffsetStack, ImportRefusal> {
        let mut stack = OffsetStack {
            basis: id,
            distance: Rational::zero(),
            back: false,
            through: Vec::new(),
        };
        for _ in 0..=NESTED {
            let Geometry::Surface(surface) = self.geometry(id, dec)? else {
                return Err(malformed(id, "expected a surface"));
            };
            match (surface.inside(), &surface) {
                (Some((parent, _)), Surface::Offset(_, distance, _)) => {
                    stack.distance = &stack.distance + distance;
                    stack.basis = parent;
                }
                (Some((parent, Holds::Same)), _) => stack.basis = parent,
                (Some((parent, Holds::Part { back })), _) => {
                    stack.basis = parent;
                    if back {
                        // What was set off along the turned normal so far.
                        stack.distance = -&stack.distance;
                        stack.back = !stack.back;
                    }
                }
                _ => return Ok(stack),
            }
            stack.through.push(id);
            id = stack.basis;
        }
        Err(too_deep(id))
    }
    /// Whether a curve runs against the parameter it is read in.
    pub(crate) fn curve_runs_back(
        &self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<bool, ImportRefusal> {
        Ok(self.curve_inside(id, |_| true, dec)?.1)
    }
    /// Whether a surface's normal is against that of the parameters it is
    /// read in. A swept surface turns with its profile.
    pub(crate) fn surface_faces_back(
        &self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<bool, ImportRefusal> {
        let (surface, back) = self.surface_inside(id, |_| true, dec)?;
        Ok(match surface {
            Surface::Extrusion(profile, _) | Surface::Revolution(profile, _) => {
                back != self.curve_runs_back(profile, dec)?
            }
            _ => back,
        })
    }
}

/// The axes of a `CARTESIAN_TRANSFORMATION_OPERATOR_3D` from the directions it
/// writes, square to each other and not yet of length one: the standard's
/// `base_axis`. The third is as written, the first square to it, and the second
/// on the side it is written, so that one on the other side mirrors. The
/// operator puts a point at its origin and its scale times the point along
/// these. `None` for a direction of no length.
pub(crate) fn moved_axes(written: [Option<Vec3>; 3]) -> Option<[Vec3; 3]> {
    let up = [Rational::zero(), Rational::zero(), Rational::one()];
    let [first, second, third] = written;
    let third = match (third, &first, &second) {
        (Some(third), ..) => third,
        // Along the third's default, the first two say it themselves.
        (None, Some(first), Some(second)) if cross(first, &up).iter().all(Rational::is_zero) => {
            cross(first, second)
        }
        _ => up,
    };
    let first = crate::recognize::placement_reference(&third, first)?;
    let (whole, along) = (dot(&third, &third), dot(&first, &third));
    let first = std::array::from_fn(|i| &(&first[i] * &whole) - &(&third[i] * &along));
    let across = cross(&third, &first);
    let mirrored = second.is_some_and(|second| dot(&second, &across) < Rational::zero());
    let second = if mirrored {
        across.map(|part| -&part)
    } else {
        across
    };
    Some([first, second, third])
}

/// A `LINE`'s step for one of its parameter, in the file's lengths. A vector
/// of no length still says which way the line goes.
pub(crate) fn line_step(magnitude: &Rational) -> Rational {
    if magnitude.is_zero() {
        Rational::one()
    } else {
        magnitude.clone()
    }
}
/// Which way along its direction a `VECTOR` sweeps. Its length says nothing of
/// the surface.
pub(crate) fn sweep_sense(magnitude: &Rational) -> i64 {
    if *magnitude < Rational::zero() { -1 } else { 1 }
}
/// The radii of a ring. A sign on one names the same surface.
pub(crate) fn ring_radii(major: &Rational, minor: &Rational) -> [Rational; 2] {
    [major.abs(), minor.abs()]
}
/// The angles of the tube, in radians, that a part of a ring has. `None` is
/// all of them: for a whole ring, and for one that does not cross its axis.
pub(crate) fn ring_tube([major, minor]: [f64; 2], part: RingPart) -> Option<[f64; 2]> {
    if minor <= major {
        return None;
    }
    // Where the tube meets the axis.
    let apex = libm::acos(-major / minor);
    match part {
        RingPart::Whole => None,
        RingPart::Outer => Some([-apex, apex]),
        RingPart::Inner => Some([apex, std::f64::consts::TAU - apex]),
    }
}

/// The way of writing a trim's end to go by: the one the file prefers, or the
/// only one there is.
pub(crate) fn trim_end(
    written: &[TrimSelect],
    preference: TrimmingPreference,
) -> Option<&TrimSelect> {
    let points = preference == TrimmingPreference::Cartesian;
    written
        .iter()
        .find(|end| matches!(end, TrimSelect::Point(_)) == points)
        .or(written.first())
}

/// What one of a file's parameters of a curve is in the readers' own. They take
/// a parabola by its height over the axis, as OpenCASCADE does, where the
/// standard counts twice the focal distance as one.
pub(crate) fn written_unit(curve: &Curve) -> Rational {
    match curve {
        Curve::Parabola(_, focal) => focal * &Rational::from_i64(2),
        _ => Rational::one(),
    }
}

/// A run of a trimmed curve this short, as a share of the whole turn, is the
/// whole turn: its two ends name one point, and a file's last digits do not
/// say which side of it they are on.
pub(crate) const ONE_POINT: f64 = 1e-9;

/// How many turns to add to the higher end of a run on a closed curve, so that
/// it goes the way `forward` says, by more than `least` of a turn and by no
/// more than that over one.
pub(crate) fn whole_turns(run: [f64; 2], forward: bool, turn: f64, least: f64) -> f64 {
    let length = (run[1] - run[0]) / turn;
    let turns = 1.0 - ((if forward { length } else { -length }) - least).ceil();
    if turns.is_finite() { turns } else { 0.0 }
}
/// A run moved by [`whole_turns`].
pub(crate) fn turned(mut run: [f64; 2], forward: bool, turn: f64, least: f64) -> [f64; 2] {
    run[usize::from(forward)] += whole_turns(run, forward, turn, least) * turn;
    run
}
/// A number held between two others. Unlike `f64::clamp` it has an answer where
/// a broken file's numbers ran over and left a limit that is no number.
pub(crate) fn held(t: f64, [low, high]: [f64; 2]) -> f64 {
    t.max(low).min(high)
}
/// Two parameters of a curve that closes name one place where they are whole
/// turns apart, however the file counts its turns. This gives the one inside
/// `limits` that names the same place as `t`, or `t` itself where none does.
/// One inside already stays as it is, and one that only rounding put past an
/// end is that end.
pub(crate) fn same_place([low, high]: [f64; 2], t: f64, turn: f64) -> f64 {
    let point = ONE_POINT * turn;
    if t >= low - point && t <= high + point {
        return held(t, [low, high]);
    }
    let on = low + (t - low).rem_euclid(turn);
    if on <= high + point {
        on.min(high)
    } else if low + turn - on <= point {
        low
    } else {
        t
    }
}
/// The parameter of a run that names the same place as `t`, or the run's
/// nearer end.
pub(crate) fn on_run([low, high]: [f64; 2], t: f64, turn: Option<f64>) -> f64 {
    let Some(turn) = turn else {
        return held(t, [low, high]);
    };
    let on = same_place([low, high], t, turn);
    if (low..=high).contains(&on) {
        return on;
    }
    let past = low + (t - low).rem_euclid(turn);
    if past - high > low + turn - past {
        low
    } else {
        high
    }
}
/// A parameter past an end of a closed curve's limits, as the one inside that
/// names the same place.
pub(crate) fn over_the_start([low, high]: [f64; 2], t: f64) -> f64 {
    same_place([low, high], t, high - low)
}

/// What a curve's own parameter says of an edge on it.
pub(crate) struct Extent {
    /// A whole turn, on a curve that repeats.
    pub turn: Option<f64>,
    /// The parameters it has, on a curve that ends.
    pub limits: Option<[f64; 2]>,
}

/// The parameters of an edge from those nearest its vertices. `forward` is
/// whether it runs with the curve's parameter, and `one_vertex` whether it
/// starts and ends at one vertex, which on a closed curve is a whole turn.
/// `closes` says whether a curve with limits ends where it starts.
///
/// An edge over the start of a curve that closes without repeating is given
/// parameters past its limits ([`over_the_start`] reads them).
pub(crate) fn edge_range<E>(
    mut ends: [f64; 2],
    forward: bool,
    one_vertex: bool,
    extent: &Extent,
    closes: impl FnOnce() -> Result<bool, E>,
) -> Result<[f64; 2], E> {
    if let Some(turn) = extent.turn {
        ends = ends.map(|end| end.rem_euclid(turn));
        if one_vertex {
            ends[1] = ends[0];
        }
        return Ok(turned(ends, forward, turn, 0.0));
    }
    let Some([low, high]) = extent.limits else {
        return Ok(ends);
    };
    let whole = if forward { [low, high] } else { [high, low] };
    let point = ONE_POINT * (high - low);
    if one_vertex {
        let at_an_end = (ends[0] - low).abs() <= point || (high - ends[0]).abs() <= point;
        if at_an_end || !closes()? {
            return Ok(whole);
        }
        return Ok(turned([ends[0]; 2], forward, high - low, 0.0));
    }
    if (ends[0] < ends[1]) == forward || !closes()? {
        return Ok(ends);
    }
    // One point has two parameters where the curve closes.
    if ends[0].to_bits() == whole[1].to_bits() {
        ends[0] = whole[0];
    }
    if ends[1].to_bits() == whole[0].to_bits() {
        ends[1] = whole[1];
    }
    if (ends[0] < ends[1]) == forward || (ends[0] - ends[1]).abs() <= point {
        return Ok(ends);
    }
    Ok(turned(ends, forward, high - low, 0.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    #[test]
    fn a_run_goes_the_way_its_sense_says() {
        let runs = [
            // Over the start, both ways.
            ([5.0, 1.0], true, [5.0, 1.0 + TAU]),
            ([1.0, 5.0], false, [1.0 + TAU, 5.0]),
            // Not over it.
            ([1.0, 5.0], true, [1.0, 5.0]),
            ([5.0, 1.0], false, [5.0, 1.0]),
            // One point at both ends is the whole turn, however it is written.
            ([0.0, 0.0], true, [0.0, TAU]),
            ([0.0, TAU], true, [0.0, TAU]),
            ([TAU, 0.0], false, [TAU, 0.0]),
            ([TAU, 0.0], true, [TAU, TAU]),
            ([-1.0, 1.0], true, [-1.0, 1.0]),
            // More than a turn is the same arc once.
            ([0.0, 1.0 + TAU], true, [0.0, 1.0]),
        ];
        for (written, forward, expected) in runs {
            let run = turned(written, forward, TAU, ONE_POINT);
            let length = |run: [f64; 2]| run[1] - run[0];
            let expected = if length(expected) == 0.0 {
                TAU
            } else {
                length(expected)
            };
            assert!(
                (length(run) - expected).abs() < 1e-12,
                "{written:?} {forward}: {run:?}"
            );
        }
        // The last digit of a whole turn does not make it a point.
        for end in [TAU - 1e-12, TAU + 1e-12] {
            for run in [
                turned([0.0, end], true, TAU, ONE_POINT),
                turned([0.0, end], false, TAU, ONE_POINT),
            ] {
                assert!(((run[1] - run[0]).abs() - TAU).abs() < 1e-9, "{run:?}");
            }
        }
    }

    #[test]
    fn a_parameter_is_found_on_whatever_turn_it_is_written() {
        // An arc over zero, as a trim from below zero is read, and arcs that
        // start and end exactly there.
        for arc in [[TAU - 1.77, TAU + 1.77], [0.0, 1.3], [TAU - 1.3, TAU]] {
            for part in 0..=8 {
                let t = arc[0] + (arc[1] - arc[0]) * f64::from(part) / 8.0;
                assert_eq!(same_place(arc, t, TAU), t);
                for turns in [-3.0, -1.0, 1.0, 4.0] {
                    let found = same_place(arc, t + turns * TAU, TAU);
                    assert!((found - t).abs() < 1e-14, "{arc:?} {t} {turns}: {found}");
                }
            }
            // A place the arc does not have stays as it is written, and a run
            // is nearest to it at one of its ends.
            let off = arc[1] + 0.25;
            assert_eq!(same_place(arc, off, TAU), off);
            assert_eq!(on_run(arc, off - TAU, Some(TAU)), arc[1]);
            assert_eq!(on_run(arc, arc[0] - 0.25, Some(TAU)), arc[0]);
        }
    }

    #[test]
    fn an_edge_over_the_start_of_a_closed_spline_keeps_its_side() {
        let extent = Extent {
            turn: None,
            limits: Some([2.0, 6.0]),
        };
        let range = |ends, forward, one| {
            edge_range::<()>(ends, forward, one, &extent, || Ok(true)).unwrap()
        };
        assert_eq!(range([5.0, 3.0], true, false), [5.0, 7.0]);
        assert_eq!(range([3.0, 5.0], false, false), [7.0, 5.0]);
        assert_eq!(over_the_start([2.0, 6.0], 7.0), 3.0);
        // Rounding alone does not take a parameter off the curve.
        assert_eq!(over_the_start([2.0, 6.0], 2.0 - 1e-15), 2.0);
        assert_eq!(over_the_start([2.0, 6.0], 6.0 + 1e-15), 6.0);
        assert_eq!(range([6.0, 3.0], true, false), [2.0, 3.0]);
        assert_eq!(range([3.0, 3.0], true, true), [3.0, 7.0]);
        assert_eq!(range([2.0, 2.0], false, true), [6.0, 2.0]);
        // A curve that does not close has no other side.
        let open = edge_range::<()>([5.0, 3.0], true, false, &extent, || Ok(false));
        assert_eq!(open, Ok([5.0, 3.0]));
    }

    #[test]
    fn a_copy_turns_and_mirrors_as_its_axes_are_written() {
        let v = |x: i64, y: i64, z: i64| [x, y, z].map(Rational::from_i64);
        let signs = |axes: [Vec3; 3]| {
            axes.map(|axis| {
                axis.map(|part| {
                    part.to_f64_nearest().signum() * f64::from(u8::from(!part.is_zero()))
                })
            })
        };
        let moved = |written| signs(moved_axes(written).unwrap());
        let (x, y, z) = ([1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
        assert_eq!(moved([None, None, None]), [x, y, z]);
        // The first is taken square to the third, and the second only for its
        // side.
        assert_eq!(
            moved([Some(v(3, 0, 5)), Some(v(1, 2, 7)), Some(v(0, 0, 2))]),
            [x, y, z]
        );
        assert_eq!(
            moved([None, Some(v(0, -1, 0)), None]),
            [x, [0., -1., 0.], z]
        );
        assert_eq!(moved([Some(v(0, 0, 1)), Some(v(1, 0, 0)), None]), [z, x, y]);
        assert_eq!(moved_axes([None, None, Some(v(0, 0, 0))]), None);
    }

    #[test]
    fn the_parts_of_a_ring_share_its_apexes() {
        let [low, high] = ring_tube([1.0, 2.0], RingPart::Outer).unwrap();
        let inner = ring_tube([1.0, 2.0], RingPart::Inner).unwrap();
        assert!((1.0 + 2.0 * high.cos()).abs() < 1e-15 && (low + high).abs() < 1e-15);
        assert!((inner[0] - high).abs() < 1e-15 && (inner[1] - (low + TAU)).abs() < 1e-15);
        assert_eq!(ring_tube([3.0, 1.0], RingPart::Outer), None);
        assert_eq!(ring_tube([1.0, 2.0], RingPart::Whole), None);
    }
}
