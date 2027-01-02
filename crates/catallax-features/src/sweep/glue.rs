//! Lets sweep pieces join across their shared sections without a boolean.
//!
//! Each piece is a line extrusion or a turn of the carried profile about an
//! axis in its plane. A piece lies on one side of the plane of each of its end
//! sections. When consecutive pieces lie on opposite sides of their shared
//! section plane, and one of them meets that plane only in the section, the
//! two meet exactly in that section. Pieces further apart are proved disjoint
//! by a plane strictly separating finite point sets whose convex hulls contain
//! them. The pieces then join by matching the section boundaries alone.

use std::cmp::Ordering;

use super::{Angle, Turn};
use crate::Profile;
use catallax_numbers::{Rational, Sign};
use catallax_recipe::Role;
use catallax_shapes::{RPoint3, RVector3};
use catallax_topology::{BodyId, BodyKind, FaceId, Model};

/// One swept piece and what the join certificate needs from it.
pub(super) struct Piece {
    pub body: BodyId,
    /// Start and end section faces, by their roles before renaming.
    pub caps: [Vec<FaceId>; 2],
    /// The carried profile normal at the end section.
    pub end_normal: RVector3,
    /// Points whose convex hull contains the piece.
    hull: Vec<RPoint3>,
    /// For the start and end section planes, the side the piece lies on about
    /// the carried profile normal there, and whether the piece meets that
    /// plane only in the section. `None` when this is not proved.
    sides: Option<[(Sign, bool); 2]>,
}

fn flip(sign: Sign) -> Sign {
    match sign {
        Sign::Negative => Sign::Positive,
        Sign::Zero => Sign::Zero,
        Sign::Positive => Sign::Negative,
    }
}

fn zero() -> RVector3 {
    RVector3::zero()
}

/// The carried profile's plane normal.
pub(super) fn normal(profile: &Profile) -> RVector3 {
    crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    )
}

/// Start and end section faces of a freshly built piece.
pub(super) fn caps(model: &Model, body: BodyId) -> [Vec<FaceId>; 2] {
    let faces = model.faces_of_body(body);
    let with = |role: Role| -> Vec<FaceId> {
        faces
            .iter()
            .copied()
            .filter(|&face| model.face_origins(face).iter().any(|o| o.role == role))
            .collect()
    };
    [with(Role::Start), with(Role::End)]
}

/// A rational at least the square root of a nonnegative rational.
fn sqrt_upper(square: &Rational) -> Rational {
    if let Some(root) = crate::extrude::sqrt(square) {
        return root;
    }
    let guess = square.to_f64_nearest().sqrt() * (1.0 + 1e-9) + 1e-12;
    let mut root = Rational::from_f64_exact(guess)
        .filter(|r| r.sign() == Sign::Positive)
        .unwrap_or_else(Rational::one);
    while &(&root * &root) < square {
        catallax_numbers::tick();
        root = &root * &Rational::from_i64(2);
    }
    root
}

/// Points of the profile plane whose convex hull contains the profile.
fn profile_hull(profile: &Profile) -> Vec<RPoint3> {
    let mut points = Vec::new();
    for boundary in &profile.loops {
        for segment in &boundary.segments {
            points.push(profile.world(&segment.start, &zero()));
            if let Some((centre, radius_sq, _)) = &segment.circle {
                let radius = sqrt_upper(radius_sq);
                for (x, y) in [(1, 1), (1, -1), (-1, 1), (-1, -1)] {
                    let corner = [
                        &centre[0] + &(&radius * &Rational::from_i64(x)),
                        &centre[1] + &(&radius * &Rational::from_i64(y)),
                    ];
                    points.push(profile.world(&corner, &zero()));
                }
            }
            for control in segment.bezier.iter().flatten() {
                catallax_numbers::tick();
                points.push(profile.world(control, &zero()));
            }
        }
    }
    points
}

fn boundary_points(profile: &Profile) -> impl Iterator<Item = RPoint3> + '_ {
    profile
        .loops
        .iter()
        .flat_map(|b| &b.segments)
        .map(|s| profile.world(&s.start, &zero()))
}

fn empty(model: &Model, body: BodyId) -> bool {
    model.body(body).kind == BodyKind::Empty
}

impl Piece {
    /// An extrusion of `start` by `delta`.
    pub fn line(
        model: &Model,
        body: BodyId,
        caps: [Vec<FaceId>; 2],
        start: &Profile,
        delta: &RVector3,
    ) -> Self {
        let n = normal(start);
        let height = delta.dot(&n).sign();
        let base = profile_hull(start);
        let mut hull: Vec<_> = base.iter().map(|p| p.plus(delta)).collect();
        hull.extend(base);
        let sides = (height != Sign::Zero && !empty(model, body))
            .then(|| [(height, true), (flip(height), true)]);
        Self {
            body,
            caps,
            end_normal: n,
            hull,
            sides,
        }
    }

    /// A revolution of `start` by `turn`.
    pub fn turn(
        model: &Model,
        body: BodyId,
        caps: [Vec<FaceId>; 2],
        start: &Profile,
        turn: &Turn,
    ) -> Self {
        let n = normal(start);
        let mut piece = Self {
            body,
            caps,
            end_normal: n.clone(),
            hull: Vec::new(),
            sides: None,
        };
        if empty(model, body) {
            return piece;
        }
        let only_section = match turn.compare_half() {
            Ordering::Less => true,
            Ordering::Equal => false,
            Ordering::Greater => return piece,
        };
        let centre = &turn.centre;
        // The axis lies in the profile plane, so axis x (p - c) is along the
        // normal; its sign is the side a small turn moves the profile to.
        let Some(side) = boundary_points(start)
            .map(|p| n.dot(&turn.axis.cross(&p.minus(centre))).sign())
            .find(|s| *s != Sign::Zero)
        else {
            return piece;
        };
        let Ok(pose) = turn.pose() else {
            return piece;
        };
        // tan(t/2) times the unit axis, for turns under a half turn.
        let half_tangent = match &turn.angle {
            Angle::Cardinal(90) => turn.unit_axis(),
            Angle::Rational { cos, sine_axis } => {
                Some(sine_axis.scaled(&(Rational::one() / (&Rational::one() + cos))))
            }
            _ => None,
        };
        let axis_sq = turn.axis.norm_squared();
        let reach = sqrt_upper(&(Rational::one() / axis_sq.clone()));
        let mut hull = Vec::new();
        for point in profile_hull(start) {
            let offset = point.minus(centre);
            let axial = turn
                .axis
                .scaled(&(offset.dot(&turn.axis) / axis_sq.clone()));
            let radial = offset.minus(&axial);
            let base = centre.plus(&axial);
            let Some(rotated) = pose.apply_rational_point(&point) else {
                return piece;
            };
            hull.push(rotated);
            if only_section {
                // The arc of each point lies in the triangle of its ends and
                // the meeting point of their tangents.
                let Some(v) = &half_tangent else {
                    return piece;
                };
                hull.push(base.plus(&radial).plus(&v.cross(&radial)));
            } else {
                // A half turn stays in the rectangle on the diameter.
                let across = turn.axis.cross(&radial).scaled(&reach);
                let back = radial.scaled(&Rational::from_i64(-1));
                hull.push(base.plus(&back));
                hull.push(base.plus(&radial).plus(&across));
                hull.push(base.plus(&back).plus(&across));
            }
            hull.push(point);
        }
        piece.hull = hull;
        piece.sides = Some([(side, only_section), (flip(side), only_section)]);
        piece
    }
}

fn range(points: &[RPoint3], direction: &RVector3) -> Option<(Rational, Rational)> {
    let mut values = points
        .iter()
        .map(|p| p.minus(&RPoint3::origin()).dot(direction));
    let first = values.next()?;
    Some(values.fold((first.clone(), first), |(lo, hi), v| {
        (
            if v < lo { v.clone() } else { lo },
            if v > hi { v } else { hi },
        )
    }))
}

fn apart(a: &[RPoint3], b: &[RPoint3], direction: &RVector3) -> bool {
    match (range(a, direction), range(b, direction)) {
        (Some((lo_a, hi_a)), Some((lo_b, hi_b))) => hi_a < lo_b || hi_b < lo_a,
        _ => false,
    }
}

/// Whether the pieces meet only across their consecutive shared sections.
pub(super) fn certified(pieces: &[Piece]) -> bool {
    if pieces.len() < 2 {
        return false;
    }
    let Some(sides) = pieces.iter().map(|p| p.sides).collect::<Option<Vec<_>>>() else {
        return false;
    };
    // A half turn can merge its two coplanar sections into one face, which
    // then cannot be dropped for one join alone.
    if pieces.iter().any(|p| {
        p.caps.iter().any(Vec::is_empty) || p.caps[0].iter().any(|f| p.caps[1].contains(f))
    }) {
        return false;
    }
    for k in 0..pieces.len() - 1 {
        let [_, (before, only_before)] = sides[k];
        let [(after, only_after), _] = sides[k + 1];
        if before == Sign::Zero || after != flip(before) || !(only_before || only_after) {
            return false;
        }
    }
    let axes = [
        RVector3::new(Rational::one(), Rational::zero(), Rational::zero()),
        RVector3::new(Rational::zero(), Rational::one(), Rational::zero()),
        RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    ];
    for i in 0..pieces.len() {
        for j in i + 2..pieces.len() {
            let (a, b) = (&pieces[i].hull, &pieces[j].hull);
            let separated = pieces[i..j]
                .iter()
                .map(|p| &p.end_normal)
                .chain(&axes)
                .any(|n| apart(a, b, n));
            if !separated {
                return false;
            }
        }
    }
    true
}
