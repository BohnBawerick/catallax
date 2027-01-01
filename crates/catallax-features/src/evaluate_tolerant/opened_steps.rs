//! Steps on a body with tolerances that the edit solid has no call of its own for.

use crate::profile::Profile;
use catallax_import::tolerant::edit::{self, BooleanKind, EditSolid};
use catallax_numbers::Rational;
use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{Origin, Role, StepId};
use catallax_recipe::{OriginPattern, WrapMode};
use catallax_shapes::{RPoint3, RVector3};
use catallax_topology::Model;

/// The prisms of a sweep from its profile up to where it first goes into or comes out of
/// the body. It is one of two: what the body leaves of the sweep where the profile is
/// outside, and what the body has of it where the profile is inside. Each keeps the pieces
/// that start at the profile. A profile partly inside has pieces of both kinds, and one
/// that misses the body has a piece that reaches the far end of the sweep: neither has a
/// next face.
pub(super) fn up_to_next(
    target: &EditSolid,
    sweep: &EditSolid,
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let none = || {
        Refusal::new(
            "extrude.no-finite-cap",
            "not all of the profile meets a next face of the body",
        )
    };
    let start = Origin {
        step: step.clone(),
        role: Role::Start,
    };
    let still = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut found: Vec<EditSolid> = Vec::new();
    let mut kinds = 0;
    for kind in [BooleanKind::Subtract, BooleanKind::Intersect] {
        let cut = sweep.boolean(target, kind, dec)?;
        if cut.origins().next().is_none() {
            continue;
        }
        let published = cut.publish(dec)?;
        let before = found.len();
        for body in published.opened.source().bodies() {
            let lump = EditSolid::of_opened(&published.opened, step, Some(body.name()), dec)?;
            let of = |origin: &Origin| match &origin.role {
                Role::Imported { key } => published.origins.get(key).and_then(|own| own.first()),
                _ => None,
            };
            if !lump.origins().flatten().any(|o| of(o) == Some(&start)) {
                continue;
            }
            // The far end of the sweep has no name.
            if lump
                .origins()
                .any(|face| face.iter().all(|o| of(o).is_none()))
            {
                return Err(none());
            }
            found.push(lump.placed(still, [0.0; 3], &|origin| match of(origin) {
                Some(own) if own.step == *step => own.clone(),
                _ => Origin {
                    step: step.clone(),
                    role: Role::End,
                },
            }));
        }
        kinds += usize::from(found.len() > before);
    }
    if kinds != 1 {
        return Err(none());
    }
    let first = found.remove(0);
    if found.is_empty() {
        return Ok(first);
    }
    first.joined_all(&found, dec)
}

/// A sketch wrapped onto a flat face of a body with tolerances: the prism over the sketch
/// standing on the face, joined to the body, cut out of it, or marking it.
#[allow(clippy::too_many_arguments)]
pub(super) fn wrap(
    target: &EditSolid,
    profile: &Profile,
    face: &OriginPattern,
    mode: WrapMode,
    height: Option<&Rational>,
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let Some((point, out)) = target.flat_face(face)? else {
        return wrap_round(target, profile, face, mode, height, step, dec);
    };
    let whole = |x: f64| Rational::from_f64_exact(x);
    let vector = |v: [f64; 3]| Some(RVector3::new(whole(v[0])?, whole(v[1])?, whole(v[2])?));
    let unread = || Refusal::new("wrap.face", "the face has no finite place");
    let (point, out) = (
        vector(point).ok_or_else(unread)?,
        vector(out).ok_or_else(unread)?,
    );
    let sketch = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    let slant = sketch.cross(&out).norm_squared().to_f64_nearest();
    if slant > 1e-18 * sketch.norm_squared().to_f64_nearest() {
        return Err(Refusal::new(
            "wrap.sketch-plane",
            "a wrap onto a plane needs a sketch plane parallel to it",
        ));
    }
    // The sketch is moved along the face's normal onto it.
    let base = crate::profile::rational_point(&profile.pose, &RPoint3::origin());
    let to = RVector3::new(&point.x - &base.x, &point.y - &base.y, &point.z - &base.z);
    let offset = out.scaled(&(&to.dot(&out) / &out.norm_squared()));
    let along = if sketch.dot(&out).sign() == catallax_numbers::Sign::Positive {
        Rational::one()
    } else {
        -Rational::one()
    };
    let mut moved = profile.clone();
    let place = moved.pose.translation.as_rational().ok_or_else(|| {
        Refusal::new(
            "wrap.sketch-plane",
            "a wrap onto a plane needs a sketch with a rational position",
        )
    })?;
    moved.pose.translation = catallax_shapes::Vector3::from(place.plus(&offset));
    let (kind, distance) = match (mode, height) {
        (WrapMode::Emboss, Some(h)) => (Some(BooleanKind::Unite), &along * h),
        (WrapMode::Deboss, Some(h)) => (Some(BooleanKind::Subtract), -(&along * h)),
        (WrapMode::Scribe, None) => (None, along.clone()),
        _ => {
            return Err(Refusal::new(
                "wrap.height",
                "an emboss or a deboss needs a positive height, and a scribe none",
            ));
        }
    };
    let mut own = Model::default();
    let sweep = crate::extrude::extrude_with_decider(&mut own, &moved, step, &distance, None, dec)?;
    let sweep = EditSolid::of_model(&own, sweep, dec)?;
    match kind {
        Some(kind) => target.boolean(&sweep, kind, dec),
        None => target.imprint(&sweep, dec),
    }
}

/// The way out of the flat face of the body that a path of straight segments lies on,
/// which is the way such a path is swept to mark the face.
pub(super) fn face_under(
    target: &EditSolid,
    path: &crate::sweep::Path,
    dec: &mut Decider,
) -> Result<RVector3, Refusal> {
    let mut own = Model::default();
    let wire = crate::surface_tools::path_wire(&mut own, path, dec)?;
    let straight = own.edges_of_body(wire).into_iter().all(|edge| {
        let curve = own.geom().curve(own.edge(edge).curve);
        matches!(curve, catallax_shapes::Curve::Line(_))
    });
    let corners: Vec<[f64; 3]> = (own.vertices_of_body(wire).into_iter())
        .map(|vertex| {
            let at = own.geom().position(own.vertex(vertex).point);
            [&at.x, &at.y, &at.z].map(|x| x.to_f64())
        })
        .collect();
    let holds = |(point, out): &([f64; 3], [f64; 3])| {
        corners.iter().all(|c| {
            (0..3)
                .map(|i| (c[i] - point[i]) * out[i])
                .sum::<f64>()
                .abs()
                < 1e-6
        })
    };
    let found = target.flat_faces().filter(|_| straight).find(holds);
    let way = found.and_then(|(_, out)| {
        let whole = |x: f64| Rational::from_f64_exact(x);
        Some(RVector3::new(
            whole(out[0])?,
            whole(out[1])?,
            whole(out[2])?,
        ))
    });
    way.ok_or_else(|| {
        Refusal::new(
            "imprint.tool",
            "Coming soon: without a direction, a part that is not exact takes a path of \
             straight segments on one of its flat faces",
        )
    })
}

/// A sketch wrapped onto a cylinder or a cone of a body with tolerances: the pad that it
/// makes on the face is joined to the body, cut out of it, or marks it.
pub(super) fn wrap_round(
    target: &EditSolid,
    profile: &Profile,
    face: &OriginPattern,
    mode: WrapMode,
    height: Option<&Rational>,
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    // A scribe's walls cross the face by this much either way.
    const ACROSS: f64 = 0.01;
    let named = |role: Role| {
        vec![Origin {
            step: step.clone(),
            role,
        }]
    };
    let (range, ends) = match (mode, height.map(Rational::to_f64_nearest)) {
        (WrapMode::Emboss, Some(h)) if h > 0.0 => {
            ([0.0, h], [named(Role::Start), named(Role::End)])
        }
        (WrapMode::Deboss, Some(h)) if h > 0.0 => {
            ([-h, 0.0], [named(Role::End), named(Role::Start)])
        }
        (WrapMode::Scribe, None) => ([-ACROSS, ACROSS], [named(Role::Start), named(Role::End)]),
        _ => {
            return Err(Refusal::new(
                "wrap.height",
                "an emboss or a deboss needs a positive height, and a scribe none",
            ));
        }
    };
    let place = |p: RPoint3| {
        let at = crate::profile::rational_point(&profile.pose, &p);
        [at.x, at.y, at.z].map(|x| x.to_f64_nearest())
    };
    let base = place(RPoint3::origin());
    let axes = [[1, 0], [0, 1]].map(|[x, y]| {
        let to = place(RPoint3::new(
            Rational::from_i64(x),
            Rational::from_i64(y),
            Rational::zero(),
        ));
        std::array::from_fn(|k| to[k] - base[k])
    });
    let outlines = crate::wrap::outlines(profile);
    let loops = outlines
        .iter()
        .map(|(hole, segments)| edit::Outline {
            hole: *hole,
            pieces: segments
                .iter()
                .map(|(at, ids)| edit::Piece {
                    at: at.as_ref(),
                    wall: ids
                        .first()
                        .map(|segment| {
                            named(Role::Side {
                                segment: segment.clone(),
                                path: None,
                            })
                        })
                        .unwrap_or_default(),
                })
                .collect(),
        })
        .collect();
    let sketch = edit::Sketch {
        base,
        axes,
        loops,
        ends,
    };
    let Some(pad) = target.wrapped_pad(face, &sketch, range, dec)? else {
        return Err(Refusal::new(
            "wrap.face",
            "a wrap needs a plane, cylinder or cone face: no other surface unrolls without stretching",
        ));
    };
    match mode {
        WrapMode::Emboss => target.boolean(&pad, BooleanKind::Unite, dec),
        WrapMode::Deboss => target.boolean(&pad, BooleanKind::Subtract, dec),
        WrapMode::Scribe => target.imprint(&pad, dec),
    }
}
