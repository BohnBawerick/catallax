//! Steps on a body with tolerances that the edit solid has no call of its own for.

use crate::EvaluationOutcome;
use crate::profile::Profile;
use catallax_import::tolerant::edit::{Band, BooleanKind, EditSolid, RimArc};
use catallax_numbers::Rational;
use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{EdgeName, EdgeRef, OriginPattern, RadiusLaw, Recipe, VertexName, WrapMode};
use catallax_recipe::{Origin, Role, StepId};
use catallax_shapes::{Pose, RPoint3, RVector3, Rotation};
use catallax_topology::Model;
use serde_json::json;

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
        let Some(band) = target.round_face(face)? else {
            return Err(Refusal::new(
                "wrap.face",
                "a wrap needs a plane or cylinder face",
            ));
        };
        return wrap_round(target, &band, profile, mode, height, step, dec);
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

/// A place in space as a place in the plane of a sketch.
type Flat = fn([f64; 3]) -> [f64; 2];

fn soon(what: &str) -> Refusal {
    Refusal::new("fillet.tolerant-support", format!("Coming soon: {what}"))
}

/// Rounds one straight edge between two flat faces of a body with tolerances with a radius
/// that goes from one value to another, from the end that `from` names. A short prism with
/// that corner is rounded by the exact construction, and what the round takes off the
/// prism, or adds to it, is taken off or added to the body.
pub(super) fn round_edge(
    target: &EditSolid,
    named: &EdgeRef,
    from: &VertexName,
    radius: &RadiusLaw,
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let Some(edge) = target.flat_edge(named)? else {
        if let Some(arc) = target.rim_arc(named)? {
            return round_arc(target, &arc, from, radius, step, dec);
        }
        return Err(soon(
            "this round on a part that is not exact is for straight edges between flat faces and \
             for arcs between a flat face and the cylinder square to it",
        ));
    };
    if edge.runs_on {
        return Err(Refusal::new(
            "fillet.unsupported-variable-contact",
            "the edge continues tangentially into an edge it is not blended with, so no face cuts \
             its strip off there",
        ));
    }
    let [mut p, mut q] = edge.ends;
    let mut at = edge.at.clone();
    let gap: [f64; 3] = std::array::from_fn(|i| q[i] - p[i]);
    let long = gap.iter().map(|x| x * x).sum::<f64>().sqrt();
    let Some(axis) = (0..3).find(|&i| gap[i].abs() > long * (1.0 - 1e-12)) else {
        return Err(soon(
            "this round on a part that is not exact is for edges that run along an axis",
        ));
    };
    if gap[axis] < 0.0 {
        std::mem::swap(&mut p, &mut q);
        at.swap(0, 1);
    }
    let [first, last] =
        crate::evaluate::numerical_fillet::end_radii(radius)?.map(|r| r.to_f64_nearest());
    let holds = |end: usize| from.faces().iter().all(|face| at[end].contains(face));
    let (start, end) = match (holds(0), holds(1)) {
        (true, false) => (first, last),
        (false, true) => (last, first),
        _ => {
            return Err(Refusal::new(
                "fillet.variable-vertex",
                "the starting vertex must name one end of the edge",
            ));
        }
    };
    let [a, b] = edge.into;
    let cosine: f64 = (0..3).map(|i| a[i] * b[i]).sum();
    let sine = (1.0 - cosine * cosine).max(0.0).sqrt();
    let most = start.max(end);
    let setback = most * (1.0 + cosine) / sine;
    if !(setback.is_finite()
        && edge
            .reach
            .iter()
            .all(|&reach| setback < reach * (1.0 - 1e-9)))
    {
        return Err(Refusal::new(
            "fillet.radius-too-large",
            "the round reaches past a face beside the edge",
        ));
    }
    // The prism reaches past both ends of the edge, the radius going on as it goes.
    let slope = (end - start) / long;
    let mut over = 0.05 * long;
    if slope != 0.0 {
        over = over.min(0.9 * start.min(end) / slope.abs());
    }
    let size = 2.0 * setback + most;
    // The plane of the sketch is square to the edge, its directions along the other axes.
    let (turn, flat): ([&str; 4], Flat) = match axis {
        0 => (["1", "0", "1", "0"], |w| [-w[2], w[1]]),
        1 => (["1", "-1", "0", "0"], |w| [w[0], -w[2]]),
        _ => (["1", "0", "0", "0"], |w| [w[0], w[1]]),
    };
    let number = |x: f64| format!("{:.9}", x);
    let corner = |along_a: f64, along_b: f64| {
        let world: [f64; 3] = std::array::from_fn(|i| size * (along_a * a[i] + along_b * b[i]));
        flat(world).map(number)
    };
    let mut base = p;
    base[axis] -= over;
    let line = |id: &str, to: [String; 2]| json!({"kind": "line", "id": id, "to": to});
    let loops = if edge.convex {
        vec![
            line("a", corner(1.0, 0.0)),
            line("c", corner(1.0, 1.0)),
            line("d", corner(0.0, 1.0)),
            line("b", corner(0.0, 0.0)),
        ]
    } else {
        vec![
            line("a", corner(1.0, 0.0)),
            line("c", corner(1.0, -1.0)),
            line("d", corner(-1.0, -1.0)),
            line("e", corner(-1.0, 1.0)),
            line("f", corner(0.0, 1.0)),
            line("b", corner(0.0, 0.0)),
        ]
    };
    let face = |segment: &str| json!({"step": "prism", "role": {"side": {"segment": segment}}});
    let between = json!({"between": [face("a"), face("b")]});
    let round = json!({"id": "round", "op": "fillet_variable", "body": "prism",
        "edges": [{"edge": between,
            "from": {"faces": [face("a"), face("b"), {"step": "prism", "role": "start"}]},
            "radius": {"kind": "linear", "start": number(start - over * slope),
                "end": number(end + over * slope)}}]});
    let steps = vec![
        json!({"id": "sketch", "op": "sketch",
            "plane": {"rotation": turn, "translation": base.map(number)},
            "loops": [loops]}),
        json!({"id": "prism", "op": "extrude", "profile": "sketch",
            "distance": number(long + 2.0 * over)}),
        round,
    ];
    let faces = [edge.faces[0].first(), edge.faces[1].first()];
    cut_sliver(target, &steps, edge.convex, faces, step, dec)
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

/// A sketch wrapped onto a band of a cylinder of a body with tolerances. The exact
/// construction wraps it onto a cylinder or a tube of the same radius and length, and
/// what that adds there or takes away is added to the body or taken from it.
fn wrap_round(
    target: &EditSolid,
    band: &Band,
    profile: &Profile,
    mode: WrapMode,
    height: Option<&Rational>,
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let tilted = || {
        Refusal::new(
            "wrap.face",
            "Coming soon: wrapping onto a cylinder whose axis runs along none of the axes, on a \
             part that is not exact",
        )
    };
    let Some(way) = (0..3).find(|&i| band.axis[i].abs() > 1.0 - 1e-12) else {
        return Err(tilted());
    };
    // The levels along the positive axis.
    let sign = band.axis[way].signum();
    let [a, b] = band.levels.map(|h| sign * h);
    let (low, high) = (a.min(b), a.max(b));
    let whole = |x: f64| Rational::from_f64_exact((x * 1e9).round() / 1e9).ok_or_else(tilted);
    let mut start = band.origin;
    start[way] += low;
    let place = RVector3::new(whole(start[0])?, whole(start[1])?, whole(start[2])?);
    let turn = match way {
        0 => [1, 0, 1, 0],
        1 => [1, -1, 0, 0],
        _ => [1, 0, 0, 0],
    };
    let [w, x, y, z] = turn.map(Rational::from_i64);
    let pose = Pose::from_rational(Rotation::from_quaternion(w, x, y, z)?, place);
    let (radius, long) = (whole(band.radius)?, whole(high - low)?);
    let mut own = Model::default();
    let stock = if band.outward {
        catallax_topology::cylinder(&mut own, radius.clone(), long, &pose)?
    } else {
        // A tube whose bore is the face, thick enough for what is sunk into it.
        let reach = height.cloned().unwrap_or_else(Rational::zero);
        let thick = &(&radius + &radius) + &reach;
        let outer = catallax_topology::cylinder(&mut own, thick, long.clone(), &pose)?;
        let bore = catallax_topology::cylinder(&mut own, radius.clone(), long, &pose)?;
        catallax_boolean::boolean(
            &mut own,
            outer,
            bore,
            catallax_boolean::BoolOp::Subtract,
            dec,
        )
        .map_err(|refused| refused.refusal)?
        .body
    };
    let square = (&radius * &radius).to_f64_nearest();
    let mut face = None;
    for found in own.faces_of_body(stock) {
        if let catallax_shapes::Surface::Cylinder(own_surface) =
            own.geom().surface(own.face(found).surface)
            && (own_surface.radius_sq.to_f64() - square).abs() < 1e-9 * square
        {
            face = Some(found);
        }
    }
    let face = face.ok_or_else(tilted)?;
    let solid = EditSolid::of_model(&own, stock, dec)?;
    let tolerance = Rational::from_ratio(1, 100).ok_or_else(tilted)?;
    // What a wrap of one mode and height adds to the stock, or takes from it.
    let mut pad = |mode: WrapMode, height: &Rational| -> Result<EditSolid, Refusal> {
        let (wrapped, _) = crate::wrap::cylinder(
            &mut own,
            profile,
            stock,
            face,
            mode,
            Some(height),
            step,
            &tolerance,
            dec,
        )?;
        let wrapped = EditSolid::of_model(&own, wrapped, dec)?;
        let (from, off) = match mode {
            WrapMode::Emboss => (&wrapped, &solid),
            _ => (&solid, &wrapped),
        };
        from.boolean(off, BooleanKind::Subtract, dec)
    };
    match (mode, height) {
        (WrapMode::Emboss, Some(h)) => {
            let pad = pad(mode, h)?;
            target.boolean(&pad, BooleanKind::Unite, dec)
        }
        (WrapMode::Deboss, Some(h)) => {
            let pad = pad(mode, h)?;
            target.boolean(&pad, BooleanKind::Subtract, dec)
        }
        (WrapMode::Scribe, None) => {
            // A pad on each side of the face, whose walls cross it.
            let small = &radius * &Rational::from_ratio(1, 20).ok_or_else(tilted)?;
            let out = pad(WrapMode::Emboss, &small)?;
            let in_ = pad(WrapMode::Deboss, &small)?;
            let tool = out.boolean(&in_, BooleanKind::Unite, dec)?;
            target.imprint(&tool, dec)
        }
        _ => Err(Refusal::new(
            "wrap.height",
            "an emboss or a deboss needs a positive height, and a scribe none",
        )),
    }
}

/// Builds the corner that `steps` set up, with the round last, and takes what the round
/// takes off the corner off the body, or adds what it adds.
fn cut_sliver(
    target: &EditSolid,
    steps: &[serde_json::Value],
    convex: bool,
    [first, second]: [Option<&Origin>; 2],
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let mut built = |steps: &[serde_json::Value]| -> Result<EditSolid, Refusal> {
        let text = json!({"format": catallax_recipe::FORMAT_V6, "name": "corner",
            "steps": steps, "result": steps[steps.len() - 1]["id"]});
        let recipe = Recipe::parse(&text.to_string())
            .map_err(|why| soon(&format!("this corner could not be set up: {why}")))?;
        let outcome = crate::evaluate_incremental_outcome(&recipe, None, &Default::default(), dec);
        let EvaluationOutcome::Model(body) = outcome.map_err(|error| match error {
            crate::BuildError::Geometry { refusal, .. } => refusal,
            other => soon(&format!("this corner could not be built: {other:?}")),
        })?;
        EditSolid::of_model(body.model(), body.body(), dec)
    };
    let prism = built(&steps[..steps.len() - 1])?;
    let rounded = built(steps)?;
    let (from, off, kind) = if convex {
        (&prism, &rounded, BooleanKind::Subtract)
    } else {
        (&rounded, &prism, BooleanKind::Unite)
    };
    let sliver = from.boolean(off, BooleanKind::Subtract, dec)?;
    // Its faces that stay in the result are the round's.
    let name = (first.zip(second)).and_then(|(x, y)| EdgeName::new(x.clone(), y.clone()).ok());
    let still = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let sliver = sliver.placed(still, [0.0; 3], &|origin| match &name {
        Some(edge) => Origin {
            step: step.clone(),
            role: Role::Blend { edge: edge.clone() },
        },
        None => origin.clone(),
    });
    target.boolean(&sliver, kind, dec)
}

/// [`round_edge`] for an arc between a flat face and a cylinder: the corner is a slice of
/// a cylinder, or of a ring round a bore.
fn round_arc(
    target: &EditSolid,
    arc: &RimArc,
    from: &VertexName,
    radius: &RadiusLaw,
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    if arc.runs_on {
        return Err(Refusal::new(
            "fillet.unsupported-variable-contact",
            "the edge continues tangentially into an edge it is not blended with, so no face cuts \
             its strip off there",
        ));
    }
    // The corner is a slice that ends where the arc does, which is the whole of what the
    // round takes off only where the part ends there in planes through the axis.
    if !arc.radial {
        return Err(soon(
            "this round on a part that is not exact is for arcs that end in flat faces through \
             their axis",
        ));
    }
    let Some(axis) = (0..3).find(|&i| arc.out[i].abs() > 1.0 - 1e-12) else {
        return Err(soon(
            "this round on a part that is not exact is for arcs round one of the axes",
        ));
    };
    let [first, last] =
        crate::evaluate::numerical_fillet::end_radii(radius)?.map(|r| r.to_f64_nearest());
    let holds = |end: usize| from.faces().iter().all(|face| arc.at[end].contains(face));
    let (start, end) = match (holds(0), holds(1)) {
        (true, false) => (first, last),
        (false, true) => (last, first),
        _ => {
            return Err(Refusal::new(
                "fillet.variable-vertex",
                "the starting vertex must name one end of the edge",
            ));
        }
    };
    let (turn, flat): ([&str; 4], Flat) = match axis {
        0 => (["1", "0", "1", "0"], |w| [-w[2], w[1]]),
        1 => (["1", "-1", "0", "0"], |w| [w[0], -w[2]]),
        _ => (["1", "0", "0", "0"], |w| [w[0], w[1]]),
    };
    let angle = |p: [f64; 3]| {
        let [u, v] = flat(std::array::from_fn(|i| p[i] - arc.center[i]));
        v.atan2(u)
    };
    let full = std::f64::consts::TAU;
    let [a0, am, a1] = [arc.start, arc.middle, arc.end].map(angle);
    // The way round from the first point by the middle one.
    let ccw = (am - a0).rem_euclid(full) < (a1 - a0).rem_euclid(full);
    let sweep = if ccw {
        (a1 - a0).rem_euclid(full)
    } else {
        -(a0 - a1).rem_euclid(full)
    };
    let most = start.max(end);
    let size = 3.0 * most;
    if !(most < arc.deep * (1.0 - 1e-9) && (!arc.boss || most < 0.5 * arc.radius)) {
        return Err(Refusal::new(
            "fillet.radius-too-large",
            "the round reaches past a face beside the edge",
        ));
    }
    // A point of a circle about the centre at about an angle, in fractions that lie on it
    // exactly.
    let on = |angle: f64, radius: f64| -> [String; 2] {
        let whole = |x: f64| Rational::from_f64_exact((x * 1e9).round() / 1e9);
        let (half, turned) = if angle.cos() >= 0.0 {
            ((0.5 * angle).tan(), false)
        } else {
            ((0.5 * (angle - std::f64::consts::PI)).tan(), true)
        };
        let (Some(t), Some(r)) = (whole(half), whole(radius)) else {
            return ["0".into(), "0".into()];
        };
        let one = Rational::one();
        let square = &t * &t;
        let below = &one + &square;
        let u = &(&r * &(&one - &square)) / &below;
        let v = &(&r * &(&t + &t)) / &below;
        let [u, v] = if turned { [-u, -v] } else { [u, v] };
        [u.to_string(), v.to_string()]
    };
    let (low, high) = (a0, a0 + sweep);
    let (way, back) = if ccw { ("ccw", "cw") } else { ("cw", "ccw") };
    let zero = ["0".to_string(), "0".to_string()];
    let line = |id: &str, to: [String; 2]| json!({"kind": "line", "id": id, "to": to});
    let bend = |id: &str, to: [String; 2], turn: &str| json!({"kind": "arc", "id": id, "centre": ["0", "0"], "to": to, "turn": turn});
    let r = arc.radius;
    let loops = if arc.boss {
        vec![
            line("a", on(low, r)),
            bend("b", on(high, r), way),
            line("c", zero),
        ]
    } else {
        // Round a bore: the ring outside it.
        vec![
            line("a", on(low, r)),
            bend("b", on(high, r), way),
            line("c", on(high, r + size)),
            bend("d", on(low, r + size), back),
        ]
    };
    let number = |x: f64| format!("{:.9}", x);
    let face = |segment: &str| json!({"step": "prism", "role": {"side": {"segment": segment}}});
    let cap = json!({"step": "prism", "role": "start"});
    let deep = arc.deep.min(size);
    let into = if arc.out[axis] > 0.0 { -deep } else { deep };
    let steps = vec![
        json!({"id": "sketch", "op": "sketch",
            "plane": {"rotation": turn, "translation": arc.center.map(number)},
            "loops": [loops]}),
        json!({"id": "prism", "op": "extrude", "profile": "sketch", "distance": number(into)}),
        json!({"id": "round", "op": "fillet_variable", "body": "prism",
            "edges": [{"edge": {"between": [face("b"), cap]},
                "from": {"faces": [face("a"), face("b"), cap]},
                "radius": {"kind": "linear", "start": number(start), "end": number(end)}}]}),
    ];
    let faces = [arc.faces[0].first(), arc.faces[1].first()];
    cut_sliver(target, &steps, true, faces, step, dec)
}
