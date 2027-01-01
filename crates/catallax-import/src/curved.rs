//! Self-intersection of faces with a curved surface or a circular edge.
//!
//! Each such pair is decided with the certified intersection engine, never with
//! floating point. The carriers of the two faces meet in curves; each curve is cut
//! where it crosses either face's boundary, and one exact point inside every piece
//! is located in both closed faces. The faces intersect when a piece lies in both
//! and in the interior of at least one, the same rule as for planar faces. Where
//! the engine cannot decide, the pair is reported as not verified, never as clear.

use catallax_boolean::face_contains;
use catallax_intersect::{
    Component, CurveSurface, Cyclic, SurfacePair, arc_point, curve_is_closed, cyclic_order,
    intersect_curve_surface, intersect_surfaces, on_curve, order_on_curve, same_curve,
};
use catallax_numbers::{Decider, Outcome, Rational, Refusal, Sign, StrictOrder};
use catallax_shapes::{CurveId, PointDef, PointId};
use catallax_topology::{EdgeId, FaceId, Loop, Model, Sense};

use crate::exact::{cross, dot, is_zero, sub, unit};
use crate::{Curve, Face, OrientedEdge, Placement, Surface, Vec3};

/// Why a pair could not be decided: the engine's refusal, which keeps the
/// undecided decision it stopped on with its `numbers.*` code and bound, or
/// `import.pair-undecided` where the pair is outside what this check covers.
pub(crate) type NotVerified = Refusal;

pub(crate) fn uncovered(detail: impl Into<String>) -> NotVerified {
    Refusal::new("import.pair-undecided", detail)
}

fn coincident<T>(o: Outcome<T>) -> Result<bool, NotVerified> {
    match o {
        Outcome::Proven(_) => Ok(false),
        Outcome::ProvenCoincident(_) => Ok(true),
        Outcome::NotExact(n) => Err(Refusal::from(n)),
        Outcome::Refused(r) => Err(r),
    }
}

/// Whether an order on a curve proves the first point strictly before the second.
fn precedes(o: Outcome<StrictOrder>) -> Result<bool, NotVerified> {
    match o {
        Outcome::Proven(order) => Ok(order == StrictOrder::Less),
        Outcome::ProvenCoincident(_) => Ok(false),
        Outcome::NotExact(n) => Err(Refusal::from(n)),
        Outcome::Refused(r) => Err(r),
    }
}

/// Whether the two surfaces cross transversely at a point on both.
fn crossing_surfaces(
    model: &Model,
    fa: FaceId,
    fb: FaceId,
    at: PointId,
    dec: &mut Decider,
) -> Result<bool, NotVerified> {
    let geom = model.geom();
    let first = geom.normal(model.face(fa).surface, at, dec)?;
    let second = geom.normal(model.face(fb).surface, at, dec)?;
    Ok(matches!(
        dec.sign(&first.cross(&second).norm_squared()),
        Outcome::Proven(_)
    ))
}

fn face_edges(model: &Model, face: FaceId) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for &l in &model.face(face).loops {
        if let Loop::Coedges(cs) = model.loop_(l) {
            for &c in cs {
                let e = model.coedge(c).edge;
                if !out.contains(&e) {
                    out.push(e);
                }
            }
        }
    }
    out
}

/// The edge's ends along its curve's natural direction; both absent for a ring.
fn arc_ends(model: &Model, edge: EdgeId) -> (Option<PointId>, Option<PointId>) {
    let e = model.edge(edge);
    let a = e.start.map(|v| model.vertex(v).point);
    let b = e.end.map(|v| model.vertex(v).point);
    if e.sense == Sense::Same {
        (a, b)
    } else {
        (b, a)
    }
}

fn on_arc(
    model: &Model,
    curve: CurveId,
    ends: (Option<PointId>, Option<PointId>),
    point: PointId,
    dec: &mut Decider,
) -> Result<bool, NotVerified> {
    if !coincident(on_curve(model.geom(), curve, point, dec))? {
        return Ok(false);
    }
    let (Some(a), Some(b)) = ends else {
        return Ok(true);
    };
    let geom = model.geom();
    if coincident(geom.same_point(a, point, dec))?
        || coincident(geom.same_point(b, point, dec))?
        || coincident(geom.same_point(a, b, dec))?
    {
        return Ok(true);
    }
    let closed = curve_is_closed(geom, curve, dec)?;
    if !closed {
        // An undecided or refused order is "not verified", never "not on the
        // arc": that would drop a real cut or invent a boundary contact.
        let after = order_on_curve(geom, curve, a, point, dec);
        let before = order_on_curve(geom, curve, point, b, dec);
        match (precedes(after), precedes(before)) {
            (Ok(false), _) | (_, Ok(false)) => Ok(false),
            (Err(e), _) | (_, Err(e)) => Err(e),
            (Ok(true), Ok(true)) => Ok(true),
        }
    } else {
        match cyclic_order(geom, curve, [a, point, b], dec) {
            Outcome::Proven(Cyclic::Forward) | Outcome::ProvenCoincident(_) => Ok(true),
            Outcome::Proven(Cyclic::Backward) => Ok(false),
            Outcome::NotExact(n) => Err(Refusal::from(n)),
            Outcome::Refused(r) => Err(r),
        }
    }
}

fn sort_points(
    model: &Model,
    curve: CurveId,
    points: &mut [PointId],
    dec: &mut Decider,
) -> Result<(), NotVerified> {
    if points.len() < 2 {
        return Ok(());
    }
    let open = !curve_is_closed(model.geom(), curve, dec)?;
    let anchor = points[0];
    for i in 1..points.len() {
        let mut j = i;
        while j > 0 {
            let before = if open {
                match order_on_curve(model.geom(), curve, points[j], points[j - 1], dec) {
                    Outcome::Proven(StrictOrder::Less) => true,
                    Outcome::Proven(StrictOrder::Greater) => false,
                    Outcome::ProvenCoincident(_) => {
                        return Err(uncovered("breakpoints on a curve were not distinct"));
                    }
                    Outcome::NotExact(n) => return Err(Refusal::from(n)),
                    Outcome::Refused(r) => return Err(r),
                }
            } else if j == 1 {
                false
            } else {
                match cyclic_order(model.geom(), curve, [anchor, points[j], points[j - 1]], dec) {
                    Outcome::Proven(Cyclic::Forward) => true,
                    Outcome::Proven(Cyclic::Backward) => false,
                    Outcome::ProvenCoincident(_) => {
                        return Err(uncovered("breakpoints on a curve were not distinct"));
                    }
                    Outcome::NotExact(n) => return Err(Refusal::from(n)),
                    Outcome::Refused(r) => return Err(r),
                }
            };
            if !before {
                break;
            }
            points.swap(j, j - 1);
            j -= 1;
        }
    }
    Ok(())
}

fn exact<T>(answer: catallax_numbers::Answer<T>, what: &str) -> Result<T, NotVerified> {
    if answer.is_exact() {
        Ok(answer.value)
    } else {
        Err(uncovered(format!("{what} is not exact")))
    }
}

/// What the proof of one pair of spline patches may spend in the check of a
/// solid's faces: what one edge may there (`gap::EDGE_WORK`, a twentieth of
/// an operation's target).
///
/// The check is work an opening can do without, and it may spend all the
/// opening has left. Every other pair has a closed form or a chart cover
/// with a cap of its own. Two patches are searched for the curves they
/// share cell by cell, and that search has no end of its own where the
/// patches share a border along several spans, as a plate's wall does with
/// the face it is drawn from. Past the cap the pair is not decided, as it
/// was before patches were searched at all, and what it spent goes back.
const PATCH_PAIR_WORK: u64 = catallax_topology::numerical::gap::EDGE_WORK;

/// [`pair_intersects`] in the check of a solid's faces: a pair of spline
/// patches under its cap ([`PATCH_PAIR_WORK`]).
pub(crate) fn pair_intersects_checked(
    model: &mut Model,
    fa: FaceId,
    fb: FaceId,
    dec: &mut Decider,
) -> Result<bool, NotVerified> {
    let patch = |face: FaceId| {
        matches!(
            model.geom().surface(model.face(face).surface),
            catallax_shapes::Surface::BSpline(catallax_shapes::SplineSupport::RationalPatch(_))
        )
    };
    if !(patch(fa) && patch(fb)) {
        return pair_intersects(model, fa, fb, dec);
    }
    catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(PATCH_PAIR_WORK);
        pair_intersects(model, fa, fb, dec)
    })
}

/// Whether the two faces' interiors intersect, `Err` when it cannot be decided.
pub(crate) fn pair_intersects(
    model: &mut Model,
    fa: FaceId,
    fb: FaceId,
    dec: &mut Decider,
) -> Result<bool, NotVerified> {
    let (sa, sb) = (model.face(fa).surface, model.face(fb).surface);
    for f in [fa, fb] {
        if model.face(f).loops.is_empty()
            && !matches!(
                model.geom().surface(model.face(f).surface),
                catallax_shapes::Surface::Sphere(_) | catallax_shapes::Surface::Torus(_)
            )
        {
            return Err(uncovered(
                "an unbounded face has no boundary to trim against",
            ));
        }
    }
    if let Some(circles) = crate::sheet::circles(model, [sa, sb], dec)? {
        for circle in circles {
            if curve_pieces_intersect(model, fa, fb, circle, dec)? {
                return Ok(true);
            }
        }
        return Ok(false);
    }
    let pair = intersect_surfaces(model.geom_mut(), sa, sb, dec)?;
    match exact(pair, "surface intersection")? {
        SurfacePair::Disjoint => Ok(false),
        SurfacePair::Coincident { same_sense } => {
            let same_way = same_sense == (model.face(fa).sense == model.face(fb).sense);
            if same_way {
                Err(uncovered(
                    "the carriers coincide and the faces look the same way; overlap of their regions is not decided",
                ))
            } else {
                Ok(false)
            }
        }
        SurfacePair::Meets(components) => {
            for component in components {
                if let Component::Curve { curve, .. } = component
                    && curve_pieces_intersect(model, fa, fb, curve, dec)?
                {
                    return Ok(true);
                }
            }
            Ok(false)
        }
    }
}

fn curve_pieces_intersect(
    model: &mut Model,
    fa: FaceId,
    fb: FaceId,
    k: CurveId,
    dec: &mut Decider,
) -> Result<bool, NotVerified> {
    let mut cuts: Vec<PointId> = Vec::new();
    for (face, other) in [(fa, fb), (fb, fa)] {
        let other_surface = model.face(other).surface;
        for edge in face_edges(model, face) {
            let curve = model.edge(edge).curve;
            let ends = arc_ends(model, edge);
            let hits = intersect_curve_surface(model.geom_mut(), curve, other_surface, dec)?;
            match exact(hits, "curve-surface intersection")? {
                CurveSurface::Disjoint => {}
                CurveSurface::Contained => {
                    // The edge lies in both carriers, so it is part of some meeting
                    // curve. Separate meeting curves do not touch, so an edge of
                    // another one cuts this curve nowhere.
                    // Finite spline edges supply breakpoints through their ends;
                    // only rings need whole-carrier equality in this branch.
                    let finite_spline = ends.0.is_some()
                        && ends.1.is_some()
                        && (matches!(
                            model.geom().curve(k),
                            catallax_shapes::Curve::BSpline(_)
                                | catallax_shapes::Curve::PatchSection(_)
                        ) || matches!(
                            model.geom().curve(curve),
                            catallax_shapes::Curve::BSpline(_)
                        ));
                    let mut same = false;
                    let mut unproven = None;
                    if !finite_spline {
                        match same_curve(model.geom(), k, curve, dec) {
                            Outcome::ProvenCoincident(_) => same = true,
                            Outcome::Proven(_) => {}
                            Outcome::NotExact(n) => unproven = Some(Refusal::from(n)),
                            Outcome::Refused(r) => unproven = Some(r),
                        }
                    }
                    let mut on_k = false;
                    for v in [ends.0, ends.1].into_iter().flatten() {
                        if coincident(on_curve(model.geom(), k, v, dec))? {
                            cuts.push(v);
                            on_k = true;
                        }
                    }
                    if !same && !on_k && ends.0.is_none() && ends.1.is_none() {
                        // A ring has no end to test; test a point of it.
                        let sample = exact(
                            arc_point(model.geom(), curve, None, None, dec)?,
                            "ring point",
                        )?;
                        let id = model.geom_mut().add_point(PointDef::Explicit(sample));
                        if coincident(on_curve(model.geom(), k, id, dec))? {
                            let ring_matches = !finite_spline
                                && curve_is_closed(model.geom(), k, dec).unwrap_or(false)
                                && crossing_surfaces(model, fa, fb, id, dec).unwrap_or(false);
                            if ring_matches {
                                // Both regular curves lie in the transverse
                                // intersection of the two surfaces and meet:
                                // a smooth 1-manifold through the point has one
                                // local branch, so the whole closed component
                                // is the ring.
                                same = true;
                            } else if unproven.is_none() {
                                return Err(uncovered(
                                    "a ring edge lies in both carriers and meets this curve without matching it",
                                ));
                            }
                        }
                    }
                    if !same && let Some(error) = unproven {
                        return Err(error);
                    }
                }
                CurveSurface::Meets(list) => {
                    for hit in list {
                        if on_arc(model, curve, ends, hit.point, dec)?
                            && coincident(on_curve(model.geom(), k, hit.point, dec))?
                        {
                            cuts.push(hit.point);
                        }
                    }
                }
            }
        }
    }
    let mut distinct: Vec<PointId> = Vec::new();
    for p in cuts {
        let mut seen = false;
        for &q in &distinct {
            if coincident(model.geom().same_point(p, q, dec))? {
                seen = true;
                break;
            }
        }
        if !seen {
            distinct.push(p);
        }
    }
    sort_points(model, k, &mut distinct, dec)?;
    let closed = curve_is_closed(model.geom(), k, dec)?;
    let mut arcs: Vec<(Option<PointId>, Option<PointId>)> = Vec::new();
    if closed {
        match distinct.len() {
            0 => arcs.push((None, None)),
            1 => arcs.push((Some(distinct[0]), Some(distinct[0]))),
            n => {
                for i in 0..n {
                    arcs.push((Some(distinct[i]), Some(distinct[(i + 1) % n])));
                }
            }
        }
    } else {
        for w in distinct.windows(2) {
            arcs.push((Some(w[0]), Some(w[1])));
        }
    }
    for (from, to) in arcs {
        let q = exact(arc_point(model.geom(), k, from, to, dec)?, "arc point")?;
        let (in_a, in_b) = (
            face_contains(model, fa, &q, dec)?,
            face_contains(model, fb, &q, dec)?,
        );
        if !(in_a && in_b) {
            continue;
        }
        let id = model.geom_mut().add_point(PointDef::Explicit(q));
        let mut boundary = [false; 2];
        for (slot, face) in [fa, fb].into_iter().enumerate() {
            for edge in face_edges(model, face) {
                let curve = model.edge(edge).curve;
                let ends = arc_ends(model, edge);
                if on_arc(model, curve, ends, id, dec)? {
                    boundary[slot] = true;
                    break;
                }
            }
        }
        if !(boundary[0] && boundary[1]) {
            return Ok(true);
        }
    }
    Ok(false)
}

type Bounds = [Vec3; 2];

fn hull(boxes: impl IntoIterator<Item = Bounds>) -> Option<Bounds> {
    let mut out: Option<Bounds> = None;
    for [lo, hi] in boxes {
        match &mut out {
            None => out = Some([lo, hi]),
            Some([l, h]) => {
                for i in 0..3 {
                    if lo[i] < l[i] {
                        l[i] = lo[i].clone();
                    }
                    if hi[i] > h[i] {
                        h[i] = hi[i].clone();
                    }
                }
            }
        }
    }
    out
}

fn around(c: &Vec3, r: &Rational) -> Bounds {
    [
        std::array::from_fn(|i| &c[i] - r),
        std::array::from_fn(|i| &c[i] + r),
    ]
}

/// A sound box around the face, or `None` when none is proven.
pub(crate) fn face_bounds(face: &Face) -> Option<Bounds> {
    match &face.surface {
        Surface::BSpline(source) => {
            return hull(
                source
                    .geometry
                    .controls()
                    .iter()
                    .map(|p| [p.clone(), p.clone()]),
            );
        }
        Surface::Sphere(p, r) => return Some(around(&p.origin, r)),
        Surface::Torus(p, major, minor) | Surface::TorusSheet(p, major, minor) => {
            return Some(around(&p.origin, &(major + minor)));
        }
        _ => {}
    }
    if face.loops.is_empty() {
        return None;
    }
    let axial = match &face.surface {
        Surface::Cylinder(p, _) | Surface::Cone45(p, _) => Some(p),
        _ => None,
    };
    let mut boxes = Vec::new();
    for e in face.loops.iter().flat_map(|l| &l.edges) {
        match &e.curve {
            Curve::Retained(_) | Curve::BSpline(_) => return None,
            Curve::Line(..) => {
                for p in [&e.start.point, &e.end.point] {
                    boxes.push([p.clone(), p.clone()]);
                }
            }
            Curve::Circle(c, _) | Curve::Ellipse(c, ..) => {
                boxes.push(around(&c.origin, &half_width(&e.curve)));
            }
            // Only a cone's flats and the cone itself end on a hyperbola.
            Curve::Hyperbola(c, a, b) if axial.is_none() => boxes.push(crate::hyperbola::bounds(
                c,
                [a, b],
                [&e.start.point, &e.end.point],
            )),
            Curve::Hyperbola(..) => return None,
        }
    }
    let planar = matches!(face.surface, Surface::Plane(_));
    if planar {
        return hull(boxes);
    }
    if matches!(face.surface, Surface::Cone(..)) {
        // A rim-defined cone runs straight between its rims, or from its rim to
        // its apex, so it lies in the hull of those.
        for v in face.loops.iter().filter_map(|l| l.vertex.as_ref()) {
            boxes.push([v.point.clone(), v.point.clone()]);
        }
        return hull(boxes);
    }
    let a = axial?;
    let (tmin, tmax) = axial_range(face, a)?;
    let radius = match &face.surface {
        Surface::Cylinder(_, r) => r.clone(),
        Surface::Cone45(_, r) => {
            // Radius grows with the unit-axis distance from the placement.
            let u = unit(&a.axis)?;
            let len = &dot(&a.axis, &u) / &dot(&u, &u);
            let (r0, r1) = (r + &(&tmin * &len), r + &(&tmax * &len));
            r0.abs().max(r1.abs())
        }
        _ => return None,
    };
    let at = |t: &Rational| -> Vec3 { std::array::from_fn(|i| &a.origin[i] + &(&a.axis[i] * t)) };
    let (p0, p1) = (at(&tmin), at(&tmax));
    hull([around(&p0, &radius), around(&p1, &radius)])
}

/// A box around the face as its edges bound it. A flat lies in the hull of its
/// edges. So do a cylinder and a cone: every straight line of theirs enters and
/// leaves the face at an edge, or ends at the apex, which a vertex loop or a
/// seam names. This is no wider than [`face_bounds`], which other faces keep.
pub(crate) fn edge_bounds(face: &Face) -> Option<Bounds> {
    if face.loops.is_empty()
        || !matches!(
            face.surface,
            Surface::Plane(_) | Surface::Cylinder(..) | Surface::Cone(..) | Surface::Cone45(..)
        )
    {
        return face_bounds(face);
    }
    let mut boxes = Vec::new();
    for bound in &face.loops {
        for e in &bound.edges {
            boxes.push(match &e.curve {
                Curve::Retained(_) | Curve::BSpline(_) => return face_bounds(face),
                Curve::Line(..) => {
                    let ends = [&e.start.point, &e.end.point].map(|p| [p.clone(), p.clone()]);
                    hull(ends)?
                }
                Curve::Circle(c, r) => arc_box(e, c, r),
                Curve::Ellipse(c, ..) => around(&c.origin, &half_width(&e.curve)),
                Curve::Hyperbola(c, a, b) => {
                    crate::hyperbola::bounds(c, [a, b], [&e.start.point, &e.end.point])
                }
            });
        }
        boxes.extend(
            bound
                .vertex
                .iter()
                .map(|v| [v.point.clone(), v.point.clone()]),
        );
    }
    hull(boxes)
}

/// A box around an edge's arc of a circle. The arc reaches the circle's own
/// extent along an axis only where it passes the circle's farthest point that
/// way.
fn arc_box(e: &OrientedEdge, c: &Placement, r: &Rational) -> Bounds {
    let (start, end) = if e.curve_same_sense {
        (&e.start.point, &e.end.point)
    } else {
        (&e.end.point, &e.start.point)
    };
    let norm = dot(&c.axis, &c.axis);
    if norm.is_zero() {
        return around(&c.origin, r);
    }
    let (from, to) = (sub(start, &c.origin), sub(end, &c.origin));
    // Whether a turn about the axis from a to b is less than half a turn.
    let turns = |a: &Vec3, b: &Vec3| dot(&cross(a, b), &c.axis).sign() == Sign::Positive;
    let mut low: Vec3 = std::array::from_fn(|i| start[i].clone().min(end[i].clone()));
    let mut high: Vec3 = std::array::from_fn(|i| start[i].clone().max(end[i].clone()));
    for i in 0..3 {
        // The farthest direction in the circle's plane along this axis.
        let along = &c.axis[i] / &norm;
        let up: Vec3 = std::array::from_fn(|k| {
            let unit = if k == i {
                Rational::one()
            } else {
                Rational::zero()
            };
            &unit - &(&c.axis[k] * &along)
        });
        if is_zero(&up) {
            continue;
        }
        // Its length is also its reach along the axis.
        let reach = r * &crate::exact::sqrt_enclosure(&dot(&up, &up)).1;
        // The rest of the circle runs on from the arc's end to its start.
        let passes = |v: &Vec3| {
            if start == end {
                true
            } else if turns(&from, &to) {
                !turns(v, &from) && !turns(&to, v)
            } else {
                !(turns(&to, v) && turns(v, &from))
            }
        };
        if passes(&up) {
            high[i] = high[i].clone().max(&c.origin[i] + &reach);
        }
        if passes(&up.map(|v| -v)) {
            low[i] = low[i].clone().min(&c.origin[i] - &reach);
        }
    }
    [low, high]
}

/// The radius of a circle, or an ellipse's longer half-axis.
fn half_width(curve: &Curve) -> Rational {
    match curve {
        Curve::Circle(_, r) => r.clone(),
        Curve::Ellipse(_, a, b) => a.clone().max(b.clone()),
        _ => Rational::zero(),
    }
}

/// Where a face's edges run along the axis of `a`, as multiples of its axis
/// vector from its origin.
fn axial_range(face: &Face, a: &crate::Placement) -> Option<(Rational, Rational)> {
    let norm = dot(&a.axis, &a.axis);
    if norm.is_zero() {
        return None;
    }
    let at = |p: &Vec3| &dot(&sub(p, &a.origin), &a.axis) / &norm;
    let mut ts: Vec<Rational> = Vec::new();
    for e in face.loops.iter().flat_map(|l| &l.edges) {
        match &e.curve {
            Curve::Retained(_) | Curve::BSpline(_) | Curve::Hyperbola(..) => return None,
            Curve::Line(..) => ts.extend([at(&e.start.point), at(&e.end.point)]),
            Curve::Circle(c, _) | Curve::Ellipse(c, ..) => {
                let t = at(&c.origin);
                if is_zero(&cross(&c.axis, &a.axis)) {
                    // A section square to the axis has one axial position.
                    ts.push(t);
                } else {
                    // Any other section lies in the cube of half-width
                    // `half_width` about its centre, so its axial positions
                    // lie within that cube's projection on the axis.
                    let reach = a
                        .axis
                        .iter()
                        .fold(Rational::zero(), |sum, v| &sum + &v.abs());
                    let spread = &(&half_width(&e.curve) * &reach) / &norm;
                    ts.push(&t - &spread);
                    ts.push(&t + &spread);
                }
            }
        }
    }
    Some((ts.iter().min()?.clone(), ts.iter().max()?.clone()))
}

/// Whether two bands of parallel cylinders lie in separate slabs across their
/// axis. A cylinder face runs along its axis no further than its edges do, so
/// such bands share no point, however close their radii. A box cannot show
/// this: it reaches a radius past each rim. The 4 nm between the slabs covers
/// faces whose edges were rebuilt up to 1 nm from the written ones.
pub(crate) fn bands_apart(a: &Face, b: &Face) -> bool {
    let (Surface::Cylinder(p, _), Surface::Cylinder(q, _)) = (&a.surface, &b.surface) else {
        return false;
    };
    if !is_zero(&cross(&p.axis, &q.axis)) {
        return false;
    }
    let (Some(x), Some(y)) = (axial_range(a, p), axial_range(b, p)) else {
        return false;
    };
    let clear = |gap: Rational| {
        gap.sign() == catallax_numbers::Sign::Positive
            && &(&gap * &gap) * &dot(&p.axis, &p.axis)
                > Rational::from_ratio(16, 1_000_000_000_000).expect("nonzero")
    };
    clear(&y.0 - &x.1) || clear(&x.0 - &y.1)
}

/// Whether two sound boxes are strictly apart.
pub(crate) fn apart(a: &Bounds, b: &Bounds) -> bool {
    (0..3).any(|i| a[1][i] < b[0][i] || b[1][i] < a[0][i])
}

/// Faces of a solid, scratch-built, ready for pair queries.
pub(crate) struct Scratch {
    pub model: Model,
    pub faces: Vec<FaceId>,
}

pub(crate) fn scratch(
    faces: &[Face],
    deadline: Option<std::time::Instant>,
) -> Result<Scratch, crate::build::BuildRefusal> {
    let mut model = Model::new();
    let faces = crate::build::scratch_faces(&mut model, faces, deadline)?;
    Ok(Scratch { model, faces })
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_cylinder_band_with_tilted_rims_keeps_a_sound_box() {
        use crate::recognize::{FaceLoop, OrientedEdge, Placement, Vertex};
        use catallax_numbers::Rational;
        let q = |s: &str| Rational::parse(s).unwrap();
        let v = |x: &str, y: &str, z: &str| [q(x), q(y), q(z)];
        let rim = |z: &str, tilt: &str| {
            let point = Vertex {
                name: format!("#v{z}"),
                point: v("1", "0", z),
            };
            OrientedEdge {
                edge: format!("#e{z}"),
                start: point.clone(),
                end: point,
                curve_same_sense: true,
                curve: crate::Curve::Circle(
                    Placement {
                        origin: v("0", "0", z),
                        axis: v("0", tilt, "1"),
                        ref_dir: v("1", "0", "0"),
                    },
                    q("1"),
                ),
                forward: true,
            }
        };
        let band = |tilt: &str| crate::Face {
            name: "#f".into(),
            surface: crate::Surface::Cylinder(
                Placement {
                    origin: v("0", "0", "0"),
                    axis: v("0", "0", "1"),
                    ref_dir: v("1", "0", "0"),
                },
                q("1"),
            ),
            same_sense: true,
            loops: ["0", "2"]
                .map(|z| FaceLoop {
                    outer: z == "0",
                    orientation: true,
                    edges: vec![rim(z, tilt)],
                    vertex: None,
                })
                .into(),
        };
        // Rims square to the axis span it exactly; the box adds the radius.
        let square = super::face_bounds(&band("0")).unwrap();
        assert_eq!(square, [v("-1", "-1", "-1"), v("1", "1", "3")]);
        // Rims a rotated copy writes are rarely exactly square to the axis.
        // Each rim's axial span grows by the reach of its radius-1 cube along
        // the unit axis, 1 either way, instead of the box being lost.
        let tilted = super::face_bounds(&band("1/1000")).unwrap();
        assert_eq!(tilted, [v("-1", "-1", "-2"), v("1", "1", "4")]);
    }

    /// Quarter arcs of a radius-5 circle, whose ends are the exact points
    /// (3, 4) and (-4, 3), and the rest of the circle between them.
    #[test]
    fn an_arc_is_boxed_by_the_part_of_the_circle_it_covers() {
        let q = |v: i64| Rational::from_i64(v);
        let vertex = |x, y| crate::Vertex {
            name: String::new(),
            point: [q(x), q(y), q(7)],
        };
        let edge = |forward| OrientedEdge {
            edge: String::new(),
            start: vertex(3, 4),
            end: vertex(-4, 3),
            curve_same_sense: forward,
            curve: Curve::Circle(
                Placement {
                    origin: [q(0), q(0), q(7)],
                    axis: [q(0), q(0), q(2)],
                    ref_dir: [q(1), q(0), q(0)],
                },
                q(5),
            ),
            forward: true,
        };
        let boxed = |forward| {
            let edge = edge(forward);
            let Curve::Circle(c, r) = &edge.curve else {
                unreachable!()
            };
            super::arc_box(&edge, c, r)
        };
        assert_eq!(boxed(true), [[q(-4), q(3), q(7)], [q(3), q(5), q(7)]]);
        assert_eq!(boxed(false), [[q(-5), q(-5), q(7)], [q(5), q(4), q(7)]]);
    }

    #[test]
    fn spline_face_bounds_include_interior_controls() {
        let file = crate::read_step(include_bytes!("../tests/fixtures/spline-roof.step")).unwrap();
        let face = file.solids[0]
            .faces
            .iter()
            .find(|face| matches!(face.surface, crate::Surface::BSpline(_)))
            .unwrap();
        let bounds = super::face_bounds(face).unwrap();
        assert_eq!(
            bounds[1][2],
            catallax_numbers::Rational::parse("1.25").unwrap()
        );
    }

    use super::*;
    use catallax_numbers::{BudgetPolicy, Fact, FactKind, FactOrigin, Real};
    use catallax_shapes::{GeomKey, Line, Point3, Vector3};

    #[test]
    fn an_undecided_arc_order_is_not_verified_never_off_the_arc() {
        // A line along (1, sqrt 2, sqrt 3). Its points differ from one another
        // in x by a rational, so `same_point` is free, while order along the
        // line needs the irrational direction.
        let root = |n: i64| Real::from_i64(n).sqrt();
        let dir = Vector3::new(Real::one(), root(2), root(3));
        let at = |t: Rational| {
            let t = Real::from(t);
            Point3::new(t.clone(), &t * &root(2), &t * &root(3))
        };
        let mut model = Model::new();
        let geom = model.geom_mut();
        let curve = geom.add_curve(catallax_shapes::Curve::Line(Line {
            origin: at(Rational::zero()),
            dir,
        }));
        let mut point = |position: Point3| {
            let id = geom.add_point(PointDef::Explicit(position));
            geom.record_fact(Fact {
                kind: FactKind::Incident,
                a: GeomKey::Point(id),
                b: GeomKey::Curve(curve),
                at: None,
                origin: FactOrigin::Construction("test.on-line"),
            });
            id
        };
        let ends = (
            Some(point(at(Rational::zero()))),
            Some(point(at(Rational::one()))),
        );
        // The middle point, its y written as (L + y) - L with L near 1e40: its
        // order needs far more than 64 bits, its x stays rational.
        let mut middle = at(Rational::from_ratio(1, 2).unwrap());
        let huge =
            &Real::from(Rational::parse("10000000000000000000000000000000000000000").unwrap())
                * &root(3);
        middle.y = &(&huge + &middle.y) - &huge;
        let inside = point(middle);
        assert!(on_arc(&model, curve, ends, inside, &mut Decider::default()).unwrap());
        let mut undecided = 0;
        for max_precision_bits in [16, 64] {
            for max_work in 0..40 {
                let mut dec = Decider::new(BudgetPolicy {
                    max_precision_bits,
                    max_work,
                });
                match on_arc(&model, curve, ends, inside, &mut dec) {
                    Ok(on) => assert!(on, "{max_precision_bits} bits, {max_work} work"),
                    // The refusal names the decision that ran out and keeps
                    // its bound, not only a sentence about it.
                    Err(refusal) => {
                        assert!(refusal.code.starts_with("numbers."), "{refusal}");
                        let decision = refusal.undecided().expect("the undecided order is kept");
                        assert_eq!(decision.code, refusal.code);
                        undecided += 1;
                    }
                }
            }
        }
        assert!(undecided > 0, "the sweep must reach an undecided allowance");
    }
}
