//! Repairs the walks and shells of a body while it is read, in the way of ShapeFix.
//!
//! What a repair needs of the tolerance of an edge or a corner is gathered first and given
//! to the body in the end, all at once.

use std::collections::BTreeMap;

use catallax_numbers::{Ball, Decider, Rational, Refusal};

use super::{Change, Error, LeftOutFace, ToleranceOptions, declared::Declaration, draft::*};
use crate::{Curve, Placement, Surface, Vec3};

mod checks;
pub(crate) mod constructed;
mod corners;
pub(crate) use corners::{straighten, untangled};
mod native_sewing;
pub(crate) mod poles;
mod sewing;
pub(crate) mod slits;
mod wire;
pub(crate) use native_sewing::Source as NativeSource;

/// A condition that the repair left open.
pub(crate) struct Issue {
    pub scope: String,
    pub code: String,
}

/// A part of a body whose tolerance a repair needs.
enum Part {
    Vertex(usize),
    Edge(usize),
}

#[derive(Default)]
struct Plan {
    growth: Vec<(Part, Rational)>,
    changes: Vec<Change>,
    issues: Vec<Issue>,
}

impl Plan {
    fn need_vertex(&mut self, index: usize, required_mm: Rational) {
        self.growth.push((Part::Vertex(index), required_mm));
    }
    fn need_edge(&mut self, index: usize, required_mm: Rational) {
        self.growth.push((Part::Edge(index), required_mm));
    }
    fn unresolved(&mut self, scope: &str, code: &str) {
        self.issues.push(Issue {
            scope: scope.into(),
            code: code.into(),
        });
    }
}

fn failure(code: &'static str, detail: &str) -> Error {
    Refusal::new(code, detail).into()
}

pub(crate) struct Repair {
    pub candidate: Draft,
    pub changes: Vec<Change>,
    /// Of a body that closes only once it is sewn, what its faces say of their marks.
    /// `None` where the marks were read as the file has them.
    pub sided: Option<Sided>,
}

/// What the faces of a sewn body say of their marks. All that was wrong is turned.
pub(crate) type Sided = Result<(), crate::geometry_source::UnsureSide>;

/// The cosine past which two faces go on from each other: 0.008 degrees. A flat cone meets
/// its base at an angle far wider than that.
const TANGENT: f64 = 1.0 - 1e-8;

/// A face with one loop of edges and loops that are single corners, which folds back on a
/// face that goes on smoothly from it: at some edge their normals point against each other,
/// and at none the same way. Two faces cannot join so. Some files mark an eighth of a ball
/// that way and list the ball's far pole beside it, and read as marked the face is the other
/// seven eighths. Its sense is turned and the corners are left out. Where every edge is
/// sharp, either part of the surface may be meant, and the file's word stands.
fn turn_folded_faces(
    body: &mut Draft,
    reader: &mut super::plain::PlainReader<'_>,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    let cornered = |face: &DraftFace| {
        let with_edges = face
            .loops
            .iter()
            .filter(|own| !own.edges.is_empty())
            .count();
        with_edges == 1 && face.loops.iter().any(|own| own.vertex.is_some())
    };
    let faces: Vec<&DraftFace> = body.shells.iter().flat_map(|shell| &shell.faces).collect();
    let suspects: Vec<usize> = (0..faces.len()).filter(|&k| cornered(faces[k])).collect();
    if suspects.is_empty() {
        return Ok(());
    }
    let mut uses: Vec<Vec<usize>> = vec![Vec::new(); body.edges.len()];
    for (place, face) in faces.iter().enumerate() {
        for usage in face.loops.iter().flat_map(|own| &own.edges) {
            dec.charge_work(1)?;
            uses[usage.edge].push(place);
        }
    }
    let mut meter = super::plain::Meter::default();
    let mut normal = |face: &DraftFace, at: [f64; 3], dec: &mut Decider| {
        let Some(id) = face
            .name
            .strip_prefix('#')
            .and_then(|name| name.parse().ok())
        else {
            return Ok::<_, Error>(None);
        };
        let crate::geometry_source::Topology::Face {
            surface: Some(surface),
            ..
        } = reader.source().topology(id, dec)?
        else {
            return Ok(None);
        };
        let Some(surface) = reader.surface(surface, dec)? else {
            return Ok(None);
        };
        let found = surface.normal_near(at, &mut meter);
        meter.charge(dec)?;
        let sense = if face.same_sense { 1.0 } else { -1.0 };
        Ok(found.map(|own| own.map(|x| sense * x)))
    };
    let mut folded = Vec::new();
    for place in suspects {
        let face = faces[place];
        // Edges where the face beside goes on from this one the wrong way, and the right.
        let [mut against, mut along] = [0, 0];
        for usage in face.loops.iter().flat_map(|own| &own.edges) {
            let [one, other] = uses[usage.edge][..] else {
                continue;
            };
            let beside = if one == place { other } else { one };
            // Halfway along the chord, which each surface takes to its own nearest point:
            // on a circle, the middle of the arc.
            let [from, to] = body.edges[usage.edge].vertices.map(|v| {
                body.vertices[v]
                    .source
                    .point
                    .each_ref()
                    .map(Rational::to_f64_nearest)
            });
            let at = std::array::from_fn(|k| 0.5 * (from[k] + to[k]));
            let pair = (normal(face, at, dec)?, normal(faces[beside], at, dec)?);
            let (Some(own), Some(next)) = pair else {
                continue;
            };
            let lean: f64 = (0..3).map(|k| own[k] * next[k]).sum();
            if beside != place {
                against += usize::from(lean < -TANGENT);
                along += usize::from(lean > TANGENT);
            }
        }
        if against > 0 && along == 0 {
            folded.push(place);
        }
    }
    let name = body.name.clone();
    let faces = body.shells.iter_mut().flat_map(|shell| &mut shell.faces);
    for (place, face) in faces.enumerate() {
        if !folded.contains(&place) {
            continue;
        }
        face.same_sense = !face.same_sense;
        face.loops.retain(|own| !own.edges.is_empty());
        plan.changes.push(Change::FaceReversed {
            body: name.clone(),
            face: face.name.clone(),
            cause: "folded-against-its-neighbours".into(),
        });
    }
    Ok(())
}

/// The source entity that declares a body.
fn entity_of(body: &Draft) -> Option<crate::geometry_source::EntityId> {
    body.name.strip_prefix('#')?.parse().ok()
}

/// Turns the faces of a body that closes only now that it is sewn, as they lie. Before,
/// no line through it could tell ([`crate::geometry_source`]). `None` where the body is
/// another, or it is too much work: it is then looked at when it is weighed.
fn put_right(
    body: &mut Draft,
    file: NativeSource<'_>,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<Option<Sided>, Error> {
    use crate::geometry_source::{UnsureSide, WORK};
    if !entity_of(body).is_some_and(|id| file.parsed.closes_once_sewn(id)) || !body.closes() {
        return Ok(None);
    }
    let looked = catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(WORK);
        Ok(super::edit::sides_of(
            body,
            file.parsed,
            file.scale,
            file.angles,
            dec,
        ))
    });
    let Ok(found) = looked else {
        return Ok(None);
    };
    let Some(sides) = found? else {
        return Ok(None);
    };
    if let Some(own) = sides.unsure {
        return Ok(Some(Err(UnsureSide::of(body, own))));
    }
    if sides.straight {
        straighten(body, dec)?;
    }
    let name = body.name.clone();
    let faces = body.shells.iter_mut().flat_map(|shell| &mut shell.faces);
    for (face, turn) in faces.zip(sides.turns) {
        dec.charge_work(1)?;
        if turn.normal {
            face.same_sense = !face.same_sense;
            plan.changes.push(Change::FaceReversed {
                body: name.clone(),
                face: face.name.clone(),
                cause: "lines-through-the-sewn-body".into(),
            });
        }
        // Only the loops that have an edge were read. One without lies on a point and
        // goes round nothing.
        let mut turns = turn.loops.into_iter();
        for (boundary, own) in face.loops.iter_mut().enumerate() {
            let read = own.vertex.is_none() && !own.edges.is_empty();
            let turned = read && turns.next().unwrap_or(false);
            own.orientation ^= turned;
            // Turning a face turns its loops with it.
            if turned != turn.normal {
                plan.changes.push(Change::BoundaryReversed {
                    body: name.clone(),
                    face: face.name.clone(),
                    boundary,
                });
            }
        }
    }
    Ok(Some(Ok(())))
}

/// Takes out the faces whose surface the reader has no form for, and adds them to
/// `unread`. What is left of a solid without some of its faces is a sheet.
fn leave_out_unread(
    body: &mut Draft,
    parsed: &crate::geometry_source::ParsedStep,
    reader: &mut super::plain::PlainReader<'_>,
    unread: &mut Vec<LeftOutFace>,
    dec: &mut Decider,
) -> Result<(), Error> {
    use crate::geometry_source::Topology;
    for shell in &mut body.shells {
        let mut kept = Vec::with_capacity(shell.faces.len());
        for face in std::mem::take(&mut shell.faces) {
            let entity = face.name.strip_prefix('#').and_then(|id| id.parse().ok());
            let surface = match entity.map(|id| parsed.topology(id, dec)).transpose()? {
                Some(Topology::Face { surface, .. }) => surface,
                _ => None,
            };
            let read = match surface.map(|surface| reader.surface(surface, dec)) {
                None | Some(Ok(Some(_))) => true,
                Some(Err(error)) if super::native::control(&error) => return Err(error),
                Some(Ok(None) | Err(_)) => false,
            };
            if read {
                kept.push(face);
            } else {
                let kind = surface.and_then(|surface| {
                    let kinds = parsed.entity_types(surface).ok()?;
                    Some(format!("#{surface} is {}", kinds.join(" ")))
                });
                unread.push(LeftOutFace {
                    face: face.name,
                    why: format!(
                        "its surface could not be read ({})",
                        kind.unwrap_or_else(|| "none".into())
                    ),
                });
            }
        }
        shell.faces = kept;
    }
    body.declared_solid &= unread.is_empty();
    Ok(())
}

/// Takes out the faces of a surface body that are on a broken edge: one from a corner
/// to itself whose curve's ends are farther apart than any corner may take. The rest
/// of the body opens. A solid without one of its faces would be no solid, and is left
/// to be refused for the edge.
fn leave_out_broken(
    body: &mut Draft,
    reader: &mut super::plain::PlainReader<'_>,
    unread: &mut Vec<LeftOutFace>,
    dec: &mut Decider,
) -> Result<(), Error> {
    if body.declared_solid {
        return Ok(());
    }
    let mut broken = std::collections::BTreeSet::new();
    let cap = body.options.maximum_mm.to_f64_nearest();
    for (index, edge) in body.edges.iter().enumerate() {
        if edge.vertices[0] == edge.vertices[1] && !closes(body, edge, reader, cap, dec)? {
            broken.insert(index);
        }
    }
    if broken.is_empty() {
        return Ok(());
    }
    for shell in &mut body.shells {
        shell.faces.retain(|face| {
            let edges = face.loops.iter().flat_map(|ring| &ring.edges);
            let on = edges
                .map(|step| step.edge)
                .find(|edge| broken.contains(edge));
            if let Some(edge) = on {
                unread.push(LeftOutFace {
                    face: face.name.clone(),
                    why: format!(
                        "{}: its curve ends away from the one corner",
                        body.edges[edge].name
                    ),
                });
            }
            on.is_none()
        });
    }
    Ok(())
}

/// Takes out the faces of a surface body whose edges were all shorter than the repair
/// may keep: specks with no more than a corner left of them, on a surface that does not
/// say which part of it they were.
fn leave_out_collapsed(before: &Draft, after: &mut Draft, plan: &mut Plan) {
    if after.declared_solid {
        return;
    }
    let bounded = |face: &DraftFace| face.loops.iter().any(|ring| !ring.edges.is_empty());
    let had: std::collections::BTreeSet<&str> = (before.shells.iter())
        .flat_map(|shell| &shell.faces)
        .filter(|face| bounded(face))
        .map(|face| face.name.as_str())
        .collect();
    let mut faces = Vec::new();
    for shell in &mut after.shells {
        shell.faces.retain(|face| {
            let collapsed = !bounded(face) && had.contains(face.name.as_str());
            if collapsed {
                faces.push(LeftOutFace {
                    face: face.name.clone(),
                    why: "its edges are no longer than a gap that may be closed".into(),
                });
            }
            !collapsed
        });
    }
    if !faces.is_empty() {
        plan.changes.push(Change::FacesLeftOut {
            body: after.name.clone(),
            faces,
        });
    }
}

/// Whether the curve of an edge from a corner to itself comes back to where it began.
/// One that cannot be read is left to what reads it later.
fn closes(
    body: &Draft,
    edge: &DraftEdge,
    reader: &mut super::plain::PlainReader<'_>,
    cap: f64,
    dec: &mut Decider,
) -> Result<bool, Error> {
    let Some(entity) = edge.source_curve(reader.source(), dec)? else {
        return Ok(true);
    };
    let curve = match reader.curve(entity, dec) {
        Ok(Some(curve)) => curve,
        Err(error) if super::native::control(&error) => return Err(error),
        _ => return Ok(true),
    };
    if curve.period().is_some() {
        return Ok(true);
    }
    let point = body.vertices[edge.vertices[0]]
        .source
        .point
        .each_ref()
        .map(Rational::to_f64_nearest);
    let mut meter = super::plain::Meter::default();
    let end = curve.project(point, &mut meter);
    let range = curve.finite_range([end, end], edge.curve_same_sense, true, &mut meter);
    let [(first, a), (last, b)] = range.map(|t| curve.point(t, &mut meter));
    meter.charge(dec)?;
    let apart = (0..3).fold(0.0f64, |far, k| libm::hypot(far, first[k] - last[k]));
    Ok(apart <= cap + a + b)
}

/// Repair source walks and shell orientations without asking for a global
/// geometry or solid certificate. The native sampled tier performs its own fits.
pub(crate) fn repair_native_topology(
    declared: &Declaration,
    options: &ToleranceOptions,
    file: NativeSource<'_>,
    reader: &mut super::plain::PlainReader<'_>,
    stage: &mut super::reading::Stage,
    dec: &mut Decider,
) -> Result<Repair, Error> {
    *stage = super::reading::Stage::BodyBuild;
    let (mut decoded, mut unread) = declared.draft_readable(options, dec)?;
    leave_out_unread(&mut decoded, file.parsed, reader, &mut unread, dec)?;
    leave_out_broken(&mut decoded, reader, &mut unread, dec)?;
    let source = &mut decoded;
    for edge in &mut source.edges {
        if let Curve::Retained(geometry) = &edge.curve
            && let Some(curve) = geometry.recognized_line(dec)?
        {
            edge.curve = curve;
        }
    }
    for face in source.shells.iter_mut().flat_map(|shell| &mut shell.faces) {
        if let Surface::Retained(geometry) = &face.surface
            && let Some(surface) = geometry.recognized_plane(dec)?
        {
            face.surface = surface;
        }
    }
    let count = source.vertices.len()
        + source.edges.len()
        + source
            .shells
            .iter()
            .map(|shell| shell.faces.len())
            .sum::<usize>();
    dec.charge_work(count as u64 + 1)?;
    let mut candidate = source.clone();
    let mut plan = Plan::default();
    if !unread.is_empty() {
        plan.changes.push(Change::FacesLeftOut {
            body: source.name.clone(),
            faces: unread,
        });
    }
    *stage = super::reading::Stage::WireConnection;
    wire::fix(source, &mut candidate, &mut plan, Some(reader), dec)?;
    leave_out_collapsed(source, &mut candidate, &mut plan);
    if let Some(issue) = plan
        .issues
        .iter()
        .find(|issue| issue.code.starts_with("wire.open") || issue.code == "wire.empty-boundary")
    {
        return Err(Refusal::new(
            "import.tolerant-non-manifold",
            format!("{}: {}", issue.scope, issue.code.replace('.', " ")),
        )
        .into());
    }
    // A file that records how far off its corners are is read as it was saved.
    if file.parsed.recorded_tolerance(file.scale).is_none() {
        corners::place(&mut candidate, file, &mut plan, dec)?;
    }
    *stage = super::reading::Stage::Sewing;
    native_sewing::sew(&mut candidate, reader, &mut plan, dec)?;
    *stage = super::reading::Stage::ShellIncidence;
    turn_folded_faces(&mut candidate, reader, &mut plan, dec)?;
    checks::shells(&mut candidate, &mut plan, dec)?;
    // A source that declares no solid may be a sheet. The incidence check that
    // follows refuses one no sheet can have.
    let sheet = |issue: &Issue| {
        !candidate.declared_solid
            && matches!(
                issue.code.as_str(),
                "shell.open-or-nonmanifold" | "shell.multiple-face-components"
            )
    };
    plan.issues.retain(|issue| !sheet(issue));
    if let Some(issue) = plan
        .issues
        .iter()
        .find(|issue| issue.code.starts_with("shell."))
    {
        return Err(Refusal::new(
            "import.tolerant-non-manifold",
            format!("{}: {}", issue.scope, issue.code.replace('.', " ")),
        )
        .into());
    }
    let sided = put_right(&mut candidate, file, &mut plan, dec)?;
    *stage = super::reading::Stage::ToleranceGrowth;
    for (part, required_mm) in &plan.growth {
        dec.charge_work(1)?;
        if *required_mm > candidate.options.maximum_mm {
            candidate.options.maximum_mm.clone_from(required_mm);
        }
        match part {
            Part::Vertex(index) => candidate.grow_vertex(*index, required_mm),
            Part::Edge(index) => candidate.grow_edge(*index, required_mm),
        }
    }
    Ok(Repair {
        candidate,
        changes: plan.changes,
        sided,
    })
}

fn arithmetic(a: &Rational, b: &Rational, op: char, dec: &mut Decider) -> Result<Rational, Error> {
    dec.reserve_exact_arithmetic(a, b, matches!(op, '*' | '/'))?;
    Ok(match op {
        '+' => a + b,
        '-' => a - b,
        '*' => a * b,
        '/' => a / b,
        _ => unreachable!(),
    })
}

fn compare(a: &Rational, b: &Rational, dec: &mut Decider) -> Result<std::cmp::Ordering, Error> {
    dec.reserve_uncounted_arithmetic(a, b, true)?;
    dec.reserve_uncounted_arithmetic(a, b, true)?;
    Ok(a.cmp(b))
}

fn sub(a: &Vec3, b: &Vec3, dec: &mut Decider) -> Result<Vec3, Error> {
    Ok([
        arithmetic(&a[0], &b[0], '-', dec)?,
        arithmetic(&a[1], &b[1], '-', dec)?,
        arithmetic(&a[2], &b[2], '-', dec)?,
    ])
}
fn dot(a: &Vec3, b: &Vec3, dec: &mut Decider) -> Result<Rational, Error> {
    let mut value = Rational::zero();
    for i in 0..3 {
        let product = arithmetic(&a[i], &b[i], '*', dec)?;
        value = arithmetic(&value, &product, '+', dec)?;
    }
    Ok(value)
}

fn distance_squared(a: &Vec3, b: &Vec3, dec: &mut Decider) -> Result<Rational, Error> {
    let d = sub(a, b, dec)?;
    dot(&d, &d, dec)
}

fn require_distance_cap(
    squared: &Rational,
    cap: &Rational,
    dec: &mut Decider,
) -> Result<(), Error> {
    let squared_cap = arithmetic(cap, cap, '*', dec)?;
    if compare(squared, &squared_cap, dec)?.is_gt() {
        return Err(failure(
            "import.repair-cap",
            "measured source correspondence exceeds the largest repair allowed",
        ));
    }
    Ok(())
}

fn distance_upper(
    squared: &Rational,
    cap: &Rational,
    dec: &mut Decider,
) -> Result<Rational, Error> {
    require_distance_cap(squared, cap, dec)?;
    charge_value(squared, dec)?;
    let bits = squared
        .numerator()
        .bit_length()
        .saturating_add(squared.denominator().bit_length());
    dec.charge_work(
        bits.saturating_mul(bits)
            .saturating_mul(4)
            .saturating_add(1),
    )?;
    // The cheap exact squared comparison also proves cap as an upper bound.
    // It can tighten an outward-rounded square root at the cap itself.
    Ok(Ball::from_rational(squared, 128)
        .sqrt()
        .ok_or_else(|| {
            failure(
                "import.repair-measurement",
                "distance could not be enclosed",
            )
        })?
        .hi()
        .min(cap.clone()))
}

pub(super) fn charge_value(value: &Rational, dec: &mut Decider) -> Result<(), Error> {
    let bits = value
        .numerator()
        .bit_length()
        .saturating_add(value.denominator().bit_length());
    dec.charge_work(1_u64.saturating_add(bits))?;
    Ok(())
}

fn charge_vector(value: &Vec3, dec: &mut Decider) -> Result<(), Error> {
    for value in value {
        charge_value(value, dec)?;
    }
    Ok(())
}

fn charge_placement(value: &Placement, dec: &mut Decider) -> Result<(), Error> {
    for value in [&value.origin, &value.axis, &value.ref_dir] {
        charge_vector(value, dec)?;
    }
    Ok(())
}

fn charge_curve(value: &Curve, dec: &mut Decider) -> Result<(), Error> {
    match value {
        Curve::Retained(_) => dec.charge_work(1)?,
        Curve::Line(a, b) => {
            charge_vector(a, dec)?;
            charge_vector(b, dec)?;
        }
        Curve::Circle(p, r) => {
            charge_placement(p, dec)?;
            charge_value(r, dec)?;
        }
        Curve::Ellipse(p, a, b) | Curve::Hyperbola(p, a, b) => {
            charge_placement(p, dec)?;
            charge_value(a, dec)?;
            charge_value(b, dec)?;
        }
        Curve::BSpline(spline) => {
            for value in spline
                .geometry
                .knots()
                .iter()
                .chain(spline.geometry.weights())
            {
                charge_value(value, dec)?;
            }
            for point in spline.geometry.controls() {
                charge_vector(point, dec)?;
            }
        }
    }
    Ok(())
}

fn charge_surface(value: &Surface, dec: &mut Decider) -> Result<(), Error> {
    match value {
        Surface::Retained(_) => dec.charge_work(1)?,
        Surface::Plane(p) => charge_placement(p, dec)?,
        Surface::Cylinder(p, r) | Surface::Cone45(p, r) | Surface::Sphere(p, r) => {
            charge_placement(p, dec)?;
            charge_value(r, dec)?;
        }
        Surface::Torus(p, a, b) | Surface::TorusSheet(p, a, b) => {
            charge_placement(p, dec)?;
            charge_value(a, dec)?;
            charge_value(b, dec)?;
        }
        Surface::Cone(p, r, angle) => {
            charge_placement(p, dec)?;
            charge_value(r, dec)?;
            charge_value(&angle.value, dec)?;
        }
        Surface::BSpline(spline) => {
            for knots in spline.geometry.knots() {
                for value in knots {
                    charge_value(value, dec)?;
                }
            }
            for value in spline.geometry.weights() {
                charge_value(value, dec)?;
            }
            for point in spline.geometry.controls() {
                charge_vector(point, dec)?;
            }
        }
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct EdgeUse {
    shell: usize,
    face: usize,
    forward: bool,
}

fn usage(body: &Draft, dec: &mut Decider) -> Result<Vec<Vec<EdgeUse>>, Error> {
    let mut result = vec![Vec::new(); body.edges.len()];
    for (s, shell) in body.shells.iter().enumerate() {
        for (f, face) in shell.faces.iter().enumerate() {
            for boundary in &face.loops {
                for coedge in &boundary.edges {
                    dec.charge_work(1)?;
                    result[coedge.edge].push(EdgeUse {
                        shell: s,
                        face: f,
                        forward: coedge.forward == boundary.orientation,
                    });
                }
            }
        }
    }
    Ok(result)
}

fn endpoints(body: &Draft, coedge: &DraftUse) -> [usize; 2] {
    let ends = body.edges[coedge.edge].vertices;
    if coedge.forward {
        ends
    } else {
        [ends[1], ends[0]]
    }
}
