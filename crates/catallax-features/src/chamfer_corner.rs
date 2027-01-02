//! Straight planar bevel joints and setback checks for recipe section 4.6.
use super::*;
use crate::refusal_limit::{bound, unknown};
use catallax_shapes::{Plane, Vector3};

pub(super) enum CornerRefusal {
    Invariant(&'static str),
    Coverage(&'static str),
    Sized(Refusal),
    Other(Refusal),
}

impl From<Refusal> for CornerRefusal {
    fn from(refusal: Refusal) -> Self {
        Self::Other(refusal)
    }
}

impl CornerRefusal {
    pub(super) fn describe(self) -> Refusal {
        let (detail, size) = match self {
            Self::Invariant(detail) => (
                detail,
                "no setback builds this corner at the current ratio (limit 0 mm)",
            ),
            Self::Coverage(detail) => (detail, "this corner kind is not supported at any size"),
            Self::Sized(refusal) => return refusal,
            Self::Other(refusal) => return unknown(refusal),
        };
        let mut refusal = bad(detail);
        refusal.detail.push_str("; ");
        refusal.detail.push_str(size);
        refusal
    }
}

pub(super) fn three(
    model: &mut Model,
    body: BodyId,
    old: VertexId,
    active: [usize; 3],
    runs: &mut [Run],
    step: &StepId,
    dec: &mut Decider,
) -> Result<Option<FaceId>, CornerRefusal> {
    let convex = active.map(|i| runs[i].definition.convex);
    if convex.iter().all(|c| !c) {
        return Err(CornerRefusal::Coverage(
            "three concave strips at a vertex need a corner continuation",
        ));
    }
    if convex.iter().any(|c| !c) {
        mixed(model, old, active, runs, dec)?;
        return Ok(None);
    }
    let faces: BTreeSet<_> = active.iter().flat_map(|i| runs[*i].faces).collect();
    let mut points = Vec::with_capacity(3);
    let mut vertices = BTreeMap::new();
    for face in faces {
        plane(model, face)?;
        let touching: Vec<_> = active
            .iter()
            .copied()
            .filter(|i| runs[*i].faces.contains(&face))
            .collect();
        let [a, b] = touching.as_slice() else {
            return Err(CornerRefusal::Coverage(
                "three strips must meet pairwise on three input planes",
            ));
        };
        let point = line_line(rail(&runs[*a], face)?, rail(&runs[*b], face)?, dec)?;
        let vertex = vertex(model, point.clone());
        points.push((vertex, point));
        vertices.insert(face, vertex);
        for i in [*a, *b] {
            runs[i].ends.insert((old, face), vertex);
        }
    }
    let [(a, p), (b, q), (c, r)] = points.as_slice() else {
        return Err(CornerRefusal::Coverage(
            "a three-strip corner needs three incident input faces",
        ));
    };
    let reference = q.minus(p);
    let mut normal = reference.cross(&r.minus(p));
    if sign(&normal.norm_squared(), dec)? == Sign::Zero {
        return Err(CornerRefusal::Invariant(
            "the three corner contacts collapse to a line",
        ));
    }
    let old_point = model.geom().position(model.vertex(old).point);
    let reverse = match sign(&old_point.minus(p).dot(&normal), dec)? {
        Sign::Positive => false,
        Sign::Negative => true,
        Sign::Zero => {
            return Err(CornerRefusal::Invariant(
                "the corner plane has no removed-material side",
            ));
        }
    };
    if reverse {
        normal = normal.scaled(&Real::from_i64(-1));
    }
    let surface = Surface::Plane(Plane {
        origin: p.clone(),
        normal,
        ref_dir: reference,
    });
    let mut edges = Vec::with_capacity(3);
    for i in active {
        let run = &mut runs[i];
        let edge = connector(
            model,
            &run.definition.surface,
            &surface,
            vertices[&run.faces[0]],
            vertices[&run.faces[1]],
            dec,
        )?;
        run.caps.insert(old, vec![edge]);
        edges.push(edge);
    }
    let order = if reverse { [*a, *c, *b] } else { [*a, *b, *c] };
    let mut path = Vec::with_capacity(3);
    for i in 0..3 {
        let ends = (Some(order[i]), Some(order[(i + 1) % 3]));
        let edge = *edges
            .iter()
            .find(|edge| {
                edge_blend::ends(model, **edge, Sense::Same) == ends
                    || edge_blend::ends(model, **edge, Sense::Reversed) == ends
            })
            .ok_or_else(|| bad("corner connectors do not form one triangle"))?;
        let sense = if edge_blend::ends(model, edge, Sense::Same) == ends {
            Sense::Same
        } else {
            Sense::Reversed
        };
        path.push((edge, sense));
    }
    let name = model
        .vertex_name(body, old)
        .ok_or_else(|| bad("corner vertex needs a persistent input name"))?;
    Ok(Some(crate::extrude::face(
        model,
        surface,
        Sense::Same,
        vec![path],
        None,
        vec![Origin {
            step: step.clone(),
            role: Role::Corner { vertex: name },
        }],
    )))
}

fn position(model: &Model, v: VertexId) -> Point3 {
    model.geom().position(model.vertex(v).point)
}

fn strip_plane(run: &Run) -> Result<Plane, CornerRefusal> {
    match &run.definition.surface {
        Surface::Plane(plane) => Ok(plane.clone()),
        _ => Err(CornerRefusal::Coverage("corner strips must be planes")),
    }
}

/// The point where three planes \`n_k . x = r_k\` meet, with \`x\` measured from
/// wherever the right-hand sides are.
fn solve3(
    rows: [&Vector3; 3],
    rhs: [&Real; 3],
    dec: &mut Decider,
) -> Result<Vector3, CornerRefusal> {
    let [a, b, c] = rows;
    let det = a.dot(&b.cross(c));
    if sign(&det, dec)? == Sign::Zero {
        return Err(CornerRefusal::Invariant(
            "corner planes do not meet in one point",
        ));
    }
    let sum = b
        .cross(c)
        .scaled(rhs[0])
        .plus(&c.cross(a).scaled(rhs[1]))
        .plus(&a.cross(b).scaled(rhs[2]));
    Ok(sum.scaled(&(Real::one() / det)))
}

fn name_size(
    refusal: &mut Refusal,
    [a, b]: &[Real; 2],
    factor: &Real,
    what: &str,
    dec: &mut Decider,
) {
    if let (Some((a, _)), Some((b, _))) = (bound(&(factor * a), dec), bound(&(factor * b), dec)) {
        refusal.detail.push_str(&format!(
            "; {what} only while the distances stay below {a} and {b}"
        ));
    }
}

/// Two strips of one convexity at a three-plane vertex whose rails reach the
/// third, unchosen edge at different points. Each strip is the half-space of
/// its plane near the corner, so the result is their intersection there: the
/// strip reaching further along the third edge runs on over the other's face
/// and the two planes meet on the line from the crossing on their shared face.
#[allow(clippy::too_many_arguments)]
pub(super) fn mitre_pair(
    model: &mut Model,
    old: VertexId,
    [i, j]: [usize; 2],
    [common, a, b]: [FaceId; 3],
    [p, qa, qb]: [Point3; 3],
    uses: &Uses,
    runs: &mut [Run],
    edit: &mut Replacement,
    end_changes: &mut BTreeMap<(EdgeId, VertexId), VertexId>,
    dec: &mut Decider,
) -> Result<(), CornerRefusal> {
    if runs[i].definition.convex != runs[j].definition.convex {
        return Err(CornerRefusal::Coverage(
            "unequal end contacts of a convex and a concave strip need a corner continuation",
        ));
    }
    let origin = position(model, old);
    let reach = qa.minus(&origin).norm_squared() - qb.minus(&origin).norm_squared();
    let (deep, shallow, deep_face, shallow_face, q) = match sign(&reach, dec)? {
        Sign::Positive => (i, j, a, b, qa.clone()),
        Sign::Negative => (j, i, b, a, qb.clone()),
        Sign::Zero => {
            return Err(CornerRefusal::Invariant(
                "the end contacts lie either side of the vertex",
            ));
        }
    };
    let cut = strip_plane(&runs[deep])?;
    let m = line_plane(rail(&runs[shallow], shallow_face)?, &cut, dec)?;
    let [vp, vq, vm] = [p, q.clone(), m].map(|point| vertex(model, point));
    runs[deep].ends.insert((old, common), vp);
    runs[deep].ends.insert((old, deep_face), vq);
    runs[shallow].ends.insert((old, common), vp);
    runs[shallow].ends.insert((old, shallow_face), vm);
    runs[shallow]
        .continuations
        .insert(vm, (if shallow == i { qa } else { qb }, q));
    let deep_surface = runs[deep].definition.surface.clone();
    let shallow_surface = runs[shallow].definition.surface.clone();
    let face_surface = model
        .geom()
        .surface(model.face(shallow_face).surface)
        .clone();
    let crease = connector(model, &deep_surface, &shallow_surface, vp, vm, dec)?;
    let trace = connector(model, &deep_surface, &face_surface, vm, vq, dec)?;
    runs[deep].caps.insert(old, vec![crease, trace]);
    runs[shallow].caps.insert(old, vec![crease]);
    edit.gaps.insert((shallow_face, old), Gap::Edge(trace));
    for edge in uses.keys() {
        if *edge == runs[i].edge || *edge == runs[j].edge {
            continue;
        }
        let e = model.edge(*edge);
        if e.start == Some(old) || e.end == Some(old) {
            end_changes.insert((*edge, old), vq);
        }
    }
    Ok(())
}

/// Three strips at a three-plane vertex, one of the other convexity than the
/// two others: an L's inner corner with its two top edges and its inner edge.
/// The face between the pair is reflex. The three strip planes run on to their
/// common point M and meet pairwise on the lines from the rails' crossings to
/// M, with no corner face: the pair's planes continue over the odd strip's
/// wedge. That holds while M lies past both of the odd strip's faces, on the
/// pair's side of the reflex face, and each crossing lies on the vertex's side
/// of the strip not through it.
fn mixed(
    model: &mut Model,
    old: VertexId,
    active: [usize; 3],
    runs: &mut [Run],
    dec: &mut Decider,
) -> Result<(), CornerRefusal> {
    let convex = active.map(|i| runs[i].definition.convex);
    let odd = (0..3)
        .find(|k| convex.iter().filter(|c| **c == convex[*k]).count() == 1)
        .ok_or_else(|| bad("a mixed corner needs one strip of the other convexity"))?;
    let o = active[odd];
    let pair: Vec<_> = active.iter().copied().filter(|k| *k != o).collect();
    let [p, q] = [pair[0], pair[1]];
    let shared = |x: usize, y: usize| {
        runs[x]
            .faces
            .iter()
            .copied()
            .find(|f| runs[y].faces.contains(f))
            .ok_or(CornerRefusal::Coverage(
                "three strips must meet pairwise on three input planes",
            ))
    };
    let faces = [shared(p, q)?, shared(p, o)?, shared(q, o)?];
    if faces[0] == faces[1] || faces[0] == faces[2] || faces[1] == faces[2] {
        return Err(CornerRefusal::Coverage(
            "three strips must meet pairwise on three input planes",
        ));
    }
    let origin = position(model, old);
    let mut normals = Vec::with_capacity(3);
    for face in faces {
        plane(model, face)?;
        normals.push(outward(model, face, &origin, dec)?);
    }
    let planes = [
        strip_plane(&runs[p])?,
        strip_plane(&runs[q])?,
        strip_plane(&runs[o])?,
    ];
    let h = planes
        .each_ref()
        .map(|plane| plane.origin.minus(&origin).dot(&plane.normal));
    let zero = Real::zero();
    // Positive when the odd strip adds material, so M lies in the air.
    let side = Real::from_i64(if convex[odd] { -1 } else { 1 });
    let n = planes.each_ref().map(|plane| &plane.normal);
    let m = solve3(n, [&h[0], &h[1], &h[2]], dec)?;
    // Crossings on faces pq, po and qo, against the third strips o, q and p.
    let crossings = [
        (
            solve3([&normals[0], n[0], n[1]], [&zero, &h[0], &h[1]], dec)?,
            2,
        ),
        (
            solve3([&normals[1], n[0], n[2]], [&zero, &h[0], &h[2]], dec)?,
            1,
        ),
        (
            solve3([&normals[2], n[1], n[2]], [&zero, &h[1], &h[2]], dec)?,
            0,
        ),
    ];
    let mut forms = vec![
        &side * &m.dot(&normals[1]),
        &side * &m.dot(&normals[2]),
        -(&side * &m.dot(&normals[0])),
    ];
    for (x, k) in &crossings {
        forms.push(-(&h[*k] * &(&x.dot(n[*k]) - &h[*k])));
    }
    for form in &forms {
        if sign(form, dec)? != Sign::Positive {
            return Err(CornerRefusal::Sized(bad(
                "a chamfer at a mixed corner is too wide for the mitre; no positive common scale of the two setbacks fits this mitre (both setbacks reach their limit at 0 mm)",
            )));
        }
    }
    let [x_pq, x_po, x_qo] = crossings.map(|(point, _)| origin.plus(&point));
    let apex = origin.plus(&m);
    let [v_pq, v_po, v_qo, v_m] = [x_pq, x_po, x_qo, apex].map(|point| vertex(model, point));
    runs[p].ends.insert((old, faces[0]), v_pq);
    runs[p].ends.insert((old, faces[1]), v_po);
    runs[q].ends.insert((old, faces[0]), v_pq);
    runs[q].ends.insert((old, faces[2]), v_qo);
    runs[o].ends.insert((old, faces[1]), v_po);
    runs[o].ends.insert((old, faces[2]), v_qo);
    let [sp, sq, so] = [p, q, o].map(|k| runs[k].definition.surface.clone());
    let pq = connector(model, &sp, &sq, v_pq, v_m, dec)?;
    let po = connector(model, &sp, &so, v_po, v_m, dec)?;
    let qo = connector(model, &sq, &so, v_qo, v_m, dec)?;
    runs[p].caps.insert(old, vec![pq, po]);
    runs[q].caps.insert(old, vec![pq, qo]);
    runs[o].caps.insert(old, vec![po, qo]);
    Ok(())
}

/// Four or more convex strips at a vertex of as many planes, every edge there
/// chosen. Section 4.6 closes them by the planar facets of the convex hull of
/// their rails' crossings; where the crossings lie in one plane and run round
/// a convex polygon, that is one planar face.
pub(super) fn facet(
    model: &mut Model,
    body: BodyId,
    old: VertexId,
    active: &[usize],
    runs: &mut [Run],
    step: &StepId,
    dec: &mut Decider,
) -> Result<FaceId, CornerRefusal> {
    if active.iter().any(|i| !runs[*i].definition.convex) {
        return Err(CornerRefusal::Coverage(
            "a corner of four or more strips of both convexities needs a corner patch",
        ));
    }
    let faces: BTreeSet<_> = active.iter().flat_map(|i| runs[*i].faces).collect();
    if faces.len() != active.len() {
        return Err(CornerRefusal::Coverage(
            "the chosen strips at a vertex must pair up its faces",
        ));
    }
    let mut touching = BTreeMap::new();
    for face in &faces {
        plane(model, *face)?;
        let at: Vec<_> = active
            .iter()
            .copied()
            .filter(|i| runs[*i].faces.contains(face))
            .collect();
        let [a, b] = at.as_slice() else {
            return Err(CornerRefusal::Coverage(
                "each face at the vertex must lie between two strips",
            ));
        };
        touching.insert(*face, [*a, *b]);
    }
    // Faces and strips in their order round the vertex.
    let first = *faces.first().unwrap();
    let mut cycle: Vec<(FaceId, usize)> = Vec::with_capacity(faces.len());
    let mut face = first;
    let mut previous = None;
    loop {
        catallax_numbers::tick();
        let [a, b] = touching[&face];
        let run = if Some(a) == previous { b } else { a };
        cycle.push((face, run));
        let next = *runs[run].faces.iter().find(|f| **f != face).unwrap();
        previous = Some(run);
        face = next;
        if face == first {
            break;
        }
        if cycle.len() == faces.len() {
            return Err(CornerRefusal::Coverage(
                "the faces at the vertex do not form one ring",
            ));
        }
    }
    if cycle.len() != faces.len() {
        return Err(CornerRefusal::Coverage(
            "the faces at the vertex do not form one ring",
        ));
    }
    let n = cycle.len();
    let mut points = Vec::with_capacity(n);
    for (k, (face, run)) in cycle.iter().enumerate() {
        let before = cycle[(k + n - 1) % n].1;
        points.push(line_line(
            rail(&runs[before], *face)?,
            rail(&runs[*run], *face)?,
            dec,
        )?);
    }
    let normal = points[1]
        .minus(&points[0])
        .cross(&points[2].minus(&points[0]));
    if sign(&normal.norm_squared(), dec)? == Sign::Zero {
        return Err(CornerRefusal::Invariant(
            "the corner crossings collapse to a line",
        ));
    }
    for point in &points[3..] {
        if sign(&point.minus(&points[0]).dot(&normal), dec)? != Sign::Zero {
            return Err(CornerRefusal::Invariant(
                "the crossings of four or more chamfers at a vertex do not lie in one plane",
            ));
        }
    }
    for k in 0..n {
        let a = &points[(k + n - 1) % n];
        let b = &points[k];
        let c = &points[(k + 1) % n];
        let turn = b.minus(a).cross(&c.minus(b)).dot(&normal);
        if sign(&turn, dec)? != Sign::Positive {
            return Err(CornerRefusal::Invariant(
                "the crossings of the chamfers at a vertex do not bound a convex polygon",
            ));
        }
    }
    // Every crossing keeps the material of the strips not through it.
    for (k, point) in points.iter().enumerate() {
        let through = [cycle[(k + n - 1) % n].1, cycle[k].1];
        for (_, run) in &cycle {
            if through.contains(run) {
                continue;
            }
            let plane = strip_plane(&runs[*run])?;
            let vertex = position(model, old);
            let at = sign(&point.minus(&plane.origin).dot(&plane.normal), dec)?;
            let removed = sign(&vertex.minus(&plane.origin).dot(&plane.normal), dec)?;
            if at == Sign::Zero || at == removed {
                return Err(CornerRefusal::Invariant(
                    "a chamfer crossing at the vertex lies inside another chamfer",
                ));
            }
        }
    }
    let origin = position(model, old);
    let reverse = match sign(&origin.minus(&points[0]).dot(&normal), dec)? {
        Sign::Positive => false,
        Sign::Negative => true,
        Sign::Zero => {
            return Err(CornerRefusal::Invariant(
                "the corner plane has no removed-material side",
            ));
        }
    };
    let reference = points[1].minus(&points[0]);
    let surface = Surface::Plane(Plane {
        origin: points[0].clone(),
        normal: if reverse {
            normal.scaled(&Real::from_i64(-1))
        } else {
            normal
        },
        ref_dir: reference,
    });
    let vertices: Vec<_> = points.into_iter().map(|p| vertex(model, p)).collect();
    for (k, (face, run)) in cycle.iter().enumerate() {
        let before = cycle[(k + n - 1) % n].1;
        runs[before].ends.insert((old, *face), vertices[k]);
        runs[*run].ends.insert((old, *face), vertices[k]);
    }
    let mut edges = Vec::with_capacity(n);
    for (k, (_, run)) in cycle.iter().enumerate() {
        let strip = runs[*run].definition.surface.clone();
        let edge = connector(
            model,
            &strip,
            &surface,
            vertices[k],
            vertices[(k + 1) % n],
            dec,
        )?;
        runs[*run].caps.insert(old, vec![edge]);
        edges.push(edge);
    }
    let path: Vec<_> = if reverse {
        edges.iter().rev().map(|e| (*e, Sense::Reversed)).collect()
    } else {
        edges.iter().map(|e| (*e, Sense::Same)).collect()
    };
    let name = model
        .vertex_name(body, old)
        .ok_or_else(|| bad("corner vertex needs a persistent input name"))?;
    Ok(crate::extrude::face(
        model,
        surface,
        Sense::Same,
        vec![path],
        None,
        vec![Origin {
            step: step.clone(),
            role: Role::Corner { vertex: name },
        }],
    ))
}

/// Two strips of one convexity sharing face \`shared\` that end, each alone, on face \`end\`
/// at the two ends of the unchosen edge between those faces, and whose rails
/// on \`shared\` reach past each other across it.
#[derive(Clone, Copy)]
pub(super) struct Crossing {
    pub(super) runs: [usize; 2],
    edge: EdgeId,
    pub(super) at: [VertexId; 2],
    feet: [VertexId; 2],
    opposite: [VertexId; 2],
    shared: FaceId,
    end: FaceId,
    blocked: Option<&'static str>,
}

/// Finds a [\`Crossing\`] between two strips whose regions overlap. Only the
/// sign of the two ends' reach along the edge is decided.
pub(super) fn crossing(
    model: &Model,
    uses: &Uses,
    runs: &[Run],
    [i, j]: [usize; 2],
    dec: &mut Decider,
) -> Result<Option<Crossing>, Refusal> {
    let (a, b) = (&runs[i], &runs[j]);
    let Some(shared) = a.faces.iter().copied().find(|f| b.faces.contains(f)) else {
        return Ok(None);
    };
    let single = |v: VertexId| {
        runs.iter()
            .filter(|r| {
                let e = model.edge(r.edge);
                e.start == Some(v) || e.end == Some(v)
            })
            .count()
            == 1
    };
    let ae = model.edge(a.edge);
    let be = model.edge(b.edge);
    for va in [ae.start, ae.end].into_iter().flatten() {
        for vb in [be.start, be.end].into_iter().flatten() {
            if va == vb || !single(va) || !single(vb) {
                continue;
            }
            for (edge, incident) in uses {
                catallax_numbers::tick();
                let e = model.edge(*edge);
                if !((e.start == Some(va) && e.end == Some(vb))
                    || (e.start == Some(vb) && e.end == Some(va)))
                {
                    continue;
                }
                let [(f, _), (g, _)] = incident.as_slice() else {
                    continue;
                };
                let end = if *f == shared {
                    *g
                } else if *g == shared {
                    *f
                } else {
                    continue;
                };
                if a.faces.contains(&end)
                    || b.faces.contains(&end)
                    || !matches!(
                        model.geom().surface(model.face(end).surface),
                        Surface::Plane(_)
                    )
                {
                    continue;
                }
                let (Some(pa), Some(pb)) = (a.ends.get(&(va, shared)), b.ends.get(&(vb, shared)))
                else {
                    continue;
                };
                let direction = position(model, vb).minus(&position(model, va));
                let span = position(model, *pb)
                    .minus(&position(model, *pa))
                    .dot(&direction);
                let blocked = match sign(&span, dec)? {
                    Sign::Positive => continue,
                    Sign::Zero => Some("chamfer ends meet exactly on a neighbouring edge"),
                    Sign::Negative => None,
                };
                return Ok(Some(Crossing {
                    runs: [i, j],
                    edge: *edge,
                    at: [va, vb],
                    feet: [*pa, *pb],
                    opposite: [(a, va), (b, vb)].map(|(run, v)| {
                        let other = run.faces[usize::from(run.faces[0] == shared)];
                        run.ends[&(v, other)]
                    }),
                    shared,
                    end,
                    blocked,
                }));
            }
        }
    }
    Ok(None)
}

impl Crossing {
    pub(super) fn blocked(self, model: &Model) -> Option<CrossingFailure> {
        self.blocked.map(|detail| self.span_failure(model, detail))
    }

    fn span_failure(self, model: &Model, detail: &str) -> CrossingFailure {
        CrossingFailure {
            refusal: Refusal::new("chamfer.unsupported-overflow", detail),
            limit: Some((self.onset(model).0, "this corner span stays open")),
        }
    }

    pub(super) fn onset(self, model: &Model) -> (Real, Point3) {
        let [a, b] = self.at.map(|v| position(model, v));
        let [pa, pb] = self.feet.map(|v| position(model, v));
        let direction = b.minus(&a);
        let original = direction.norm_squared();
        let span = pb.minus(&pa).dot(&direction);
        let scale = &original / &(&original - &span);
        let point = a.plus(&pa.minus(&a).scaled(&scale));
        (scale, point)
    }

    pub(super) fn provisional_foot(self, run: usize) -> Option<VertexId> {
        self.runs
            .into_iter()
            .zip(self.feet)
            .find_map(|(i, v)| (i == run).then_some(v))
    }

    fn foot(self, run: &Run, old: VertexId, v: VertexId, model: &Model) -> bool {
        self.at.contains(&old)
            && run.caps.get(&old).is_some_and(|caps| {
                caps.iter().any(|&edge| {
                    let crease = model.edge(edge);
                    crease.start == run.ends.get(&(old, self.shared)).copied()
                        && (crease.start == Some(v) || crease.end == Some(v))
                })
            })
    }
}

pub(super) struct CrossingFailure {
    pub(super) refusal: Refusal,
    pub(super) limit: Option<(Real, &'static str)>,
}

impl From<Refusal> for CrossingFailure {
    fn from(refusal: Refusal) -> Self {
        Self {
            refusal,
            limit: None,
        }
    }
}

impl CrossingFailure {
    pub(super) fn describe(mut self, distances: &[Real; 2], dec: &mut Decider) -> Refusal {
        if let Some((scale, what)) = self.limit {
            name_size(&mut self.refusal, distances, &scale, what, dec);
        }
        unknown(self.refusal)
    }
}

pub(super) struct Track {
    start: Real,
    before: Point3,
    from: Point3,
    to: Point3,
}

impl Track {
    fn at(&self, scale: &Real, dec: &mut Decider) -> Result<Point3, Refusal> {
        if sign(&(scale - &self.start), dec)? == Sign::Negative {
            return Ok(self
                .before
                .plus(&self.from.minus(&self.before).scaled(&(scale / &self.start))));
        }
        Ok(self.from.plus(
            &self
                .to
                .minus(&self.from)
                .scaled(&((scale - &self.start) / (&Real::one() - &self.start))),
        ))
    }
}

pub(super) fn foot_track(
    model: &Model,
    run: &Run,
    old: VertexId,
    v: VertexId,
    crossings: &[Crossing],
) -> Track {
    let before = position(model, old);
    let (start, from) = crossings
        .iter()
        .find(|crossing| crossing.foot(run, old, v, model))
        .map_or_else(
            || (Real::zero(), before.clone()),
            |crossing| crossing.onset(model),
        );
    Track {
        start,
        before,
        from,
        to: position(model, v),
    }
}

/// Builds a [\`Crossing\`]. The two planes meet on the line from their rails' crossing
/// on the shared face to their common point Y on the end face. Each strip then
/// ends on the end face from Y to its other rail, and the unchosen edge is
/// gone.
pub(super) fn cross(
    model: &mut Model,
    crossing: Crossing,
    runs: &mut [Run],
    edit: &mut Replacement,
    end_changes: &mut BTreeMap<(EdgeId, VertexId), VertexId>,
    dec: &mut Decider,
) -> Result<(), CrossingFailure> {
    let Crossing {
        runs: [i, j],
        edge,
        at: [va, vb],
        feet: _,
        opposite: [za, zb],
        shared,
        end,
        blocked: _,
    } = crossing;
    let singular = |refusal: Refusal| {
        if refusal.code == "chamfer.unsupported-topology" {
            crossing.span_failure(model, &refusal.detail)
        } else {
            refusal.into()
        }
    };
    let x = line_line(rail(&runs[i], shared)?, rail(&runs[j], shared)?, dec).map_err(singular)?;
    let ci = strip_plane(&runs[i]).map_err(CornerRefusal::describe)?;
    let cj = strip_plane(&runs[j]).map_err(CornerRefusal::describe)?;
    let face = plane(model, end)?.clone();
    let rhs = [&ci, &cj, &face].map(|p| p.origin.minus(&Point3::origin()).dot(&p.normal));
    let y = Point3::origin().plus(
        &solve3(
            [&ci.normal, &cj.normal, &face.normal],
            [&rhs[0], &rhs[1], &rhs[2]],
            dec,
        )
        .map_err(|error| match error {
            CornerRefusal::Invariant(detail) => crossing.span_failure(model, detail),
            other => other.describe().into(),
        })?,
    );
    if !catallax_boolean::face_contains(model, end, &y, dec)? {
        let (start, from) = crossing.onset(model);
        let track = Track {
            start,
            before: from.clone(),
            from,
            to: y,
        };
        return Err(CrossingFailure {
            refusal: Refusal::new(
                "chamfer.unsupported-overflow",
                "crossing chamfer ends meet outside the face between them",
            ),
            limit: foot_limit(model, end, &track, dec)
                .ok()
                .flatten()
                .map(|scale| (scale, "this corner point stays on its face")),
        });
    }
    if runs[i].definition.convex != runs[j].definition.convex {
        // One cap runs beyond its old foot on the shared plane, the other
        // stops short. Neither may reverse past its opposite rail. The
        // crease and both caps vary affinely from the crossing onset.
        for (outer, foot) in [za, zb].into_iter().zip(crossing.feet) {
            let origin = position(model, outer);
            let before = position(model, foot).minus(&origin);
            let after = y.minus(&origin);
            if sign(&before.dot(&after), dec)? != Sign::Positive {
                let (onset, point) = crossing.onset(model);
                let old = if outer == za { va } else { vb };
                let start = position(model, old);
                let at_onset = start.plus(&origin.minus(&start).scaled(&onset));
                let initial = point.minus(&at_onset).dot(&before);
                let fraction = &initial / &(&initial - &before.dot(&after));
                return Err(CrossingFailure {
                    refusal: Refusal::new(
                        "chamfer.unsupported-overflow",
                        "the crossing consumes an opposite-convexity end cap",
                    ),
                    limit: Some((
                        scale_between(&onset, &Real::one(), &fraction),
                        "this cap stays open",
                    )),
                });
            }
        }
    }
    let [vx, vy] = [x, y].map(|p| vertex(model, p));
    let [si, sj] = [i, j].map(|k| runs[k].definition.surface.clone());
    let end_surface = Surface::Plane(face);
    let connect = |model: &mut Model,
                   a: &Surface,
                   b: &Surface,
                   from: VertexId,
                   to: VertexId,
                   old: Option<VertexId>,
                   dec: &mut Decider| {
        connector(model, a, b, from, to, dec).map_err(|mut refusal| {
            let limit = if refusal.code == "chamfer.unsupported-topology"
                && matches!(
                    same(&position(model, from), &position(model, to), dec),
                    Ok(true)
                ) {
                let (onset, point) = crossing.onset(model);
                let limit = if let Some(old) = old {
                    let origin = position(model, old);
                    let at_onset = origin.plus(&position(model, to).minus(&origin).scaled(&onset));
                    same(&point, &at_onset, dec)
                        .ok()
                        .map(|coincident| if coincident { onset } else { Real::one() })
                } else {
                    Some(onset)
                };
                refusal.code = "chamfer.unsupported-overflow";
                limit.map(|scale| (scale, "this crossing connector stays open"))
            } else {
                None
            };
            CrossingFailure { refusal, limit }
        })
    };
    let crease = connect(model, &si, &sj, vx, vy, None, dec)?;
    for (side, (k, v, surface)) in [(i, va, &si), (j, vb, &sj)].into_iter().enumerate() {
        let run = &mut runs[k];
        let mut caps = vec![crease];
        // A previous crossing at this same end already shortened the
        // other rail. Join the two crease tips, not the provisional feet.
        let mut to = crossing.opposite[side];
        if let [previous, _] = run.caps[&v][..] {
            to = model.edge(previous).end.expect("finite crease");
            let direction = position(model, crossing.opposite[side])
                .minus(&position(model, crossing.feet[side]));
            let span = position(model, to)
                .minus(&position(model, vy))
                .dot(&direction);
            if sign(&span, dec)? != Sign::Positive {
                return Err(
                    crossing.span_failure(model, "the two crossings consume their common end cap")
                );
            }
            caps.push(previous);
        }
        caps.push(connect(model, surface, &end_surface, vy, to, Some(v), dec)?);
        run.ends.insert((v, shared), vx);
        run.caps.insert(v, caps);
        end_changes.remove(&(edge, v));
    }
    edit.removed.insert((shared, edge));
    edit.removed.insert((end, edge));
    Ok(())
}

/// Walk each chain of removed edges once. The end face now follows the
/// last connector of each strip; the other cap edges are strip creases.
pub(super) fn sew_crossings(
    model: &Model,
    runs: &[Run],
    crossings: &[Crossing],
    edit: &mut Replacement,
) -> Result<(), Refusal> {
    let mut links = BTreeMap::<_, Vec<_>>::new();
    for crossing in crossings {
        let [a, b] = crossing.at;
        for (side, (v, next)) in [(a, b), (b, a)].into_iter().enumerate() {
            let cap = &runs[crossing.runs[side]].caps[&v];
            links
                .entry((crossing.end, v))
                .or_default()
                .push((next, *cap.last().expect("cap")));
        }
    }
    let tips: Vec<_> = links
        .iter()
        .filter_map(|(&key, row)| (row.len() == 1).then_some(key))
        .collect();
    for (face, start) in tips {
        let Some(row) = links.remove(&(face, start)) else {
            continue;
        };
        let (mut current, first) = row[0];
        let mut path = vec![(first, Sense::Reversed)];
        let mut previous = start;
        let mut at = model.edge(first).start;
        loop {
            catallax_numbers::tick();
            let row = links
                .remove(&(face, current))
                .ok_or_else(|| bad("crossing caps do not form a chain"))?;
            let edge = row[0].1;
            let sense = if model.edge(edge).start == at {
                Sense::Same
            } else {
                Sense::Reversed
            };
            let (from, to) = edge_blend::ends(model, edge, sense);
            if from != at {
                return Err(bad("crossing caps do not meet at a crease"));
            }
            path.push((edge, sense));
            at = to;
            let Some(&(next, _)) = row.iter().find(|(v, _)| *v != previous) else {
                break;
            };
            previous = current;
            current = next;
        }
        edit.gaps.insert((face, start), Gap::Path(path.clone()));
        edit.gaps.insert((face, current), Gap::Path(path));
    }
    if !links.is_empty() {
        return Err(unknown(bad("crossings consume a complete end boundary")));
    }
    Ok(())
}

pub(super) fn name_foot_limit(
    model: &mut Model,
    mut refusal: Refusal,
    face: FaceId,
    track: &Track,
    distances: &[Real; 2],
    dec: &mut Decider,
) -> Result<Refusal, Refusal> {
    if let Some(scale) = foot_limit(model, face, track, dec)? {
        name_size(
            &mut refusal,
            distances,
            &scale,
            "this corner point stays on its face",
            dec,
        );
    }
    Ok(unknown(refusal))
}

fn foot_limit(
    model: &mut Model,
    face: FaceId,
    track: &Track,
    dec: &mut Decider,
) -> Result<Option<Real>, Refusal> {
    let Surface::Plane(support) = model.geom().surface(model.face(face).surface) else {
        return Ok(None);
    };
    let ray = track.to.minus(&track.from);
    let mut best: Option<Real> = None;
    for lp in &model.face(face).loops {
        let Loop::Coedges(cs) = model.loop_(*lp) else {
            return Ok(None);
        };
        for c in cs {
            let e = model.edge(model.coedge(*c).edge);
            let (Some(s), Some(t)) = (e.start, e.end) else {
                return Ok(None);
            };
            if !matches!(model.geom().curve(e.curve), Curve::Line(_)) {
                return Ok(None);
            }
            let a = position(model, s);
            let along = position(model, t).minus(&a);
            let denominator = ray.cross(&along).dot(&support.normal);
            if sign(&denominator, dec)? == Sign::Zero {
                continue;
            }
            let offset = a.minus(&track.from);
            let factor = offset.cross(&along).dot(&support.normal) / denominator.clone();
            let place = offset.cross(&ray).dot(&support.normal) / denominator;
            if sign(&factor, dec)? != Sign::Positive
                || sign(&(&factor - &Real::one()), dec)? == Sign::Positive
                || sign(&place, dec)? == Sign::Negative
                || sign(&(&place - &Real::one()), dec)? == Sign::Positive
            {
                continue;
            }
            let better = match &best {
                None => true,
                Some(b) => sign(&(&factor - b), dec)? == Sign::Negative,
            };
            if better {
                best = Some(factor);
            }
        }
    }
    if let Some(factor) = best
        && catallax_boolean::face_contains(
            model,
            face,
            &track
                .from
                .plus(&ray.scaled(&(&factor / &Real::from_i64(2)))),
            dec,
        )?
    {
        return Ok(Some(scale_between(&track.start, &Real::one(), &factor)));
    }
    Ok(None)
}

pub(super) fn name_span_limit(
    mut refusal: Refusal,
    distances: &[Real; 2],
    original: &Real,
    trimmed: &Real,
    dec: &mut Decider,
) -> Refusal {
    name_size(
        &mut refusal,
        distances,
        &(original / &(original - trimmed)),
        "this corner span stays open",
        dec,
    );
    unknown(refusal)
}

/// Prove clearance for the swept region up to a common scale. Between
/// crossing events every vertex follows a straight track, so the box of
/// both endpoint sets encloses the complete interval. This is a lower
/// bound on clearance, not an exact collision or a largest fitting size.
pub(super) fn curved_clearance(
    run: &Run,
    support: &Surface,
    tracks: &[Track],
    distances: &[Real; 2],
    dec: &mut Decider,
) -> Result<Option<String>, Refusal> {
    if !matches!(run.definition.edge, Curve::Line(_)) || support.implicit().is_none() {
        return Ok(None);
    }
    let breaks = track_breaks(tracks.iter(), dec)?;
    let mut clear = Real::zero();
    let mut points = Vec::with_capacity(tracks.len() * 2);
    for pair in breaks.windows(2) {
        points.clear();
        for track in tracks {
            points.push(track.at(&pair[0], dec)?);
        }
        let mut through = |at: &Real, dec: &mut Decider| {
            points.truncate(tracks.len());
            for track in tracks {
                points.push(track.at(at, dec)?);
            }
            run.definition.avoids_support(support, &points, dec)
        };
        if through(&pair[1], dec)? {
            clear = pair[1].clone();
            continue;
        }
        let mut hi = pair[1].clone();
        for _ in 0..12 {
            let mid = (&clear + &hi) / Real::from_i64(2);
            if through(&mid, dec)? {
                clear = mid;
            } else {
                hi = mid;
            }
        }
        break;
    }
    if sign(&clear, dec)? != Sign::Positive {
        return Ok(None);
    }
    let [a, b] = distances.each_ref().map(|d| bound(&(&clear * d), dec));
    Ok(a.zip(b).map(|((a, _), (b, _))| {
        format!("; this strip stays clear of the curved support through setbacks of {a} and {b}")
    }))
}

pub(super) fn support_limit(
    surface: &Surface,
    tracks: &[Track],
    dec: &mut Decider,
) -> Result<Option<Real>, Refusal> {
    let Surface::Plane(plane) = surface else {
        return Ok(None);
    };
    let value = |point: &Point3| point.minus(&plane.origin).dot(&plane.normal);
    let breaks = track_breaks(tracks.iter(), dec)?;
    let Some(first) = tracks.first() else {
        return Ok(None);
    };
    let side = sign(&value(&first.before), dec)?;
    if side == Sign::Zero {
        return Ok(None);
    }
    for interval in breaks.windows(2) {
        let [lo, hi] = [&interval[0], &interval[1]];
        let mut first = None;
        for track in tracks {
            let a = value(&track.at(lo, dec)?);
            let b = value(&track.at(hi, dec)?);
            if sign(&a, dec)? != side {
                return Ok(None);
            }
            if sign(&b, dec)? != side {
                keep_first(&mut first, &a / &(&a - &b), dec)?;
            }
        }
        if let Some(fraction) = first {
            return Ok(Some(scale_between(lo, hi, &fraction)));
        }
    }
    Ok(None)
}

pub(super) fn name_overlap_limit(
    mut refusal: Refusal,
    a: &[Track],
    b: &[Track],
    distances: &[Real; 2],
    dec: &mut Decider,
) -> Result<Refusal, Refusal> {
    let breaks = track_breaks(a.iter().chain(b), dec)?;
    let coordinates = |p: Point3| [p.x, p.y, p.z];
    for interval in breaks.windows(2) {
        let [lo, hi] = [&interval[0], &interval[1]];
        let mut samples = |tracks: &[Track]| {
            tracks
                .iter()
                .map(|t| Ok((coordinates(t.at(lo, dec)?), coordinates(t.at(hi, dec)?))))
                .collect::<Result<Vec<_>, Refusal>>()
        };
        let [a, b] = [samples(a)?, samples(b)?];
        let mut candidates = vec![Real::zero()];
        for (low, high) in [(&a, &b), (&b, &a)] {
            for axis in 0..3 {
                let mut first = None;
                for (p, q) in low.iter().flat_map(|p| high.iter().map(move |q| (p, q))) {
                    catallax_numbers::tick();
                    let from = &q.0[axis] - &p.0[axis];
                    let to = &q.1[axis] - &p.1[axis];
                    if sign(&to, dec)? == Sign::Positive {
                        continue;
                    }
                    if sign(&from, dec)? != Sign::Positive {
                        first = None;
                        break;
                    }
                    keep_first(&mut first, &from / &(&from - &to), dec)?;
                }
                candidates.extend(first);
            }
        }
        let mut first = None;
        for fraction in candidates {
            let mut separated = false;
            'axes: for (low, high) in [(&a, &b), (&b, &a)] {
                for axis in 0..3 {
                    let mut clear = true;
                    for (p, q) in low.iter().flat_map(|p| high.iter().map(move |q| (p, q))) {
                        catallax_numbers::tick();
                        let from = &q.0[axis] - &p.0[axis];
                        let to = &q.1[axis] - &p.1[axis];
                        if sign(&scale_between(&from, &to, &fraction), dec)? != Sign::Positive {
                            clear = false;
                            break;
                        }
                    }
                    if clear {
                        separated = true;
                        break 'axes;
                    }
                }
            }
            if !separated {
                keep_first(&mut first, fraction, dec)?;
            }
        }
        if let Some(fraction) = first {
            let scale = scale_between(lo, hi, &fraction);
            if sign(&scale, dec)? == Sign::Positive {
                name_size(
                    &mut refusal,
                    distances,
                    &scale,
                    "these corner bounds remain separate",
                    dec,
                );
            }
            break;
        }
    }
    Ok(unknown(refusal))
}

fn keep_first(first: &mut Option<Real>, candidate: Real, dec: &mut Decider) -> Result<(), Refusal> {
    if first.as_ref().map_or(Ok(true), |f| {
        sign(&(&candidate - f), dec).map(|s| s == Sign::Negative)
    })? {
        *first = Some(candidate);
    }
    Ok(())
}

fn scale_between(lo: &Real, hi: &Real, fraction: &Real) -> Real {
    lo + &(&(hi - lo) * fraction)
}

fn track_breaks<'a>(
    tracks: impl Iterator<Item = &'a Track>,
    dec: &mut Decider,
) -> Result<Vec<Real>, Refusal> {
    let mut breaks = vec![Real::zero(), Real::one()];
    for track in tracks {
        for i in 0..breaks.len() {
            match sign(&(&track.start - &breaks[i]), dec)? {
                Sign::Negative => {
                    breaks.insert(i, track.start.clone());
                    break;
                }
                Sign::Zero => break,
                Sign::Positive => {}
            }
        }
    }
    Ok(breaks)
}

pub(super) fn name_rail_limit(
    mut refusal: Refusal,
    distances: &[Real; 2],
    direction: &Vector3,
    [a, b]: &[Track; 2],
    dec: &mut Decider,
) -> Result<Refusal, Refusal> {
    let span = |at: &Real, dec: &mut Decider| -> Result<Real, Refusal> {
        Ok(b.at(at, dec)?.minus(&a.at(at, dec)?).dot(direction))
    };
    let breaks = track_breaks([a, b].into_iter(), dec)?;
    for interval in breaks.windows(2) {
        let [lo, hi] = [&interval[0], &interval[1]];
        let original = span(lo, dec)?;
        let trimmed = span(hi, dec)?;
        if sign(&original, dec)? != Sign::Positive {
            break;
        }
        if sign(&trimmed, dec)? != Sign::Positive {
            let scale = scale_between(lo, hi, &(&original / &(&original - &trimmed)));
            name_size(
                &mut refusal,
                distances,
                &scale,
                "this corner span stays open",
                dec,
            );
            break;
        }
    }
    Ok(unknown(refusal))
}
