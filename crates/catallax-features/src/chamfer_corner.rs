//! Corners where straight bevels between planes meet at a vertex.
//!
//! Three convex strips at a three-plane vertex close with the planar triangle
//! through their rails' crossings, and four or more convex strips at a vertex
//! of as many planes close with the one planar polygon through theirs. Two
//! strips whose ends reach the third edge at different points meet in a mitre,
//! and so do three strips of both convexities: the strip planes run on to
//! where they meet. Two strips that end on one face from the two ends of an
//! unchosen edge, and reach past each other across it, meet along their
//! planes' common line down to that face. Every point is an exact solve of
//! planes, and every check is a sign test on a linear form.
use super::*;
use crate::refusal_limit::{bound, unknown};
use catallax_shapes::{Plane, Vector3};

pub(super) fn three(
    model: &mut Model,
    body: BodyId,
    old: VertexId,
    active: [usize; 3],
    runs: &mut [Run],
    step: &StepId,
    dec: &mut Decider,
) -> Result<Option<FaceId>, Refusal> {
    let convex = active.map(|i| runs[i].definition.convex);
    if convex.iter().all(|c| !c) {
        return Err(unknown(bad(
            "three concave strips at a vertex need a corner continuation",
        )));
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
            return Err(bad("three strips must meet pairwise on three input planes"));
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
        return Err(bad("a three-strip corner needs three incident input faces"));
    };
    let reference = q.minus(p);
    let mut normal = reference.cross(&r.minus(p));
    if sign(&normal.norm_squared(), dec)? == Sign::Zero {
        return Err(bad("the three corner contacts collapse to a line"));
    }
    let old_point = model.geom().position(model.vertex(old).point);
    let reverse = match sign(&old_point.minus(p).dot(&normal), dec)? {
        Sign::Positive => false,
        Sign::Negative => true,
        Sign::Zero => return Err(bad("the corner plane has no removed-material side")),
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

fn strip_plane(run: &Run) -> Result<Plane, Refusal> {
    match &run.definition.surface {
        Surface::Plane(plane) => Ok(plane.clone()),
        _ => Err(bad("corner strips must be planes")),
    }
}

/// The point where three planes \`n_k . x = r_k\` meet, with \`x\` measured from
/// wherever the right-hand sides are.
fn solve3(rows: [&Vector3; 3], rhs: [&Real; 3], dec: &mut Decider) -> Result<Vector3, Refusal> {
    let [a, b, c] = rows;
    let det = a.dot(&b.cross(c));
    if sign(&det, dec)? == Sign::Zero {
        return Err(bad("corner planes do not meet in one point"));
    }
    let sum = b
        .cross(c)
        .scaled(rhs[0])
        .plus(&c.cross(a).scaled(rhs[1]))
        .plus(&a.cross(b).scaled(rhs[2]));
    Ok(sum.scaled(&(Real::one() / det)))
}

/// Appends the sizes of one strip that the corner still builds at: its two
/// distances times \`factor\`.
fn name_size(refusal: &mut Refusal, run: &Run, factor: &Real, what: &str, dec: &mut Decider) {
    let [a, b] = &run.definition.distances;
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
) -> Result<(), Refusal> {
    if runs[i].definition.convex != runs[j].definition.convex {
        return Err(unknown(bad(
            "unequal end contacts of a convex and a concave strip need a corner continuation",
        )));
    }
    let vertex = position(model, old);
    let reach = qa.minus(&vertex).norm_squared() - qb.minus(&vertex).norm_squared();
    let (deep, shallow, deep_face, shallow_face, q) = match sign(&reach, dec)? {
        Sign::Positive => (i, j, a, b, qa),
        Sign::Negative => (j, i, b, a, qb),
        Sign::Zero => return Err(bad("the end contacts lie either side of the vertex")),
    };
    let cut = strip_plane(&runs[deep])?;
    let m = line_plane(rail(&runs[shallow], shallow_face)?, &cut, dec)?;
    let [vp, vq, vm] = [p, q, m].map(|point| vertex_at(model, point));
    runs[deep].ends.insert((old, common), vp);
    runs[deep].ends.insert((old, deep_face), vq);
    runs[shallow].ends.insert((old, common), vp);
    runs[shallow].ends.insert((old, shallow_face), vm);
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

fn vertex_at(model: &mut Model, p: Point3) -> VertexId {
    super::vertex(model, p)
}

/// Three strips at a three-plane vertex, one of the other convexity than the
/// two others: an L's inner corner with its two top edges and its inner edge.
/// The face between the pair is reflex. The three strip planes run on to their
/// common point M and meet pairwise on the lines from the rails' crossings to
/// M, with no corner face: the pair's planes continue over the odd strip's
/// wedge. That holds while M lies past both of the odd strip's faces, on the
/// pair's side of the reflex face, and each crossing lies on the vertex's side
/// of the strip not through it. Each test is affine in one strip's size, so a
/// strip too wide for the mitre is refused naming the size it builds below.
fn mixed(
    model: &mut Model,
    old: VertexId,
    active: [usize; 3],
    runs: &mut [Run],
    dec: &mut Decider,
) -> Result<(), Refusal> {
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
            .ok_or_else(|| bad("three strips must meet pairwise on three input planes"))
    };
    let faces = [shared(p, q)?, shared(p, o)?, shared(q, o)?];
    if faces[0] == faces[1] || faces[0] == faces[2] || faces[1] == faces[2] {
        return Err(bad("three strips must meet pairwise on three input planes"));
    }
    let vertex = position(model, old);
    let mut normals = Vec::with_capacity(3);
    for face in faces {
        plane(model, face)?;
        normals.push(outward(model, face, &vertex, dec)?);
    }
    let planes = [
        strip_plane(&runs[p])?,
        strip_plane(&runs[q])?,
        strip_plane(&runs[o])?,
    ];
    // Each strip plane as n . (x - V) = h, scaled by its strip's size.
    let offsets = planes
        .each_ref()
        .map(|plane| plane.origin.minus(&vertex).dot(&plane.normal));
    let zero = Real::zero();
    // Positive when the odd strip adds material, so M lies in the air.
    let side = Real::from_i64(if convex[odd] { -1 } else { 1 });
    let forms = |scale: &[Real; 3], dec: &mut Decider| -> Result<Vec<Real>, Refusal> {
        let h = [0, 1, 2].map(|k| &scale[k] * &offsets[k]);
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
        let mut out = vec![
            &side * &m.dot(&normals[1]),
            &side * &m.dot(&normals[2]),
            -(&side * &m.dot(&normals[0])),
        ];
        for (x, k) in crossings {
            out.push(-(&offsets[k] * &(&x.dot(n[k]) - &h[k])));
        }
        Ok(out)
    };
    let ones = [Real::one(), Real::one(), Real::one()];
    let at_size = forms(&ones, dec)?;
    let mut holds = true;
    for form in &at_size {
        if sign(form, dec)? != Sign::Positive {
            holds = false;
            break;
        }
    }
    if !holds {
        let mut refusal = bad("a chamfer at a mixed corner is too wide for the mitre");
        if let Some((k, factor)) = too_wide(&forms, &at_size, dec)? {
            name_size(
                &mut refusal,
                &runs[[p, q, o][k]],
                &factor,
                "the mitre holds",
                dec,
            );
        }
        return Err(unknown(refusal));
    }
    let x_pq = line_line(rail(&runs[p], faces[0])?, rail(&runs[q], faces[0])?, dec)?;
    let x_po = line_line(rail(&runs[p], faces[1])?, rail(&runs[o], faces[1])?, dec)?;
    let x_qo = line_line(rail(&runs[q], faces[2])?, rail(&runs[o], faces[2])?, dec)?;
    let n = planes.each_ref().map(|plane| &plane.normal);
    let apex = vertex.plus(&solve3(n, [&offsets[0], &offsets[1], &offsets[2]], dec)?);
    let [v_pq, v_po, v_qo, v_m] = [x_pq, x_po, x_qo, apex].map(|point| vertex_at(model, point));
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

/// The strip, among three, whose size alone makes the failing tests fail,
/// with the factor on its size below which they all hold, the others held at
/// their size; the least such factor. Every test is affine in one size, so
/// its value at the factor \`s\` is \`a + b s\` from its values at 0 and 1.
#[allow(clippy::type_complexity)]
fn too_wide(
    forms: &dyn Fn(&[Real; 3], &mut Decider) -> Result<Vec<Real>, Refusal>,
    at_one: &[Real],
    dec: &mut Decider,
) -> Result<Option<(usize, Real)>, Refusal> {
    let mut best: Option<(usize, Real)> = None;
    for k in 0..3 {
        let mut scale = [Real::one(), Real::one(), Real::one()];
        scale[k] = Real::zero();
        let at_zero = forms(&scale, dec)?;
        let mut lo: Option<Real> = None;
        let mut hi: Option<Real> = None;
        let mut empty = false;
        for (a, one) in at_zero.iter().zip(at_one) {
            let b = one - a;
            let root = || -(a / &b);
            match sign(&b, dec)? {
                Sign::Zero => {
                    if sign(a, dec)? != Sign::Positive {
                        empty = true;
                    }
                }
                Sign::Positive => {
                    let r = root();
                    if lo.as_ref().map_or(Ok(true), |lo| {
                        sign(&(&r - lo), dec).map(|s| s == Sign::Positive)
                    })? {
                        lo = Some(r);
                    }
                }
                Sign::Negative => {
                    let r = root();
                    if hi.as_ref().map_or(Ok(true), |hi| {
                        sign(&(&r - hi), dec).map(|s| s == Sign::Negative)
                    })? {
                        hi = Some(r);
                    }
                }
            }
        }
        let Some(hi) = hi else { continue };
        if empty
            || sign(&hi, dec)? != Sign::Positive
            || sign(&(&hi - &Real::one()), dec)? != Sign::Negative
        {
            continue;
        }
        if let Some(lo) = &lo
            && sign(&(&hi - lo), dec)? != Sign::Positive
        {
            continue;
        }
        let better = match &best {
            None => true,
            Some((_, b)) => sign(&(&hi - b), dec)? == Sign::Negative,
        };
        if better {
            best = Some((k, hi));
        }
    }
    Ok(best)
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
) -> Result<FaceId, Refusal> {
    if active.iter().any(|i| !runs[*i].definition.convex) {
        return Err(unknown(bad(
            "a corner of four or more strips of both convexities needs a corner patch",
        )));
    }
    let faces: BTreeSet<_> = active.iter().flat_map(|i| runs[*i].faces).collect();
    if faces.len() != active.len() {
        return Err(bad("the chosen strips at a vertex must pair up its faces"));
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
            return Err(bad("each face at the vertex must lie between two strips"));
        };
        touching.insert(*face, [*a, *b]);
    }
    // Faces and strips in their order round the vertex.
    let first = *faces.first().unwrap();
    let mut cycle: Vec<(FaceId, usize)> = Vec::with_capacity(faces.len());
    let mut face = first;
    let mut previous = None;
    loop {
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
            return Err(bad("the faces at the vertex do not form one ring"));
        }
    }
    if cycle.len() != faces.len() {
        return Err(bad("the faces at the vertex do not form one ring"));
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
        return Err(bad("the corner crossings collapse to a line"));
    }
    for point in &points[3..] {
        if sign(&point.minus(&points[0]).dot(&normal), dec)? != Sign::Zero {
            return Err(unknown(bad(
                "the crossings of four or more chamfers at a vertex do not lie in one plane",
            )));
        }
    }
    for k in 0..n {
        let a = &points[(k + n - 1) % n];
        let b = &points[k];
        let c = &points[(k + 1) % n];
        let turn = b.minus(a).cross(&c.minus(b)).dot(&normal);
        if sign(&turn, dec)? != Sign::Positive {
            return Err(unknown(bad(
                "the crossings of the chamfers at a vertex do not bound a convex polygon",
            )));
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
                return Err(unknown(bad(
                    "a chamfer crossing at the vertex lies inside another chamfer",
                )));
            }
        }
    }
    let vertex = position(model, old);
    let reverse = match sign(&vertex.minus(&points[0]).dot(&normal), dec)? {
        Sign::Positive => false,
        Sign::Negative => true,
        Sign::Zero => return Err(bad("the corner plane has no removed-material side")),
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
    let vertices: Vec<_> = points.into_iter().map(|p| vertex_at(model, p)).collect();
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

/// Two convex strips sharing face \`shared\` that end, each alone, on face \`end\`
/// at the two ends of the unchosen edge between those faces, and whose rails
/// on \`shared\` reach past each other across it.
pub(super) struct Crossing {
    runs: [usize; 2],
    edge: EdgeId,
    at: [VertexId; 2],
    shared: FaceId,
    end: FaceId,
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
    if !a.definition.convex || !b.definition.convex {
        return Ok(None);
    }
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
                let reach = position(model, *pa)
                    .minus(&position(model, *pb))
                    .dot(&position(model, vb).minus(&position(model, va)));
                if sign(&reach, dec)? == Sign::Positive {
                    return Ok(Some(Crossing {
                        runs: [i, j],
                        edge: *edge,
                        at: [va, vb],
                        shared,
                        end,
                    }));
                }
            }
        }
    }
    Ok(None)
}

/// Builds a [\`Crossing\`]. Near the edge each strip removes its plane's
/// half-space, so the two planes meet on the line from their rails' crossing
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
) -> Result<(), Refusal> {
    let Crossing {
        runs: [i, j],
        edge,
        at: [va, vb],
        shared,
        end,
    } = crossing;
    let x = line_line(rail(&runs[i], shared)?, rail(&runs[j], shared)?, dec)?;
    let [ci, cj] = [strip_plane(&runs[i])?, strip_plane(&runs[j])?];
    let face = plane(model, end)?.clone();
    let rhs = [&ci, &cj, &face].map(|p| p.origin.minus(&Point3::origin()).dot(&p.normal));
    let y = Point3::origin().plus(&solve3(
        [&ci.normal, &cj.normal, &face.normal],
        [&rhs[0], &rhs[1], &rhs[2]],
        dec,
    )?);
    if !catallax_boolean::face_contains(model, end, &y, dec)? {
        return Err(unknown(Refusal::new(
            "chamfer.unsupported-overflow",
            "crossing chamfer ends meet outside the face between them",
        )));
    }
    let other = |k: usize| *runs[k].faces.iter().find(|f| **f != shared).unwrap();
    let za = runs[i].ends[&(va, other(i))];
    let zb = runs[j].ends[&(vb, other(j))];
    let [vx, vy] = [x, y].map(|p| vertex_at(model, p));
    let [si, sj] = [i, j].map(|k| runs[k].definition.surface.clone());
    let end_surface = Surface::Plane(face);
    let crease = connector(model, &si, &sj, vx, vy, dec)?;
    let ya = connector(model, &si, &end_surface, vy, za, dec)?;
    let yb = connector(model, &sj, &end_surface, vy, zb, dec)?;
    runs[i].ends.insert((va, shared), vx);
    runs[j].ends.insert((vb, shared), vx);
    runs[i].caps.insert(va, vec![crease, ya]);
    runs[j].caps.insert(vb, vec![crease, yb]);
    for v in [va, vb] {
        edit.gaps.insert(
            (end, v),
            Gap::Path(vec![(ya, Sense::Reversed), (yb, Sense::Same)]),
        );
        end_changes.remove(&(edge, v));
    }
    edit.removed.insert((shared, edge));
    edit.removed.insert((end, edge));
    Ok(())
}

/// For a corner point that leaves its face: the factor on the chamfer's size
/// where the ray from the vertex through the point first crosses the face's
/// boundary away from the vertex. Every corner point lies on such a ray at a
/// distance proportional to the size, so smaller sizes keep this one on the
/// face; other causes can still refuse below it.
pub(super) fn name_foot_limit(
    model: &Model,
    mut refusal: Refusal,
    face: FaceId,
    old: VertexId,
    foot: &Point3,
    run: &Run,
    dec: &mut Decider,
) -> Result<Refusal, Refusal> {
    let Surface::Plane(support) = model.geom().surface(model.face(face).surface) else {
        return Ok(unknown(refusal));
    };
    let vertex = position(model, old);
    let ray = foot.minus(&vertex);
    let mut best: Option<Real> = None;
    for lp in &model.face(face).loops {
        let Loop::Coedges(cs) = model.loop_(*lp) else {
            continue;
        };
        for c in cs {
            let e = model.edge(model.coedge(*c).edge);
            if e.start == Some(old) || e.end == Some(old) {
                continue;
            }
            let (Some(s), Some(t)) = (e.start, e.end) else {
                continue;
            };
            if !matches!(model.geom().curve(e.curve), Curve::Line(_)) {
                continue;
            }
            let a = position(model, s);
            let along = position(model, t).minus(&a);
            let denominator = ray.cross(&along).dot(&support.normal);
            if sign(&denominator, dec)? == Sign::Zero {
                continue;
            }
            let offset = a.minus(&vertex);
            let factor = offset.cross(&along).dot(&support.normal) / denominator.clone();
            let place = offset.cross(&ray).dot(&support.normal) / denominator;
            if sign(&factor, dec)? != Sign::Positive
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
    if let Some(factor) = best {
        name_size(
            &mut refusal,
            run,
            &factor,
            "this corner point stays on its face",
            dec,
        );
    }
    Ok(unknown(refusal))
}
