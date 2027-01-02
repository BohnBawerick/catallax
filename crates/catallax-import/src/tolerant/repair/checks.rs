//! Wire, face, shell and solid checks on the unpublished repair candidate.
use super::*;
use std::collections::VecDeque;

pub(super) fn project_line(
    point: &Vec3,
    origin: &Vec3,
    direction: &Vec3,
    dec: &mut Decider,
) -> Result<Vec3, Error> {
    let length = dot(direction, direction, dec)?;
    if length.is_zero() {
        return Err(failure(
            "import.repair-degenerate-curve",
            "line carrier has zero direction",
        ));
    }
    let offset = sub(point, origin, dec)?;
    let parameter = arithmetic(&dot(&offset, direction, dec)?, &length, '/', dec)?;
    let mut result = origin.clone();
    for i in 0..3 {
        let part = arithmetic(&direction[i], &parameter, '*', dec)?;
        result[i] = arithmetic(&origin[i], &part, '+', dec)?;
    }
    Ok(result)
}

fn plane_squared(point: &Vec3, plane: &Placement, dec: &mut Decider) -> Result<Rational, Error> {
    let length = dot(&plane.axis, &plane.axis, dec)?;
    if length.is_zero() {
        return Err(failure(
            "import.repair-degenerate-surface",
            "plane carrier has zero normal",
        ));
    }
    let distance = dot(&sub(point, &plane.origin, dec)?, &plane.axis, dec)?;
    arithmetic(
        &arithmetic(&distance, &distance, '*', dec)?,
        &length,
        '/',
        dec,
    )
}

fn cross(a: &Vec3, b: &Vec3, dec: &mut Decider) -> Result<Vec3, Error> {
    let mut result = std::array::from_fn(|_| Rational::zero());
    for (i, j, k) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
        let p = arithmetic(&a[j], &b[k], '*', dec)?;
        let q = arithmetic(&a[k], &b[j], '*', dec)?;
        result[i] = arithmetic(&p, &q, '-', dec)?;
    }
    Ok(result)
}

fn orientation(
    a: &Vec3,
    b: &Vec3,
    c: &Vec3,
    normal: &Vec3,
    dec: &mut Decider,
) -> Result<Rational, Error> {
    let u = sub(b, a, dec)?;
    let v = sub(c, a, dec)?;
    dot(&cross(&u, &v, dec)?, normal, dec)
}

fn opposite(a: &Rational, b: &Rational) -> bool {
    !a.is_zero() && !b.is_zero() && a.sign() != b.sign()
}

fn between(
    a: &Vec3,
    b: &Vec3,
    p: &Vec3,
    plane: &Placement,
    dec: &mut Decider,
) -> Result<bool, Error> {
    let y = cross(&plane.axis, &plane.ref_dir, dec)?;
    let ab = sub(b, a, dec)?;
    let ap = sub(p, a, dec)?;
    for axis in [&plane.ref_dir, &y] {
        let end = dot(&ab, axis, dec)?;
        let point = dot(&ap, axis, dec)?;
        let low = end.clone().min(Rational::zero());
        let high = end.max(Rational::zero());
        if compare(&point, &low, dec)?.is_lt() || compare(&point, &high, dec)?.is_gt() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether every edge and corner that was sewn away or taken out ended near enough to
/// what stands for it now, over all the steps between the two.
pub(super) fn source_geometry(
    source: &Draft,
    candidate: &Draft,
    plan: &Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    let cap = &source.options.maximum_mm;
    dec.charge_work(plan.changes.len() as u64)?;
    let targets: BTreeMap<&str, &str> = plan
        .changes
        .iter()
        .filter_map(|change| match change {
            Change::VerticesJoined {
                source, retained, ..
            } => Some((source.as_str(), retained.as_str())),
            _ => None,
        })
        .collect();
    // Where a corner of the source is now.
    let now = |name: &str, dec: &mut Decider| -> Result<Vec3, Error> {
        let mut retained = name;
        let mut steps = 0;
        while let Some(next) = targets.get(retained) {
            dec.charge_work(1)?;
            steps += 1;
            if steps > candidate.vertices.len() {
                return Err(failure(
                    "import.repair-topology",
                    "cyclic vertex correspondence",
                ));
            }
            retained = next;
        }
        let index = *candidate
            .vertex_indices
            .get(retained)
            .ok_or_else(|| failure("import.repair-topology", "unknown retained vertex"))?;
        Ok(candidate.vertices[index].source.point.clone())
    };
    for vertex in &source.vertices {
        dec.charge_work(1)?;
        let current = now(&vertex.source.name, dec)?;
        require_distance_cap(
            &distance_squared(&vertex.source.point, &current, dec)?,
            cap,
            dec,
        )?;
    }
    for edge in &source.edges {
        let Curve::Line(origin, direction) = &edge.curve else {
            continue;
        };
        for vertex in edge.vertices {
            let point = &source.vertices[vertex].source.point;
            let projection = project_line(point, origin, direction, dec)?;
            require_distance_cap(&distance_squared(point, &projection, dec)?, cap, dec)?;
        }
    }
    for face in source.shells.iter().flat_map(|shell| &shell.faces) {
        let Surface::Plane(plane) = &face.surface else {
            continue;
        };
        for usage in face.loops.iter().flat_map(|own| &own.edges) {
            line_on_plane(source, &source.edges[usage.edge], plane, dec)?;
        }
    }
    dec.charge_work(plan.changes.len() as u64)?;
    for change in &plan.changes {
        match change {
            Change::EdgesSewn {
                retained,
                replaced,
                reversed,
                ..
            } => {
                let original = &source.edges[source.edge_indices[replaced]];
                let result = &candidate.edges[candidate.edge_indices[retained]];
                // Conics are sewn only with unchanged finite domains. A later vertex join
                // must not change either arc's endpoints.
                let lines = match (&original.curve, &result.curve) {
                    (Curve::Line(a, along), Curve::Line(b, onward)) => {
                        Some([(a, along), (b, onward)])
                    }
                    _ => None,
                };
                if lines.is_none() {
                    charge_curve(&original.curve, dec)?;
                    charge_curve(&result.curve, dec)?;
                    if original.curve != result.curve
                        || (result.curve_same_sense ^ reversed) != original.curve_same_sense
                    {
                        return Err(failure(
                            "import.repair-finite-correspondence",
                            "sewn conic carrier or traversal changed",
                        ));
                    }
                }
                for end in 0..2 {
                    let old = original.vertices[if *reversed { 1 - end } else { end }];
                    let old = &source.vertices[old].source.point;
                    let current = &candidate.vertices[result.vertices[end]].source.point;
                    let Some([(a, along), (b, onward)]) = lines else {
                        if !distance_squared(old, current, dec)?.is_zero() {
                            return Err(failure(
                                "import.repair-finite-correspondence",
                                "a later vertex join changed a sewn conic's finite domain",
                            ));
                        }
                        continue;
                    };
                    let old = project_line(old, a, along, dec)?;
                    let current = project_line(current, b, onward, dec)?;
                    require_distance_cap(&distance_squared(&old, &current, dec)?, cap, dec)?;
                }
            }
            Change::SmallLineRemoved {
                edge,
                retained_vertex,
                ..
            } => {
                let edge = &source.edges[source.edge_indices[edge]];
                let point = now(retained_vertex, dec)?;
                for vertex in edge.vertices {
                    let end = &source.vertices[vertex].source.point;
                    let end = match &edge.curve {
                        Curve::Line(origin, direction) => {
                            project_line(end, origin, direction, dec)?
                        }
                        _ => end.clone(),
                    };
                    require_distance_cap(&distance_squared(&end, &point, dec)?, cap, dec)?;
                }
            }
            _ => {}
        }
    }
    Ok(())
}

/// Refuses a straight edge that is farther than the cap from a flat that has it.
fn line_on_plane(
    body: &Draft,
    edge: &DraftEdge,
    plane: &Placement,
    dec: &mut Decider,
) -> Result<(), Error> {
    let Curve::Line(origin, direction) = &edge.curve else {
        return Ok(());
    };
    for vertex in edge.vertices {
        let point = project_line(&body.vertices[vertex].source.point, origin, direction, dec)?;
        require_distance_cap(
            &plane_squared(&point, plane, dec)?,
            &body.options.maximum_mm,
            dec,
        )?;
    }
    Ok(())
}

pub(super) fn faces(body: &mut Draft, plan: &mut Plan, dec: &mut Decider) -> Result<(), Error> {
    let uses = usage(body, dec)?;
    for (edge, _) in body
        .edges
        .iter()
        .zip(uses)
        .filter(|(_, uses)| !uses.is_empty())
    {
        if let Curve::Line(origin, direction) = &edge.curve {
            for vertex in edge.vertices {
                let point = &body.vertices[vertex].source.point;
                let projected = project_line(point, origin, direction, dec)?;
                require_distance_cap(
                    &distance_squared(point, &projected, dec)?,
                    &body.options.maximum_mm,
                    dec,
                )?;
            }
        } else {
            plan.unresolved(&edge.name, "edge.native-parameter-incidence-pending");
        }
    }
    for s in 0..body.shells.len() {
        for f in 0..body.shells[s].faces.len() {
            let face = body.shells[s].faces[f].clone();
            let Surface::Plane(plane) = &face.surface else {
                plan.unresolved(&face.name, "face.finite-curved-embedding-pending");
                continue;
            };
            if face.loops.len() > 1 {
                plan.unresolved(&face.name, "face.inter-boundary-containment-pending");
            }
            let outer = outer_boundary(body, &face, plane, dec)?;
            for (b, boundary) in face.loops.iter().enumerate() {
                let mut closed = true;
                for i in 0..boundary.edges.len() {
                    dec.charge_work(1)?;
                    closed &= endpoints(body, &boundary.edges[i])[1]
                        == endpoints(body, &boundary.edges[(i + 1) % boundary.edges.len()])[0];
                }
                if !closed {
                    plan.unresolved(&face.name, "face.open-boundary");
                    continue;
                }
                if boundary.edges.len() < 3
                    || !boundary
                        .edges
                        .iter()
                        .all(|u| matches!(body.edges[u.edge].curve, Curve::Line(..)))
                {
                    plan.unresolved(&face.name, "face.nonpolygonal-boundary-pending");
                    continue;
                }
                let points: Vec<_> = boundary
                    .edges
                    .iter()
                    .map(|u| body.vertices[endpoints(body, u)[0]].source.point.clone())
                    .collect();
                for usage in &boundary.edges {
                    catallax_numbers::tick();
                    line_on_plane(body, &body.edges[usage.edge], plane, dec)?;
                }
                let mut crossing = false;
                for i in 0..points.len() {
                    for j in i + 1..points.len() {
                        dec.charge_work(1)?;
                        if j == i + 1 || (i == 0 && j + 1 == points.len()) {
                            continue;
                        }
                        let a = &points[i];
                        let c = &points[j];
                        let d = &points[(j + 1) % points.len()];
                        let p = &points[(i + 1) % points.len()];
                        let ab_c = orientation(a, p, c, &plane.axis, dec)?;
                        let ab_d = orientation(a, p, d, &plane.axis, dec)?;
                        let cd_a = orientation(c, d, a, &plane.axis, dec)?;
                        let cd_b = orientation(c, d, p, &plane.axis, dec)?;
                        // Collinearity on an infinite extension is not a trim
                        // crossing. Test the finite projected segment too.
                        crossing |= (ab_c.is_zero() && between(a, p, c, plane, dec)?)
                            || (ab_d.is_zero() && between(a, p, d, plane, dec)?)
                            || (cd_a.is_zero() && between(c, d, a, plane, dec)?)
                            || (cd_b.is_zero() && between(c, d, p, plane, dec)?)
                            || (opposite(&ab_c, &ab_d) && opposite(&cd_a, &cd_b));
                    }
                }
                if crossing {
                    plan.unresolved(
                        &face.name,
                        "face.crossing-or-collinear-nonadjacent-boundaries",
                    );
                    continue;
                }
                let mut area = Rational::zero();
                for i in 0..points.len() {
                    catallax_numbers::tick();
                    let value = dot(
                        &cross(&points[i], &points[(i + 1) % points.len()], dec)?,
                        &plane.axis,
                        dec,
                    )?;
                    area = arithmetic(&area, &value, '+', dec)?;
                }
                if area.is_zero() {
                    plan.unresolved(&face.name, "face.zero-projected-area");
                    continue;
                }
                let positive =
                    (area.sign() == catallax_numbers::Sign::Positive) == boundary.orientation;
                let desired = outer.map(|outer| (outer == b) == face.same_sense);
                if desired.is_some_and(|desired| positive != desired) {
                    body.shells[s].faces[f].loops[b].orientation = !boundary.orientation;
                    plan.changes.push(Change::BoundaryReversed {
                        body: body.name.clone(),
                        face: face.name.clone(),
                        boundary: b,
                    });
                }
            }
        }
    }
    Ok(())
}

/// Which bound of a planar face is its outer boundary, by index. A
/// `FACE_OUTER_BOUND` says so. Without one, a lone `FACE_BOUND` is the outer
/// boundary, as the reader and the strict build take it. Among several
/// unmarked bounds, all closed polygons, the outer one encloses the others,
/// so its projected area is the only largest. Otherwise none is known, and
/// no bound's orientation is changed.
fn outer_boundary(
    body: &Draft,
    face: &DraftFace,
    plane: &Placement,
    dec: &mut Decider,
) -> Result<Option<usize>, Error> {
    if let Some(marked) = face.loops.iter().position(|boundary| boundary.outer) {
        return Ok(Some(marked));
    }
    if face.loops.len() == 1 {
        return Ok(Some(0));
    }
    let mut largest: Option<(usize, Rational)> = None;
    let mut tied = false;
    for (b, boundary) in face.loops.iter().enumerate() {
        let n = boundary.edges.len();
        if n < 3
            || !boundary
                .edges
                .iter()
                .all(|u| matches!(body.edges[u.edge].curve, Curve::Line(..)))
        {
            return Ok(None);
        }
        let points: Vec<_> = boundary.edges.iter().map(|u| endpoints(body, u)).collect();
        if (0..n).any(|i| points[i][1] != points[(i + 1) % n][0]) {
            return Ok(None);
        }
        let mut area = Rational::zero();
        for i in 0..n {
            dec.charge_work(1)?;
            let value = dot(
                &cross(
                    &body.vertices[points[i][0]].source.point,
                    &body.vertices[points[(i + 1) % n][0]].source.point,
                    dec,
                )?,
                &plane.axis,
                dec,
            )?;
            area = arithmetic(&area, &value, '+', dec)?;
        }
        if area.sign() == catallax_numbers::Sign::Negative {
            area = arithmetic(&Rational::zero(), &area, '-', dec)?;
        }
        match &largest {
            Some((_, best)) if compare(&area, best, dec)?.is_lt() => {}
            Some((_, best)) if compare(&area, best, dec)?.is_eq() => tied = true,
            _ => {
                tied = false;
                largest = Some((b, area));
            }
        }
    }
    Ok(largest.filter(|_| !tied).map(|(b, _)| b))
}

/// Leaves out of a solid's shells the faces that no closed part of a shell can
/// hold. An edge used once cannot be inside a closed part, so its face is not in
/// one; without that face its other edges may be used once in turn. Which of the
/// owners of an edge used more than twice belong together is not decided here:
/// where that is still open in the end, and where nothing or everything goes, the
/// shell stays as it is.
fn leave_out_strays(body: &mut Draft, plan: &mut Plan, dec: &mut Decider) -> Result<(), Error> {
    if !body.declared_solid {
        return Ok(());
    }
    for shell in &mut body.shells {
        let edges = |face: usize| {
            shell.faces[face]
                .loops
                .iter()
                .flat_map(|bound| &bound.edges)
                .map(|usage| usage.edge)
        };
        // How often each edge is used, and its users' numbers combined, so that
        // the last one is left when the others go.
        let mut uses = BTreeMap::<usize, (usize, usize)>::new();
        for face in 0..shell.faces.len() {
            for edge in edges(face) {
                dec.charge_work(1)?;
                let (count, owners) = uses.entry(edge).or_default();
                *count += 1;
                *owners ^= face;
            }
        }
        let mut queue: Vec<usize> = uses
            .values()
            .filter_map(|&(count, owner)| (count == 1).then_some(owner))
            .collect();
        let mut stray = vec![false; shell.faces.len()];
        while let Some(face) = queue.pop() {
            if std::mem::replace(&mut stray[face], true) {
                continue;
            }
            for edge in edges(face) {
                dec.charge_work(1)?;
                let (count, owners) = uses.get_mut(&edge).expect("a counted edge");
                *count -= 1;
                *owners ^= face;
                if *count == 1 {
                    queue.push(*owners);
                }
            }
        }
        if !stray.contains(&true)
            || !stray.contains(&false)
            || uses.values().any(|(count, _)| *count > 2)
        {
            continue;
        }
        let (left, kept) = std::mem::take(&mut shell.faces)
            .into_iter()
            .zip(stray)
            .partition::<Vec<_>, _>(|(_, stray)| *stray);
        shell.faces = kept.into_iter().map(|(face, _)| face).collect();
        plan.changes.push(Change::FacesLeftOut {
            body: body.name.clone(),
            faces: left
                .into_iter()
                .map(|(face, _)| LeftOutFace {
                    face: face.name,
                    why: "it is no part of a closed shell".into(),
                })
                .collect(),
        });
    }
    Ok(())
}

/// Takes a declared shell for as many as its shared edges make of it, where
/// each of them closes. A file can write a solid's hollows, or its separate
/// pieces, as the faces of one shell.
fn separate(body: &mut Draft, plan: &mut Plan, dec: &mut Decider) -> Result<(), Error> {
    let mut separated = Vec::with_capacity(body.shells.len());
    for shell in std::mem::take(&mut body.shells) {
        let edges = |face: usize| {
            shell.faces[face]
                .loops
                .iter()
                .flat_map(|bound| &bound.edges)
                .map(|usage| usage.edge)
        };
        let parts = catallax_topology::numerical::joined_by_edges(shell.faces.len(), edges);
        if parts.len() < 2 {
            separated.push(shell);
            continue;
        }
        let mut uses = BTreeMap::<usize, usize>::new();
        for edge in (0..shell.faces.len()).flat_map(edges) {
            dec.charge_work(1)?;
            *uses.entry(edge).or_default() += 1;
        }
        if uses.values().any(|count| *count != 2) {
            separated.push(shell);
            continue;
        }
        let names: Vec<String> = (0..parts.len())
            .map(|index| super::super::shell_name(&shell.name, index))
            .collect();
        plan.changes.push(Change::ShellsSeparated {
            body: body.name.clone(),
            source_shell: shell.name.clone(),
            shells: names.clone(),
        });
        let mut faces: Vec<_> = shell.faces.into_iter().map(Some).collect();
        for (name, part) in names.into_iter().zip(parts) {
            separated.push(DraftShell {
                name,
                declared_closed: shell.declared_closed,
                faces: part
                    .into_iter()
                    .map(|face| faces[face].take().expect("a face is in one shell"))
                    .collect(),
            });
        }
    }
    body.shells = separated;
    Ok(())
}

pub(super) fn shells(body: &mut Draft, plan: &mut Plan, dec: &mut Decider) -> Result<(), Error> {
    leave_out_strays(body, plan, dec)?;
    separate(body, plan, dec)?;
    let uses = usage(body, dec)?;
    for s in 0..body.shells.len() {
        let count = body.shells[s].faces.len();
        let mut adjacent = vec![Vec::new(); count];
        let mut closed = true;
        for edge in &uses {
            let local: Vec<_> = edge.iter().filter(|edge| edge.shell == s).collect();
            if local.is_empty() {
                continue;
            }
            dec.charge_work(1)?;
            if local.len() != 2 {
                closed = false;
                continue;
            }
            let (a, direction_a) = (local[0].face, local[0].forward);
            let (b, direction_b) = (local[1].face, local[1].forward);
            if a == b {
                if direction_a == direction_b {
                    closed = false;
                    plan.unresolved(&body.shells[s].name, "shell.inconsistent-seam-use");
                }
            } else {
                adjacent[a].push((b, direction_a == direction_b));
                adjacent[b].push((a, direction_a == direction_b));
            }
        }
        let mut flipped = vec![None; count];
        let mut components = 0;
        for first in 0..count {
            if flipped[first].is_some() {
                continue;
            }
            components += 1;
            let mut queue = VecDeque::from([first]);
            let mut component = Vec::new();
            let mut consistent = true;
            flipped[first] = Some(false);
            while let Some(face) = queue.pop_front() {
                dec.charge_work(1)?;
                component.push(face);
                for &(other, different) in &adjacent[face] {
                    catallax_numbers::tick();
                    let expected = flipped[face].expect("queued face") ^ different;
                    match flipped[other] {
                        Some(actual) => consistent &= actual == expected,
                        None => {
                            flipped[other] = Some(expected);
                            queue.push_back(other);
                        }
                    }
                }
            }
            if !consistent {
                plan.unresolved(&body.shells[s].name, "shell.non-orientable-edge-uses");
                continue;
            }
            for index in component {
                catallax_numbers::tick();
                if flipped[index] == Some(true) {
                    reverse_face(body, s, index, "shell-consistent-edge-uses", plan, dec)?;
                }
            }
        }
        let name = body.shells[s].name.clone();
        if closed {
        } else {
            plan.unresolved(&name, "shell.open-or-nonmanifold");
        }
        if components == 1 {
        } else {
            plan.unresolved(&name, "shell.multiple-face-components");
        }
    }
    Ok(())
}

fn reverse_face(
    body: &mut Draft,
    s: usize,
    f: usize,
    cause: &str,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    dec.charge_work(1 + body.shells[s].faces[f].loops.len() as u64)?;
    let face = &mut body.shells[s].faces[f];
    face.same_sense = !face.same_sense;
    for boundary in &mut face.loops {
        boundary.orientation = !boundary.orientation;
    }
    plan.changes.push(Change::FaceReversed {
        body: body.name.clone(),
        face: face.name.clone(),
        cause: cause.into(),
    });
    Ok(())
}

pub(super) fn solid(body: &mut Draft, plan: &mut Plan, dec: &mut Decider) -> Result<(), Error> {
    if !plan.issues.is_empty() {
        plan.unresolved(&body.name, "solid.unresolved-prerequisites");
        return Ok(());
    }
    let mut volume = Rational::zero();
    for shell in &body.shells {
        for face in &shell.faces {
            for boundary in &face.loops {
                let points: Vec<_> = boundary
                    .edges
                    .iter()
                    .map(|u| body.vertices[endpoints(body, u)[0]].source.point.clone())
                    .collect();
                if points.len() < 3 {
                    plan.unresolved(&body.name, "solid.volume-domain-pending");
                    return Ok(());
                }
                for i in 1..points.len() - 1 {
                    catallax_numbers::tick();
                    let part = dot(&points[0], &cross(&points[i], &points[i + 1], dec)?, dec)?;
                    volume = arithmetic(
                        &volume,
                        &part,
                        if boundary.orientation { '+' } else { '-' },
                        dec,
                    )?;
                }
            }
        }
    }
    if volume.is_zero() {
        plan.unresolved(&body.name, "solid.zero-oriented-polyhedral-volume");
        return Ok(());
    }
    if volume.sign() == catallax_numbers::Sign::Negative {
        for s in 0..body.shells.len() {
            for f in 0..body.shells[s].faces.len() {
                reverse_face(
                    body,
                    s,
                    f,
                    "solid-positive-oriented-polyhedral-volume",
                    plan,
                    dec,
                )?;
            }
        }
    }
    // Cross-face separation and a checked B-rep remain admission obligations.
    plan.unresolved(&body.name, "solid.cross-face-validity-pending");
    Ok(())
}
