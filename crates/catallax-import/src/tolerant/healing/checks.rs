//! Wire, face, shell and solid checks on the unpublished repair candidate.
use super::super::plain::PlainReader;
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
            "import.healing-degenerate-curve",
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
            "import.healing-degenerate-surface",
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

// Validate the immutable source too. A carrier removed by sewing must never
// escape its original incidence checks or acquire an unproved correspondence.
pub(super) fn source_geometry(
    body_index: usize,
    source: &TolerantBody,
    candidate: &TolerantBody,
    plan: &mut Plan,
    bounds: IncidenceBounds,
    dec: &mut Decider,
) -> Result<(), Error> {
    let (point_check, point_cause, plane_check, plane_cause) = match bounds {
        IncidenceBounds::Tight => (
            "original-source-point-to-original-line-carrier",
            "healing.original-source-vertex-incidence",
            "original-finite-line-segment-to-original-plane",
            "healing.original-source-finite-line-incidence",
        ),
        IncidenceBounds::CapCertified => (
            "original-source-point-to-original-line-carrier.exact-squared-cap-upper-bound",
            "healing.cap-certified-original-source-vertex-incidence",
            "original-finite-line-segment-to-original-plane.exact-squared-cap-upper-bound",
            "healing.cap-certified-original-source-finite-line-incidence",
        ),
    };
    // The log contains changes for every body. Prepay the complete visited span,
    // including foreign-body entries rejected by the filter.
    dec.charge_work(plan.changes.len() as u64)?;
    let targets: BTreeMap<_, _> = plan
        .changes
        .iter()
        .filter_map(|change| match change {
            HealingChange::VerticesJoined {
                body,
                source: vertex,
                retained,
                ..
            } if *body == source.name => Some((vertex.clone(), retained.clone())),
            _ => None,
        })
        .collect();
    for vertex in &source.vertices {
        dec.charge_work(1)?;
        let mut retained = vertex.source.name.as_str();
        let mut steps = 0;
        while let Some(next) = targets.get(retained) {
            dec.charge_work(1)?;
            steps += 1;
            if steps > candidate.vertices.len() {
                return Err(failure(
                    "import.healing-topology",
                    "cyclic vertex correspondence",
                ));
            }
            retained = next;
        }
        let index = *candidate
            .vertex_indices
            .get(retained)
            .ok_or_else(|| failure("import.healing-topology", "unknown retained vertex"))?;
        let current = &candidate.vertices[index].source.point;
        if retained == vertex.source.name && *current == vertex.source.point {
            continue;
        }
        let upper = distance_upper(
            &distance_squared(&vertex.source.point, current, dec)?,
            &source.options.maximum_mm,
            dec,
        )?;
        plan.measured(
            source,
            &format!("{} -> {retained}", vertex.source.name),
            "original-source-point-to-final-shared-vertex",
            &upper,
        );
        for name in [vertex.source.name.as_str(), retained] {
            plan.need(
                body_index,
                ToleranceEntity::Vertex(name.into()),
                upper.clone(),
                "healing.measured-final-vertex-correspondence",
            );
        }
    }
    for edge in &source.edges {
        let Curve::Line(origin, direction) = &edge.curve else {
            continue;
        };
        for (end, vertex) in edge.vertices.iter().enumerate() {
            let point = &source.vertices[*vertex].source.point;
            let projection = project_line(point, origin, direction, dec)?;
            let upper = bounds.upper(
                &distance_squared(point, &projection, dec)?,
                &source.options.maximum_mm,
                dec,
            )?;
            plan.measured(
                source,
                &format!("original {} endpoint {end}", edge.name),
                point_check,
                &upper,
            );
            plan.need(
                body_index,
                ToleranceEntity::Vertex(source.vertices[*vertex].source.name.clone()),
                upper,
                point_cause,
            );
        }
    }
    for shell in &source.shells {
        for face in &shell.faces {
            let Surface::Plane(plane) = &face.surface else {
                continue;
            };
            for boundary in &face.loops {
                for coedge in &boundary.edges {
                    let edge = &source.edges[coedge.edge];
                    let Curve::Line(origin, direction) = &edge.curve else {
                        continue;
                    };
                    let mut maximum = Rational::zero();
                    for vertex in edge.vertices {
                        let point = project_line(
                            &source.vertices[vertex].source.point,
                            origin,
                            direction,
                            dec,
                        )?;
                        let upper = bounds.upper(
                            &plane_squared(&point, plane, dec)?,
                            &source.options.maximum_mm,
                            dec,
                        )?;
                        if compare(&upper, &maximum, dec)?.is_gt() {
                            maximum = upper;
                        }
                    }
                    plan.measured(
                        source,
                        &format!("original {} on {}", edge.name, face.name),
                        plane_check,
                        &maximum,
                    );
                    plan.need(
                        body_index,
                        ToleranceEntity::Edge(edge.name.clone()),
                        maximum,
                        plane_cause,
                    );
                }
            }
        }
    }
    dec.charge_work(plan.changes.len() as u64)?;
    let sewn: Vec<_> = plan
        .changes
        .iter()
        .filter_map(|change| match change {
            HealingChange::EdgesSewn {
                body,
                retained,
                replaced,
                reversed,
                ..
            } if *body == source.name => Some((retained.clone(), replaced.clone(), *reversed)),
            _ => None,
        })
        .collect();
    for (retained, replaced, reversed) in sewn {
        let original = &source.edges[source.edge_indices[&replaced]];
        let result = &candidate.edges[candidate.edge_indices[&retained]];
        let (Curve::Line(old_origin, old_direction), Curve::Line(origin, direction)) =
            (&original.curve, &result.curve)
        else {
            // Conics are sewn only with unchanged finite domains. A later
            // transitive vertex join must not change either arc's endpoints.
            charge_curve(&original.curve, dec)?;
            charge_curve(&result.curve, dec)?;
            if original.curve != result.curve
                || (result.curve_same_sense ^ reversed) != original.curve_same_sense
            {
                return Err(failure(
                    "import.healing-finite-correspondence",
                    "sewn conic carrier or traversal changed",
                ));
            }
            for end in 0..2 {
                let old = &source.vertices[original.vertices[if reversed { 1 - end } else { end }]]
                    .source
                    .point;
                let current = &candidate.vertices[result.vertices[end]].source.point;
                if !distance_squared(old, current, dec)?.is_zero() {
                    return Err(failure(
                        "import.healing-finite-correspondence",
                        "a later vertex join changed a sewn conic's finite domain",
                    ));
                }
            }
            plan.passed(
                source,
                &replaced,
                "original-conic-to-final-retained-conic-identical-finite-domain",
            );
            continue;
        };
        let mut maximum = Rational::zero();
        for end in 0..2 {
            let old = &source.vertices[original.vertices[if reversed { 1 - end } else { end }]]
                .source
                .point;
            let current = &candidate.vertices[result.vertices[end]].source.point;
            let a = project_line(old, old_origin, old_direction, dec)?;
            let b = project_line(current, origin, direction, dec)?;
            let upper = distance_upper(
                &distance_squared(&a, &b, dec)?,
                &source.options.maximum_mm,
                dec,
            )?;
            plan.measured(
                source,
                &format!("{replaced} -> {retained} endpoint {end}"),
                "original-finite-line-to-final-retained-line-endpoint-correspondence",
                &upper,
            );
            if compare(&upper, &maximum, dec)?.is_gt() {
                maximum = upper;
            }
        }
        for name in [retained, replaced] {
            plan.need(
                body_index,
                ToleranceEntity::Edge(name),
                maximum.clone(),
                "healing.measured-finite-source-line-correspondence",
            );
        }
    }
    dec.charge_work(plan.changes.len() as u64)?;
    let collapsed: Vec<_> = plan
        .changes
        .iter()
        .filter_map(|change| match change {
            HealingChange::SmallLineRemoved {
                body,
                edge,
                retained_vertex,
                ..
            } if *body == source.name => Some((edge.clone(), retained_vertex.clone())),
            _ => None,
        })
        .collect();
    for (name, vertex) in collapsed {
        let edge = &source.edges[source.edge_indices[&name]];
        let mut retained = vertex.as_str();
        let mut steps = 0;
        while let Some(next) = targets.get(retained) {
            dec.charge_work(1)?;
            steps += 1;
            if steps > candidate.vertices.len() {
                return Err(failure(
                    "import.healing-topology",
                    "cyclic collapsed-edge correspondence",
                ));
            }
            retained = next;
        }
        let point = &candidate.vertices[candidate.vertex_indices[retained]]
            .source
            .point;
        let mut maximum = Rational::zero();
        for endpoint in edge.vertices {
            let end = &source.vertices[endpoint].source.point;
            let end = match &edge.curve {
                Curve::Line(origin, direction) => project_line(end, origin, direction, dec)?,
                _ => end.clone(),
            };
            let upper = distance_upper(
                &distance_squared(&end, point, dec)?,
                &source.options.maximum_mm,
                dec,
            )?;
            if compare(&upper, &maximum, dec)?.is_gt() {
                maximum = upper;
            }
        }
        plan.measured(
            source,
            &format!("removed {name} -> {retained}"),
            "complete-original-finite-line-segment-to-final-retained-vertex",
            &maximum,
        );
        plan.need(
            body_index,
            ToleranceEntity::Edge(name),
            maximum.clone(),
            "healing.measured-collapsed-line-correspondence",
        );
        plan.need(
            body_index,
            ToleranceEntity::Vertex(retained.into()),
            maximum,
            "healing.measured-collapsed-line-correspondence",
        );
    }
    Ok(())
}

pub(super) fn faces(
    body_index: usize,
    body: &mut TolerantBody,
    plan: &mut Plan,
    bounds: IncidenceBounds,
    dec: &mut Decider,
) -> Result<(), Error> {
    let (point_check, point_cause, plane_check, plane_cause) = match bounds {
        IncidenceBounds::Tight => (
            "point-to-retained-line-carrier",
            "healing.measured-vertex-curve-incidence",
            "complete-line-segment-between-projected-endpoints-to-plane",
            "healing.measured-finite-line-plane-incidence",
        ),
        IncidenceBounds::CapCertified => (
            "point-to-retained-line-carrier.exact-squared-cap-upper-bound",
            "healing.cap-certified-vertex-curve-incidence",
            "complete-line-segment-between-projected-endpoints-to-plane.exact-squared-cap-upper-bound",
            "healing.cap-certified-finite-line-plane-incidence",
        ),
    };
    let uses = usage(body, dec)?;
    for (index, edge) in body
        .edges
        .iter()
        .enumerate()
        .filter(|(i, _)| !uses[*i].is_empty())
    {
        if let Curve::Line(origin, direction) = &edge.curve {
            for (end, vertex) in edge.vertices.iter().enumerate() {
                let point = &body.vertices[*vertex].source.point;
                let projected = project_line(point, origin, direction, dec)?;
                let upper = bounds.upper(
                    &distance_squared(point, &projected, dec)?,
                    &body.options.maximum_mm,
                    dec,
                )?;
                plan.measured(
                    body,
                    &format!("{} endpoint {end}", edge.name),
                    point_check,
                    &upper,
                );
                plan.need(
                    body_index,
                    ToleranceEntity::Vertex(body.vertices[*vertex].source.name.clone()),
                    upper,
                    point_cause,
                );
            }
        } else {
            plan.unresolved(
                body,
                &body.edges[index].name,
                "edge.native-parameter-incidence-pending",
            );
        }
    }
    for s in 0..body.shells.len() {
        for f in 0..body.shells[s].faces.len() {
            let face = body.shells[s].faces[f].clone();
            let Surface::Plane(plane) = &face.surface else {
                plan.unresolved(body, &face.name, "face.finite-curved-embedding-pending");
                continue;
            };
            if face.loops.len() > 1 {
                plan.unresolved(body, &face.name, "face.inter-boundary-containment-pending");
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
                    plan.unresolved(body, &face.name, "face.open-boundary");
                    continue;
                }
                if boundary.edges.len() < 3
                    || !boundary
                        .edges
                        .iter()
                        .all(|u| matches!(body.edges[u.edge].curve, Curve::Line(..)))
                {
                    plan.unresolved(body, &face.name, "face.nonpolygonal-boundary-pending");
                    continue;
                }
                let points: Vec<_> = boundary
                    .edges
                    .iter()
                    .map(|u| body.vertices[endpoints(body, u)[0]].source.point.clone())
                    .collect();
                for coedge in &boundary.edges {
                    let edge = &body.edges[coedge.edge];
                    let Curve::Line(origin, direction) = &edge.curve else {
                        unreachable!()
                    };
                    let mut maximum = Rational::zero();
                    for vertex in edge.vertices {
                        let point = project_line(
                            &body.vertices[vertex].source.point,
                            origin,
                            direction,
                            dec,
                        )?;
                        let upper = bounds.upper(
                            &plane_squared(&point, plane, dec)?,
                            &body.options.maximum_mm,
                            dec,
                        )?;
                        if compare(&upper, &maximum, dec)?.is_gt() {
                            maximum = upper;
                        }
                    }
                    plan.measured(
                        body,
                        &format!("{} on {}", edge.name, face.name),
                        plane_check,
                        &maximum,
                    );
                    plan.need(
                        body_index,
                        ToleranceEntity::Edge(edge.name.clone()),
                        maximum,
                        plane_cause,
                    );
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
                        body,
                        &face.name,
                        "face.crossing-or-collinear-nonadjacent-boundaries",
                    );
                    continue;
                }
                let mut area = Rational::zero();
                for i in 0..points.len() {
                    let value = dot(
                        &cross(&points[i], &points[(i + 1) % points.len()], dec)?,
                        &plane.axis,
                        dec,
                    )?;
                    area = arithmetic(&area, &value, '+', dec)?;
                }
                if area.is_zero() {
                    plan.unresolved(body, &face.name, "face.zero-projected-area");
                    continue;
                }
                let positive =
                    (area.sign() == catallax_numbers::Sign::Positive) == boundary.orientation;
                let desired = outer.map(|outer| (outer == b) == face.same_sense);
                if desired.is_some_and(|desired| positive != desired) {
                    body.shells[s].faces[f].loops[b].orientation = !boundary.orientation;
                    plan.changes.push(HealingChange::BoundaryReversed {
                        body: body.name.clone(),
                        face: face.name.clone(),
                        boundary: b,
                    });
                }
                plan.passed(
                    body,
                    &face.name,
                    "face.simple-nondegenerate-oriented-planar-line-boundary",
                );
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
    body: &TolerantBody,
    face: &super::super::TolerantFace,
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

/// Takes a declared shell for as many as its shared edges make of it, where
/// each of them closes. A file can write a solid's hollows, or its separate
/// pieces, as the faces of one shell.
fn separate(body: &mut TolerantBody, plan: &mut Plan, dec: &mut Decider) -> Result<(), Error> {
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
        plan.changes.push(HealingChange::ShellsSeparated {
            body: body.name.clone(),
            source_shell: shell.name.clone(),
            shells: names.clone(),
        });
        let mut faces: Vec<_> = shell.faces.into_iter().map(Some).collect();
        for (name, part) in names.into_iter().zip(parts) {
            separated.push(super::super::TolerantShell {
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

/// Turns faces and loops so that every shared edge is travelled once each way.
///
/// Two neighbours that travel an edge the same way tell that a loop is wrong, and
/// not whether the normal is too. The loops of a face say that themselves where they
/// enclose it ([`turns::agree`]), and a normal is turned only where they say so. Where
/// they do not tell, the face is taken for one like most others of its shell.
///
/// Either half of a shell could be the one that is wrong. The fewest normals are
/// turned. Which way the whole shell looks is not asked here.
pub(super) fn shells(
    body: &mut TolerantBody,
    plan: &mut Plan,
    mut reader: Option<&mut PlainReader<'_>>,
    dec: &mut Decider,
) -> Result<(), Error> {
    separate(body, plan, dec)?;
    let uses = usage(body, dec)?;
    for s in 0..body.shells.len() {
        let count = body.shells[s].faces.len();
        let mut adjacent = vec![Vec::new(); count];
        let mut seam = vec![false; count];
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
                seam[a] = true;
                if direction_a == direction_b {
                    closed = false;
                    plan.unresolved(body, &body.shells[s].name, "shell.inconsistent-seam-use");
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
                plan.unresolved(body, &body.shells[s].name, "shell.non-orientable-edge-uses");
                continue;
            }
            let turned = |face: usize| flipped[face] == Some(true);
            let mut agrees: BTreeMap<usize, bool> = BTreeMap::new();
            let mut all = component.iter().any(|face| turned(*face));
            // Where no neighbours are at odds, all of the shell may still be: a closed
            // surface shows it by its seam, and then every face is asked.
            loop {
                for &face in &component {
                    if !all && !seam[face] || agrees.contains_key(&face) {
                        continue;
                    }
                    let own = &body.shells[s].faces[face];
                    let told = turns::agree(body, own, !all, reader.as_deref_mut(), dec)?;
                    agrees.extend(told.map(|told| (face, told)));
                }
                if all || agrees.values().all(|agrees| *agrees) {
                    break;
                }
                all = true;
            }
            // One program wrote the file. A face that does not tell is taken for one of
            // the most that do.
            let odd = agrees.values().filter(|agrees| !**agrees).count();
            let most = 2 * odd <= agrees.len();
            let normal = |face: usize, other: bool| {
                (turned(face) != other) == agrees.get(&face).copied().unwrap_or(most)
            };
            let cost = |other: bool| {
                component
                    .iter()
                    .filter(|face| normal(**face, other))
                    .count()
            };
            let other = cost(true) < cost(false);
            for &index in &component {
                let (loops, normal) = (turned(index) != other, normal(index, other));
                if normal {
                    reverse_face(body, s, index, "shell-consistent-edge-uses", plan, dec)?;
                }
                if loops != normal {
                    reverse_loops(body, s, index, plan, dec)?;
                }
            }
        }
        let name = body.shells[s].name.clone();
        if closed {
            plan.passed(body, &name, "shell.two-opposite-uses-per-active-edge");
        } else {
            plan.unresolved(body, &name, "shell.open-or-nonmanifold");
        }
        if components == 1 {
            plan.passed(body, &name, "shell.connected-face-incidence");
        } else {
            plan.unresolved(body, &name, "shell.multiple-face-components");
        }
    }
    Ok(())
}

fn reverse_loops(
    body: &mut TolerantBody,
    s: usize,
    f: usize,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    let face = &mut body.shells[s].faces[f];
    dec.charge_work(1 + face.loops.len() as u64)?;
    for (index, boundary) in face.loops.iter_mut().enumerate() {
        boundary.orientation = !boundary.orientation;
        plan.changes.push(HealingChange::BoundaryReversed {
            body: body.name.clone(),
            face: face.name.clone(),
            boundary: index,
        });
    }
    Ok(())
}

fn reverse_face(
    body: &mut TolerantBody,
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
    plan.changes.push(HealingChange::FaceReversed {
        body: body.name.clone(),
        face: face.name.clone(),
        cause: cause.into(),
    });
    Ok(())
}

pub(super) fn solid(
    body: &mut TolerantBody,
    plan: &mut Plan,
    dec: &mut Decider,
) -> Result<(), Error> {
    // Conservatively prepay the full scan even if an own-body issue permits
    // early termination; no cross-body metadata inspection is free.
    dec.charge_work(plan.issues.len() as u64)?;
    if plan.issues.iter().any(|issue| issue.body == body.name) {
        plan.unresolved(body, &body.name, "solid.unresolved-prerequisites");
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
                    plan.unresolved(body, &body.name, "solid.volume-domain-pending");
                    return Ok(());
                }
                for i in 1..points.len() - 1 {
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
        plan.unresolved(body, &body.name, "solid.zero-oriented-polyhedral-volume");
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
    plan.passed(
        body,
        &body.name,
        "solid.positive-oriented-polyhedral-volume",
    );
    // Cross-face separation and a checked B-rep remain admission obligations.
    plan.unresolved(body, &body.name, "solid.cross-face-validity-pending");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn unrelated_body_change_and_issue_visits_consume_the_callers_work() {
        let body = TolerantBody::new("#1", true, &Default::default());
        let mut changes = Plan::default();
        for _ in 0..1024 {
            changes.changes.push(HealingChange::VerticesJoined {
                body: "#2".into(),
                source: "#3".into(),
                retained: "#4".into(),
                distance_upper_mm: "0".into(),
            });
        }
        let (result, work) = with_operation_budget(512, || {
            source_geometry(
                0,
                &body,
                &body,
                &mut changes,
                IncidenceBounds::Tight,
                &mut Decider::default(),
            )
        });
        assert!(work.exhausted);
        assert!(matches!(result, Err(Error::Numerical(r)) if r.code == "numbers.operation-budget"));

        let mut issues = Plan::default();
        for _ in 0..1024 {
            issues.issues.push(HealingIssue {
                body: "#2".into(),
                scope: "#3".into(),
                code: "unresolved".into(),
            });
        }
        let mut candidate = body.clone();
        let (result, work) = with_operation_budget(512, || {
            solid(&mut candidate, &mut issues, &mut Decider::default())
        });
        assert!(work.exhausted);
        assert!(matches!(result, Err(Error::Numerical(r)) if r.code == "numbers.operation-budget"));
        assert_eq!(candidate, body);
    }
}
