use super::*;

/// The four-sided SMLib construction: two side supports and two end supports.
/// Unlike a low-level face deletion, this reconstructs every shared edge use.
/// Without a fillet, a three-sided face gives way to the corner where its three
/// planar neighbours meet, and four planar neighbours with no parallel ends may
/// still close the gap along one new edge.
pub(super) fn face(
    faces: &mut Vec<Face>,
    key: &str,
    fillet: bool,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<Construction, ImportError> {
    let selected = index(faces, key)?;
    let removed = &faces[selected];
    let three = !fillet && removed.loops.first().is_some_and(|b| b.edges.len() == 3);
    if removed.loops.len() != 1
        || removed.outer_bound() != Some(0)
        || removed.loops[0].vertex.is_some()
        || (removed.loops[0].edges.len() != 4 && !three)
    {
        return Err(bad(
            "direct.four-sided",
            if fillet {
                "face removal requires one four-sided outer boundary"
            } else {
                "face removal requires one three- or four-sided outer boundary"
            },
        ));
    }
    let boundary = &removed.loops[0].edges;
    let count = boundary.len();
    let edge_keys: BTreeSet<_> = boundary.iter().map(|e| e.edge.as_str()).collect();
    let corner_keys: BTreeSet<_> = boundary
        .iter()
        .flat_map(|e| [&e.start.name, &e.end.name])
        .collect();
    if edge_keys.len() != count || corner_keys.len() != count {
        return Err(bad(
            "direct.four-sided",
            "periodic seams or repeated corners do not define a removable four-sided feature",
        ));
    }
    let ownership = owners(faces, dec)?;
    let mut adjacent = Vec::with_capacity(count);
    for edge in boundary {
        let owners = &ownership[&edge.edge];
        if owners.len() != 2 {
            return Err(bad(
                "direct.neighbourhood",
                "each removed boundary edge needs one distinct neighbouring face",
            ));
        }
        adjacent.push(*owners.iter().find(|i| **i != selected).expect("two owners"));
    }
    if adjacent.iter().copied().collect::<BTreeSet<_>>().len() != count {
        return Err(bad(
            "direct.neighbourhood",
            if three {
                "three distinct neighbouring faces are required"
            } else {
                "four distinct side and end faces are required"
            },
        ));
    }
    let incidence = vertex_owners(faces, dec)?;
    if corner_keys.iter().any(|key| incidence[*key].len() != 3) {
        return Err(bad(
            "direct.neighbourhood",
            "high-valence corner removal is not uniquely defined",
        ));
    }
    if three {
        return corner(faces, selected, &adjacent, dec);
    }
    let mut partition = None;
    for start in 0..2 {
        let ends = [start, start + 2];
        let sides = [(start + 1) % 4, (start + 3) % 4];
        let e0 = plane(&faces[adjacent[ends[0]]].surface)?;
        let e1 = plane(&faces[adjacent[ends[1]]].surface)?;
        let s0 = plane(&faces[adjacent[sides[0]]].surface)?;
        let s1 = plane(&faces[adjacent[sides[1]]].surface)?;
        if parallel(&e0.axis, &e1.axis, dec)? && !parallel(&s0.axis, &s1.axis, dec)? {
            if partition.is_some() {
                return Err(bad(
                    "direct.neighbourhood",
                    "the side/end support assignment is ambiguous",
                ));
            }
            partition = Some((ends, sides));
        }
    }
    let partition = match partition {
        Some(partition) => Some(partition),
        None if !fillet => extension(faces, boundary, &adjacent, dec)?,
        None => None,
    };
    let (ends, sides) = partition.ok_or_else(|| {
        bad(
            "direct.neighbourhood",
            if fillet {
                "removal needs parallel end planes and intersecting side planes"
            } else {
                "the neighbouring planes do not close the gap along one new edge"
            },
        )
    })?;
    let side_planes = [
        plane(&faces[adjacent[sides[0]]].surface)?,
        plane(&faces[adjacent[sides[1]]].surface)?,
    ];
    if fillet {
        let Surface::Cylinder(cylinder, radius) = &removed.surface else {
            return Err(bad(
                "direct.fillet-family",
                "fillet removal requires a cylindrical blend",
            ));
        };
        for side in side_planes {
            if !a::dot(&side.axis, &cylinder.axis, dec)?.is_zero() {
                return Err(bad(
                    "direct.fillet-tangency",
                    "a fillet side plane must be parallel to the cylinder axis",
                ));
            }
            if !tangent(side, cylinder, radius, tolerance_mm, dec)? {
                return Err(bad(
                    "direct.fillet-tangency",
                    "retained side-support tangency exceeds the stated millimetre tolerance",
                ));
            }
        }
        for end in ends {
            if !parallel(
                &plane(&faces[adjacent[end]].surface)?.axis,
                &cylinder.axis,
                dec,
            )? {
                return Err(bad(
                    "direct.fillet-end",
                    "fillet end planes must be perpendicular to its axis",
                ));
            }
        }
    }
    let mut vertices = BTreeMap::new();
    for end in ends {
        let edge = &boundary[end];
        let point = triple(
            [
                side_planes[0],
                side_planes[1],
                plane(&faces[adjacent[end]].surface)?,
            ],
            dec,
        )?;
        let vertex = Vertex {
            name: edge.start.name.clone(),
            point,
        };
        vertices.insert(edge.start.name.clone(), vertex.clone());
        vertices.insert(edge.end.name.clone(), vertex);
    }
    let rails = [&boundary[sides[0]], &boundary[sides[1]]];
    if rails.iter().any(|e| !matches!(e.curve, Curve::Line(..))) {
        return Err(bad(
            "direct.side-curve",
            "side rails must be straight support intersections",
        ));
    }
    let canonical = rails[0].edge.clone();
    let rail_keys = [rails[0].edge.clone(), rails[1].edge.clone()];
    let start = vertices[&rails[0].start.name].clone();
    let end = vertices[&rails[0].end.name].clone();
    let direction = a::sub(&end.point, &start.point, dec)?;
    if crate::exact::is_zero(&direction) {
        return Err(bad(
            "direct.topology-change",
            "extended side supports would collapse the replacement edge",
        ));
    }
    let collapsed = [
        boundary[ends[0]].edge.clone(),
        boundary[ends[1]].edge.clone(),
    ];
    faces.remove(selected);
    for face in faces.iter_mut() {
        for boundary in &mut face.loops {
            boundary.edges.retain(|e| !collapsed.contains(&e.edge));
            for edge in &mut boundary.edges {
                if rail_keys.contains(&edge.edge) {
                    let previous_start = &vertices[&edge.start.name];
                    let previous_end = &vertices[&edge.end.name];
                    if previous_start.name != start.name {
                        if previous_start.name != end.name || previous_end.name != start.name {
                            return Err(bad(
                                "direct.edge-correspondence",
                                "side rails do not share the reconstructed end vertices",
                            ));
                        }
                        edge.forward = !edge.forward;
                    } else if previous_end.name != end.name {
                        return Err(bad(
                            "direct.edge-correspondence",
                            "side rails do not connect opposite end supports",
                        ));
                    }
                    edge.edge = canonical.clone();
                    edge.start = start.clone();
                    edge.end = end.clone();
                    edge.curve = Curve::Line(start.point.clone(), direction.clone());
                    edge.curve_same_sense = true;
                }
            }
        }
    }
    update_vertices(faces, &vertices, &BTreeMap::new(), dec)?;
    Ok(Construction::Rational)
}

/// Whether a plane parallel to a cylinder's axis lies at the cylinder's radius
/// from it, within the tolerance.
fn tangent(
    side: &Placement,
    cylinder: &Placement,
    radius: &Rational,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<bool, ImportError> {
    let delta = a::sub(&cylinder.origin, &side.origin, dec)?;
    let distance = a::dot(&delta, &side.axis, dec)?;
    let lhs = a::arithmetic(&distance, &distance, '*', dec)?;
    let norm_squared = a::dot(&side.axis, &side.axis, dec)?;
    let lower = a::maximum(
        a::arithmetic(radius, tolerance_mm, '-', dec)?,
        Rational::zero(),
        dec,
    )?;
    let upper = a::arithmetic(radius, tolerance_mm, '+', dec)?;
    let lower_squared = a::arithmetic(&lower, &lower, '*', dec)?;
    let upper_squared = a::arithmetic(&upper, &upper, '*', dec)?;
    let lower_squared = a::arithmetic(&lower_squared, &norm_squared, '*', dec)?;
    let upper_squared = a::arithmetic(&upper_squared, &norm_squared, '*', dec)?;
    // Squared inequalities enclose the actual normal-distance error
    // without treating rounded imported normals as exact tangency.
    Ok(!(a::compare(&lhs, &lower_squared, dec)?.is_lt()
        || a::compare(&lhs, &upper_squared, dec)?.is_gt()))
}

/// A cylindrical blend: its two planar supports and the straight rail it
/// shares with each.
pub(super) struct Blend {
    pub(super) supports: [usize; 2],
    rails: [String; 2],
}

/// The face as a blend: a cylinder with one boundary whose two straight rails
/// along its axis lie on two distinct tangent planes.
pub(super) fn blend(
    faces: &[Face],
    i: usize,
    ownership: &BTreeMap<String, BTreeSet<usize>>,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<Option<Blend>, ImportError> {
    let face = &faces[i];
    let Surface::Cylinder(cylinder, radius) = &face.surface else {
        return Ok(None);
    };
    if face.loops.len() != 1 || face.loops[0].vertex.is_some() {
        return Ok(None);
    }
    let mut rails = Vec::new();
    for edge in &face.loops[0].edges {
        dec.charge_work(1)?;
        let Curve::Line(_, direction) = &edge.curve else {
            continue;
        };
        let Some(other) = ownership[&edge.edge].iter().copied().find(|j| *j != i) else {
            continue;
        };
        let Surface::Plane(side) = &faces[other].surface else {
            continue;
        };
        if parallel(direction, &cylinder.axis, dec)?
            && a::dot(&side.axis, &cylinder.axis, dec)?.is_zero()
            && tangent(side, cylinder, radius, tolerance_mm, dec)?
        {
            rails.push((other, edge.edge.clone()));
        }
    }
    match rails.as_slice() {
        [(s0, r0), (s1, r1)] if s0 != s1 => Ok(Some(Blend {
            supports: [*s0, *s1],
            rails: [r0.clone(), r1.clone()],
        })),
        _ => Ok(None),
    }
}

/// The one point where all these planar faces meet.
fn corner_of(
    faces: &[Face],
    planes: &BTreeSet<usize>,
    dec: &mut Decider,
) -> Result<Vec3, ImportError> {
    let supports = planes
        .iter()
        .map(|i| plane(&faces[*i].surface))
        .collect::<Result<Vec<_>, _>>()?;
    let mut point = None;
    'triples: for i in 0..supports.len() {
        for j in i + 1..supports.len() {
            for k in j + 1..supports.len() {
                point = meet([supports[i], supports[j], supports[k]], dec)?;
                if point.is_some() {
                    break 'triples;
                }
            }
        }
    }
    let point = point.ok_or_else(|| {
        bad(
            "direct.intersection",
            "the extended supports do not meet at a unique corner",
        )
    })?;
    for support in supports {
        let delta = a::sub(&point, &support.origin, dec)?;
        if !a::dot(&delta, &support.axis, dec)?.is_zero() {
            return Err(bad(
                "direct.neighbourhood",
                "more than three extended supports do not meet at one corner",
            ));
        }
    }
    Ok(point)
}

/// Removes a chain of cylindrical blends that meet one another, such as the
/// rounds along a block's top edges, which meet in mitres at its corners. The
/// pick grows to every blend reached across an edge that is not a rail. Each
/// blend's two supports extend until they meet along a sharp edge, and each
/// corner of the chain moves to where its supports and remaining faces meet.
/// `None` when the pick has no neighbouring blend.
pub(super) fn chain(
    faces: &mut Vec<Face>,
    key: &str,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<Option<Construction>, ImportError> {
    let selected = index(faces, key)?;
    let ownership = owners(faces, dec)?;
    let Some(first) = blend(faces, selected, &ownership, tolerance_mm, dec)? else {
        return Ok(None);
    };
    let mut blends = BTreeMap::from([(selected, first)]);
    let mut pending = vec![selected];
    while let Some(i) = pending.pop() {
        let rails = blends[&i].rails.clone();
        for edge in faces[i].loops.iter().flat_map(|b| &b.edges) {
            dec.charge_work(1)?;
            if rails.contains(&edge.edge) {
                continue;
            }
            for j in ownership[&edge.edge].iter().copied() {
                if j != i
                    && !blends.contains_key(&j)
                    && let Some(next) = blend(faces, j, &ownership, tolerance_mm, dec)?
                {
                    blends.insert(j, next);
                    pending.push(j);
                }
            }
        }
    }
    if blends.len() < 2 {
        return Ok(None);
    }
    // Each corner of the chain moves to where its remaining faces and the
    // supports of its blends meet. Corners that land together merge.
    let incidence = vertex_owners(faces, dec)?;
    let mut targets: BTreeMap<String, (Vec3, Vec3)> = BTreeMap::new();
    for i in blends.keys() {
        for edge in faces[*i].loops.iter().flat_map(|b| &b.edges) {
            for vertex in [&edge.start, &edge.end] {
                if targets.contains_key(&vertex.name) {
                    continue;
                }
                let mut planes = BTreeSet::new();
                for j in &incidence[&vertex.name] {
                    match blends.get(j) {
                        Some(b) => planes.extend(b.supports),
                        None => {
                            planes.insert(*j);
                        }
                    }
                }
                let point = corner_of(faces, &planes, dec)?;
                targets.insert(vertex.name.clone(), (vertex.point.clone(), point));
            }
        }
    }
    let mut merged: BTreeMap<Vec3, String> = BTreeMap::new();
    for (name, (_, point)) in &targets {
        merged.entry(point.clone()).or_insert_with(|| name.clone());
    }
    let vertices: BTreeMap<String, Vertex> = targets
        .iter()
        .map(|(name, (_, point))| {
            let vertex = Vertex {
                name: merged[point].clone(),
                point: point.clone(),
            };
            (name.clone(), vertex)
        })
        .collect();
    // A remaining edge with one moved end keeps its direction from the other.
    for (i, face) in faces.iter().enumerate() {
        if blends.contains_key(&i) {
            continue;
        }
        for edge in face.loops.iter().flat_map(|b| &b.edges) {
            dec.charge_work(1)?;
            let (from, to, far) = match (targets.get(&edge.start.name), targets.get(&edge.end.name))
            {
                (Some((from, to)), None) => (from, to, &edge.end.point),
                (None, Some((from, to))) => (from, to, &edge.start.point),
                _ => continue,
            };
            let before = a::sub(from, far, dec)?;
            let after = a::sub(to, far, dec)?;
            if a::dot(&before, &after, dec)?.sign() != catallax_numbers::Sign::Positive {
                return Err(bad(
                    "direct.topology-change",
                    "the extended supports meet beyond the far end of a remaining edge",
                ));
            }
        }
    }
    // Both rails of a blend become the one sharp edge where its supports meet.
    let mut sharp: BTreeMap<String, crate::OrientedEdge> = BTreeMap::new();
    for (i, b) in &blends {
        let rails: Vec<_> = b
            .rails
            .iter()
            .map(|k| {
                faces[*i].loops[0]
                    .edges
                    .iter()
                    .find(|e| &e.edge == k)
                    .expect("a blend's rail is on its boundary")
            })
            .collect();
        let start = vertices[&rails[0].start.name].clone();
        let end = vertices[&rails[0].end.name].clone();
        let other = BTreeSet::from([
            &vertices[&rails[1].start.name].name,
            &vertices[&rails[1].end.name].name,
        ]);
        if other != BTreeSet::from([&start.name, &end.name]) {
            return Err(bad(
                "direct.edge-correspondence",
                "a blend's rails do not end at the same extended corners",
            ));
        }
        let direction = a::sub(&end.point, &start.point, dec)?;
        if crate::exact::is_zero(&direction) {
            return Err(bad(
                "direct.topology-change",
                "extended supports would collapse a sharp edge",
            ));
        }
        let edge = crate::OrientedEdge {
            edge: rails[0].edge.clone(),
            curve: Curve::Line(start.point.clone(), direction),
            start,
            end,
            curve_same_sense: true,
            forward: true,
        };
        for rail in &b.rails {
            sharp.insert(rail.clone(), edge.clone());
        }
    }
    let mut position = 0;
    faces.retain(|_| {
        position += 1;
        !blends.contains_key(&(position - 1))
    });
    for face in faces.iter_mut() {
        for boundary in &mut face.loops {
            let mut kept = Vec::with_capacity(boundary.edges.len());
            for edge in boundary.edges.drain(..) {
                if let Some(replacement) = sharp.get(&edge.edge) {
                    let from = if edge.forward { &edge.start } else { &edge.end };
                    let mut next = replacement.clone();
                    next.forward = renamed(&vertices, from) == replacement.start.name;
                    kept.push(next);
                } else if !(vertices.contains_key(&edge.start.name)
                    && vertices.contains_key(&edge.end.name))
                    || renamed(&vertices, &edge.start) != renamed(&vertices, &edge.end)
                {
                    // An edge whose two ends merge into one corner collapses.
                    kept.push(edge);
                }
            }
            boundary.edges = kept;
        }
    }
    update_vertices(faces, &vertices, &BTreeMap::new(), dec)?;
    Ok(Some(Construction::Rational))
}

/// The name a vertex takes after merging.
fn renamed<'a>(vertices: &'a BTreeMap<String, Vertex>, vertex: &'a Vertex) -> &'a str {
    vertices.get(&vertex.name).map_or(&vertex.name, |v| &v.name)
}

/// Three planar neighbours meet at one point, which replaces all three corners.
fn corner(
    faces: &mut Vec<Face>,
    selected: usize,
    adjacent: &[usize],
    dec: &mut Decider,
) -> Result<Construction, ImportError> {
    let boundary = &faces[selected].loops[0].edges;
    let point = triple(
        [
            plane(&faces[adjacent[0]].surface)?,
            plane(&faces[adjacent[1]].surface)?,
            plane(&faces[adjacent[2]].surface)?,
        ],
        dec,
    )?;
    let mut targets = BTreeMap::new();
    for vertex in boundary.iter().flat_map(|e| [&e.start, &e.end]) {
        targets.insert(vertex.name.clone(), (vertex.point.clone(), point.clone()));
    }
    if !slides_forward(faces, boundary, &targets, dec)? {
        return Err(bad(
            "direct.topology-change",
            "the neighbouring planes meet beyond the far end of a remaining edge",
        ));
    }
    let vertex = Vertex {
        name: boundary[0].start.name.clone(),
        point,
    };
    let vertices: BTreeMap<_, _> = targets
        .into_keys()
        .map(|name| (name, vertex.clone()))
        .collect();
    let collapsed: Vec<_> = boundary.iter().map(|e| e.edge.clone()).collect();
    faces.remove(selected);
    for face in faces.iter_mut() {
        for boundary in &mut face.loops {
            boundary.edges.retain(|e| !collapsed.contains(&e.edge));
        }
    }
    update_vertices(faces, &vertices, &BTreeMap::new(), dec)?;
    Ok(Construction::Rational)
}

/// End and side positions on a four-sided boundary.
type Assignment = ([usize; 2], [usize; 2]);

/// The side and end assignment of a four-sided face whose side planes close the
/// gap along one new edge, when the parallel-end rule finds no assignment. The new
/// edge must run the same way as both side edges it replaces, and every corner
/// must slide forward along its remaining edge. Both assignments passing is
/// ambiguous and refused.
fn extension(
    faces: &[Face],
    boundary: &[crate::OrientedEdge],
    adjacent: &[usize],
    dec: &mut Decider,
) -> Result<Option<Assignment>, ImportError> {
    let mut found = None;
    'assignments: for start in 0..2 {
        let ends = [start, start + 2];
        let sides = [(start + 1) % 4, (start + 3) % 4];
        let side_planes = [
            plane(&faces[adjacent[sides[0]]].surface)?,
            plane(&faces[adjacent[sides[1]]].surface)?,
        ];
        let mut points = Vec::with_capacity(2);
        for end in ends {
            let end_plane = plane(&faces[adjacent[end]].surface)?;
            match meet([side_planes[0], side_planes[1], end_plane], dec)? {
                Some(point) => points.push(point),
                None => continue 'assignments,
            }
        }
        let rail = a::sub(&points[1], &points[0], dec)?;
        let first = &boundary[ends[0]];
        for side in sides {
            let edge = &boundary[side];
            let (from, to) =
                if edge.start.name == first.start.name || edge.start.name == first.end.name {
                    (&edge.start, &edge.end)
                } else {
                    (&edge.end, &edge.start)
                };
            let along = a::dot(&rail, &a::sub(&to.point, &from.point, dec)?, dec)?;
            if along.sign() != catallax_numbers::Sign::Positive {
                continue 'assignments;
            }
        }
        let mut targets = BTreeMap::new();
        for (end, point) in ends.iter().zip(&points) {
            for vertex in [&boundary[*end].start, &boundary[*end].end] {
                targets.insert(vertex.name.clone(), (vertex.point.clone(), point.clone()));
            }
        }
        if !slides_forward(faces, boundary, &targets, dec)? {
            continue;
        }
        if found.is_some() {
            return Err(bad(
                "direct.neighbourhood",
                "the side/end support assignment is ambiguous",
            ));
        }
        found = Some((ends, sides));
    }
    Ok(found)
}

/// Each corner of a removed face keeps one edge outside the face. Moving the
/// corner from its position to its target must keep that edge pointing the same
/// way from its far end: no collapse and no reversal.
fn slides_forward(
    faces: &[Face],
    boundary: &[crate::OrientedEdge],
    targets: &BTreeMap<String, (Vec3, Vec3)>,
    dec: &mut Decider,
) -> Result<bool, ImportError> {
    let removed: BTreeSet<_> = boundary.iter().map(|e| e.edge.as_str()).collect();
    for (name, (from, to)) in targets {
        let mut remaining = BTreeMap::new();
        for edge in faces.iter().flat_map(|f| &f.loops).flat_map(|b| &b.edges) {
            dec.charge_work(1)?;
            if removed.contains(edge.edge.as_str()) {
                continue;
            }
            if &edge.start.name == name {
                remaining.insert(edge.edge.as_str(), &edge.end.point);
            } else if &edge.end.name == name {
                remaining.insert(edge.edge.as_str(), &edge.start.point);
            }
        }
        if remaining.len() != 1 {
            return Err(bad(
                "direct.neighbourhood",
                "each removed corner needs exactly one remaining edge",
            ));
        }
        let far = remaining.into_values().next().expect("one remaining edge");
        let before = a::sub(from, far, dec)?;
        let after = a::sub(to, far, dec)?;
        if a::dot(&before, &after, dec)?.sign() != catallax_numbers::Sign::Positive {
            return Ok(false);
        }
    }
    Ok(true)
}

pub(super) fn coaxial(
    a0: &Placement,
    b: &Placement,
    dec: &mut Decider,
) -> Result<bool, ImportError> {
    Ok(parallel(&a0.axis, &b.axis, dec)?
        && parallel(&a0.axis, &a::sub(&b.origin, &a0.origin, dec)?, dec)?)
}

/// The axis of a cylindrical support, or of a conical one when `cones` holds.
fn wall_axis(surface: &Surface, cones: bool) -> Option<&Placement> {
    match surface {
        Surface::Cylinder(axis, _) => Some(axis),
        Surface::Cone45(axis, _) | Surface::Cone(axis, ..) if cones => Some(axis),
        _ => None,
    }
}

/// Connected inward cylindrical walls, and with `cones` conical walls such as a
/// countersink or a chamfer at a mouth, including internal blind/step caps.
/// Only complete inner loops on retained exterior faces may disappear.
pub(super) fn hole(
    faces: &mut Vec<Face>,
    key: &str,
    cones: bool,
    dec: &mut Decider,
) -> Result<Construction, ImportError> {
    let selected = index(faces, key)?;
    let Some(axis) = wall_axis(&faces[selected].surface, cones) else {
        return Err(bad(
            "direct.hole-wall",
            "select an inward cylindrical or conical hole wall",
        ));
    };
    if faces[selected].same_sense {
        return Err(bad(
            "direct.hole-wall",
            "an outside cylinder or cone is not a cavity wall",
        ));
    }
    let ownership = owners(faces, dec)?;
    let mut walls = BTreeSet::new();
    for (i, face) in faces.iter().enumerate() {
        if !face.same_sense
            && let Some(candidate) = wall_axis(&face.surface, cones)
            && coaxial(axis, candidate, dec)?
        {
            walls.insert(i);
        }
    }
    let mut removable = walls.clone();
    for (i, face) in faces.iter().enumerate() {
        let Surface::Plane(cap) = &face.surface else {
            continue;
        };
        if !parallel(&axis.axis, &cap.axis, dec)? {
            continue;
        }
        let mut neighbours = BTreeSet::new();
        let mut circles_only = true;
        for boundary in &face.loops {
            if boundary.vertex.is_some() || boundary.edges.is_empty() {
                circles_only = false;
            }
            for edge in &boundary.edges {
                if let Curve::Circle(frame, _) = &edge.curve {
                    circles_only &= coaxial(axis, frame, dec)?;
                } else {
                    circles_only = false;
                }
                neighbours.extend(ownership[&edge.edge].iter().copied().filter(|j| *j != i));
            }
        }
        if circles_only && !neighbours.is_empty() && neighbours.iter().all(|j| walls.contains(j)) {
            removable.insert(i);
        }
    }
    let mut removed = BTreeSet::from([selected]);
    let mut pending = vec![selected];
    while let Some(i) = pending.pop() {
        for boundary in &faces[i].loops {
            for edge in &boundary.edges {
                dec.charge_work(1)?;
                for other in &ownership[&edge.edge] {
                    if removable.contains(other) && removed.insert(*other) {
                        pending.push(*other);
                    }
                }
            }
        }
    }
    let mut mouths = 0;
    for (i, face) in faces.iter_mut().enumerate() {
        if removed.contains(&i) {
            continue;
        }
        let outer = face.outer_bound();
        let mut keep = Vec::with_capacity(face.loops.len());
        let mut opened = false;
        for (index, boundary) in face.loops.drain(..).enumerate() {
            let touches: Vec<_> = boundary
                .edges
                .iter()
                .map(|e| ownership[&e.edge].iter().any(|j| removed.contains(j)))
                .collect();
            if touches.iter().any(|v| *v) {
                if Some(index) == outer || boundary.vertex.is_some() || touches.iter().any(|v| !*v)
                {
                    return Err(bad(
                        "direct.hole-mouth",
                        "hole removal requires complete inner loops, not an outside wall or a partial slot",
                    ));
                }
                mouths += 1;
                opened = true;
            } else {
                keep.push(boundary);
            }
        }
        // A face whose every bound borders the cavity has no outer wall left,
        // whether or not the file marked one.
        if opened && keep.is_empty() {
            return Err(bad(
                "direct.hole-mouth",
                "hole removal requires complete inner loops, not an outside wall or a partial slot",
            ));
        }
        face.loops = keep;
    }
    if mouths == 0 {
        return Err(bad(
            "direct.hole-mouth",
            "no complete exterior hole mouth was found",
        ));
    }
    let mut i = 0;
    faces.retain(|_| {
        let keep = !removed.contains(&i);
        i += 1;
        keep
    });
    Ok(Construction::Rational)
}
