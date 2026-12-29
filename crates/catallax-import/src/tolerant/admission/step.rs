use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational};

use crate::geometry_source::{ParsedStep, Topology};
use crate::part21::{Entity, Graph, Param, Text};
use crate::{Curve, Placement, Surface, Vec3};

use super::{Error, TolerantSolid, invalid};
mod halves;
mod uv;

struct Builder<'a> {
    parsed: &'a ParsedStep,
    changes: Graph,
    next: u64,
}
impl Builder<'_> {
    fn add(&mut self, kind: &str, parameters: Vec<Param>) -> Result<u64, Error> {
        self.complex(vec![(kind.into(), parameters)])
    }
    fn complex(&mut self, parts: Vec<(Text, Vec<Param>)>) -> Result<u64, Error> {
        let id = self.next;
        self.next = self.next.checked_add(1).ok_or_else(|| {
            invalid(
                "import.tolerant-broken-reference",
                "STEP entity index overflow",
            )
        })?;
        self.changes.insert(id, Entity { parts });
        Ok(id)
    }
    fn set(&mut self, id: u64, kind: &str, parameters: Vec<Param>) -> Result<(), Error> {
        let value = Entity {
            parts: vec![(kind.into(), parameters)],
        };
        if self.changes.get(&id).is_some_and(|prior| *prior != value) {
            return Err(invalid(
                "import.tolerant-shared-repair-conflict",
                format!("independent repairs require different bindings for shared entity #{id}"),
            ));
        }
        self.changes.insert(id, value);
        Ok(())
    }
    fn name(&self, source_name: &str) -> Param {
        let source = source_name
            .strip_prefix('#')
            .and_then(|value| value.parse().ok())
            .and_then(|id| self.parsed.source_graph().get(&id));
        let value = source.and_then(|entity| {
            entity
                .part("REPRESENTATION_ITEM")
                .and_then(|parameters| parameters.first())
                .or_else(|| {
                    entity.parts.iter().find_map(|(_, parameters)| {
                        parameters
                            .first()
                            .filter(|value| matches!(value, Param::Str(_)))
                    })
                })
        });
        value
            .filter(|value| matches!(value, Param::Str(_)))
            .cloned()
            .unwrap_or_else(|| text(source_name))
    }
    fn point(&mut self, position: &Vec3, scale: &Rational) -> Result<u64, Error> {
        let coordinates = position
            .iter()
            .map(|coordinate| decimal(&(coordinate / scale)))
            .collect::<Result<Vec<_>, _>>()?;
        self.add("CARTESIAN_POINT", vec![text(""), Param::List(coordinates)])
    }
    fn direction(&mut self, direction: &Vec3) -> Result<u64, Error> {
        self.add(
            "DIRECTION",
            vec![
                text(""),
                Param::List(direction.iter().map(decimal).collect::<Result<_, _>>()?),
            ],
        )
    }
    fn placement(&mut self, placement: &Placement, scale: &Rational) -> Result<u64, Error> {
        let origin = self.point(&placement.origin, scale)?;
        let axis = self.direction(&placement.axis)?;
        let reference = self.direction(&placement.ref_dir)?;
        self.add(
            "AXIS2_PLACEMENT_3D",
            vec![
                text(""),
                reference_to(origin),
                reference_to(axis),
                reference_to(reference),
            ],
        )
    }
    fn oriented(&mut self, edge: u64, forward: bool) -> Result<u64, Error> {
        self.add(
            "ORIENTED_EDGE",
            vec![
                text(""),
                Param::Derived,
                Param::Derived,
                reference_to(edge),
                boolean(forward),
            ],
        )
    }
    /// One use of an edge written as one or more edges in a row.
    fn traversed(&mut self, parts: &[u64], forward: bool) -> Result<Vec<u64>, Error> {
        if parts.is_empty() {
            return Err(invalid(
                "import.tolerant-broken-reference",
                "native trim references an inactive edge",
            ));
        }
        let mut uses = parts
            .iter()
            .map(|&edge| self.oriented(edge, forward))
            .collect::<Result<Vec<_>, _>>()?;
        if !forward {
            uses.reverse();
        }
        Ok(uses)
    }
    fn source_curve(&self, name: &str, dec: &mut Decider) -> Result<Option<u64>, Error> {
        let Some(entity) = name.strip_prefix('#').and_then(|value| value.parse().ok()) else {
            return Ok(None);
        };
        Ok(match self.parsed.topology(entity, dec)? {
            Topology::Edge { curve, .. } => curve,
            _ => None,
        })
    }
    fn source_surface(&self, name: &str, dec: &mut Decider) -> Result<Option<u64>, Error> {
        let Some(entity) = name.strip_prefix('#').and_then(|value| value.parse().ok()) else {
            return Ok(None);
        };
        Ok(match self.parsed.topology(entity, dec)? {
            Topology::Face { surface, .. } => surface,
            _ => None,
        })
    }
    fn shell_id(&self, mut id: u64, dec: &mut Decider) -> Result<u64, Error> {
        for _ in 0..32 {
            match self.parsed.topology(id, dec)? {
                Topology::OrientedShell(parent, _) => id = parent,
                Topology::Shell { .. } => return Ok(id),
                _ => {
                    return Err(invalid(
                        "import.tolerant-broken-reference",
                        "source shell reference is not a shell",
                    ));
                }
            }
        }
        Err(invalid(
            "import.tolerant-broken-reference",
            "cyclic source shell reference",
        ))
    }
}

fn text(value: &str) -> Param {
    Param::Str(value.into())
}
fn reference_to(id: u64) -> Param {
    Param::Ref(id)
}
fn boolean(value: bool) -> Param {
    Param::Enum(if value { "T" } else { "F" }.into())
}
fn references(values: impl IntoIterator<Item = u64>) -> Param {
    Param::List(values.into_iter().map(reference_to).collect())
}
fn decimal(value: &Rational) -> Result<Param, Error> {
    let number = value.to_f64_nearest();
    if !number.is_finite() {
        return Err(invalid(
            "import.tolerant-broken-geometry",
            "non-finite tolerant STEP coordinate",
        ));
    }
    Ok(Param::Number(format!("{number:.17e}").into()))
}

pub(super) struct Rebuilt {
    pub changes: Graph,
    pub body_roots: Vec<Vec<u64>>,
    pub checks: Vec<super::SampledCheck>,
}

pub(super) fn rebuild(
    import: &super::TolerantImport,
    bodies: &[TolerantSolid],
    dec: &mut Decider,
) -> Result<Rebuilt, Error> {
    let parsed = import.parsed.as_ref();
    let scale = &import.source.mm_per_unit;
    let next = parsed
        .entities()
        .last()
        .unwrap_or(0)
        .checked_add(1)
        .ok_or_else(|| {
            invalid(
                "import.tolerant-broken-reference",
                "STEP entity index overflow",
            )
        })?;
    let mut builder = Builder {
        parsed,
        changes: Graph::new(),
        next,
    };
    let mut expanded_roots = BTreeMap::<u64, usize>::new();
    let mut body_roots = Vec::with_capacity(bodies.len());
    let mut uv = uv::Writer::new(import);
    for solid in bodies {
        let body = &solid.body;
        if let Some(index) = import.bodies.iter().position(|b| std::ptr::eq(b, solid)) {
            import.compile_carriers(index, dec)?;
        }
        let mut trims = BTreeMap::<&str, Vec<&super::NativeTrim>>::new();
        for trim in import
            .evidence
            .native_trims
            .iter()
            .filter(|trim| trim.body == body.name)
        {
            trims.entry(&trim.edge).or_default().push(trim);
        }
        let root: u64 = body
            .name
            .strip_prefix('#')
            .and_then(|value| value.parse().ok())
            .ok_or_else(|| {
                invalid(
                    "import.tolerant-broken-reference",
                    "native body lacks a source root",
                )
            })?;
        if !matches!(
            parsed.topology(root, dec)?,
            Topology::Solid { .. } | Topology::SurfaceModel(_) | Topology::FaceModel(_)
        ) {
            return Err(invalid(
                "import.tolerant-broken-topology",
                "native body root has no finite shells",
            ));
        }
        // A seam has two copies on one face, not just two surfaces with
        // equal geometry. Rotate its associations with the corresponding uses.
        let mut starts = BTreeMap::new();
        for uses in trims.values() {
            if let [a, b] = uses.as_slice()
                && a.face == b.face
                && a.boundary == b.boundary
            {
                starts.insert((a.face.as_str(), a.boundary), 0);
            }
        }
        let mut active = vec![false; body.edges.len()];
        let mut active_vertices = vec![false; body.vertices.len()];
        for shell in &body.shells {
            for face in &shell.faces {
                uv.plan_band(&builder, body, face, &trims, dec)?;
                for (i, boundary) in face.loops.iter().enumerate() {
                    if let Some(start) = starts.get_mut(&(face.name.as_str(), i)) {
                        *start = catallax_step::numerical::seam_start(
                            &boundary.edges,
                            |usage| {
                                let same = usage.forward == body.edges[usage.edge].curve_same_sense;
                                Some((
                                    usage.edge,
                                    same == (boundary.orientation == face.same_sense),
                                ))
                            },
                            dec,
                        )?;
                    }
                    if let Some(vertex) = boundary.vertex {
                        active_vertices[vertex] = true;
                    }
                    // An edge has a length above zero (ISO 10303-42, `edge`),
                    // so the point a surface closes in is no edge of the file.
                    // The edges beside it meet in its vertex, and a reader
                    // finds the pole on the surface.
                    for usage in &boundary.edges {
                        if body.edges[usage.edge].degenerate {
                            continue;
                        }
                        active[usage.edge] = true;
                        for vertex in body.edges[usage.edge].vertices {
                            active_vertices[vertex] = true;
                        }
                    }
                }
            }
        }
        let mut vertices = vec![None; body.vertices.len()];
        for (index, vertex) in body.vertices.iter().enumerate() {
            if !active_vertices[index] {
                continue;
            }
            dec.charge_work(1)?;
            let point = builder.point(&vertex.source.point, scale)?;
            let id = builder.add(
                "VERTEX_POINT",
                vec![builder.name(&vertex.source.name), reference_to(point)],
            )?;
            vertices[index] = Some(id);
        }
        let touched = halves::touched(body);
        let mut edges = vec![Vec::new(); body.edges.len()];
        for (index, edge) in body.edges.iter().enumerate() {
            if !active[index] {
                continue;
            }
            dec.charge_work(1)?;
            let endpoints = edge
                .vertices
                .map(|vertex| vertices[vertex].expect("active endpoint"));
            let curve = match builder.source_curve(&edge.name, dec)? {
                Some(curve) => curve,
                None => match &edge.curve {
                    Curve::Line(origin, direction) => {
                        let origin = builder.point(origin, scale)?;
                        let direction = builder.direction(direction)?;
                        let vector = builder.add(
                            "VECTOR",
                            vec![
                                text(""),
                                reference_to(direction),
                                Param::Number("1.".into()),
                            ],
                        )?;
                        builder.add(
                            "LINE",
                            vec![text(""), reference_to(origin), reference_to(vector)],
                        )?
                    }
                    _ => {
                        return Err(invalid(
                            "import.tolerant-broken-reference",
                            "native edge has no exportable source carrier",
                        ));
                    }
                },
            };
            let uses = trims
                .get_mut(edge.name.as_str())
                .map_or(&mut [][..], Vec::as_mut_slice);
            if let [a, b] = uses
                && a.face == b.face
                && a.boundary == b.boundary
            {
                let start = starts[&(a.face.as_str(), a.boundary)];
                if (a.use_index < start, a.use_index) > (b.use_index < start, b.use_index) {
                    std::mem::swap(a, b);
                }
            }
            let mut stops = vec![endpoints[0]];
            let mut cut = None;
            if touched.contains(&index)
                && let Some(trim) = uses.first()
                && let Some((middle, parameter)) = uv.middle(&builder, curve, trim, dec)?
            {
                let point = builder.point(&middle, scale)?;
                stops.push(builder.add("VERTEX_POINT", vec![text(""), reference_to(point)])?);
                cut = Some(parameter);
            }
            stops.push(endpoints[1]);
            let mut curves = uv.edge_geometry(&mut builder, edge, curve, uses, cut, dec)?;
            if !edge.curve_same_sense {
                curves.reverse();
            }
            for (ends, curve) in stops.windows(2).zip(curves) {
                let parameters = vec![
                    builder.name(&edge.name),
                    reference_to(ends[0]),
                    reference_to(ends[1]),
                    reference_to(curve),
                    boolean(edge.curve_same_sense),
                ];
                edges[index].push(builder.add("EDGE_CURVE", parameters)?);
            }
        }
        let sheet = solid.kind() == catallax_topology::BodyKind::Surface;
        let mut shells = Vec::with_capacity(body.shells.len());
        let mut faces = Vec::new();
        for (shell_index, shell) in body.shells.iter().enumerate() {
            for face in &shell.faces {
                dec.charge_work(1)?;
                let surface = match builder.source_surface(&face.name, dec)? {
                    Some(surface) => surface,
                    None => match &face.surface {
                        Surface::Plane(placement) => {
                            let placement = builder.placement(placement, scale)?;
                            builder.add("PLANE", vec![text(""), reference_to(placement)])?
                        }
                        _ => {
                            return Err(invalid(
                                "import.tolerant-broken-reference",
                                "native face has no exportable source surface",
                            ));
                        }
                    },
                };
                let mut bounds = Vec::with_capacity(face.loops.len());
                let boundaries = if let Some(bound) =
                    uv.band_bound(&mut builder, face, surface, &vertices, &edges)?
                {
                    bounds.push(bound);
                    &[][..]
                } else {
                    &face.loops[..]
                };
                for (i, boundary) in boundaries.iter().enumerate() {
                    let loop_id = if let Some(vertex) = boundary.vertex {
                        builder.add(
                            "VERTEX_LOOP",
                            vec![
                                text(""),
                                reference_to(vertices[vertex].expect("active vertex loop")),
                            ],
                        )?
                    } else {
                        let start = starts.get(&(face.name.as_str(), i)).copied().unwrap_or(0);
                        let mut uses = Vec::with_capacity(boundary.edges.len());
                        let (before, after) = boundary.edges.split_at(start);
                        for usage in after.iter().chain(before) {
                            if body.edges[usage.edge].degenerate {
                                continue;
                            }
                            uses.extend(builder.traversed(&edges[usage.edge], usage.forward)?);
                        }
                        builder.add("EDGE_LOOP", vec![text(""), references(uses)])?
                    };
                    bounds.push(builder.add(
                        if boundary.outer {
                            "FACE_OUTER_BOUND"
                        } else {
                            "FACE_BOUND"
                        },
                        vec![
                            text(""),
                            reference_to(loop_id),
                            boolean(boundary.orientation),
                        ],
                    )?);
                }
                let parameters = vec![
                    builder.name(&face.name),
                    references(bounds),
                    reference_to(surface),
                    boolean(face.same_sense),
                ];
                faces.push(builder.add("ADVANCED_FACE", parameters)?);
            }
            // Shells found in one declared shell go back into it.
            let declared = |shell: &super::super::TolerantShell| -> Option<u64> {
                let name = shell.name.strip_prefix('#')?;
                name.split('/').next()?.parse().ok()
            };
            let source = declared(shell);
            if source.is_some() && body.shells.get(shell_index + 1).and_then(declared) == source {
                continue;
            }
            let faces = std::mem::take(&mut faces);
            let source = source.ok_or_else(|| {
                invalid(
                    "import.tolerant-broken-reference",
                    "native shell lacks a source identity",
                )
            })?;
            let source = builder.shell_id(source, dec)?;
            let entity = builder.add(
                if sheet { "OPEN_SHELL" } else { "CLOSED_SHELL" },
                vec![builder.name(&format!("#{source}")), references(faces)],
            )?;
            shells.push(entity);
        }
        if sheet {
            let parameters = vec![builder.name(&body.name), references(shells)];
            builder.set(root, "SHELL_BASED_SURFACE_MODEL", parameters)?;
            body_roots.push(vec![root]);
        } else if body.declared_solid && shells.len() > 1 {
            let mut voids = Vec::with_capacity(shells.len() - 1);
            for &shell in &shells[1..] {
                voids.push(builder.add(
                    "ORIENTED_CLOSED_SHELL",
                    vec![text(""), Param::Derived, reference_to(shell), boolean(true)],
                )?);
            }
            builder.set(
                root,
                "BREP_WITH_VOIDS",
                vec![
                    builder.name(&body.name),
                    reference_to(shells[0]),
                    references(voids),
                ],
            )?;
            body_roots.push(vec![root]);
        } else {
            let mut roots = Vec::with_capacity(shells.len());
            for (index, shell) in shells.into_iter().enumerate() {
                let parameters = vec![builder.name(&body.name), reference_to(shell)];
                roots.push(if index == 0 {
                    builder.set(root, "MANIFOLD_SOLID_BREP", parameters)?;
                    root
                } else {
                    builder.add("MANIFOLD_SOLID_BREP", parameters)?
                });
            }
            if roots.len() > 1 {
                expanded_roots.insert(root, body_roots.len());
            }
            body_roots.push(roots);
        }
    }
    // Preserve the original occurrence/assembly graph. Only representation items
    // which held a promoted multi-shell surface set need item-list expansion.
    for (&entity, source) in parsed.source_graph() {
        for (kind, parameters) in &source.parts {
            if !kind.ends_with("REPRESENTATION") || kind == "DEFINITIONAL_REPRESENTATION" {
                continue;
            }
            let Some(Param::List(items)) = parameters.get(1) else {
                continue;
            };
            let mut changed = false;
            let mut replacement = Vec::new();
            for item in items {
                if let Param::Ref(root) = item
                    && let Some(roots) = expanded_roots.get(root)
                {
                    replacement.extend(body_roots[*roots].iter().copied().map(reference_to));
                    changed = true;
                } else {
                    replacement.push(item.clone());
                }
            }
            let promote = matches!(kind.as_str(), "MANIFOLD_SURFACE_SHAPE_REPRESENTATION" | "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION")
                && items.iter().any(|item| matches!(item, Param::Ref(root) if bodies.iter().any(|body| body.kind() != catallax_topology::BodyKind::Surface && body.name().strip_prefix('#').and_then(|name|name.parse::<u64>().ok()) == Some(*root))));
            if changed || promote {
                let mut value = source.clone();
                for (name, parameters) in &mut value.parts {
                    if name == kind {
                        parameters[1] = Param::List(replacement.clone());
                        if promote {
                            *name = "ADVANCED_BREP_SHAPE_REPRESENTATION".into();
                        }
                    }
                }
                builder.changes.insert(entity, value);
            }
        }
    }
    Ok(Rebuilt {
        changes: builder.changes,
        body_roots,
        checks: uv.into_checks(),
    })
}

pub(super) fn standalone_frame(
    import: &super::TolerantImport,
    changes: &mut Graph,
    name: &str,
    roots: &[u64],
    dec: &mut Decider,
) -> Result<(u64, u64), Error> {
    let parsed = &import.parsed;
    if roots.is_empty() {
        return Err(invalid(
            "import.tolerant-broken-topology",
            "selected body has no reconstructed solid root",
        ));
    }
    let next = parsed
        .entities()
        .chain(changes.keys().copied())
        .max()
        .unwrap_or(0)
        .checked_add(1)
        .ok_or_else(|| {
            invalid(
                "import.tolerant-broken-reference",
                "STEP entity index overflow",
            )
        })?;
    let mut builder = Builder {
        parsed,
        changes: std::mem::take(changes),
        next,
    };
    let mut context = None;
    let mut units = Vec::new();
    for entity in parsed.entities() {
        dec.charge_work(1)?;
        let kinds = parsed.entity_types(entity)?;
        if kinds.contains(&"GEOMETRIC_REPRESENTATION_CONTEXT") {
            let candidate = parsed.representation_context(entity)?;
            if candidate.dimension == Some(3) && !candidate.units.is_empty() {
                let units = parsed.context_units(entity, dec)?;
                if units.length_mm.as_ref() == Some(&import.source.mm_per_unit)
                    && super::source_angles(std::slice::from_ref(&units))? == import.carriers.angles
                {
                    context = Some(entity);
                    break;
                }
            }
        }
        if kinds.iter().any(|kind| {
            matches!(
                *kind,
                "LENGTH_UNIT" | "PLANE_ANGLE_UNIT" | "SOLID_ANGLE_UNIT"
            )
        }) {
            units.push(entity);
        }
    }
    let context = if let Some(context) = context {
        context
    } else {
        if units.is_empty() {
            let unit = builder.complex(vec![
                ("LENGTH_UNIT".into(), vec![]),
                ("NAMED_UNIT".into(), vec![Param::Derived]),
                (
                    "SI_UNIT".into(),
                    vec![Param::Enum("MILLI".into()), Param::Enum("METRE".into())],
                ),
            ])?;
            units.push(unit);
            let unit = builder.complex(vec![
                ("NAMED_UNIT".into(), vec![Param::Derived]),
                ("PLANE_ANGLE_UNIT".into(), vec![]),
                (
                    "SI_UNIT".into(),
                    vec![Param::Unset, Param::Enum("RADIAN".into())],
                ),
            ])?;
            units.push(unit);
        }
        builder.complex(vec![
            (
                "GEOMETRIC_REPRESENTATION_CONTEXT".into(),
                vec![Param::Number("3".into())],
            ),
            (
                "GLOBAL_UNIT_ASSIGNED_CONTEXT".into(),
                vec![references(units)],
            ),
            ("REPRESENTATION_CONTEXT".into(), vec![text(""), text("")]),
        ])?
    };
    let application = builder.add("APPLICATION_CONTEXT", vec![text("automotive_design")])?;
    let product_context = builder.add(
        "PRODUCT_CONTEXT",
        vec![text(""), reference_to(application), text("mechanical")],
    )?;
    let product = builder.add(
        "PRODUCT",
        vec![
            text(name),
            text(name),
            text("tolerant body-local geometry"),
            references([product_context]),
        ],
    )?;
    let formation = builder.add(
        "PRODUCT_DEFINITION_FORMATION",
        vec![text(""), text(""), reference_to(product)],
    )?;
    let definition_context = builder.add(
        "PRODUCT_DEFINITION_CONTEXT",
        vec![
            text("part definition"),
            reference_to(application),
            text("design"),
        ],
    )?;
    let definition = builder.add(
        "PRODUCT_DEFINITION",
        vec![
            text("design"),
            text(""),
            reference_to(formation),
            reference_to(definition_context),
        ],
    )?;
    let shape = builder.add(
        "PRODUCT_DEFINITION_SHAPE",
        vec![text(""), text(""), reference_to(definition)],
    )?;
    let representation = builder.add(
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
        vec![
            text(name),
            references(roots.iter().copied()),
            reference_to(context),
        ],
    )?;
    let root = builder.add(
        "SHAPE_DEFINITION_REPRESENTATION",
        vec![reference_to(shape), reference_to(representation)],
    )?;
    *changes = builder.changes;
    Ok((root, representation))
}
