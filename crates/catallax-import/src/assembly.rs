//! Read the AP242 occurrence relationship used by the STEP assembly writer
//! and OpenCASCADE XDE. Parts stay in definition coordinates.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational};
use catallax_shapes::{Pose, RVector3, Rotation};
use catallax_step::assembly::{Assembly, Colour, Occurrence, Product, ProductContent};
use catallax_topology::FaceStyle;

use crate::{
    ImportRefusal, StepFile, StepPmi,
    part21::{Graph, Param, parse},
    pmi::read_assembly_pmi,
    recognize::{number, read_graph, source_length_scale, source_placement, unit_millimetres},
};

mod exchange;
mod place;
pub(crate) mod tree;

pub(crate) use exchange::{encode, lists_items};
pub(crate) use place::Place;
pub(crate) use tree::Tree;

pub use exchange::{
    PartFace, StepAssembly, StepComponent, StepContent, StepDefinition, StepProblem,
    compose_step_assembly, compose_step_assembly_with_notes, split_step_assembly,
};

/// A product's recognized source geometry and metadata. The original STEP
/// entity keys tie PMI to its faces and can be passed to the part builder.
#[derive(Clone, Debug)]
pub struct Part {
    /// Geometry in product-local coordinates.
    pub geometry: StepFile,
    /// Uniform surface colour inherited by occurrences of this part.
    pub colour: Option<Colour>,
    /// Semantic PMI owned by this product.
    pub pmi: StepPmi,
}

#[derive(Clone, Copy)]
struct Representation {
    shape: u64,
    representation: u64,
}

/// Reads one rooted assembly. Rigid placement matrices are recovered from
/// STEP frames and converted into millimetres. Unsupported shapes or layouts
/// refuse instead of dropping geometry or returning a flattened assembly.
pub fn read_step_assembly(
    bytes: &[u8],
    dec: &mut Decider,
) -> Result<Assembly<Part>, ImportRefusal> {
    let source = crate::geometry_source::ParsedStep::from_graph(parse(bytes)?);
    // Each part once, where its own file has it, with every face marked as it lies.
    let source = source.settled(None, dec)?;
    let graph = source.source_graph();
    dec.charge_work(graph.len() as u64)
        .map_err(crate::recognize::source_error)?;
    let scale = source_length_scale(graph, dec)?;

    let (leaf_relationships, relationship_error) = RepresentationLinks::read(graph);
    if let Some(error) = relationship_error {
        return Err(error);
    }
    let tree = tree::Tree::read(&source, dec);
    let mut representations = BTreeMap::new();
    for (&id, definition) in &tree.definitions {
        match definition.shapes.as_slice() {
            [] => {}
            &[(_, shape, representation)] => {
                representations.insert(
                    id,
                    Representation {
                        shape,
                        representation,
                    },
                );
            }
            _ => {
                return Err(invalid(format!(
                    "product #{id} has multiple representations"
                )));
            }
        }
    }
    let mut styles = BTreeMap::<u64, Vec<u64>>::new();
    for (&id, entry) in graph {
        if entry.type_name() == "STYLED_ITEM" {
            let fields = fields(graph, id, "STYLED_ITEM")?;
            styles
                .entry(reference(fields, 2)?)
                .or_default()
                .extend(references(fields, 1)?);
        }
    }

    let indices: BTreeMap<_, _> = representations
        .keys()
        .enumerate()
        .map(|(i, &id)| (id, i))
        .collect();
    let representation_ids: BTreeSet<_> = representations
        .values()
        .flat_map(|rep| leaf_relationships.related(rep.representation))
        .collect();
    let mut representation_items = BTreeMap::new();
    for id in representation_ids {
        let (frames, geometry): (BTreeSet<_>, BTreeSet<_>) = items(graph, id)?
            .into_iter()
            .filter(|item| !tree.mapped.contains(item))
            .partition(|item| is_frame(graph, *item));
        representation_items.insert(id, (frames, geometry));
    }
    let mut child_definitions = BTreeSet::new();
    let mut children = BTreeMap::<u64, Vec<Occurrence>>::new();
    for usage in &tree.usages {
        let id = usage.entity;
        for definition in [usage.parent, usage.child] {
            if !representations.contains_key(&definition) {
                return Err(invalid(format!(
                    "missing representation for product #{definition}"
                )));
            }
        }
        let placement = usage
            .placement
            .and_then(|placement| placement.ok_or("has no transform"))
            .map_err(|reason| invalid(format!("occurrence #{id} {reason}")))?;
        if !placement.listed {
            return Err(invalid(format!(
                "occurrence #{id} uses frames outside its representations"
            )));
        }
        let mut pose = |frame: tree::Frame| {
            let scale = representation_scale(graph, frame.representation).unwrap_or(scale.clone());
            let placement = source_placement(graph, frame.item, &scale, dec)?;
            let vector = |[x, y, z]: crate::Vec3| RVector3::new(x, y, z);
            let rotation = Rotation::from_frame(
                &vector(placement.axis).to_real(),
                &vector(placement.ref_dir).to_real(),
                dec,
            )
            .map_err(crate::recognize::source_error)?;
            Ok::<_, ImportRefusal>(Pose::from_rational(rotation, vector(placement.origin)))
        };
        let second = pose(placement.second)?;
        let motion = match placement.first {
            Some(first) => pose(first)?.inverse().then(&second),
            None => second,
        };
        children.entry(usage.parent).or_default().push(Occurrence {
            name: usage
                .name
                .clone()
                .ok_or_else(|| invalid(format!("occurrence #{id} has no name")))?,
            product: indices[&usage.child],
            pose: if placement.inverted {
                motion.inverse()
            } else {
                motion
            },
        });
        child_definitions.insert(usage.child);
    }
    let roots: Vec<_> = representations
        .keys()
        .filter(|id| !child_definitions.contains(id))
        .collect();
    let [root] = roots.as_slice() else {
        return Err(invalid("expected a single assembly root"));
    };
    let root = indices[root];
    let leaf_shapes = representations
        .iter()
        .filter(|(definition, _)| !children.contains_key(definition))
        .map(|(&definition, rep)| (rep.shape, definition))
        .collect();
    let mut pmi = read_assembly_pmi(graph, &leaf_shapes)?;
    let mut products = Vec::new();
    for (&id, rep) in &representations {
        let name = tree.definitions[&id]
            .name
            .clone()
            .ok_or_else(|| invalid(format!("product #{id} has no name")))?;
        let related: Vec<_> = leaf_relationships.related(rep.representation).collect();
        let content = if let Some(children) = children.remove(&id) {
            for representation in related {
                if !representation_items[&representation].1.is_empty() {
                    return Err(invalid(format!(
                        "assembly #{id} also contains direct geometry"
                    )));
                }
            }
            ProductContent::Assembly(children)
        } else {
            let mut local = Graph::new();
            let geometry_items = related
                .iter()
                .flat_map(|representation| representation_items[representation].1.iter().copied())
                .collect::<BTreeSet<_>>();
            for &item in &geometry_items {
                let entity = graph
                    .get(&item)
                    .ok_or_else(|| invalid(format!("missing representation item #{item}")))?;
                if entity.type_name() != "MANIFOLD_SOLID_BREP" {
                    return Err(ImportRefusal::Unsupported {
                        entity: format!("#{item}"),
                        type_name: entity.type_name().into(),
                        refusal: None,
                    });
                }
            }
            let mut pending = related;
            while let Some(entity) = pending.pop() {
                if local.contains_key(&entity) {
                    continue;
                }
                let entry = graph
                    .get(&entity)
                    .ok_or_else(|| invalid(format!("missing entity #{entity}")))?;
                for (_, params) in &entry.parts {
                    collect_refs(params, &mut pending);
                }
                local.insert(entity, entry.clone());
            }
            let geometry = source.noted(read_graph(&local, dec)?);
            if geometry.solids.is_empty()
                || geometry.solids.len() != geometry_items.len()
                || !geometry.surface_models.is_empty()
            {
                return Err(invalid(format!(
                    "part #{id} has unsupported representation items"
                )));
            }
            let colour = part_colour(graph, &styles, &geometry_items)?;
            let pmi = pmi.remove(&rep.shape).expect("indexed leaf PMI");
            let faces: BTreeSet<_> = geometry
                .named_faces()
                .map(|(_, face)| face.name.as_str())
                .collect();
            for item in &pmi.pmi.items {
                if item
                    .kind
                    .faces()
                    .into_iter()
                    .any(|face| !faces.contains(face.as_str()))
                {
                    return Err(invalid(format!(
                        "PMI item {:?} references a face outside product #{id}",
                        item.id
                    )));
                }
            }
            ProductContent::Part(Part {
                geometry,
                colour,
                pmi,
            })
        };
        products.push(Product { name, content });
    }
    let assembly = Assembly { root, products };
    assembly.validate().map_err(|r| invalid(r.detail))?;
    Ok(assembly)
}

fn invalid(detail: impl Into<String>) -> ImportRefusal {
    ImportRefusal::Malformed {
        detail: detail.into(),
    }
}

fn fields<'a>(graph: &'a Graph, id: u64, kind: &str) -> Result<&'a [Param], ImportRefusal> {
    graph
        .get(&id)
        .and_then(|e| e.part(kind))
        .ok_or_else(|| invalid(format!("expected {kind} at #{id}")))
}

fn reference(fields: &[Param], index: usize) -> Result<u64, ImportRefusal> {
    match fields.get(index) {
        Some(Param::Ref(id)) => Ok(*id),
        _ => Err(invalid(format!(
            "expected reference at parameter {}",
            index + 1
        ))),
    }
}

fn references(fields: &[Param], index: usize) -> Result<Vec<u64>, ImportRefusal> {
    let Some(Param::List(list)) = fields.get(index) else {
        return Err(invalid(format!(
            "expected a list at parameter {}",
            index + 1
        )));
    };
    (0..list.len()).map(|i| reference(list, i)).collect()
}

fn collect_refs(fields: &[Param], out: &mut Vec<u64>) {
    for field in fields {
        match field {
            Param::Ref(id) => out.push(*id),
            value => {
                if let Some(list) = value.inner() {
                    collect_refs(list, out);
                }
            }
        }
    }
}

/// Millimetres in one length unit of a representation's own context.
fn representation_scale(graph: &Graph, representation: u64) -> Option<Rational> {
    let (_, context) = tree::representation(graph, representation)?;
    let units = graph.get(&context)?.part("GLOBAL_UNIT_ASSIGNED_CONTEXT")?;
    let Some(Param::List(units)) = units.last() else {
        return None;
    };
    units.iter().filter_map(tree::as_ref).find_map(|unit| {
        graph.get(&unit)?.part("LENGTH_UNIT")?;
        unit_millimetres(graph, unit, 0).ok()
    })
}

pub(crate) struct RepresentationLinks {
    links: BTreeMap<u64, BTreeSet<u64>>,
    owners: BTreeMap<u64, BTreeSet<u64>>,
    /// The representations a mapped item or a transformation puts in one or it in
    /// them.
    apart: BTreeMap<u64, BTreeSet<u64>>,
}

impl RepresentationLinks {
    pub(crate) fn read(graph: &Graph) -> (Self, Option<ImportRefusal>) {
        let mut links = BTreeMap::<u64, BTreeSet<u64>>::new();
        let mut owners = BTreeMap::<u64, BTreeSet<u64>>::new();
        for entry in graph.values() {
            if let Some([Param::Ref(shape), Param::Ref(representation)]) =
                entry.part("SHAPE_DEFINITION_REPRESENTATION")
                && let Some(fields) = graph
                    .get(shape)
                    .and_then(|e| e.part("PRODUCT_DEFINITION_SHAPE"))
                && let Ok(product) = reference(fields, 2)
                && graph
                    .get(&product)
                    .is_some_and(|e| e.part("PRODUCT_DEFINITION").is_some())
            {
                owners.entry(*representation).or_default().insert(*shape);
            }
        }
        // One a usage names says where a part is used, not that two shapes are one.
        let used: BTreeSet<u64> = graph
            .values()
            .filter_map(|entry| {
                let usage = entry.part("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")?;
                reference(usage, 0).ok()
            })
            .collect();
        // Nor are two shapes one where a mapped item or a transformation puts
        // one of them in the other.
        let mut apart = BTreeMap::<u64, BTreeSet<u64>>::new();
        let mut part = |a: u64, b: u64| {
            apart.entry(a).or_default().insert(b);
            apart.entry(b).or_default().insert(a);
        };
        for (&id, entry) in graph {
            if entry
                .part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
                .is_some()
                && let Some((a, b, _)) = tree::related(graph, id)
            {
                part(a, b);
            }
        }
        if graph
            .values()
            .any(|entry| entry.part("MAPPED_ITEM").is_some())
        {
            for &using in graph.keys() {
                let items = tree::representation(graph, using).map_or_else(Vec::new, |r| r.0);
                for inner in items
                    .into_iter()
                    .filter_map(|item| tree::mapped_item(graph, using, item))
                {
                    part(using, inner.child);
                }
            }
        }
        let mut error = None;
        for (id, entry) in graph {
            if used.contains(id)
                || entry.part("SHAPE_REPRESENTATION_RELATIONSHIP").is_none()
                || entry
                    .part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
                    .is_some()
            {
                continue;
            }
            let relation = entry
                .part("REPRESENTATION_RELATIONSHIP")
                .unwrap_or(&entry.parts[0].1);
            match reference(relation, 2).and_then(|a| Ok((a, reference(relation, 3)?))) {
                Ok((a, b)) if apart.get(&a).is_some_and(|apart| apart.contains(&b)) => {}
                Ok((a, b)) => {
                    if let (Some(a_owners), Some(b_owners)) = (owners.get(&a), owners.get(&b))
                        && a_owners != b_owners
                    {
                        for (frame, solid) in [(a, b), (b, a)] {
                            if items(graph, frame).is_ok_and(|items| {
                                !items.is_empty()
                                    && items.into_iter().all(|item| is_frame(graph, item))
                            }) && items(graph, solid).is_ok_and(|items| {
                                items.into_iter().any(|item| {
                                    graph.get(&item).is_some_and(|entity| {
                                        matches!(
                                            entity.type_name(),
                                            "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
                                        )
                                    })
                                })
                            }) {
                                links.entry(frame).or_default().insert(solid);
                            }
                        }
                        continue;
                    }
                    links.entry(a).or_default().insert(b);
                    links.entry(b).or_default().insert(a);
                }
                Err(reason) => {
                    error.get_or_insert(reason);
                }
            }
        }
        let links = Self {
            links,
            owners,
            apart,
        };
        (links, error)
    }

    pub(crate) fn reaches_outside(&self, owner: u64, selected: &BTreeSet<u64>) -> bool {
        selected.iter().any(|id| {
            self.links.get(id).into_iter().flatten().any(|related| {
                !selected.contains(related)
                    && self
                        .owners
                        .get(related)
                        .is_none_or(|owners| owners.contains(&owner))
            })
        })
    }

    pub(crate) fn related(&self, root: u64) -> impl Iterator<Item = u64> + '_ {
        std::iter::once(root).chain(self.links.get(&root).into_iter().flatten().copied())
    }

    /// The representations that place this one or that it places.
    pub(crate) fn apart(&self, id: u64) -> impl Iterator<Item = u64> + '_ {
        self.apart.get(&id).into_iter().flatten().copied()
    }

    /// The representation and all that belong with it, directly or through others.
    pub(crate) fn all_related(&self, root: u64) -> Vec<u64> {
        let mut found = vec![root];
        let mut next = 0;
        while let Some(&id) = found.get(next) {
            next += 1;
            for other in self.related(id) {
                if !found.contains(&other) {
                    found.push(other);
                }
            }
        }
        found
    }
}

fn items(graph: &Graph, representation: u64) -> Result<Vec<u64>, ImportRefusal> {
    let entity = graph
        .get(&representation)
        .ok_or_else(|| invalid(format!("missing representation #{representation}")))?;
    if !matches!(
        entity.type_name(),
        "SHAPE_REPRESENTATION" | "ADVANCED_BREP_SHAPE_REPRESENTATION"
    ) {
        return Err(invalid(format!(
            "unsupported representation #{representation}"
        )));
    }
    references(&entity.parts[0].1, 1)
}

fn is_frame(graph: &Graph, id: u64) -> bool {
    graph
        .get(&id)
        .is_some_and(|entity| entity.part("AXIS2_PLACEMENT_3D").is_some())
}

fn part_colour(
    graph: &Graph,
    styles: &BTreeMap<u64, Vec<u64>>,
    solids: &BTreeSet<u64>,
) -> Result<Option<Colour>, ImportRefusal> {
    let mut colours = BTreeSet::new();
    for solid in solids {
        let assignments = styles.get(solid).map_or(&[][..], Vec::as_slice);
        let ([positive, negative], has_one_sided_style) = side_colours(graph, assignments)?;
        if positive != negative || (has_one_sided_style && positive.is_none()) {
            return Err(invalid("a part colour must resolve equally on both sides"));
        }
        colours.insert(positive);
    }
    if colours.len() > 1 {
        return Err(invalid("bodies of one product have different colours"));
    }
    Ok(colours.pop_first().flatten())
}

/// The colours that presentation style assignments give the positive and
/// negative sides of one item, and whether any style names only one side.
fn side_colours(
    graph: &Graph,
    assignments: &[u64],
) -> Result<([Option<Colour>; 2], bool), ImportRefusal> {
    let mut side_colours = [None, None];
    let mut has_one_sided_style = false;
    for assignment in assignments {
        let fields = fields(graph, *assignment, "PRESENTATION_STYLE_ASSIGNMENT")?;
        for style in references(fields, 0)? {
            let Some(usage) = graph
                .get(&style)
                .and_then(|entry| entry.part("SURFACE_STYLE_USAGE"))
            else {
                continue;
            };
            let sides: &[usize] = match usage.first() {
                Some(Param::Enum(side)) if side == "BOTH" => &[0, 1],
                Some(Param::Enum(side)) if side == "POSITIVE" => &[0],
                Some(Param::Enum(side)) if side == "NEGATIVE" => &[1],
                _ => return Err(invalid("unknown surface style side")),
            };
            has_one_sided_style |= sides.len() == 1;
            let side = reference(usage, 1)?;
            for fill in references(self::fields(graph, side, "SURFACE_SIDE_STYLE")?, 1)? {
                let Some(fill) = graph
                    .get(&fill)
                    .and_then(|entry| entry.part("SURFACE_STYLE_FILL_AREA"))
                else {
                    continue;
                };
                let area = reference(fill, 0)?;
                for paint in references(self::fields(graph, area, "FILL_AREA_STYLE")?, 1)? {
                    let Some(paint) = graph
                        .get(&paint)
                        .and_then(|entry| entry.part("FILL_AREA_STYLE_COLOUR"))
                    else {
                        continue;
                    };
                    let rgb = reference(paint, 1)?;
                    let args = self::fields(graph, rgb, "COLOUR_RGB")?;
                    let read = |i| {
                        let q = args
                            .get(i)
                            .ok_or_else(|| invalid("expected an RGB channel"))
                            .and_then(number)?;
                        if q < Rational::zero() || q > Rational::one() {
                            return Err(invalid("RGB channels must be between zero and one"));
                        }
                        Ok(q)
                    };
                    let current = [read(1)?, read(2)?, read(3)?];
                    for &side in sides {
                        let colour = &mut side_colours[side];
                        if colour.as_ref().is_some_and(|previous| previous != &current) {
                            return Err(invalid("one side of an item has conflicting colours"));
                        }
                        *colour = Some(current.clone());
                    }
                }
            }
        }
    }
    Ok((side_colours, has_one_sided_style))
}

/// Face colours and layers of a STEP file, keyed by face entity name such as
/// `"#17"`, as [`crate::read_step`] names faces. A colour comes from a
/// `STYLED_ITEM` or `OVER_RIDING_STYLED_ITEM` on the face, the later one in
/// file order winning; a layer from a `PRESENTATION_LAYER_ASSIGNMENT` that
/// lists the face. Colours of shells, solids and parts are not given to
/// faces here; [`read_step_assembly`] reads part colours.
pub fn read_step_styles(bytes: &[u8]) -> Result<BTreeMap<String, FaceStyle>, ImportRefusal> {
    let source = crate::geometry_source::ParsedStep::from_graph(parse(bytes)?);
    let source = source.assembled(None, false, &mut Decider::default())?;
    let graph = source.source_graph();
    let mut styled = BTreeMap::<u64, Vec<u64>>::new();
    let mut layers = BTreeMap::<u64, String>::new();
    for (&id, entry) in graph {
        let kind = entry.type_name();
        if kind == "STYLED_ITEM" || kind == "OVER_RIDING_STYLED_ITEM" {
            let fields = fields(graph, id, kind)?;
            // A later styling of the same item replaces an earlier one.
            styled.insert(reference(fields, 2)?, references(fields, 1)?);
        } else if kind == "PRESENTATION_LAYER_ASSIGNMENT" {
            let fields = fields(graph, id, kind)?;
            let Some(Param::Str(name)) = fields.first() else {
                return Err(invalid("a layer assignment needs a name"));
            };
            for item in references(fields, 2)? {
                layers.insert(item, name.to_string());
            }
        }
    }
    let mut out = BTreeMap::new();
    for (&id, entry) in graph {
        if entry.part("ADVANCED_FACE").is_none() && entry.part("FACE_SURFACE").is_none() {
            continue;
        }
        let colour = match styled.get(&id) {
            Some(assignments) => {
                let ([positive, negative], _) = side_colours(graph, assignments)?;
                if positive != negative {
                    return Err(invalid(format!(
                        "the colour of face #{id} differs between its sides"
                    )));
                }
                positive
            }
            None => None,
        };
        let style = FaceStyle {
            colour,
            layer: layers.get(&id).cloned(),
        };
        if style != FaceStyle::default() {
            out.insert(format!("#{id}"), style);
        }
    }
    Ok(out)
}
