//! STEP assemblies in the shape an assembly document holds: definitions placed
//! by components, each part with a STEP file of its own.
//!
//! Splitting does not read any geometry. A part's file holds its product, its
//! shape and everything attached to it, under the source file's entity names,
//! so the ordinary part importer reads it as it reads any single-part file.
//! Composing is the reverse: it takes single-part files from any writer and
//! places them.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

use catallax_numbers::{Decider, Rational, Refusal};

use super::place::{Place, quaternion};
use super::tree::{self, Tree, arg, as_ref, representation};
use super::{representation_scale, side_colours};
use crate::geometry_source::{ParsedStep, write_instance};
use crate::part21::{Entity, Graph, Param, parse_document};
use crate::recognize::{number, source_length_scale};
use crate::{ImportRefusal, pmi::assembly_name};
use catallax_step::pmi::Pmi;
use catallax_step::{PlacedFace, ProductEntities, product_pmi_data};

/// A product structure. A file holding one part has that part as its root.
#[derive(Clone, Debug, PartialEq)]
pub struct StepAssembly {
    /// Index of the top definition.
    pub root: usize,
    /// Every part and assembly, each once however often it is placed.
    pub definitions: Vec<StepDefinition>,
    /// What was left out of the structure, and why.
    pub problems: Vec<StepProblem>,
}

/// One part or assembly.
#[derive(Clone, Debug, PartialEq)]
pub struct StepDefinition {
    /// The product name.
    pub name: String,
    /// The product id, which CAD systems use for the part number.
    pub part_number: String,
    /// A part's geometry or an assembly's components.
    pub content: StepContent,
    /// The `PRODUCT_DEFINITION` of the split file this came from, which
    /// [`crate::read_step_pmi_of`] takes. `None` for one the split made, and
    /// not read by [`compose_step_assembly`].
    pub product: Option<u64>,
}

/// A face of one of the parts being composed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct PartFace {
    /// The part's index in [`StepAssembly::definitions`].
    pub definition: usize,
    /// The face's entity number in that part's file.
    pub face: u64,
}

/// What a definition holds.
#[derive(Clone, Debug, PartialEq)]
pub enum StepContent {
    /// A part.
    Part {
        /// A STEP file holding this part alone, in its own coordinates.
        step: Vec<u8>,
        /// The part's one surface colour, as sRGB channels from 0 to 1. Face
        /// colours stay in `step`.
        colour: Option<[f64; 3]>,
    },
    /// An assembly.
    Assembly(Vec<StepComponent>),
}

/// One placed instance of a definition.
#[derive(Clone, Debug, PartialEq)]
pub struct StepComponent {
    /// The instance name.
    pub name: String,
    /// Index of the placed definition.
    pub definition: usize,
    /// Position in the parent assembly, in millimetres.
    pub translation_mm: [f64; 3],
    /// Unit quaternion `[x, y, z, w]`, applied before the translation.
    pub rotation: [f64; 4],
}

/// Something the structure could not keep.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepProblem {
    /// The instance or part concerned.
    pub name: String,
    /// What happened to it, for people.
    pub reason: String,
}

pub(super) const AXES: &str = "AXIS2_PLACEMENT_3D";
const USAGE: &str = "NEXT_ASSEMBLY_USAGE_OCCURRENCE";
/// How far a frame's numbers may be from an identity's and still be one.
const RIGID: f64 = 1e-9;

type Vector = [f64; 3];

/// A rigid motion, `x -> columns * x + origin`.
#[derive(Clone, Copy)]
struct Motion {
    columns: [Vector; 3],
    origin: Vector,
}

impl Motion {
    const IDENTITY: Self = Self {
        columns: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        origin: [0.; 3],
    };

    fn from_quaternion([x, y, z, w]: [f64; 4]) -> Option<Self> {
        let norm = x * x + y * y + z * z + w * w;
        if !(norm.is_finite() && norm > 1e-12) {
            return None;
        }
        let s = 2. / norm;
        Some(Self {
            columns: [
                [
                    1. - s * (y * y + z * z),
                    s * (x * y + z * w),
                    s * (x * z - y * w),
                ],
                [
                    s * (x * y - z * w),
                    1. - s * (x * x + z * z),
                    s * (y * z + x * w),
                ],
                [
                    s * (x * z + y * w),
                    s * (y * z - x * w),
                    1. - s * (x * x + y * y),
                ],
            ]
            .map(|column| column.map(clean)),
            origin: [0.; 3],
        })
    }
}

/// Drops the rounding noise of a value that is zero.
fn clean(v: f64) -> f64 {
    if v.abs() < 1e-15 { 0. } else { v }
}

/// The unit quaternion `[x, y, z, w]` and the shift of a rigid place.
fn pose(place: &Place) -> ([f64; 4], [f64; 3]) {
    let (columns, shift) = place.to_doubles();
    let [w, x, y, z] = quaternion(&columns);
    ([x, y, z, w].map(clean), shift.map(clean))
}

/// The millimetres to a unit of each representation.
fn unit_of(graph: &Graph, fallback: &Rational) -> impl Fn(u64) -> Rational {
    move |id| representation_scale(graph, id).unwrap_or_else(|| fallback.clone())
}

fn is_solid_or_surface(entity: &Entity) -> bool {
    entity.parts.iter().any(|(kind, _)| {
        matches!(
            kind.as_str(),
            "MANIFOLD_SOLID_BREP"
                | "BREP_WITH_VOIDS"
                | "FACETED_BREP"
                | "SHELL_BASED_SURFACE_MODEL"
                | "FACE_BASED_SURFACE_MODEL"
        )
    })
}

/// The geometry items of a definition: what its representations hold besides
/// placement frames, placed children and what another definition places.
fn geometry(graph: &Graph, tree: &Tree, definition: u64) -> BTreeSet<u64> {
    let idle = tree.idle.get(&definition);
    tree.within(graph, definition)
        .into_iter()
        .filter_map(|id| representation(graph, id))
        .flat_map(|(items, _)| items)
        .filter(|item| {
            !tree.mapped.contains(item)
                && !idle.is_some_and(|idle| idle.contains(item))
                && graph.get(item).is_some_and(|e| e.part(AXES).is_none())
        })
        .collect()
}

fn refs(params: &[Param], out: &mut Vec<u64>) {
    for param in params {
        match param {
            Param::Ref(id) => out.push(*id),
            value => {
                if let Some(list) = value.inner() {
                    refs(list, out);
                }
            }
        }
    }
}

fn entity_refs(entity: &Entity) -> Vec<u64> {
    let mut out = Vec::new();
    for (_, params) in &entity.parts {
        refs(params, &mut out);
    }
    out
}

/// Entities that many parts use, so what else uses them says nothing about one
/// part.
fn is_shared(kind: &str) -> bool {
    kind.contains("CONTEXT")
        || kind.ends_with("_UNIT")
        || matches!(
            kind,
            "CARTESIAN_POINT"
                | "DIRECTION"
                | "VECTOR"
                | "AXIS2_PLACEMENT_3D"
                | "COLOUR_RGB"
                | "DRAUGHTING_PRE_DEFINED_COLOUR"
                | "FILL_AREA_STYLE_COLOUR"
                | "FILL_AREA_STYLE"
                | "SURFACE_STYLE_FILL_AREA"
                | "SURFACE_SIDE_STYLE"
                | "SURFACE_STYLE_USAGE"
                | "PRESENTATION_STYLE_ASSIGNMENT"
        )
}

/// Entities that place one definition in another.
fn places(entity: &Entity) -> bool {
    entity.parts.iter().any(|(kind, _)| {
        matches!(
            kind.as_str(),
            USAGE
                | "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
                | "MAPPED_ITEM"
                | "REPRESENTATION_MAP"
                | "ITEM_DEFINED_TRANSFORMATION"
                | "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
        )
    })
}

/// Records that list styled or layered items. A writer may make one for every
/// part at once.
pub(crate) fn lists_items(entity: &Entity) -> bool {
    entity.parts.iter().any(|(kind, _)| {
        matches!(
            kind.as_str(),
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION"
                | "MECHANICAL_DESIGN_SHADED_PRESENTATION_REPRESENTATION"
                | "DRAUGHTING_MODEL"
                | "PRESENTATION_LAYER_ASSIGNMENT"
                | "INVISIBILITY"
        )
    })
}

/// The geometry items and everything they are made of, short of the entities
/// that parts share.
fn under_geometry(graph: &Graph, tree: &Tree, definition: u64) -> BTreeSet<u64> {
    let mut found = geometry(graph, tree, definition);
    let mut pending: Vec<u64> = found.iter().copied().collect();
    while let Some(id) = pending.pop() {
        let Some(entity) = graph.get(&id) else {
            continue;
        };
        for used in entity_refs(entity) {
            let own = !tree.mapped.contains(&used)
                && graph.get(&used).is_some_and(|e| !is_shared(e.type_name()));
            if own && found.insert(used) {
                pending.push(used);
            }
        }
    }
    found
}

struct Splitter<'a> {
    graph: &'a Graph,
    tree: &'a Tree,
    header: &'a str,
    users: BTreeMap<u64, Vec<u64>>,
    styles: BTreeMap<u64, Vec<u64>>,
    /// Records every part file needs.
    protocols: Vec<u64>,
    /// Entities that belong to particular definitions, with those definitions.
    /// Two can share one solid.
    owned: BTreeMap<u64, BTreeSet<u64>>,
}

impl<'a> Splitter<'a> {
    fn new(
        graph: &'a Graph,
        tree: &'a Tree,
        header: &'a str,
        dec: &mut Decider,
    ) -> Result<Self, ImportRefusal> {
        let mut users = BTreeMap::<u64, Vec<u64>>::new();
        for (&id, entity) in graph {
            for used in entity_refs(entity) {
                users.entry(used).or_default().push(id);
            }
        }
        let mut owned = BTreeMap::<u64, BTreeSet<u64>>::new();
        for (&id, definition) in &tree.definitions {
            let formation = arg(graph, id, "PRODUCT_DEFINITION", 2);
            let product = formation.and_then(|f| graph.get(&f)?.parts[0].1.get(2).and_then(as_ref));
            let inside = under_geometry(graph, tree, id);
            dec.charge_work(inside.len() as u64 + 1)
                .map_err(crate::recognize::source_error)?;
            let entities = [id]
                .into_iter()
                .chain(formation)
                .chain(product)
                .chain(definition.shapes.iter().map(|shape| shape.1))
                .chain(tree.within(graph, id))
                .chain(inside);
            for entity in entities {
                owned.entry(entity).or_default().insert(id);
            }
        }
        let protocols = graph
            .iter()
            .filter(|(_, e)| e.part("APPLICATION_PROTOCOL_DEFINITION").is_some())
            .map(|(&id, _)| id)
            .collect();
        Ok(Self {
            graph,
            tree,
            header,
            users,
            styles: styles(graph.values()),
            protocols,
            owned,
        })
    }

    /// The entities `from` reaches that `kept` does not hold, or nothing if
    /// they include another definition's entities. An `attached` entity, one
    /// found by what it refers to, also may not place anything.
    fn reach(
        &self,
        from: u64,
        definition: u64,
        kept: &BTreeSet<u64>,
        attached: bool,
    ) -> Option<BTreeSet<u64>> {
        let mut new = BTreeSet::new();
        let mut pending = vec![from];
        while let Some(id) = pending.pop() {
            if kept.contains(&id) || new.contains(&id) {
                continue;
            }
            let entity = self.graph.get(&id)?;
            let foreign = self
                .owned
                .get(&id)
                .is_some_and(|d| !d.contains(&definition));
            if foreign || attached && places(entity) {
                return None;
            }
            new.insert(id);
            // A representation names the children it shows; the part does not.
            let idle = self.tree.idle.get(&definition);
            pending.extend(entity_refs(entity).into_iter().filter(|used| {
                !self.tree.mapped.contains(used) && !idle.is_some_and(|idle| idle.contains(used))
            }));
        }
        Some(new)
    }

    /// The single-part file of one definition, mirrored or scaled by `shape`
    /// about its origin.
    fn part(&self, id: u64, shape: &Place, dec: &mut Decider) -> Result<Vec<u8>, ImportRefusal> {
        let definition = &self.tree.definitions[&id];
        let mut seeds: Vec<u64> = definition
            .shapes
            .iter()
            .flat_map(|&(link, shape, _)| [link, shape])
            .collect();
        seeds.extend(geometry(self.graph, self.tree, id));
        seeds.extend(&self.protocols);
        // Relationships that join this definition's own representations.
        let shapes = self.tree.within(self.graph, id);
        for shaped in &shapes {
            for &user in self.users.get(shaped).into_iter().flatten() {
                if self.graph[&user]
                    .part("SHAPE_REPRESENTATION_RELATIONSHIP")
                    .is_some()
                {
                    seeds.push(user);
                }
            }
        }
        let mut kept = BTreeSet::new();
        for seed in seeds {
            if let Some(new) = self.reach(seed, id, &kept, false) {
                kept.extend(new);
            }
        }
        // Whatever else is attached to the part only: colours, layers, notes
        // and manufacturing information.
        let mut pending: Vec<u64> = kept.iter().copied().collect();
        let mut refused = BTreeSet::new();
        // Lists that also cover other parts, to be cut to this part's entries.
        let mut trimmed = BTreeSet::new();
        while let Some(member) = pending.pop() {
            if is_shared(self.graph[&member].type_name()) {
                continue;
            }
            for &user in self.users.get(&member).into_iter().flatten() {
                if kept.contains(&user) || refused.contains(&user) {
                    continue;
                }
                match self.reach(user, id, &kept, true) {
                    Some(new) => {
                        pending.extend(new.iter().copied());
                        kept.extend(new);
                    }
                    None if lists_items(&self.graph[&user]) => {
                        trimmed.insert(user);
                        kept.insert(user);
                        pending.push(user);
                        // The list's context, which is named outside its items.
                        for (_, params) in &self.graph[&user].parts {
                            for used in params.iter().filter_map(as_ref) {
                                if let Some(new) = self.reach(used, id, &kept, true) {
                                    pending.extend(new.iter().copied());
                                    kept.extend(new);
                                }
                            }
                        }
                    }
                    None => {
                        refused.insert(user);
                    }
                }
            }
        }
        let listed: usize = trimmed
            .iter()
            .map(|list| entity_refs(&self.graph[list]).len())
            .sum();
        dec.charge_work((kept.len() + listed) as u64 + 1)
            .map_err(crate::recognize::source_error)?;
        let mut part = Graph::new();
        for &number in &kept {
            let mut entity = self.graph[&number].clone();
            let cut = trimmed.contains(&number);
            if cut || shapes.contains(&number) {
                for (_, params) in &mut entity.parts {
                    for param in params {
                        if let Param::List(items) = param {
                            items.retain(|item| {
                                as_ref(item).is_none_or(|i| {
                                    if cut {
                                        kept.contains(&i)
                                    } else {
                                        kept.contains(&i) && !self.tree.mapped.contains(&i)
                                    }
                                })
                            });
                        }
                    }
                }
            }
            part.insert(number, entity);
        }
        let mut header = self.header.to_owned();
        if !shape.is_identity() {
            part = ParsedStep::from_graph(part)
                .assembled(Some(shape), false, dec)?
                .into_graph();
            // The file's own says how closely its numbers fit, which no longer
            // describes these.
            if let Some((from, to)) = description(&header) {
                header.replace_range(from..to, "FILE_DESCRIPTION((''),'2;1')");
            }
        }
        let mut out = header;
        out.push_str("DATA;\n");
        for (&number, entity) in &part {
            write_instance(&mut out, number, entity);
        }
        out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        Ok(out.into_bytes())
    }
}

/// Where the header's `FILE_DESCRIPTION` is, short of its semicolon.
fn description(header: &str) -> Option<(usize, usize)> {
    let from = header.find("FILE_DESCRIPTION")?;
    let mut quoted = false;
    let to = header[from..].find(|c: char| {
        quoted ^= c == '\'';
        c == ';' && !quoted
    })?;
    Some((from, from + to))
}

/// The style assignments of each styled item among `entities`.
fn styles<'a>(entities: impl Iterator<Item = &'a Entity>) -> BTreeMap<u64, Vec<u64>> {
    let mut styles = BTreeMap::<u64, Vec<u64>>::new();
    for entity in entities {
        if let Some([_, Param::List(assignments), Param::Ref(item)]) = entity.part("STYLED_ITEM") {
            styles
                .entry(*item)
                .or_default()
                .extend(assignments.iter().filter_map(as_ref));
        }
    }
    styles
}

/// The one surface colour of a part's solids, or of all its faces.
fn part_colour(
    graph: &Graph,
    styles: &BTreeMap<u64, Vec<u64>>,
    items: &BTreeSet<u64>,
) -> Option<[f64; 3]> {
    let colour_of = |id: u64| {
        let ([positive, negative], _) = side_colours(graph, styles.get(&id)?).ok()?;
        positive.or(negative)
    };
    let one = |ids: Vec<u64>| {
        let mut colours = ids.into_iter().map(&colour_of);
        let first = colours.next()??;
        colours.all(|c| c.as_ref() == Some(&first)).then_some(first)
    };
    let solids: Vec<u64> = items
        .iter()
        .copied()
        .filter(|id| graph.get(id).is_some_and(is_solid_or_surface))
        .collect();
    let colour = one(solids.clone()).or_else(|| {
        let mut faces = Vec::new();
        let mut pending = solids;
        let mut seen = BTreeSet::new();
        while let Some(id) = pending.pop() {
            if !seen.insert(id) {
                continue;
            }
            let entity = graph.get(&id)?;
            if entity.part("ADVANCED_FACE").is_some() || entity.part("FACE_SURFACE").is_some() {
                faces.push(id);
            } else {
                pending.extend(entity_refs(entity));
            }
        }
        one(faces)
    })?;
    Some(colour.map(|channel| channel.to_f64_nearest()))
}

/// The header of a file, through its `ENDSEC;`.
fn header(bytes: &[u8]) -> Result<&str, ImportRefusal> {
    std::str::from_utf8(bytes)
        .ok()
        .and_then(|text| Some(&text[..text.find("ENDSEC;")? + "ENDSEC;".len()]))
        .ok_or_else(|| ImportRefusal::Malformed {
            detail: "the file has no header section".into(),
        })
}

fn text_or(value: &Option<String>, fallback: &str) -> String {
    value
        .as_deref()
        .filter(|v| !v.is_empty())
        .unwrap_or(fallback)
        .to_owned()
}

/// Splits a STEP file into its definitions and their placements.
///
/// Placements are rigid. A mirrored or scaled copy places a definition of its
/// own, whose geometry has the mirror or the scale in it. An occurrence whose
/// position cannot be read is left out and named in
/// [`StepAssembly::problems`], as is a part without geometry; the rest of the
/// structure is kept. A file without an
/// assembly is one part whose bytes are the file's own. Geometry is not read
/// here, so a part's file can still be refused by the part importer.
pub fn split_step_assembly(bytes: &[u8], dec: &mut Decider) -> Result<StepAssembly, ImportRefusal> {
    let source = ParsedStep::from_graph(parse_document(bytes)?.graph);
    let graph = source.source_graph();
    dec.charge_work(graph.len() as u64)
        .map_err(crate::recognize::source_error)?;
    let tree = Tree::read(&source, dec);
    let file_name = file_name(bytes);
    let shaped: Vec<u64> = tree
        .definitions
        .keys()
        .copied()
        .filter(|&id| !geometry(graph, &tree, id).is_empty())
        .collect();
    if tree.usages.is_empty() && shaped.len() <= 1 {
        let only = shaped.first();
        let definition = only.map(|id| &tree.definitions[id]);
        let number = text_or(&definition.and_then(|d| d.number.clone()), &file_name);
        let name = text_or(&definition.and_then(|d| d.name.clone()), &number);
        let items = only.map_or_else(
            || {
                graph
                    .iter()
                    .filter(|(_, e)| is_solid_or_surface(e))
                    .map(|(&id, _)| id)
                    .collect()
            },
            |&id| geometry(graph, &tree, id),
        );
        return Ok(StepAssembly {
            root: 0,
            definitions: vec![StepDefinition {
                product: only.copied(),
                part_number: text_or(&definition.and_then(|d| d.number.clone()), &name),
                name,
                content: StepContent::Part {
                    step: bytes.to_vec(),
                    colour: part_colour(graph, &styles(graph.values()), &items),
                },
            }],
            problems: Vec::new(),
        });
    }
    let fallback = source_length_scale(graph, dec).unwrap_or_else(|_| Rational::one());
    let splitter = Splitter::new(graph, &tree, header(bytes)?, dec)?;
    let mut children = BTreeMap::<u64, Vec<u64>>::new();
    for (index, usage) in tree.usages.iter().enumerate() {
        children.entry(usage.parent).or_default().push(index as u64);
    }
    let mut build = Build {
        source: &source,
        graph,
        tree: &tree,
        splitter,
        children,
        fallback,
        definitions: Vec::new(),
        problems: Vec::new(),
        done: BTreeMap::new(),
        open: BTreeSet::new(),
    };
    let mut tops = Vec::new();
    for id in tree.tops() {
        if (build.children.contains_key(&id) || shaped.contains(&id))
            && let Some(index) = build.definition(id, &Place::identity(), dec)?
        {
            tops.push(index);
        }
    }
    let root = match tops.as_slice() {
        [] => {
            let elsewhere = graph.values().any(|e| e.part("DOCUMENT_FILE").is_some());
            let detail = if elsewhere {
                "the parts of this assembly are in other files. Coming soon"
            } else {
                "the assembly holds no part that can be placed"
            };
            return Err(ImportRefusal::Malformed {
                detail: detail.into(),
            });
        }
        [root] => *root,
        _ => {
            let components = tops
                .iter()
                .map(|&definition| StepComponent {
                    name: build.definitions[definition].name.clone(),
                    definition,
                    translation_mm: [0.; 3],
                    rotation: [0., 0., 0., 1.],
                })
                .collect();
            build.definitions.push(StepDefinition {
                product: None,
                name: file_name.clone(),
                part_number: file_name,
                content: StepContent::Assembly(components),
            });
            build.definitions.len() - 1
        }
    };
    Ok(StepAssembly {
        root,
        definitions: build.definitions,
        problems: build.problems,
    })
}

fn file_name(bytes: &[u8]) -> String {
    let name = header(bytes).ok().and_then(|text| {
        let rest = &text[text.find("FILE_NAME")?..];
        let rest = &rest[rest.find('\'')? + 1..];
        let raw = &rest[..rest.find('\'')?];
        assembly_name(Some(&Param::Str(raw.into())))
    });
    let name = name.unwrap_or_default();
    let stem = name.rsplit(['/', '\\']).next().unwrap_or_default();
    let stem = stem.rsplit_once('.').map_or(stem, |(stem, _)| stem);
    if stem.is_empty() {
        "Assembly".into()
    } else {
        stem.into()
    }
}

struct Build<'a> {
    source: &'a ParsedStep,
    graph: &'a Graph,
    tree: &'a Tree,
    splitter: Splitter<'a>,
    /// Usage indices by parent definition.
    children: BTreeMap<u64, Vec<u64>>,
    fallback: Rational,
    definitions: Vec<StepDefinition>,
    problems: Vec<StepProblem>,
    /// Definitions already built, or found to hold nothing, by the mirror and
    /// scale they are built with.
    done: BTreeMap<(u64, Place), Option<usize>>,
    open: BTreeSet<u64>,
}

impl Build<'_> {
    fn problem(&mut self, name: &str, reason: impl Into<String>) {
        self.problems.push(StepProblem {
            name: name.to_owned(),
            reason: reason.into(),
        });
    }

    /// The index of a definition with a mirror and scale in it, building its
    /// children first. Nothing is returned for a definition with nothing left
    /// in it.
    fn definition(
        &mut self,
        id: u64,
        shape: &Place,
        dec: &mut Decider,
    ) -> Result<Option<usize>, ImportRefusal> {
        let key = (id, shape.clone());
        if let Some(&index) = self.done.get(&key) {
            return Ok(index);
        }
        let (graph, tree) = (self.graph, self.tree);
        let definition = &tree.definitions[&id];
        let number = text_or(&definition.number, &format!("Part {}", self.done.len() + 1));
        let name = text_or(&definition.name, &number) + &said(shape);
        let part_number = text_or(&definition.number, &name);
        self.open.insert(id);
        if self.open.len() > 256 {
            return Err(ImportRefusal::Malformed {
                detail: "assemblies are nested more than 256 deep".into(),
            });
        }
        let usages = self.children.get(&id).cloned().unwrap_or_default();
        let mut components = Vec::new();
        for index in &usages {
            let usage = &tree.usages[*index as usize];
            let child = &tree.definitions[&usage.child];
            let child_name = text_or(&child.name, &text_or(&child.number, "part"));
            let instance = text_or(
                &usage.name,
                &text_or(&Some(usage.label.clone()), &child_name),
            );
            if self.open.contains(&usage.child) {
                self.problem(
                    &instance,
                    format!("\"{child_name}\" contains itself, so this copy was left out"),
                );
                continue;
            }
            let place = match usage.placement {
                Ok(Some(found)) => {
                    let unit = unit_of(graph, &self.fallback);
                    Place::of_child(self.source, found, unit, dec)
                }
                Ok(None) => Some(Place::identity()),
                Err(_) => None,
            };
            dec.check_deadline_if_set()
                .map_err(crate::recognize::source_error)?;
            let Some(place) = place else {
                self.problem(
                    &instance,
                    format!(
                        "this copy of \"{child_name}\" has a position that cannot be read and was left out"
                    ),
                );
                continue;
            };
            let (within, motion) = place.then(shape).split();
            // The definition is named when it is first found to be empty, and
            // each later copy here.
            let known_empty = self.done.get(&(usage.child, within.clone())) == Some(&None);
            let Some(definition) = self.definition(usage.child, &within, dec)? else {
                if known_empty {
                    self.problem(
                        &instance,
                        format!(
                            "this copy of \"{child_name}\" has nothing to place and was left out"
                        ),
                    );
                }
                continue;
            };
            let (rotation, translation_mm) = pose(&motion);
            components.push(StepComponent {
                name: instance,
                definition,
                translation_mm,
                rotation,
            });
        }
        self.open.remove(&id);
        let items = geometry(graph, tree, id);
        let solid = items
            .iter()
            .any(|item| graph.get(item).is_some_and(is_solid_or_surface));
        let part = if solid || (usages.is_empty() && !items.is_empty()) {
            Some(StepContent::Part {
                step: self.splitter.part(id, shape, dec)?,
                colour: part_colour(graph, &self.splitter.styles, &items),
            })
        } else {
            None
        };
        let content = if usages.is_empty() {
            part
        } else {
            // Geometry held by an assembly itself becomes a part inside it.
            if let Some(content) = part {
                self.definitions.push(StepDefinition {
                    product: Some(id),
                    name: name.clone(),
                    part_number: part_number.clone(),
                    content,
                });
                components.push(StepComponent {
                    name: name.clone(),
                    definition: self.definitions.len() - 1,
                    translation_mm: [0.; 3],
                    rotation: [0., 0., 0., 1.],
                });
            }
            (!components.is_empty()).then_some(StepContent::Assembly(components))
        };
        let index = match content {
            Some(content) => {
                self.definitions.push(StepDefinition {
                    product: Some(id),
                    name,
                    part_number,
                    content,
                });
                Some(self.definitions.len() - 1)
            }
            None => {
                self.problem(&name, "has no geometry and was left out");
                None
            }
        };
        self.done.insert(key, index);
        Ok(index)
    }
}

/// What a mirror and a scale add to a name.
fn said(shape: &Place) -> String {
    let mut said = String::new();
    if shape.mirrored() {
        said.push_str(" (mirrored)");
    }
    if shape.scale != Rational::one() {
        write!(said, " (scale {})", shape.scale.to_f64_nearest()).expect("string formatting");
    }
    said
}

fn invalid(detail: impl Into<String>) -> Refusal {
    Refusal::new("step.assembly-invalid", detail.into())
}

/// Text as the content of a Part 21 string, before its quotes are doubled.
pub(crate) fn encode(value: &str) -> String {
    let mut out = String::new();
    for c in value.chars() {
        let code = u32::from(c);
        match c {
            '\\' => out.push_str("\\\\"),
            ' '..='~' => out.push(c),
            '\u{0}'..='\u{1F}' | '\u{7F}' => {
                write!(out, "\\X\\{code:02X}").expect("string formatting");
            }
            '\u{80}'..='\u{FFFF}' => {
                write!(out, "\\X2\\{code:04X}\\X0\\").expect("string formatting");
            }
            _ => write!(out, "\\X4\\{code:08X}\\X0\\").expect("string formatting"),
        }
    }
    out
}

fn text(value: &str) -> Param {
    Param::Str(encode(value).into())
}

fn step_real(value: f64) -> Param {
    let value = if value == 0. { 0. } else { value };
    let written = format!("{value:?}");
    Param::number(&match written.split_once('e') {
        Some((mantissa, exponent)) if mantissa.contains('.') => format!("{mantissa}E{exponent}"),
        Some((mantissa, exponent)) => format!("{mantissa}.E{exponent}"),
        None => written,
    })
}

/// The document being composed.
#[derive(Default)]
struct Document {
    graph: Graph,
    next: u64,
}

impl Document {
    fn complex(&mut self, parts: Vec<(&str, Vec<Param>)>) -> u64 {
        self.next += 1;
        let parts = parts
            .into_iter()
            .map(|(kind, params)| (kind.into(), params))
            .collect();
        self.graph.insert(self.next, Entity { parts });
        self.next
    }

    fn add(&mut self, kind: &str, params: Vec<Param>) -> u64 {
        self.complex(vec![(kind, params)])
    }

    fn frame(&mut self, motion: &Motion) -> u64 {
        let triple = |v: Vector| Param::List(v.map(step_real).to_vec());
        let origin = self.add("CARTESIAN_POINT", vec![text(""), triple(motion.origin)]);
        let z = self.add("DIRECTION", vec![text(""), triple(motion.columns[2])]);
        let x = self.add("DIRECTION", vec![text(""), triple(motion.columns[0])]);
        self.add(
            AXES,
            vec![text(""), Param::Ref(origin), Param::Ref(z), Param::Ref(x)],
        )
    }
}

/// The product definition and shape representation that place a definition.
#[derive(Clone, Copy)]
struct Handle {
    definition: u64,
    representation: u64,
    frame: u64,
}

struct Contexts {
    product: u64,
    definition: u64,
    geometry: u64,
    millimetre: u64,
}

fn contexts(out: &mut Document) -> Contexts {
    let app = out.add(
        "APPLICATION_CONTEXT",
        vec![text("managed model based 3d engineering")],
    );
    out.add(
        "APPLICATION_PROTOCOL_DEFINITION",
        vec![
            text("international standard"),
            text("ap242_managed_model_based_3d_engineering"),
            Param::Number("2014".into()),
            Param::Ref(app),
        ],
    );
    let product = out.add(
        "PRODUCT_CONTEXT",
        vec![text(""), Param::Ref(app), text("mechanical")],
    );
    let definition = out.add(
        "PRODUCT_DEFINITION_CONTEXT",
        vec![text("part definition"), Param::Ref(app), text("design")],
    );
    let enumeration = |v: &str| Param::Enum(v.into());
    let length = out.complex(vec![
        ("LENGTH_UNIT", vec![]),
        ("NAMED_UNIT", vec![Param::Derived]),
        ("SI_UNIT", vec![enumeration("MILLI"), enumeration("METRE")]),
    ]);
    let angle = out.complex(vec![
        ("NAMED_UNIT", vec![Param::Derived]),
        ("PLANE_ANGLE_UNIT", vec![]),
        ("SI_UNIT", vec![Param::Unset, enumeration("RADIAN")]),
    ]);
    let solid = out.complex(vec![
        ("NAMED_UNIT", vec![Param::Derived]),
        ("SI_UNIT", vec![Param::Unset, enumeration("STERADIAN")]),
        ("SOLID_ANGLE_UNIT", vec![]),
    ]);
    let units = Param::List([length, angle, solid].map(Param::Ref).to_vec());
    let geometry = out.complex(vec![
        (
            "GEOMETRIC_REPRESENTATION_CONTEXT",
            vec![Param::Number("3".into())],
        ),
        ("GLOBAL_UNIT_ASSIGNED_CONTEXT", vec![units]),
        ("REPRESENTATION_CONTEXT", vec![text(""), text("")]),
    ]);
    Contexts {
        product,
        definition,
        geometry,
        millimetre: length,
    }
}

/// A product with its definition, shape and representation links.
fn product(
    out: &mut Document,
    contexts: &Contexts,
    definition: &StepDefinition,
    shaped: u64,
    category: &str,
) -> (u64, u64) {
    let product = out.add(
        "PRODUCT",
        vec![
            text(&definition.part_number),
            text(&definition.name),
            text(""),
            Param::List(vec![Param::Ref(contexts.product)]),
        ],
    );
    let formation = out.add(
        "PRODUCT_DEFINITION_FORMATION",
        vec![text(""), text(""), Param::Ref(product)],
    );
    let record = out.add(
        "PRODUCT_DEFINITION",
        vec![
            text("design"),
            text(""),
            Param::Ref(formation),
            Param::Ref(contexts.definition),
        ],
    );
    let shape = out.add(
        "PRODUCT_DEFINITION_SHAPE",
        vec![text(""), text(""), Param::Ref(record)],
    );
    out.add(
        "SHAPE_DEFINITION_REPRESENTATION",
        vec![Param::Ref(shape), Param::Ref(shaped)],
    );
    out.add(
        "PRODUCT_RELATED_PRODUCT_CATEGORY",
        vec![
            text(category),
            Param::Unset,
            Param::List(vec![Param::Ref(product)]),
        ],
    );
    (record, shape)
}

/// A part's entity number after those already written, unless it leaves no
/// room for the records that follow.
fn moved(id: u64, offset: u64) -> Option<u64> {
    offset.checked_add(id).filter(|&n| n <= u64::MAX / 2)
}

fn renumber(params: &mut [Param], offset: u64) -> Option<()> {
    for param in params {
        match param {
            Param::Ref(id) => *id = moved(*id, offset)?,
            value => {
                if let Some(list) = value.inner_mut() {
                    renumber(list, offset)?;
                }
            }
        }
    }
    Some(())
}

/// Copies one single-part file into the document and names its product.
fn add_part(
    out: &mut Document,
    contexts: &Contexts,
    definition: &StepDefinition,
    step: &[u8],
    colour: Option<[f64; 3]>,
) -> Result<Handle, Refusal> {
    let name = &definition.name;
    let unreadable = |_| invalid(format!("part \"{name}\" is not a readable STEP file"));
    let source = ParsedStep::from_graph(parse_document(step).map_err(unreadable)?.graph);
    let tree = Tree::read(&source, &mut Decider::default());
    if !tree.usages.is_empty() {
        return Err(invalid(format!("part \"{name}\" is itself an assembly")));
    }
    let shaped: Vec<&tree::Definition> = tree
        .definitions
        .values()
        .filter(|d| !d.shapes.is_empty())
        .collect();
    if shaped.len() > 1 {
        return Err(invalid(format!("part \"{name}\" holds several products")));
    }
    let offset = out.next;
    let too_large = || {
        invalid(format!(
            "part \"{name}\" has an entity number too large to write"
        ))
    };
    for (id, mut entity) in source.into_graph() {
        for (_, params) in &mut entity.parts {
            renumber(params, offset).ok_or_else(too_large)?;
        }
        let id = moved(id, offset).ok_or_else(too_large)?;
        out.next = out.next.max(id);
        out.graph.insert(id, entity);
    }
    // The part's product, or one made for bare geometry.
    let (record, shaped) = match shaped.first() {
        Some(found) => {
            let (_, shape, shaped) = found.shapes[0];
            let record = arg(&out.graph, shape + offset, "PRODUCT_DEFINITION_SHAPE", 2)
                .ok_or_else(|| invalid(format!("part \"{name}\" has a broken product")))?;
            let product = arg(&out.graph, record, "PRODUCT_DEFINITION", 2)
                .and_then(|f| {
                    let formation = out.graph.get(&f)?;
                    formation.parts[0].1.get(2).and_then(as_ref)
                })
                .ok_or_else(|| invalid(format!("part \"{name}\" has a broken product")))?;
            if let Some(entity) = out.graph.get_mut(&product) {
                for (kind, params) in &mut entity.parts {
                    if kind == "PRODUCT" && params.len() > 1 {
                        params[0] = text(&definition.part_number);
                        params[1] = text(&definition.name);
                    }
                }
            }
            (record, shaped + offset)
        }
        None => {
            let shaped = out
                .graph
                .range(offset + 1..)
                .find_map(|(&id, _)| {
                    let (items, _) = representation(&out.graph, id)?;
                    items
                        .iter()
                        .any(|item| out.graph.get(item).is_some_and(is_solid_or_surface))
                        .then_some(id)
                })
                .ok_or_else(|| invalid(format!("part \"{name}\" has no shape representation")))?;
            (product(out, contexts, definition, shaped, "part").0, shaped)
        }
    };
    let (items, _) = representation(&out.graph, shaped)
        .ok_or_else(|| invalid(format!("part \"{name}\" has no shape representation")))?;
    let unit = unit_of(&out.graph, &Rational::one())(shaped);
    let mut frames = Graph::new();
    let mut pending: Vec<u64> = items
        .iter()
        .copied()
        .filter(|item| out.graph.get(item).is_some_and(|e| e.part(AXES).is_some()))
        .collect();
    while let Some(id) = pending.pop() {
        if let Some(entity) = out.graph.get(&id) {
            pending.extend(entity_refs(entity));
            frames.insert(id, entity.clone());
        }
    }
    let frames = ParsedStep::from_graph(frames);
    let identity = items.iter().copied().find(|&item| {
        let place = Place::of(&frames, item, &unit, &mut Decider::default());
        place.is_some_and(|place| {
            let (columns, shift) = place.to_doubles();
            shift
                .iter()
                .chain(columns.as_flattened())
                .zip(
                    Motion::IDENTITY
                        .origin
                        .iter()
                        .chain(Motion::IDENTITY.columns.as_flattened()),
                )
                .all(|(a, b)| (a - b).abs() < RIGID)
        })
    });
    let frame = match identity {
        Some(frame) => frame,
        None => {
            let frame = out.frame(&Motion::IDENTITY);
            add_item(out, shaped, frame);
            frame
        }
    };
    if let Some(colour) = colour {
        paint(out, offset, shaped, colour);
    }
    Ok(Handle {
        definition: record,
        representation: shaped,
        frame,
    })
}

fn add_item(out: &mut Document, representation: u64, item: u64) {
    let Some(entity) = out.graph.get_mut(&representation) else {
        return;
    };
    let complex = entity
        .parts
        .iter()
        .any(|(kind, _)| kind == "REPRESENTATION");
    for (kind, params) in &mut entity.parts {
        if (!complex || kind == "REPRESENTATION")
            && let Some(Param::List(items)) = params.get_mut(1)
        {
            items.push(Param::Ref(item));
            return;
        }
    }
}

/// Gives a part's solids one colour unless they already have it. The part's
/// entities are those after `offset`.
fn paint(out: &mut Document, offset: u64, shaped: u64, colour: [f64; 3]) {
    let Some((_, context)) = representation(&out.graph, shaped) else {
        return;
    };
    let copied = || out.graph.range(offset + 1..);
    let solids: BTreeSet<u64> = copied()
        .filter(|(_, entity)| is_solid_or_surface(entity))
        .map(|(&id, _)| id)
        .collect();
    let same = part_colour(&out.graph, &styles(copied().map(|(_, e)| e)), &solids)
        .is_some_and(|found| found.iter().zip(colour).all(|(a, b)| (a - b).abs() < RIGID));
    if same || solids.is_empty() {
        return;
    }
    let colour = colour.map(|c| step_real(c.clamp(0., 1.)));
    let [r, g, b] = colour;
    let rgb = out.add("COLOUR_RGB", vec![text(""), r, g, b]);
    let fill = out.add("FILL_AREA_STYLE_COLOUR", vec![text(""), Param::Ref(rgb)]);
    let list = |id| Param::List(vec![Param::Ref(id)]);
    let style = out.add("FILL_AREA_STYLE", vec![text(""), list(fill)]);
    let area = out.add("SURFACE_STYLE_FILL_AREA", vec![Param::Ref(style)]);
    let side = out.add("SURFACE_SIDE_STYLE", vec![text(""), list(area)]);
    let usage = out.add(
        "SURFACE_STYLE_USAGE",
        vec![Param::Enum("BOTH".into()), Param::Ref(side)],
    );
    let assignment = out.add("PRESENTATION_STYLE_ASSIGNMENT", vec![list(usage)]);
    let mut unstyled = solids;
    for (_, entity) in out.graph.range_mut(offset + 1..) {
        for (kind, params) in &mut entity.parts {
            if kind == "STYLED_ITEM"
                && params
                    .get(2)
                    .and_then(as_ref)
                    .is_some_and(|item| unstyled.remove(&item))
            {
                params[1] = list(assignment);
            }
        }
    }
    let styles: Vec<Param> = unstyled
        .into_iter()
        .map(|item| {
            Param::Ref(out.add(
                "STYLED_ITEM",
                vec![text(""), list(assignment), Param::Ref(item)],
            ))
        })
        .collect();
    if !styles.is_empty() {
        out.add(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
            vec![text(""), Param::List(styles), Param::Ref(context)],
        );
    }
}

/// The shape representation that holds each face.
fn faces_by_representation(graph: &Graph) -> BTreeMap<u64, u64> {
    let mut held = BTreeMap::new();
    for &id in graph.keys() {
        let Some((items, _)) = representation(graph, id) else {
            continue;
        };
        let mut pending: Vec<u64> = items;
        let mut seen = BTreeSet::new();
        while let Some(item) = pending.pop() {
            let Some(entity) = graph.get(&item).filter(|_| seen.insert(item)) else {
                continue;
            };
            match entity.type_name() {
                "ADVANCED_FACE" | "FACE_SURFACE" => {
                    held.entry(item).or_insert(id);
                }
                "MANIFOLD_SOLID_BREP"
                | "BREP_WITH_VOIDS"
                | "FACETED_BREP"
                | "CLOSED_SHELL"
                | "OPEN_SHELL"
                | "ORIENTED_CLOSED_SHELL"
                | "ORIENTED_OPEN_SHELL"
                | "CONNECTED_FACE_SET"
                | "SHELL_BASED_SURFACE_MODEL" => pending.extend(entity_refs(entity)),
                _ => {}
            }
        }
    }
    held
}

/// The outward normal of a face on a plane whose axis is written out.
fn flat_normal(graph: &Graph, face: u64) -> Option<[Rational; 3]> {
    let [_, _, Param::Ref(surface), Param::Enum(same)] =
        graph.get(&face)?.parts.first()?.1.as_slice()
    else {
        return None;
    };
    let [_, Param::Ref(placement)] = graph.get(surface)?.part("PLANE")? else {
        return None;
    };
    let [_, _, axis, _] = graph.get(placement)?.part(AXES)? else {
        return None;
    };
    let normal = match axis {
        Param::Ref(direction) => {
            let [_, Param::List(ratios)] = graph.get(direction)?.part("DIRECTION")? else {
                return None;
            };
            let [x, y, z] = ratios.as_slice() else {
                return None;
            };
            [number(x).ok()?, number(y).ok()?, number(z).ok()?]
        }
        _ => [Rational::zero(), Rational::zero(), Rational::one()],
    };
    Some(if same == "T" {
        normal
    } else {
        normal.map(|value| -value)
    })
}

/// Definitions reachable from the root, each after what it places.
fn order(assembly: &StepAssembly) -> Result<Vec<usize>, Refusal> {
    let mut order = Vec::new();
    let mut active = BTreeSet::new();
    let mut done = BTreeSet::new();
    let mut pending = vec![(assembly.root, false)];
    while let Some((index, leaving)) = pending.pop() {
        if leaving {
            active.remove(&index);
            if done.insert(index) {
                order.push(index);
            }
            continue;
        }
        if done.contains(&index) {
            continue;
        }
        let definition = assembly
            .definitions
            .get(index)
            .ok_or_else(|| invalid("a component places a missing definition"))?;
        if !active.insert(index) {
            return Err(invalid(format!("\"{}\" contains itself", definition.name)));
        }
        pending.push((index, true));
        if let StepContent::Assembly(components) = &definition.content {
            if components.is_empty() {
                return Err(invalid(format!(
                    "assembly \"{}\" has no components",
                    definition.name
                )));
            }
            pending.extend(components.iter().rev().map(|c| (c.definition, false)));
        }
    }
    Ok(order)
}

/// Writes a product structure as one AP242 file, with each definition once.
///
/// Each part's file is copied in as it is, in its own units, so any writer of
/// single-part STEP can supply it. A root that is a part is written as its file.
/// [`StepAssembly::problems`] is not read.
pub fn compose_step_assembly(
    assembly: &StepAssembly,
    dec: &mut Decider,
) -> Result<Vec<u8>, Refusal> {
    compose_step_assembly_with_notes(assembly, &BTreeMap::new(), dec)
}

/// [`compose_step_assembly`] with the manufacturing information of products
/// that place others, by the index of each in [`StepAssembly::definitions`]:
/// its items are on faces of the parts it places, and each dimension is written
/// with the nominal it states.
pub fn compose_step_assembly_with_notes(
    assembly: &StepAssembly,
    notes: &BTreeMap<usize, Pmi<PartFace>>,
    dec: &mut Decider,
) -> Result<Vec<u8>, Refusal> {
    let order = order(assembly)?;
    let root = &assembly.definitions[assembly.root];
    if let StepContent::Part { step, .. } = &root.content {
        return Ok(step.clone());
    }
    let mut out = Document::default();
    let contexts = contexts(&mut out);
    let mut handles = BTreeMap::new();
    let mut occurrences = 0u64;
    // What each part's entity numbers moved by, and each placing product's shape.
    let mut offsets = BTreeMap::new();
    let mut shapes = BTreeMap::new();
    for index in order {
        let definition = &assembly.definitions[index];
        let handle = match &definition.content {
            StepContent::Part { step, colour } => {
                dec.charge_work(step.len() as u64 / 64 + 1)?;
                offsets.insert(index, out.next);
                add_part(&mut out, &contexts, definition, step, *colour)?
            }
            StepContent::Assembly(components) => {
                dec.charge_work(components.len() as u64 + 1)?;
                let frame = out.frame(&Motion::IDENTITY);
                let shaped = out.add(
                    "SHAPE_REPRESENTATION",
                    vec![
                        text(&definition.name),
                        Param::List(vec![Param::Ref(frame)]),
                        Param::Ref(contexts.geometry),
                    ],
                );
                let (record, shape) = product(&mut out, &contexts, definition, shaped, "assembly");
                shapes.insert(index, shape);
                for component in components {
                    let child: Handle = handles[&component.definition];
                    let mut motion = Motion::from_quaternion(component.rotation)
                        .filter(|_| component.translation_mm.iter().all(|c| c.is_finite()))
                        .ok_or_else(|| {
                            invalid(format!(
                                "component \"{}\" has no usable position",
                                component.name
                            ))
                        })?;
                    motion.origin = component.translation_mm;
                    let placed = out.frame(&motion);
                    add_item(&mut out, shaped, placed);
                    occurrences += 1;
                    let usage = out.add(
                        USAGE,
                        vec![
                            text(&occurrences.to_string()),
                            text(&component.name),
                            text(""),
                            Param::Ref(record),
                            Param::Ref(child.definition),
                            Param::Unset,
                        ],
                    );
                    let shape = out.add(
                        "PRODUCT_DEFINITION_SHAPE",
                        vec![text(""), text(""), Param::Ref(usage)],
                    );
                    let transform = out.add(
                        "ITEM_DEFINED_TRANSFORMATION",
                        vec![
                            text(""),
                            text(""),
                            Param::Ref(child.frame),
                            Param::Ref(placed),
                        ],
                    );
                    let relationship = out.complex(vec![
                        (
                            "REPRESENTATION_RELATIONSHIP",
                            vec![
                                text(""),
                                text(""),
                                Param::Ref(child.representation),
                                Param::Ref(shaped),
                            ],
                        ),
                        (
                            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
                            vec![Param::Ref(transform)],
                        ),
                        ("SHAPE_REPRESENTATION_RELATIONSHIP", vec![]),
                    ]);
                    out.add(
                        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
                        vec![Param::Ref(relationship), Param::Ref(shape)],
                    );
                }
                Handle {
                    definition: record,
                    representation: shaped,
                    frame,
                }
            }
        };
        handles.insert(index, handle);
    }
    let mut file = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('catallax assembly export'),'2;1');\nFILE_NAME('",
    );
    for c in encode(&format!("{}.step", root.name)).chars() {
        file.push(c);
        if c == '\'' {
            file.push(c);
        }
    }
    file.push_str("','1970-01-01T00:00:00',(''),(''),'catallax','catallax','');\nFILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }'));\nENDSEC;\nDATA;\n");
    for (id, entity) in &out.graph {
        write_instance(&mut file, *id, entity);
    }
    // The information of the products that place others, after everything it names.
    let mut next = out.next + 1;
    let mut held = None;
    for (&index, pmi) in notes {
        let (Some(handle), Some(&shape)) = (handles.get(&index), shapes.get(&index)) else {
            return Err(invalid("notes are on a definition that places nothing"));
        };
        if pmi.is_empty() {
            continue;
        }
        let held = held.get_or_insert_with(|| faces_by_representation(&out.graph));
        let mut faces = BTreeMap::new();
        let pmi = pmi.try_map(|item, face| {
            let placed = offsets
                .get(&face.definition)
                .and_then(|offset| moved(face.face, *offset));
            let found = placed.and_then(|id| Some((id, *held.get(&id)?)));
            let Some((id, representation)) = found else {
                return Err(Refusal::new(
                    "step.pmi-face-not-written",
                    format!("{}: a face it is attached to is not in the file", item.id),
                ));
            };
            faces.insert(
                id,
                PlacedFace {
                    representation,
                    normal: flat_normal(&out.graph, id),
                },
            );
            Ok(id)
        })?;
        let entities = ProductEntities {
            definition: handle.definition,
            shape,
            representation: handle.representation,
            context: contexts.geometry,
            length_unit: contexts.millimetre,
        };
        let (data, after) = product_pmi_data(&pmi, entities, &faces, next, dec)?;
        file.push_str(&data);
        next = after;
    }
    file.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    Ok(file.into_bytes())
}
