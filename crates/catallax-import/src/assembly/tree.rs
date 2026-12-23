//! The product structure of a STEP file: definitions, their representations
//! and the occurrences that place them. AP203, AP214 and AP242 write these with
//! the same entities. Nothing here reads geometry or refuses a file; callers
//! decide what a missing or unreadable record costs them.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use super::RepresentationLinks;
use crate::part21::{Graph, Param};
use crate::pmi::assembly_name;

/// One `PRODUCT_DEFINITION`.
#[derive(Default)]
pub(super) struct Definition {
    pub name: Option<String>,
    /// The product id, which is its part number.
    pub number: Option<String>,
    /// `SHAPE_DEFINITION_REPRESENTATION`s as (entity, shape, representation).
    pub shapes: Vec<(u64, u64, u64)>,
    /// The shapes' representations and those related to them without a
    /// transformation.
    pub representations: BTreeSet<u64>,
}

/// An item that places something, in the representation whose units it is in.
#[derive(Clone, Copy)]
pub(super) struct Frame {
    pub item: u64,
    pub representation: u64,
}

/// The motion that carries frame `first` (the representation's origin when
/// absent) onto `second`, which is an axis placement or a transformation
/// operator.
#[derive(Clone, Copy)]
pub(super) struct Placement {
    pub first: Option<Frame>,
    pub second: Frame,
    /// The motion runs from the parent to the child.
    pub inverted: bool,
    /// Both frames are items of the representations that name them.
    pub listed: bool,
}

/// One occurrence of a child definition in a parent definition.
pub(super) struct Usage {
    /// The `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, or a `MAPPED_ITEM` without one.
    pub entity: u64,
    pub parent: u64,
    pub child: u64,
    pub name: Option<String>,
    /// The reference designator or usage id, for an occurrence without a name.
    pub label: String,
    pub placement: Result<Placement, &'static str>,
}

#[derive(Default)]
pub(super) struct Tree {
    pub definitions: BTreeMap<u64, Definition>,
    /// Usages in entity order, then mapped items that have no usage record.
    pub usages: Vec<Usage>,
    /// Mapped items that place a child; other mapped items are part geometry.
    pub mapped: BTreeSet<u64>,
}

/// The items and context of a representation.
pub(super) fn representation(graph: &Graph, id: u64) -> Option<(Vec<u64>, u64)> {
    let entity = graph.get(&id)?;
    let args = entity
        .part("REPRESENTATION")
        .or_else(|| match entity.parts.as_slice() {
            [(kind, args)] if kind.ends_with("REPRESENTATION") => Some(args.as_slice()),
            _ => None,
        })?;
    let (Some(Param::List(items)), Some(Param::Ref(context))) = (args.get(1), args.get(2)) else {
        return None;
    };
    Some((items.iter().filter_map(as_ref).collect(), *context))
}

pub(super) fn as_ref(param: &Param) -> Option<u64> {
    match param {
        Param::Ref(id) => Some(*id),
        _ => None,
    }
}

pub(super) fn arg(graph: &Graph, id: u64, kind: &str, index: usize) -> Option<u64> {
    graph.get(&id)?.part(kind)?.get(index).and_then(as_ref)
}

impl Tree {
    pub(super) fn read(graph: &Graph) -> Self {
        let mut tree = Self::default();
        let (links, _) = RepresentationLinks::read(graph);
        let mut usages = BTreeMap::new();
        let mut transforms = BTreeMap::<u64, Vec<u64>>::new();
        // Representations that place one usage, by the usage.
        let mut usage_shapes = BTreeMap::<u64, Vec<u64>>::new();
        for (&id, entry) in graph {
            match entry.type_name() {
                "PRODUCT_DEFINITION" | "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS" => {
                    tree.definitions.entry(id).or_default();
                }
                "SHAPE_DEFINITION_REPRESENTATION" => {
                    let Some([Param::Ref(shape), Param::Ref(shaped), ..]) =
                        entry.part("SHAPE_DEFINITION_REPRESENTATION")
                    else {
                        continue;
                    };
                    if graph
                        .get(shaped)
                        .is_some_and(|e| e.part("SHAPE_REPRESENTATION_WITH_PARAMETERS").is_some())
                    {
                        continue;
                    }
                    let Some(target) = arg(graph, *shape, "PRODUCT_DEFINITION_SHAPE", 2) else {
                        continue;
                    };
                    match graph.get(&target) {
                        Some(e)
                            if e.part("PRODUCT_DEFINITION").is_some()
                                || e.part("PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS")
                                    .is_some() =>
                        {
                            tree.definitions
                                .entry(target)
                                .or_default()
                                .shapes
                                .push((id, *shape, *shaped));
                        }
                        Some(e) if e.part("NEXT_ASSEMBLY_USAGE_OCCURRENCE").is_some() => {
                            usage_shapes.entry(target).or_default().push(*shaped);
                        }
                        _ => {}
                    }
                }
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE" => {
                    if let Some(args) = entry.part("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
                        usages.insert(id, args);
                    }
                }
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" => {
                    if let Some([Param::Ref(relationship), Param::Ref(shape)]) =
                        entry.part("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
                        && let Some(usage) = arg(graph, *shape, "PRODUCT_DEFINITION_SHAPE", 2)
                    {
                        transforms.entry(usage).or_default().push(*relationship);
                    }
                }
                _ => {}
            }
        }
        // A usage names its ends even when a definition has no shape.
        for args in usages.values() {
            for index in [3, 4] {
                if let Some(definition) = args.get(index).and_then(as_ref) {
                    tree.definitions.entry(definition).or_default();
                }
            }
        }

        let mut owners = BTreeMap::new();
        for (&id, definition) in &mut tree.definitions {
            let product = arg(graph, id, "PRODUCT_DEFINITION", 2)
                .or_else(|| arg(graph, id, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS", 2))
                .and_then(|formation| {
                    arg(graph, formation, "PRODUCT_DEFINITION_FORMATION", 2).or_else(|| {
                        arg(
                            graph,
                            formation,
                            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
                            2,
                        )
                    })
                })
                .and_then(|product| graph.get(&product)?.part("PRODUCT"));
            if let Some(product) = product {
                definition.number = assembly_name(product.first());
                definition.name = assembly_name(product.get(1));
            }
            let mut pending: Vec<u64> = definition.shapes.iter().map(|shape| shape.2).collect();
            while let Some(next) = pending.pop() {
                if definition.representations.insert(next) {
                    pending.extend(links.related(next));
                }
            }
            for &shaped in &definition.representations {
                owners.entry(shaped).or_insert(id);
            }
        }

        // Mapped items that show one definition's shape inside another.
        let mut mapped = BTreeMap::<u64, (u64, u64, Placement, Option<String>)>::new();
        let users = tree
            .definitions
            .iter()
            .flat_map(|(&id, definition)| definition.representations.iter().map(move |&r| (id, r)))
            .chain(
                usage_shapes
                    .iter()
                    .filter_map(|(usage, shapes)| {
                        let parent = usages.get(usage)?.get(3).and_then(as_ref)?;
                        Some(shapes.iter().map(move |&r| (parent, r)))
                    })
                    .flatten(),
            );
        for (parent, using) in users {
            let Some((items, _)) = representation(graph, using) else {
                continue;
            };
            for item in items {
                let Some([name, Param::Ref(map), Param::Ref(target)]) =
                    graph.get(&item).and_then(|e| e.part("MAPPED_ITEM"))
                else {
                    continue;
                };
                let Some([Param::Ref(origin), Param::Ref(source)]) =
                    graph.get(map).and_then(|e| e.part("REPRESENTATION_MAP"))
                else {
                    continue;
                };
                let Some(&child) = owners.get(source) else {
                    continue;
                };
                if child == parent {
                    continue;
                }
                mapped.entry(item).or_insert((
                    parent,
                    child,
                    Placement {
                        first: Some(Frame {
                            item: *origin,
                            representation: *source,
                        }),
                        second: Frame {
                            item: *target,
                            representation: using,
                        },
                        inverted: false,
                        listed: true,
                    },
                    assembly_name(Some(name)),
                ));
            }
        }
        tree.mapped = mapped.keys().copied().collect();
        let mut candidates = BTreeMap::<(u64, u64), VecDeque<u64>>::new();
        for (&item, (parent, child, ..)) in &mapped {
            candidates
                .entry((*parent, *child))
                .or_default()
                .push_back(item);
        }

        let mut recorded = BTreeSet::new();
        for (&id, args) in &usages {
            let (Some(parent), Some(child)) =
                (args.get(3).and_then(as_ref), args.get(4).and_then(as_ref))
            else {
                continue;
            };
            recorded.insert((parent, child));
            let own = usage_shapes.get(&id).and_then(|shapes| {
                shapes.iter().find_map(|&shaped| {
                    representation(graph, shaped)?
                        .0
                        .into_iter()
                        .find(|item| mapped.contains_key(item))
                })
            });
            let queue = candidates.entry((parent, child)).or_default();
            if let Some(item) = own {
                queue.retain(|candidate| *candidate != item);
            }
            let placement = match transforms.get(&id).map(Vec::as_slice) {
                Some([relationship]) => {
                    // The mapped item that shows the same occurrence is spent.
                    queue.pop_front();
                    tree.relationship(graph, *relationship, parent, child)
                }
                Some(_) => Err("has multiple transforms"),
                None => own
                    .or_else(|| queue.pop_front())
                    .map(|item| mapped[&item].2)
                    .ok_or("has no transform"),
            };
            tree.usages.push(Usage {
                entity: id,
                parent,
                child,
                name: assembly_name(args.get(1)),
                label: assembly_name(args.get(5))
                    .filter(|label| !label.is_empty())
                    .or_else(|| assembly_name(args.first()))
                    .unwrap_or_default(),
                placement,
            });
        }
        for (item, (parent, child, placement, name)) in mapped {
            if !recorded.contains(&(parent, child)) {
                tree.usages.push(Usage {
                    entity: item,
                    parent,
                    child,
                    name,
                    label: String::new(),
                    placement: Ok(placement),
                });
            }
        }
        tree
    }

    fn relationship(
        &self,
        graph: &Graph,
        relationship: u64,
        parent: u64,
        child: u64,
    ) -> Result<Placement, &'static str> {
        const BROKEN: &str = "has a broken transform";
        let entry = graph.get(&relationship).ok_or(BROKEN)?;
        let related = entry.part("REPRESENTATION_RELATIONSHIP").ok_or(BROKEN)?;
        let (Some(a), Some(b)) = (
            related.get(2).and_then(as_ref),
            related.get(3).and_then(as_ref),
        ) else {
            return Err(BROKEN);
        };
        let owns = |definition: u64, shaped| {
            self.definitions[&definition]
                .representations
                .contains(&shaped)
        };
        let inverted = if owns(child, a) && owns(parent, b) {
            false
        } else if owns(child, b) && owns(parent, a) {
            true
        } else {
            return Err("relates the wrong representations");
        };
        let operator = arg(
            graph,
            relationship,
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
            0,
        )
        .ok_or(BROKEN)?;
        let entry = graph.get(&operator).ok_or(BROKEN)?;
        let Some(frames) = entry.part("ITEM_DEFINED_TRANSFORMATION") else {
            return Ok(Placement {
                first: None,
                second: Frame {
                    item: operator,
                    representation: b,
                },
                inverted,
                listed: false,
            });
        };
        let (Some(one), Some(two)) = (
            frames.get(2).and_then(as_ref),
            frames.get(3).and_then(as_ref),
        ) else {
            return Err(BROKEN);
        };
        let holds = |shaped, item| {
            representation(graph, shaped).is_some_and(|(items, _)| items.contains(&item))
        };
        let listed = holds(a, one) && holds(b, two);
        // Some writers give the two frames in the other order.
        let (one, two) = if !listed && holds(b, one) && holds(a, two) {
            (two, one)
        } else {
            (one, two)
        };
        Ok(Placement {
            first: Some(Frame {
                item: one,
                representation: a,
            }),
            second: Frame {
                item: two,
                representation: b,
            },
            inverted,
            listed,
        })
    }
}
