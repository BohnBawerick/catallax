//! The product structure of a STEP file: definitions, their representations
//! and the occurrences that place them. AP203, AP214 and AP242 write these with
//! the same entities. Nothing here reads geometry or refuses a file; callers
//! decide what a missing or unreadable record costs them.
//!
//! A placement is a relation of two representations (ISO 10303-43): a mapped
//! item, or a relationship with a transformation. The product structure says
//! which is the parent where it has the two, in either order; without it the
//! first representation of a relationship lies in the second.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use super::RepresentationLinks;
use crate::part21::{Graph, Param};
use crate::pmi::assembly_name;

/// One `PRODUCT_DEFINITION`.
#[derive(Default)]
pub(crate) struct Definition {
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
pub(crate) struct Frame {
    pub item: u64,
    pub representation: u64,
}

/// The motion that carries frame `first` (the representation's origin when
/// absent) onto `second`, which is an axis placement or a transformation
/// operator.
#[derive(Clone, Copy)]
pub(crate) struct Placement {
    pub first: Option<Frame>,
    pub second: Frame,
    /// The motion runs from the parent to the child.
    pub inverted: bool,
    /// Both frames are items of the representations that name them.
    pub listed: bool,
}

/// One occurrence of a child definition in a parent definition.
pub(crate) struct Usage {
    /// The `NEXT_ASSEMBLY_USAGE_OCCURRENCE`, or a `MAPPED_ITEM` without one.
    pub entity: u64,
    pub parent: u64,
    pub child: u64,
    pub name: Option<String>,
    /// The reference designator or usage id, for an occurrence without a name.
    pub label: String,
    /// `None` where the file puts the child nowhere but at the parent's origin.
    pub placement: Result<Option<Placement>, &'static str>,
}

/// A representation placed in another without a product structure between them.
#[derive(Clone, Copy)]
pub(crate) struct Inner {
    /// The `MAPPED_ITEM` or the relationship.
    pub entity: u64,
    pub parent: u64,
    pub child: u64,
    pub placement: Placement,
}

#[derive(Default)]
pub(crate) struct Tree {
    pub definitions: BTreeMap<u64, Definition>,
    /// Usages in entity order, then mapped items that have no usage record.
    pub usages: Vec<Usage>,
    /// Mapped items that place a child; other mapped items are part geometry.
    pub mapped: BTreeSet<u64>,
    /// Relationships that place a representation within a part, or in a file
    /// without products.
    pub inner: Vec<Inner>,
}

/// The mapped item `item` of the representation `using`.
pub(crate) fn mapped_item(graph: &Graph, using: u64, item: u64) -> Option<Inner> {
    let [_, Param::Ref(map), Param::Ref(target)] = graph.get(&item)?.part("MAPPED_ITEM")? else {
        return None;
    };
    let [Param::Ref(origin), Param::Ref(source)] = graph.get(map)?.part("REPRESENTATION_MAP")?
    else {
        return None;
    };
    Some(Inner {
        entity: item,
        parent: using,
        child: *source,
        placement: Placement {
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
    })
}

/// The items and context of a representation.
pub(crate) fn representation(graph: &Graph, id: u64) -> Option<(Vec<u64>, u64)> {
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

pub(crate) fn as_ref(param: &Param) -> Option<u64> {
    match param {
        Param::Ref(id) => Some(*id),
        _ => None,
    }
}

pub(crate) fn arg(graph: &Graph, id: u64, kind: &str, index: usize) -> Option<u64> {
    graph.get(&id)?.part(kind)?.get(index).and_then(as_ref)
}

impl Tree {
    pub(crate) fn read(graph: &Graph) -> Self {
        let mut tree = Self::default();
        let (links, _) = RepresentationLinks::read(graph);
        let mut usages = BTreeMap::new();
        let mut transforms = BTreeMap::<u64, Vec<u64>>::new();
        // Representations that place one usage, by the usage.
        let mut usage_shapes = BTreeMap::<u64, Vec<u64>>::new();
        // Relationships with a transformation, less those a usage names.
        let mut loose = BTreeSet::new();
        for (&id, entry) in graph {
            if entry
                .part("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
                .is_some()
            {
                loose.insert(id);
            }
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
        for named in transforms.values().flatten() {
            loose.remove(named);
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
                let Some(inner) = mapped_item(graph, using, item) else {
                    continue;
                };
                let Some(&child) = owners.get(&inner.child) else {
                    continue;
                };
                if child == parent {
                    continue;
                }
                mapped.entry(item).or_insert((
                    parent,
                    child,
                    inner.placement,
                    assembly_name(graph[&item].part("MAPPED_ITEM").and_then(<[_]>::first)),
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

        // Relationships between two definitions whose usage does not name them.
        let mut relations = BTreeMap::<(u64, u64), VecDeque<(u64, Placement)>>::new();
        for relationship in loose {
            let Some((a, b, transform)) = related(graph, relationship) else {
                continue;
            };
            let Some(place) = transform.and_then(|t| placement(graph, t, a, b, false)) else {
                continue;
            };
            let turned = Placement {
                inverted: true,
                ..place
            };
            match (owners.get(&a), owners.get(&b)) {
                // Where one definition has both, its shape already holds them.
                (Some(x), Some(y)) if x == y => {}
                (Some(&x), Some(&y)) => {
                    relations
                        .entry((y, x))
                        .or_default()
                        .push_back((relationship, place));
                }
                (Some(_), None) => tree.inner.push(Inner {
                    entity: relationship,
                    parent: a,
                    child: b,
                    placement: turned,
                }),
                (None, _) => tree.inner.push(Inner {
                    entity: relationship,
                    parent: b,
                    child: a,
                    placement: place,
                }),
            }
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
                None => Ok(own
                    .or_else(|| queue.pop_front())
                    .map(|item| mapped[&item].2)
                    .or_else(|| Some(relations.get_mut(&(parent, child))?.pop_front()?.1))
                    .or_else(|| {
                        let (_, place) = relations.get_mut(&(child, parent))?.pop_front()?;
                        Some(Placement {
                            inverted: true,
                            ..place
                        })
                    })),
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
                    placement: Ok(Some(placement)),
                });
            }
        }
        for ((parent, child), places) in relations {
            if recorded.contains(&(parent, child)) || recorded.contains(&(child, parent)) {
                continue;
            }
            for (entity, placement) in places {
                tree.usages.push(Usage {
                    entity,
                    parent,
                    child,
                    name: None,
                    label: String::new(),
                    placement: Ok(Some(placement)),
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
    ) -> Result<Option<Placement>, &'static str> {
        const BROKEN: &str = "has a broken transform";
        let (a, b, transform) = related(graph, relationship).ok_or(BROKEN)?;
        let owns = |definition: u64, shaped| {
            self.definitions[&definition]
                .representations
                .contains(&shaped)
        };
        // The first lies in the second, unless the shapes the file gives the two
        // say otherwise. A product of parts alone may have no shape.
        let forward = owns(child, a) || owns(parent, b);
        let inverted = !forward && (owns(child, b) || owns(parent, a));
        match transform {
            None => Ok(None),
            Some(transform) => placement(graph, transform, a, b, inverted)
                .map(Some)
                .ok_or(BROKEN),
        }
    }
}

/// The two representations of a relationship and its transformation, if it has
/// one.
fn related(graph: &Graph, relationship: u64) -> Option<(u64, u64, Option<u64>)> {
    const WITH: &str = "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION";
    let entry = graph.get(&relationship)?;
    let args = match entry.parts.as_slice() {
        [(_, args)] => args.as_slice(),
        _ => entry.part("REPRESENTATION_RELATIONSHIP")?,
    };
    let transform = match entry.part(WITH) {
        // A simple instance writes the transformation after what it inherits.
        Some(own) => Some(own.last().and_then(as_ref)?),
        None => None,
    };
    Some((as_ref(args.get(2)?)?, as_ref(args.get(3)?)?, transform))
}

/// The placement a transformation of representation `a` into `b` states.
fn placement(graph: &Graph, operator: u64, a: u64, b: u64, inverted: bool) -> Option<Placement> {
    let Some(frames) = graph.get(&operator)?.part("ITEM_DEFINED_TRANSFORMATION") else {
        return Some(Placement {
            first: None,
            second: Frame {
                item: operator,
                representation: b,
            },
            inverted,
            listed: false,
        });
    };
    let (one, two) = (as_ref(frames.get(2)?)?, as_ref(frames.get(3)?)?);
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
    Some(Placement {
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
