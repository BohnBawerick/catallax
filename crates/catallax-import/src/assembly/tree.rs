//! The product structure of a STEP file: definitions, their representations
//! and the occurrences that place them. AP203, AP214 and AP242 write these with
//! the same entities. Nothing here reads geometry or refuses a file; callers
//! decide what a missing or unreadable record costs them.
//!
//! A placement is a relation of two representations (ISO 10303-43): a mapped
//! item, or a relationship with a transformation. The product structure says
//! which is the parent where it has the two, in either order; without it the
//! first representation of a relationship lies in the second.
//!
//! Every occurrence of a body has one home. A file can name one shape in
//! several places: plain relationships join the shape of an assembly to that of
//! its part, two products share a shape, and a usage, a mapped item and a
//! relationship each state the same occurrence. [`Homes`] says which definition
//! has which representation, [`Tree::idle`] what a definition lists that another
//! places, and usages are matched to the other statements by where they put the
//! part.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use catallax_numbers::{Decider, Rational};

use super::exchange::AXES;
use super::place::PlaceNumbers;
use super::{Place, RepresentationLinks, representation_scale};
use crate::geometry_source::ParsedStep;
use crate::part21::{Entity, Graph, Name, Param};
use crate::pmi::assembly_name;

/// One `PRODUCT_DEFINITION`.
#[derive(Clone, Debug, Default)]
pub(crate) struct Definition {
    pub name: Option<String>,
    /// The product id, which is its part number.
    pub number: Option<String>,
    /// `SHAPE_DEFINITION_REPRESENTATION`s as (entity, shape, representation).
    pub shapes: Vec<(u64, u64, u64)>,
    /// The shapes' representations and those related to them without a
    /// transformation, less what a definition it uses has.
    pub representations: BTreeSet<u64>,
}

/// An item that places something, in the representation whose units it is in.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Frame {
    pub item: u64,
    pub representation: u64,
}

/// The motion that carries frame `first` (the representation's origin when
/// absent) onto `second`, which is an axis placement or a transformation
/// operator.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Placement {
    pub first: Option<Frame>,
    pub second: Frame,
    /// The motion runs from the parent to the child.
    pub inverted: bool,
    /// Both frames are items of the representations that name them.
    pub listed: bool,
}

/// One occurrence of a child definition in a parent definition.
#[derive(Clone, Debug)]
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
#[derive(Clone, Copy, Debug)]
pub(crate) struct Inner {
    /// The `MAPPED_ITEM` or the relationship.
    pub entity: u64,
    pub parent: u64,
    pub child: u64,
    pub placement: Placement,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Tree {
    pub definitions: BTreeMap<u64, Definition>,
    /// Usages in entity order, then mapped items that have no usage record.
    pub usages: Vec<Usage>,
    /// Mapped items that place a child; other mapped items are part geometry.
    pub mapped: BTreeSet<u64>,
    /// Relationships that place a representation within a part, or in a file
    /// without products, by the representation they place it in.
    pub inner: BTreeMap<u64, Vec<Inner>>,
    /// Representations of no product that place others and that nothing places,
    /// and one of each circle of those.
    pub roots: Vec<u64>,
    /// The representations that belong with one that is placed or places others
    /// without being a definition's shape, by that one, which is among them.
    pub groups: BTreeMap<u64, BTreeSet<u64>>,
    /// Items a definition lists that another definition places, by definition.
    pub idle: BTreeMap<u64, BTreeSet<u64>>,
}

/// A mapped item, or a relationship with a transformation that no usage names:
/// the representation `child` lies in `parent`.
#[derive(Clone, Copy)]
struct Link {
    inner: Inner,
    mapped: bool,
}

/// Which representations each definition has. A plain relationship says that two
/// representations describe one thing, so a definition has all it reaches over
/// them, except along a line of usage: there the nearer of the two has it, and
/// the used one where both are as near. Definitions that do not use one another
/// may share a shape, and each occurrence of either is a body.
///
/// A representation that is placed inside a definition, or in a file without
/// products, has its own in the same way.
#[derive(Default)]
struct Homes {
    /// Steps to each representation, by definition or lone representation.
    has: BTreeMap<u64, BTreeMap<u64, usize>>,
    /// Who has each representation.
    of: BTreeMap<u64, Vec<u64>>,
}

/// Everything below `id`.
fn beneath(below: &BTreeMap<u64, BTreeSet<u64>>, id: u64) -> BTreeSet<u64> {
    let mut found = BTreeSet::new();
    let mut pending = vec![id];
    while let Some(id) = pending.pop() {
        for &next in below.get(&id).into_iter().flatten() {
            if found.insert(next) {
                pending.push(next);
            }
        }
    }
    found
}

impl Homes {
    /// `lone` are the representations that have others without a definition.
    fn read<'a>(
        links: &RepresentationLinks,
        definitions: &BTreeMap<u64, Definition>,
        lone: impl Iterator<Item = &'a u64>,
        below: &BTreeMap<u64, BTreeSet<u64>>,
    ) -> Self {
        let mut homes = Self::default();
        let shapes = definitions
            .iter()
            .map(|(&id, definition)| (id, definition.shapes.iter().map(|s| s.2).collect()));
        let lone = lone.map(|&id| (id, vec![id]));
        for (id, roots) in shapes.chain(lone) {
            let roots: Vec<u64> = roots;
            // What places a shape, or is placed in it, is another by any way round.
            let apart: BTreeSet<u64> = roots.iter().flat_map(|&root| links.apart(root)).collect();
            let mut steps = BTreeMap::new();
            let mut pending: VecDeque<_> = roots.into_iter().map(|root| (root, 0)).collect();
            while let Some((next, step)) = pending.pop_front() {
                if step > 0 && apart.contains(&next) {
                    continue;
                }
                if let std::collections::btree_map::Entry::Vacant(entry) = steps.entry(next) {
                    entry.insert(step);
                    pending.extend(links.related(next).skip(1).map(|other| (other, step + 1)));
                }
            }
            for &shaped in steps.keys() {
                homes.of.entry(shaped).or_default().push(id);
            }
            homes.has.insert(id, steps);
        }
        let mut under = BTreeMap::new();
        let mut lost = Vec::new();
        for (&shaped, owners) in homes.of.iter().filter(|(_, owners)| owners.len() > 1) {
            for &upper in owners.iter().filter(|id| below.contains_key(id)) {
                for &lower in owners {
                    let mut uses = |a: u64, b: u64| {
                        let found = under.entry(a).or_insert_with(|| beneath(below, a));
                        found.contains(&b)
                    };
                    if lower == upper || !uses(upper, lower) || uses(lower, upper) {
                        continue;
                    }
                    let [above, beneath] = [upper, lower].map(|id| homes.has[&id][&shaped]);
                    if above < beneath {
                        lost.push((lower, shaped));
                    } else if above > 0 || definitions.contains_key(&lower) {
                        lost.push((upper, shaped));
                    }
                }
            }
        }
        for (id, shaped) in lost {
            homes.has.entry(id).or_default().remove(&shaped);
            homes.of.entry(shaped).or_default().retain(|&o| o != id);
        }
        homes
    }

    fn of(&self, shaped: u64) -> &[u64] {
        self.of.get(&shaped).map_or(&[], Vec::as_slice)
    }
}

/// Whether the entity is a shape, and not a drawing that shows one.
pub(crate) fn is_shape(entity: &Entity) -> bool {
    let shape = |(kind, _): &(Name, Vec<Param>)| kind.ends_with("SHAPE_REPRESENTATION");
    entity.parts.iter().any(shape) && entity.part("DRAUGHTING_MODEL").is_none()
}

/// Every link of the graph that places one representation in another, less the
/// relationships that usages name.
fn placing_links(graph: &Graph, named: &BTreeSet<u64>) -> Vec<Link> {
    let mut links = Vec::new();
    if graph
        .values()
        .any(|entity| entity.part("MAPPED_ITEM").is_some())
    {
        for &using in graph.keys() {
            let items = representation(graph, using).map_or_else(Vec::new, |(items, _)| items);
            let mut seen = BTreeSet::new();
            for item in items.into_iter().filter(|&item| seen.insert(item)) {
                if let Some(inner) = mapped_item(graph, using, item) {
                    links.push(Link {
                        inner,
                        mapped: true,
                    });
                }
            }
        }
    }
    for (&entity, entry) in graph {
        if entry.part(TRANSFORMED).is_some()
            && !named.contains(&entity)
            && let Some((child, parent, Some(transform))) = related(graph, entity)
            && let Some(placement) = placement(graph, transform, child, parent, false)
        {
            links.push(Link {
                inner: Inner {
                    entity,
                    parent,
                    child,
                    placement,
                },
                mapped: false,
            });
        }
    }
    links
}

/// Where a placement puts something, near enough to tell two positions apart.
/// Nothing for one that cannot be read, which is like no other.
type Spot = Option<PlaceNumbers>;

fn spot(source: &ParsedStep, placement: Placement, dec: &mut Decider) -> Spot {
    let unit = |id| representation_scale(source.source_graph(), id).unwrap_or_else(Rational::one);
    Place::of_child(source, placement, unit, dec).map(|place| place.numbers())
}

fn same(a: &Spot, b: &Spot) -> bool {
    matches!((a, b), (Some(a), Some(b)) if a.is_near(b))
}

/// A link that shows one definition's shape inside another.
struct Shown {
    link: Link,
    parent: u64,
    /// The definitions that have the shape.
    children: Vec<u64>,
    place: Spot,
    spent: bool,
}

const TRANSFORMED: &str = "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION";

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
    pub(crate) fn read(source: &ParsedStep, dec: &mut Decider) -> Self {
        let graph = source.source_graph();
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
        }

        let named: BTreeSet<u64> = transforms.values().flatten().copied().collect();
        let ends = |args: &[Param]| Some((as_ref(args.get(3)?)?, as_ref(args.get(4)?)?));
        let used: BTreeSet<(u64, u64)> = usages.values().filter_map(|args| ends(args)).collect();
        // Shapes of a usage itself show the child in the parent.
        let mut shown_in = BTreeMap::<u64, BTreeSet<u64>>::new();
        for (usage, shapes) in &usage_shapes {
            if let Some((parent, _)) = usages.get(usage).and_then(|args| ends(args)) {
                for &shaped in shapes {
                    shown_in.entry(shaped).or_default().insert(parent);
                }
            }
        }
        let shown = tree.find_homes(
            graph,
            &links,
            placing_links(graph, &named),
            &used,
            &shown_in,
        );
        let mut shown: Vec<Shown> = shown
            .into_iter()
            .map(|(link, parent, children)| Shown {
                link,
                parent,
                children,
                place: spot(source, link.inner.placement, dec),
                spent: false,
            })
            .collect();
        let mut queues = BTreeMap::<(u64, u64), Vec<usize>>::new();
        for (index, one) in shown.iter().enumerate() {
            for &child in &one.children {
                queues.entry((one.parent, child)).or_default().push(index);
            }
        }

        // What each usage says of itself, and one link that says the same.
        let mut spots = BTreeMap::<(u64, u64), Vec<Spot>>::new();
        let mut unmatched = Vec::new();
        let origin = Some(Place::identity().numbers());
        for (&id, args) in &usages {
            let Some(pair) = ends(args) else { continue };
            let queue = queues.get(&pair).map_or(&[][..], Vec::as_slice);
            let mut placement = Ok(None);
            if let Some(relationships) = transforms.get(&id) {
                placement = tree.stated(source, relationships, pair, dec);
                if let Ok(Some(stated)) = placement
                    && !queue.is_empty()
                {
                    let place = spot(source, stated, dec);
                    let twin = queue
                        .iter()
                        .find(|&&i| !shown[i].spent && same(&shown[i].place, &place));
                    match twin {
                        Some(&twin) => shown[twin].spent = true,
                        None => unmatched.push(pair),
                    }
                    spots.entry(pair).or_default().push(place);
                }
            }
            tree.usages.push(Usage {
                entity: id,
                parent: pair.0,
                child: pair.1,
                name: assembly_name(args.get(1)),
                label: assembly_name(args.get(5))
                    .filter(|label| !label.is_empty())
                    .or_else(|| assembly_name(args.first()))
                    .unwrap_or_default(),
                placement,
            });
        }
        // A usage that does not say takes a link: its own shape's, or the next that
        // puts the part where no other usage has it.
        for own_shape in [true, false] {
            for usage in &mut tree.usages {
                let pair = (usage.parent, usage.child);
                if !matches!(usage.placement, Ok(None)) {
                    continue;
                }
                let own = usage_shapes.get(&usage.entity);
                let queue = queues.get(&pair).map_or(&[][..], Vec::as_slice);
                let taken = spots.entry(pair).or_default();
                let next = if own_shape {
                    let own = |i: usize| own?.contains(&shown[i].link.inner.parent).then_some(());
                    queue.iter().find(|&&i| !shown[i].spent && own(i).is_some())
                } else {
                    let near = |i: usize, place: &Spot| same(&shown[i].place, place);
                    let mut free = queue.iter().filter(|&&i| !shown[i].spent);
                    free.clone()
                        .find(|&&i| !taken.iter().any(|place| near(i, place)))
                        .or_else(|| free.next())
                };
                let place = match next {
                    Some(&next) => {
                        shown[next].spent = true;
                        usage.placement = Ok(Some(shown[next].link.inner.placement));
                        shown[next].place
                    }
                    None if own_shape => continue,
                    None => origin,
                };
                taken.push(place);
            }
        }
        // A mapped item elsewhere than its usage says still shows that usage.
        for pair in unmatched {
            let mut queue = queues.get(&pair).into_iter().flatten();
            if let Some(&next) = queue.find(|&&i| shown[i].link.mapped && !shown[i].spent) {
                shown[next].spent = true;
            }
        }
        // What is left places the part again, unless a record of another kind has it
        // there already. Two mapped items at one place are two items.
        let mut mapped = Vec::new();
        for one in shown.iter().filter(|one| !one.spent) {
            if !one.link.mapped {
                for (pair, place) in mapped.drain(..) {
                    spots.entry(pair).or_default().push(place);
                }
            }
            let pairs = one.children.iter().map(|&child| (one.parent, child));
            let mut stated = pairs.clone().filter_map(|pair| spots.get(&pair)).flatten();
            if stated.any(|place| same(place, &one.place)) {
                continue;
            }
            let Some(pair) = pairs
                .clone()
                .find(|pair| used.contains(pair))
                .or_else(|| pairs.clone().next())
            else {
                continue;
            };
            let entity = one.link.inner.entity;
            if one.link.mapped {
                mapped.push((pair, one.place));
            } else {
                spots.entry(pair).or_default().push(one.place);
            }
            tree.usages.push(Usage {
                entity,
                parent: pair.0,
                child: pair.1,
                name: assembly_name(graph[&entity].part("MAPPED_ITEM").and_then(<[_]>::first)),
                label: String::new(),
                placement: Ok(Some(one.link.inner.placement)),
            });
        }
        tree.find_idle(graph);
        tree
    }

    /// Gives each definition its representations, and finds the links that show
    /// one definition's shape in another, each with who shows and who has it.
    /// The others place a representation within one definition or without any.
    fn find_homes(
        &mut self,
        graph: &Graph,
        related: &RepresentationLinks,
        links: Vec<Link>,
        used: &BTreeSet<(u64, u64)>,
        shown_in: &BTreeMap<u64, BTreeSet<u64>>,
    ) -> Vec<(Link, u64, Vec<u64>)> {
        let mut below = BTreeMap::<u64, BTreeSet<u64>>::new();
        for &(parent, child) in used {
            below.entry(parent).or_default().insert(child);
        }
        let mut placers = BTreeMap::<u64, BTreeSet<u64>>::new();
        let mut homes = Homes::read(related, &self.definitions, placers.keys(), &below);
        let mut shown = Vec::new();
        // Each round can find a link between two homes that only the last one
        // told apart. The nesting of a file does not add rounds.
        for _ in 0..16 {
            let mut grown = false;
            shown.clear();
            self.inner.clear();
            for &link in &links {
                let Some(link) = self.oriented(link, &homes, used) else {
                    continue;
                };
                let Inner { parent, child, .. } = link.inner;
                let holders: BTreeSet<u64> = homes
                    .of(parent)
                    .iter()
                    .chain(shown_in.get(&parent).into_iter().flatten())
                    .copied()
                    .collect();
                if holders.is_empty() {
                    // A drawing or a view shows a part and does not place it.
                    if !link.mapped || graph.get(&parent).is_some_and(is_shape) {
                        grown |= !placers.contains_key(&parent);
                        placers.entry(parent).or_default();
                    }
                    continue;
                }
                let mut lone = false;
                for holder in holders {
                    let defined = self.definitions.contains_key(&holder);
                    let others: Vec<u64> = homes
                        .of(child)
                        .iter()
                        .copied()
                        .filter(|id| *id != holder && self.definitions.contains_key(id))
                        .collect();
                    let under = below.entry(holder).or_default();
                    for &other in &others {
                        grown |= under.insert(other);
                    }
                    if others.is_empty() || !defined {
                        lone = true;
                        grown |= holder != child && under.insert(child);
                    }
                    if defined && !others.is_empty() {
                        shown.push((link, holder, others));
                    }
                }
                if lone {
                    grown |= placers.entry(child).or_default().insert(parent);
                    if !link.mapped {
                        self.inner.entry(parent).or_default().push(link.inner);
                    }
                }
            }
            if !grown {
                break;
            }
            homes = Homes::read(related, &self.definitions, placers.keys(), &below);
        }
        let defined = |id: &u64| self.definitions.contains_key(id);
        self.roots = placers
            .iter()
            .filter(|(id, placers)| placers.is_empty() && !homes.of(**id).iter().any(defined))
            .map(|(&id, _)| id)
            .collect();
        let starts = self.definitions.keys().chain(&self.roots).copied();
        let mut reached: BTreeSet<u64> = starts.flat_map(|id| beneath(&below, id)).collect();
        for &id in placers.keys() {
            if !placers[&id].is_empty() && reached.insert(id) {
                reached.extend(beneath(&below, id));
                self.roots.push(id);
            }
        }
        for (id, steps) in homes.has {
            let all = steps.into_keys().collect();
            match self.definitions.get_mut(&id) {
                Some(definition) => definition.representations = all,
                None => {
                    self.groups.insert(id, all);
                }
            }
        }
        let mapped = shown.iter().filter(|(link, ..)| link.mapped);
        self.mapped = mapped.map(|(link, ..)| link.inner.entity).collect();
        shown
    }

    /// The link with its parent and child as the product structure has them,
    /// where it has them. Nothing for a relationship between two shapes that one
    /// definition names, which hold what they hold already.
    fn oriented(&self, link: Link, homes: &Homes, used: &BTreeSet<(u64, u64)>) -> Option<Link> {
        if link.mapped {
            return Some(link);
        }
        let Inner { parent, child, .. } = link.inner;
        let of = |shaped| {
            let owners = homes.of(shaped).iter().copied();
            owners.filter(|id| self.definitions.contains_key(id))
        };
        if of(child).any(|id| homes.has[&id][&child] == 0 && homes.has[&id].contains_key(&parent)) {
            return None;
        }
        let uses = |a, b| of(a).any(|x| of(b).any(|y| used.contains(&(x, y))));
        let inside_out = of(parent).next().is_none() && of(child).next().is_some();
        if !inside_out && !(uses(child, parent) && !uses(parent, child)) {
            return Some(link);
        }
        Some(Link {
            inner: Inner {
                parent: child,
                child: parent,
                placement: Placement {
                    inverted: !link.inner.placement.inverted,
                    ..link.inner.placement
                },
                ..link.inner
            },
            mapped: false,
        })
    }

    /// The position the relationships of one usage state. Several may state the
    /// same one.
    fn stated(
        &self,
        source: &ParsedStep,
        relationships: &[u64],
        (parent, child): (u64, u64),
        dec: &mut Decider,
    ) -> Result<Option<Placement>, &'static str> {
        let mut found = None;
        let mut seen = BTreeSet::new();
        for &relationship in relationships.iter().filter(|&&id| seen.insert(id)) {
            let next = self.relationship(source.source_graph(), relationship, parent, child)?;
            let (Some(first), Some(next)) = (found, next) else {
                found = found.or(next);
                continue;
            };
            let [first, next] = [first, next].map(|placement| spot(source, placement, dec));
            if !same(&first, &next) {
                return Err("has multiple transforms");
            }
        }
        Ok(found)
    }

    /// The name of the product that a representation item is the shape of, or its number
    /// where it has no name.
    pub(crate) fn product_of(&self, graph: &Graph, item: u64) -> Option<String> {
        let holds =
            |id: &u64| representation(graph, *id).is_some_and(|(own, _)| own.contains(&item));
        let named = |own: &Definition| {
            let mut texts = [&own.name, &own.number].into_iter().flatten();
            texts.find(|text| !text.is_empty()).cloned()
        };
        let mut homes = (self.definitions.values())
            .filter(|definition| definition.representations.iter().any(holds));
        homes.find_map(named)
    }

    /// The representations a definition shows without another: its own and those
    /// placed inside it.
    pub(crate) fn within(&self, graph: &Graph, definition: u64) -> BTreeSet<u64> {
        let mut found = self.definitions[&definition].representations.clone();
        if self.groups.is_empty() {
            return found;
        }
        let mut pending: Vec<u64> = found.iter().copied().collect();
        while let Some(id) = pending.pop() {
            let items = representation(graph, id).map_or_else(Vec::new, |(items, _)| items);
            let mapped = items
                .into_iter()
                .filter(|item| !self.mapped.contains(item))
                .filter_map(|item| mapped_item(graph, id, item));
            let related = self.inner.get(&id).into_iter().flatten().copied();
            for inner in mapped.chain(related) {
                for &shaped in self.groups.get(&inner.child).into_iter().flatten() {
                    if found.insert(shaped) {
                        pending.push(shaped);
                    }
                }
            }
        }
        found
    }

    /// Finds what a definition lists that another definition places: one it uses,
    /// or any where nothing uses it. Two shapes can hold one solid.
    fn find_idle(&mut self, graph: &Graph) {
        let mut holders = BTreeMap::<u64, Vec<(u64, bool)>>::new();
        for (&id, definition) in &self.definitions {
            let mut seen = BTreeSet::new();
            for shaped in self.within(graph, id) {
                let direct = definition.representations.contains(&shaped);
                for item in representation(graph, shaped).map_or_else(Vec::new, |(items, _)| items)
                {
                    let frame = graph.get(&item).is_none_or(|e| e.part(AXES).is_some());
                    if !frame && seen.insert((item, direct)) {
                        holders.entry(item).or_default().push((id, direct));
                    }
                }
            }
        }
        holders.retain(|_, held| held.iter().any(|(id, _)| *id != held[0].0));
        if holders.is_empty() {
            return;
        }
        let used: BTreeSet<u64> = self.usages.iter().map(|usage| usage.child).collect();
        let mut below = BTreeMap::<u64, BTreeSet<u64>>::new();
        for usage in &self.usages {
            below.entry(usage.parent).or_default().insert(usage.child);
        }
        let mut under = BTreeMap::new();
        for (item, held) in holders {
            let first = held.iter().find(|(_, direct)| *direct).map(|(id, _)| *id);
            let placed = held.iter().any(|(id, _)| used.contains(id));
            for &(id, _) in held.iter().filter(|(_, direct)| *direct) {
                let elsewhere = if used.contains(&id) {
                    false
                } else {
                    let linked = held.iter().any(|&(other, direct)| other != id && !direct);
                    placed || linked || first != Some(id)
                };
                if elsewhere
                    || below.contains_key(&id) && {
                        let under = under.entry(id).or_insert_with(|| beneath(&below, id));
                        !under.contains(&id) && held.iter().any(|(other, _)| under.contains(other))
                    }
                {
                    self.idle.entry(id).or_default().insert(item);
                }
            }
        }
        let idle = &self.idle;
        self.usages.retain(|usage| {
            !(self.mapped.contains(&usage.entity)
                && idle
                    .get(&usage.parent)
                    .is_some_and(|items| items.contains(&usage.entity)))
        });
    }

    /// The definitions to start from: those nothing uses, and one of each circle
    /// that no such definition leads to.
    pub(crate) fn tops(&self) -> Vec<u64> {
        let mut below = BTreeMap::<u64, BTreeSet<u64>>::new();
        let mut used = BTreeSet::new();
        for usage in &self.usages {
            below.entry(usage.parent).or_default().insert(usage.child);
            used.insert(usage.child);
        }
        let (circled, mut tops): (Vec<u64>, Vec<u64>) =
            self.definitions.keys().partition(|id| used.contains(id));
        let mut reached = BTreeSet::new();
        let mut pending = tops.clone();
        let mut circled = circled.into_iter();
        loop {
            while let Some(id) = pending.pop() {
                if reached.insert(id) {
                    pending.extend(below.get(&id).into_iter().flatten());
                }
            }
            let Some(next) = circled.find(|id| !reached.contains(id)) else {
                return tops;
            };
            tops.push(next);
            pending.push(next);
        }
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
pub(crate) fn related(graph: &Graph, relationship: u64) -> Option<(u64, u64, Option<u64>)> {
    let entry = graph.get(&relationship)?;
    let args = match entry.parts.as_slice() {
        [(_, args)] => args.as_slice(),
        _ => entry.part("REPRESENTATION_RELATIONSHIP")?,
    };
    let transform = match entry.part(TRANSFORMED) {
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
