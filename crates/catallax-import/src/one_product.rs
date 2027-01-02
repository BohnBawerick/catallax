//! Several finished STEP files as one part.
//!
//! A part can have several solids: a box and its lid, or what a cut left of a body. Each is
//! made and judged on its own, and has its own file, exact or within a tolerance. Here the
//! solids of those files become the items of one product. No number of them is changed, so
//! each stands where its file has it, and nothing of its shape is worked out again.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Refusal};

use crate::assembly::encode;
use crate::geometry_source::{quoted, write_instance};
use crate::part21::{Document, Entity, Graph, Param, parse_document};
use crate::recorded;

/// A finished file with the solids of one body.
#[derive(Clone, Copy, Debug)]
pub struct PartFile<'a> {
    /// What the solid is called in the part. Empty where it keeps the name its file has.
    pub name: &'a str,
    /// The file, with one product.
    pub step: &'a [u8],
}

fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

/// What says which product a file's items belong to, and how they are measured.
struct Head {
    /// The items of the representation that are no placement.
    items: Vec<u64>,
    representation: u64,
    context: u64,
    /// Each record that the joined file has once, by what it is.
    once: BTreeMap<&'static str, u64>,
}

/// Kinds that belong to the product of a file and are said once in the joined one.
const SAID_ONCE: [&str; 3] = [
    "APPLICATION_PROTOCOL_DEFINITION",
    "PRODUCT_RELATED_PRODUCT_CATEGORY",
    "APPLICATION_CONTEXT",
];

fn reference(values: Option<&[Param]>, at: usize) -> Option<u64> {
    match values?.get(at)? {
        Param::Ref(id) => Some(*id),
        Param::List(all) => match all.as_slice() {
            [Param::Ref(id)] => Some(*id),
            _ => None,
        },
        _ => None,
    }
}

fn references(value: &Param, out: &mut Vec<u64>) {
    match value {
        Param::Ref(id) => out.push(*id),
        value => {
            for value in value.inner().unwrap_or_default() {
                references(value, out);
            }
        }
    }
}

fn all_of(entity: &Entity) -> Vec<u64> {
    let mut out = Vec::new();
    for value in entity.parts.iter().flat_map(|(_, values)| values) {
        references(value, &mut out);
    }
    out
}

impl Head {
    fn of(graph: &Graph) -> Result<Self, Refusal> {
        let odd = || {
            refuse(
                "step.join-not-one-part",
                "a file to be joined has to hold one product with its solids, and no assembly",
            )
        };
        let mut links = graph
            .iter()
            .filter(|(_, entity)| entity.type_name() == "SHAPE_DEFINITION_REPRESENTATION");
        let (Some((&link, entity)), None) = (links.next(), links.next()) else {
            return Err(odd());
        };
        let follow = |id: u64, kind: &str, at: usize| {
            reference(graph.get(&id).and_then(|own| own.part(kind)), at).ok_or_else(odd)
        };
        let own = entity.part("SHAPE_DEFINITION_REPRESENTATION");
        let shape = reference(own, 0).ok_or_else(odd)?;
        let representation = reference(own, 1).ok_or_else(odd)?;
        let definition = follow(shape, "PRODUCT_DEFINITION_SHAPE", 2)?;
        let formation = follow(definition, "PRODUCT_DEFINITION", 2)?;
        let design = follow(definition, "PRODUCT_DEFINITION", 3)?;
        let held = &graph.get(&formation).ok_or_else(odd)?.parts[0].1;
        let product = reference(Some(held), 2).ok_or_else(odd)?;
        let market = follow(product, "PRODUCT", 3)?;
        let [(_, held)] = graph.get(&representation).ok_or_else(odd)?.parts.as_slice() else {
            return Err(odd());
        };
        let context = reference(Some(held), 2).ok_or_else(odd)?;
        let Some(Param::List(items)) = held.get(1) else {
            return Err(odd());
        };
        let mut all = Vec::new();
        for item in items {
            references(item, &mut all);
        }
        let placed = |id: &u64| {
            let kind = graph.get(id).map(Entity::type_name);
            kind.is_some_and(|kind| kind.starts_with("AXIS2_PLACEMENT"))
        };
        all.retain(|id| !placed(id));
        if all.is_empty() {
            return Err(odd());
        }
        Ok(Self {
            items: all,
            representation,
            context,
            once: BTreeMap::from([
                ("link", link),
                ("shape", shape),
                ("representation", representation),
                ("definition", definition),
                ("formation", formation),
                ("design", design),
                ("product", product),
                ("market", market),
                ("context", context),
            ]),
        })
    }
}

/// The entity that says how closely the lengths of a context are known, with the number.
fn uncertainty(graph: &Graph, context: u64) -> Option<(u64, Rational)> {
    let own = graph.get(&context)?;
    let id = reference(own.part("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"), 0)?;
    let measure = graph.get(&id)?.part("UNCERTAINTY_MEASURE_WITH_UNIT")?;
    match measure.first()?.as_typed()?.1.first()? {
        Param::Number(number) => Some((id, Rational::parse(&number.text()).ok()?)),
        _ => None,
    }
}

/// Everything of a file but its product: what its items are made of, with colours, layers
/// and whatever else is said of them.
fn belongings(graph: &Graph, head: &Head, dec: &mut Decider) -> Result<BTreeSet<u64>, Refusal> {
    let left: BTreeSet<u64> = head.once.values().copied().collect();
    let said_once = |entity: &Entity| SAID_ONCE.contains(&entity.type_name());
    let mut named = BTreeSet::new();
    for entity in graph.values() {
        dec.charge_work(1)?;
        named.extend(all_of(entity));
    }
    let roots = graph
        .iter()
        .filter(|(id, entity)| !named.contains(id) && !left.contains(id) && !said_once(entity));
    let mut pending: Vec<u64> = roots.map(|(id, _)| *id).collect();
    pending.extend(&head.items);
    let mut own = BTreeSet::new();
    while let Some(id) = pending.pop() {
        if left.contains(&id) || !own.insert(id) {
            continue;
        }
        dec.charge_work(1)?;
        let entity = graph
            .get(&id)
            .ok_or_else(|| refuse("step.join-broken", format!("the file has no entity #{id}")))?;
        pending.extend(all_of(entity));
    }
    Ok(own)
}

/// Gives the solids of a file the name that they have in the part, which is written as the
/// file has it. Of several, each after the first has its number too.
fn name_items(graph: &mut Graph, items: &[u64], name: &str) {
    if name.is_empty() {
        return;
    }
    for (index, item) in items.iter().enumerate() {
        let Some(entity) = graph.get_mut(item) else {
            continue;
        };
        let whole = entity
            .parts
            .iter()
            .position(|(kind, _)| kind == "REPRESENTATION_ITEM");
        if let Some(own @ Param::Str(_)) = entity.parts[whole.unwrap_or(0)].1.first_mut() {
            *own = Param::Str(match index {
                0 => name.into(),
                _ => format!("{name} ({})", index + 1).as_str().into(),
            });
        }
    }
}

/// Joins finished STEP files into one file with one product, which has the solids of all of
/// them as they are. Read back it is one part: [`crate::tolerant::opened::OpenedStep`] gives
/// each solid with its name, and `product_of` gives the one product for all of them.
///
/// The files state their lengths in the same unit, as those do that this kernel writes. A
/// file states one tolerance, so the joined one states the widest. Solids may touch or reach
/// into each other: whether they may is for the caller to say.
pub fn join_step_solids(
    product: &str,
    solids: &[PartFile<'_>],
    dec: &mut Decider,
) -> Result<Vec<u8>, Refusal> {
    let bytes: u64 = solids.iter().map(|own| own.step.len() as u64).sum();
    // As much as reading them and writing one.
    dec.charge_work(bytes.div_ceil(2))?;
    let mut joined: Option<(Document, Head, Rational)> = None;
    let mut records = Vec::with_capacity(solids.len());
    let mut noted = 0;
    for own in solids {
        dec.check_deadline()?;
        records.push(recorded::Header::of(own.step));
        let malformed = |why: crate::ImportRefusal| refuse("step.join-source", format!("{why:?}"));
        let mut file = parse_document(own.step).map_err(malformed)?;
        let scale = crate::recognize::source_length_scale(&file.graph, dec).map_err(malformed)?;
        let head = Head::of(&file.graph)?;
        name_items(&mut file.graph, &head.items, &encode(own.name));
        noted += usize::from(file.graph.values().any(|own| own.part("DATUM").is_some()));
        if noted > 1 {
            // Two datums of one part cannot have one letter.
            return Err(refuse(
                "step.join-notes",
                "more than one of the files has datums, and a part has each letter once",
            ));
        }
        let Some((all, first, unit)) = &mut joined else {
            joined = Some((file, head, scale));
            continue;
        };
        let degrees = |graph: &Graph, head: &Head| {
            crate::recognize::degree_context(graph, head.items.first().copied()).map_err(malformed)
        };
        if *unit != scale || degrees(&all.graph, first)? != degrees(&file.graph, &head)? {
            return Err(refuse(
                "step.join-units",
                "the files state their lengths or angles in different units",
            ));
        }
        take_in(all, first, &file.graph, &head, dec)?;
    }
    let Some((mut file, head, _)) = joined else {
        return Err(refuse("step.join-nothing", "a part needs a solid"));
    };
    if !product.is_empty()
        && let Some(entity) = file.graph.get_mut(&head.once["product"])
    {
        for value in entity.parts[0].1.iter_mut().take(2) {
            *value = Param::Str(encode(product).into());
        }
    }
    let mut out = String::with_capacity(bytes as usize + 1024);
    out.push_str("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((");
    for (index, note) in recorded::Header::joined(&records).iter().enumerate() {
        out.push_str(if index > 0 { "," } else { "" });
        quoted(&mut out, note);
    }
    out.push_str("),'2;1');\nFILE_NAME(");
    quoted(&mut out, &encode(&format!("{product}.step")));
    out.push_str(",'1970-01-01T00:00:00',(''),(''),'catallax','catallax','');\nFILE_SCHEMA((");
    for (index, schema) in file.schemas.iter().enumerate() {
        out.push_str(if index > 0 { "," } else { "" });
        quoted(&mut out, schema);
    }
    out.push_str("));\nENDSEC;\nDATA;\n");
    for (id, entity) in &file.graph {
        dec.check_deadline()?;
        write_instance(&mut out, *id, entity);
    }
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    Ok(out.into_bytes())
}

/// Takes the solids of another file into the first one.
fn take_in(
    all: &mut Document,
    first: &Head,
    other: &Graph,
    head: &Head,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut next = all.graph.keys().next_back().copied().unwrap_or(0);
    // What both say once is the first one's.
    let mut number: BTreeMap<u64, u64> = BTreeMap::new();
    for (what, id) in &head.once {
        number.insert(*id, first.once[what]);
    }
    let own = belongings(other, head, dec)?;
    for id in &own {
        next += 1;
        number.insert(*id, next);
    }
    fn renumber(value: &mut Param, number: &BTreeMap<u64, u64>) -> bool {
        match value {
            Param::Ref(id) => match number.get(id) {
                Some(new) => {
                    *id = *new;
                    true
                }
                None => false,
            },
            value => (value.inner_mut().unwrap_or_default().iter_mut())
                .all(|value| renumber(value, number)),
        }
    }
    for id in &own {
        let mut entity = other[id].clone();
        let values = entity.parts.iter_mut().flat_map(|(_, values)| values);
        for value in values {
            if !renumber(value, &number) {
                return Err(refuse(
                    "step.join-broken",
                    format!("#{id} of a file names an entity that is not in it"),
                ));
            }
        }
        all.graph.insert(number[id], entity);
    }
    let kind = |graph: &Graph, id: u64| graph.get(&id).map(|own| own.type_name().to_owned());
    let same = kind(&all.graph, first.representation) == kind(other, head.representation);
    if let Some(entity) = all.graph.get_mut(&first.representation) {
        let (kind, values) = &mut entity.parts[0];
        if !same {
            // One that may hold solids and surfaces side by side.
            *kind = "SHAPE_REPRESENTATION".into();
        }
        if let Some(Param::List(items)) = values.get_mut(1) {
            items.extend(head.items.iter().map(|item| Param::Ref(number[item])));
        }
    }
    if let (Some((id, known)), Some((from, wider))) = (
        uncertainty(&all.graph, first.context),
        uncertainty(other, head.context),
    ) && wider > known
    {
        let measure = other[&from].parts[0].1[0].clone();
        if let Some(entity) = all.graph.get_mut(&id) {
            entity.parts[0].1[0] = measure;
        }
    }
    Ok(())
}
