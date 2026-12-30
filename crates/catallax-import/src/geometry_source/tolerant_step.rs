//! Serialize labelled body graphs with their retained source context.
//! Geometry authority remains separate for native and selected-body artifacts.

use std::collections::BTreeSet;
use std::fmt::Write;

use catallax_numbers::{Decider, Rational, Refusal};

use super::ParsedStep;
use crate::part21::{Entity, Graph, Param};

/// What is written, with how far healing moved a corner of it, in the file's length unit.
pub(crate) enum StepGraphKind {
    Native(Option<f64>),
    Selected(Option<f64>),
}

/// Entities already in their Part 21 form, with every reference checked. A
/// file of several million entities takes many times its text to hold as
/// parameters, so what is finished is kept as the text it ends as.
pub(crate) struct Written {
    ids: std::ops::Range<u64>,
    text: String,
}

impl Written {
    /// The entities of `part`, whose names fill `ids`. A reference is to one
    /// of them or to one that `source` has.
    pub(crate) fn new(
        part: Graph,
        ids: std::ops::Range<u64>,
        source: &Graph,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut text = String::with_capacity(part.len() * 80);
        let bound = |id: &u64| ids.contains(id) || source.contains_key(id);
        for (id, entity) in part {
            write_checked(&mut text, id, &entity, &bound, dec)?;
        }
        text.shrink_to_fit();
        Ok(Self { ids, text })
    }
}

fn write_checked(
    output: &mut String,
    id: u64,
    entity: &Entity,
    bound: &impl Fn(&u64) -> bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    dec.check_deadline()?;
    dec.charge_work(1)?;
    for (_, parameters) in &entity.parts {
        for parameter in parameters {
            validate(parameter, bound, dec)?;
        }
    }
    write_instance(output, id, entity);
    Ok(())
}

impl ParsedStep {
    /// Immutable declarations for the native tolerant topology mapper.
    pub(crate) fn source_graph(&self) -> &Graph {
        &self.graph
    }

    /// Serialize actual parsed geometry and repaired topology, not input bytes.
    /// The evidence travels in ignored report comments; no exact authority is inferred.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn write_step_graph(
        &self,
        changes: &Graph,
        schemas: &[String],
        evidence_json: &str,
        ids: Option<BTreeSet<u64>>,
        written: Vec<Written>,
        kind: StepGraphKind,
        dec: &mut Decider,
    ) -> Result<Vec<u8>, Refusal> {
        let ids = ids.unwrap_or_else(|| self.graph.keys().chain(changes.keys()).copied().collect());
        let after: usize = written.iter().map(|part| part.text.len()).sum();
        let mut output = String::with_capacity(evidence_json.len() + ids.len() * 80 + after);
        output.push_str("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((");
        let (description, file_name, moved) = match kind {
            StepGraphKind::Native(moved) => (
                "CATALLAX TOLERANT: sampled native B-rep, not certified; per-entity millimetre tolerances and repair/check record: CATALLAX_REPORT_JSON comments",
                "catallax-tolerant.step",
                moved,
            ),
            StepGraphKind::Selected(moved) => (
                "CATALLAX SELECTED BODY DOCUMENT: retained source occurrences and separately labelled selected body exports; CATALLAX_REPORT_JSON comments",
                "catallax-selected.step",
                moved,
            ),
        };
        quoted(&mut output, description);
        if let Some(moved) = moved {
            output.push(',');
            quoted(&mut output, &crate::recorded::moved_note(moved));
        }
        output.push_str("),'2;1');\nFILE_NAME(");
        quoted(&mut output, file_name);
        output.push_str(",'',(''),(''),'Catallax','Catallax','');\nFILE_SCHEMA((");
        if schemas.is_empty() {
            quoted(&mut output, "AUTOMOTIVE_DESIGN");
        } else {
            for (index, schema) in schemas.iter().enumerate() {
                if index > 0 {
                    output.push(',');
                }
                quoted(&mut output, schema);
            }
        }
        output.push_str("));\nENDSEC;\n");
        // Concatenating comment payloads reconstructs one JSON report. Escaped
        // JSON slashes cannot start or terminate STEP comments, even in names.
        let mut remaining = evidence_json;
        while !remaining.is_empty() {
            dec.check_deadline()?;
            let mut end = remaining.len().min(2048);
            while !remaining.is_char_boundary(end) {
                end -= 1;
            }
            output.push_str("/* CATALLAX_REPORT_JSON ");
            for character in remaining[..end].chars() {
                if character == '/' {
                    output.push('\\');
                }
                output.push(character);
            }
            output.push_str(" */\n");
            remaining = &remaining[end..];
        }
        output.push_str("DATA;\n");
        let bound = |id: &u64| {
            self.graph.contains_key(id)
                || changes.contains_key(id)
                || written.iter().any(|part| part.ids.contains(id))
        };
        for id in ids {
            let entity = changes
                .get(&id)
                .or_else(|| self.graph.get(&id))
                .expect("union key");
            write_checked(&mut output, id, entity, &bound, dec)?;
        }
        // Each part's text goes as soon as the file has it.
        for part in written {
            output.push_str(&part.text);
        }
        output.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        // As much as reading it: a unit for four bytes.
        dec.charge_work((output.len() as u64).div_ceil(4))?;
        Ok(output.into_bytes())
    }
}

/// Appends one entity instance as a Part 21 statement.
pub(crate) fn write_instance(output: &mut String, id: u64, entity: &Entity) {
    write!(output, "#{id}=").expect("string formatting");
    if entity.parts.len() == 1 {
        let (kind, parameters) = &entity.parts[0];
        output.push_str(kind);
        parameters_text(output, parameters);
    } else {
        output.push('(');
        for (kind, parameters) in &entity.parts {
            output.push_str(kind);
            parameters_text(output, parameters);
        }
        output.push(')');
    }
    output.push_str(";\n");
}

pub(crate) fn step_reachable(
    source: &Graph,
    changes: &Graph,
    roots: &[u64],
    dec: &mut Decider,
) -> Result<BTreeSet<u64>, Refusal> {
    let mut seen = BTreeSet::new();
    step_extend_reachable(source, changes, roots, &mut seen, dec)?;
    Ok(seen)
}

pub(crate) fn step_extend_reachable(
    source: &Graph,
    changes: &Graph,
    roots: &[u64],
    seen: &mut BTreeSet<u64>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    fn references(value: &Param, pending: &mut Vec<u64>) {
        match value {
            Param::Ref(id) => pending.push(*id),
            value => {
                for value in value.inner().unwrap_or_default() {
                    references(value, pending);
                }
            }
        }
    }
    let mut pending = roots.to_vec();
    while let Some(id) = pending.pop() {
        // Looking an entity up is what costs. Its numbers are passed over.
        dec.charge_work(1)?;
        if !seen.insert(id) {
            continue;
        }
        let entity = changes
            .get(&id)
            .or_else(|| source.get(&id))
            .ok_or_else(|| {
                Refusal::new(
                    "import.tolerant-broken-reference",
                    format!("absent entity #{id}"),
                )
            })?;
        for (_, parameters) in &entity.parts {
            for value in parameters {
                references(value, &mut pending);
            }
        }
    }
    Ok(())
}

pub(crate) fn product_representations(
    graph: &Graph,
    dec: &mut Decider,
) -> Result<Vec<u64>, Refusal> {
    fn product_bound(graph: &Graph, root: u64, dec: &mut Decider) -> Result<bool, Refusal> {
        let mut pending = vec![root];
        let mut seen = BTreeSet::new();
        while let Some(id) = pending.pop() {
            dec.charge_work(1)?;
            if !seen.insert(id) {
                continue;
            }
            let Some(entity) = graph.get(&id) else {
                continue;
            };
            if entity.parts.iter().any(|(kind, _)| {
                kind == "PRODUCT_DEFINITION"
                    || kind == "PRODUCT_DEFINITION_RELATIONSHIP"
                    || kind.ends_with("USAGE_OCCURRENCE")
            }) {
                return Ok(true);
            }
            for (kind, parameters) in &entity.parts {
                if matches!(
                    kind.as_str(),
                    "PRODUCT_DEFINITION_SHAPE" | "PROPERTY_DEFINITION" | "SHAPE_ASPECT"
                ) && let Some(Param::Ref(target)) = parameters.get(2)
                {
                    pending.push(*target);
                }
            }
        }
        Ok(false)
    }
    let mut roots = Vec::new();
    for entity in graph.values() {
        dec.charge_work(1)?;
        if entity.part("SHAPE_DEFINITION_REPRESENTATION").is_none() {
            continue;
        }
        let parameters = entity
            .part("SHAPE_DEFINITION_REPRESENTATION")
            .filter(|parameters| parameters.len() >= 2)
            .or_else(|| entity.part("PROPERTY_DEFINITION_REPRESENTATION"));
        if let Some([Param::Ref(definition), Param::Ref(representation), ..]) = parameters
            && product_bound(graph, *definition, dec)?
        {
            roots.push(*representation);
        }
    }
    Ok(roots)
}

fn validate(
    value: &Param,
    bound: &impl Fn(&u64) -> bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    match value {
        Param::Ref(id) => {
            dec.charge_work(1)?;
            if bound(id) {
                return Ok(());
            }
            Err(Refusal::new(
                "import.tolerant-broken-reference",
                format!("repaired STEP references absent entity #{id}"),
            ))
        }
        value => (value.inner().unwrap_or_default().iter())
            .try_for_each(|value| validate(value, bound, dec)),
    }
}

fn quoted(output: &mut String, value: &str) {
    output.push('\'');
    for character in value.chars() {
        output.push(character);
        if character == '\'' {
            output.push('\'');
        }
    }
    output.push('\'');
}

fn parameters_text(output: &mut String, values: &[Param]) {
    output.push('(');
    for (index, value) in values.iter().enumerate() {
        if index > 0 {
            output.push(',');
        }
        match value {
            Param::Ref(id) => write!(output, "#{id}").expect("string formatting"),
            Param::Number(number) => {
                let text = number.text();
                match text.contains('/').then(|| Rational::parse(&text)) {
                    Some(Ok(exact)) => write!(output, "{:.17e}", exact.to_f64_nearest())
                        .expect("string formatting"),
                    _ => output.push_str(&text),
                }
            }
            Param::Str(text) => quoted(output, text),
            Param::Enum(text) => {
                output.push('.');
                output.push_str(text);
                output.push('.');
            }
            Param::List(values) => parameters_text(output, values),
            Param::Typed(typed) => {
                output.push_str(&typed.0);
                parameters_text(output, &typed.1);
            }
            Param::Unset => output.push('$'),
            Param::Derived => output.push('*'),
        }
    }
    output.push(')');
}

#[cfg(test)]
mod tests {
    use super::*;

    fn point(parameters: Vec<Param>) -> Entity {
        Entity {
            parts: vec![("VERTEX_POINT".into(), parameters)],
        }
    }

    /// Entities kept as text come out as they would from the graph, and refer
    /// only to what the finished file has.
    #[test]
    fn written_entities_end_as_the_graph_would_write_them() {
        let dec = &mut Decider::default();
        let source = Graph::from([(1, point(vec![Param::Unset]))]);
        let part = |to| {
            Graph::from([
                (7, point(vec![Param::Str("a'b".into()), Param::Ref(1)])),
                (8, point(vec![Param::List(vec![Param::Ref(to)])])),
            ])
        };
        let mut expected = String::new();
        for (&id, entity) in &part(7) {
            write_instance(&mut expected, id, entity);
        }
        let written = Written::new(part(7), 7..9, &source, dec).unwrap();
        assert_eq!(written.text, expected);
        let refused = Written::new(part(9), 7..9, &source, dec).err().unwrap();
        assert_eq!(refused.code, "import.tolerant-broken-reference");
    }
}
