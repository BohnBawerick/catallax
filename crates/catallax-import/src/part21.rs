//! A small ISO 10303-21 reader: entity instances as typed parameter trees.
//!
//! All entities of a file stay in memory for as long as the part is open, and a large
//! file has millions. So a parameter takes 24 bytes with its number in it, and a type
//! name that a file writes a million times is held once.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::{Deref, DerefMut};
use std::sync::OnceLock;

use crate::ImportRefusal;

// Named by its path, since the census example takes this file in by its own.
#[path = "part21/text.rs"]
mod text;
pub(crate) use text::{Name, Number, Text};

/// One STEP parameter.
#[derive(Clone, PartialEq, Eq, Debug)]
pub(crate) enum Param {
    Ref(u64),
    /// Integer or real, kept as written. A pose can move a coordinate to
    /// a value no decimal has: it is then `n/d`, which the writer rounds.
    Number(Number),
    Str(Text),
    Enum(Name),
    List(Vec<Param>),
    /// A typed value such as `LENGTH_MEASURE(1.)`.
    Typed(Box<(Name, Vec<Param>)>),
    Unset,
    Derived,
}

impl Param {
    pub fn number(text: &str) -> Self {
        Self::Number(text.into())
    }
    pub fn typed(name: impl Into<Name>, values: Vec<Param>) -> Self {
        Self::Typed(Box::new((name.into(), values)))
    }
    /// The parameters inside a list or a typed value.
    pub fn inner(&self) -> Option<&[Param]> {
        match self {
            Self::List(values) => Some(values),
            Self::Typed(typed) => Some(&typed.1),
            _ => None,
        }
    }
    pub fn inner_mut(&mut self) -> Option<&mut [Param]> {
        match self {
            Self::List(values) => Some(values),
            Self::Typed(typed) => Some(&mut typed.1),
            _ => None,
        }
    }
    /// The name and the values of a typed value.
    pub fn as_typed(&self) -> Option<(&str, &[Param])> {
        match self {
            Self::Typed(typed) => Some((&typed.0, &typed.1)),
            _ => None,
        }
    }
}

/// One entity instance. A complex instance has several parts, in file order.
#[derive(Clone, PartialEq, Eq, Debug)]
pub(crate) struct Entity {
    pub parts: Vec<(Name, Vec<Param>)>,
}

impl Entity {
    pub fn part(&self, name: &str) -> Option<&[Param]> {
        self.parts
            .iter()
            .find(|(n, _)| n == name)
            .map(|(_, p)| p.as_slice())
    }
    /// The type name of a simple instance, or the first part of a complex one.
    pub fn type_name(&self) -> &str {
        &self.parts[0].0
    }
}

/// The entity instances of a file by their numbers.
#[derive(Clone, Default)]
pub(crate) struct Graph {
    entities: BTreeMap<u64, Entity>,
    /// What holds what, once it was asked for. A change takes it away.
    holding: OnceLock<Holding>,
}

/// What of a file is found only by reading all of it, and is asked for body by body.
#[derive(Clone, Default)]
pub(crate) struct Holding {
    /// The contexts of the representations that hold each item.
    pub contexts: BTreeMap<u64, BTreeSet<u64>>,
    /// The geometric contexts of space.
    pub spatial: BTreeSet<u64>,
}

impl Graph {
    pub fn new() -> Self {
        Self::default()
    }
    /// What holds what, as `find` reads it from these entities.
    pub fn holding(&self, find: impl FnOnce(&BTreeMap<u64, Entity>) -> Holding) -> &Holding {
        self.holding.get_or_init(|| find(&self.entities))
    }
}

impl Deref for Graph {
    type Target = BTreeMap<u64, Entity>;
    fn deref(&self) -> &Self::Target {
        &self.entities
    }
}

impl DerefMut for Graph {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.holding = OnceLock::new();
        &mut self.entities
    }
}

impl From<BTreeMap<u64, Entity>> for Graph {
    fn from(entities: BTreeMap<u64, Entity>) -> Self {
        Self {
            entities,
            holding: OnceLock::new(),
        }
    }
}

impl<const N: usize> From<[(u64, Entity); N]> for Graph {
    fn from(entities: [(u64, Entity); N]) -> Self {
        BTreeMap::from(entities).into()
    }
}

impl FromIterator<(u64, Entity)> for Graph {
    fn from_iter<T: IntoIterator<Item = (u64, Entity)>>(entities: T) -> Self {
        BTreeMap::from_iter(entities).into()
    }
}

impl IntoIterator for Graph {
    type Item = (u64, Entity);
    type IntoIter = std::collections::btree_map::IntoIter<u64, Entity>;
    fn into_iter(self) -> Self::IntoIter {
        self.entities.into_iter()
    }
}

impl<'a> IntoIterator for &'a Graph {
    type Item = (&'a u64, &'a Entity);
    type IntoIter = std::collections::btree_map::Iter<'a, u64, Entity>;
    fn into_iter(self) -> Self::IntoIter {
        self.entities.iter()
    }
}

impl<'a> IntoIterator for &'a mut Graph {
    type Item = (&'a u64, &'a mut Entity);
    type IntoIter = std::collections::btree_map::IterMut<'a, u64, Entity>;
    fn into_iter(self) -> Self::IntoIter {
        self.holding = OnceLock::new();
        self.entities.iter_mut()
    }
}

impl PartialEq for Graph {
    fn eq(&self, other: &Self) -> bool {
        self.entities == other.entities
    }
}

impl Eq for Graph {}

impl std::fmt::Debug for Graph {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.entities.fmt(f)
    }
}

pub(crate) struct Document {
    pub graph: Graph,
    pub schemas: Vec<String>,
    pub schema_error: Option<String>,
}

fn malformed(detail: impl Into<String>) -> ImportRefusal {
    ImportRefusal::Malformed {
        detail: detail.into(),
    }
}

/// The file's text. Only names go past ASCII. The standard writes those as
/// UTF-8 or as escapes, and older writers put them down in Latin-1, where each
/// byte is a character.
fn decoded(bytes: &[u8]) -> Cow<'_, str> {
    match std::str::from_utf8(bytes) {
        Ok(text) => text.into(),
        Err(_) => bytes
            .iter()
            .copied()
            .map(char::from)
            .collect::<String>()
            .into(),
    }
}

/// Parses every DATA section of a Part 21 file, respecting quoted delimiters.
pub(crate) fn parse(bytes: &[u8]) -> Result<Graph, ImportRefusal> {
    Ok(parse_document(bytes)?.graph)
}

#[cfg(test)]
thread_local! {
    static PARSE_COUNT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
pub(crate) fn parse_count() -> usize {
    PARSE_COUNT.with(std::cell::Cell::get)
}

pub(crate) fn parse_document(bytes: &[u8]) -> Result<Document, ImportRefusal> {
    #[cfg(test)]
    PARSE_COUNT.with(|count| count.set(count.get() + 1));
    let text = decoded(bytes);
    let (mut in_data, mut seen_data) = (false, false);
    let mut entities = Vec::new();
    let mut schemas = Vec::new();
    let mut schema_error = None;
    let mut names = Names::default();
    for (count, statement) in Statements(&text).enumerate() {
        catallax_numbers::tick();
        // A file of a few hundred megabytes takes seconds to parse, so whoever
        // cancels the request is heard on the way. Looking costs it no work.
        if count % LOOK == LOOK - 1 && catallax_numbers::current_operation_work().exhausted {
            return Err(ImportRefusal::ResourceLimit);
        }
        let statement = statement?;
        let statement = statement.trim();
        if statement.is_empty() {
            continue;
        }
        let mut section = Cursor::new(statement, &mut names);
        let keyword = section.keyword();
        if keyword == "FILE_SCHEMA" && !in_data {
            match section.args() {
                Ok(values) => {
                    for value in values {
                        if let Param::List(names) = value {
                            for name in names {
                                if let Param::Str(name) = name {
                                    schemas.push(name.to_string());
                                } else {
                                    schema_error =
                                        Some("FILE_SCHEMA contains a non-string name".into());
                                }
                            }
                        } else {
                            schema_error = Some("FILE_SCHEMA has no schema-name list".into());
                        }
                    }
                }
                Err(error) => schema_error = Some(format!("{error:?}")),
            }
            continue;
        }
        if keyword == "DATA" {
            if in_data {
                return Err(malformed("nested DATA section"));
            }
            section.skip_space();
            if !section.done() {
                section.args()?;
                section.skip_space();
                if !section.done() {
                    return Err(malformed("trailing DATA section declaration text"));
                }
            }
            in_data = true;
            seen_data = true;
            continue;
        }
        if keyword == "ENDSEC" {
            section.skip_space();
            if !section.done() {
                return Err(malformed("trailing ENDSEC text"));
            }
            in_data = false;
            continue;
        }
        if !in_data {
            continue;
        }
        let rest = statement
            .strip_prefix('#')
            .ok_or_else(|| malformed(format!("statement without an entity name: {statement}")))?;
        let (id, value) = rest
            .split_once('=')
            .ok_or_else(|| malformed(format!("no '=' in #{rest}")))?;
        let id: u64 = id
            .trim()
            .parse()
            .map_err(|_| malformed(format!("bad entity name #{id}")))?;
        let mut cursor = Cursor::new(value.trim(), &mut names);
        let parts = cursor.entity_parts()?;
        cursor.skip_space();
        if !cursor.done() {
            return Err(malformed(format!("trailing text in #{id}")));
        }
        entities.push((id, Entity { parts }));
    }
    if in_data {
        return Err(malformed("DATA section is not closed"));
    }
    if !seen_data {
        return Err(malformed("no DATA section"));
    }
    // Built from the whole list, the map is full. One entity after the other leaves
    // it half empty.
    entities.sort_by_key(|(id, _)| *id);
    let twice = entities.windows(2).find(|pair| pair[0].0 == pair[1].0);
    if let Some([(id, _), _]) = twice {
        return Err(malformed(format!("entity #{id} defined twice")));
    }
    Ok(Document {
        graph: entities.into_iter().collect(),
        schemas,
        schema_error,
    })
}

/// How many statements the parser reads between two looks at whether its request
/// is still wanted.
const LOOK: usize = 4096;

/// The description strings of the header's `FILE_DESCRIPTION`, or none where
/// the header has none this reader can parse. Only the header is read: the
/// scan stops at the first `ENDSEC` or `DATA` outside a string or comment.
pub(crate) fn header_description(bytes: &[u8]) -> Vec<String> {
    let (mut quoted, mut comment, mut start) = (false, false, 0);
    for index in 0..bytes.len() {
        if comment {
            if index > 0 && bytes[index - 1] == b'*' && bytes[index] == b'/' {
                comment = false;
            }
            continue;
        }
        match bytes[index] {
            b'\'' => quoted = !quoted,
            b'*' if !quoted && index > 0 && bytes[index - 1] == b'/' => comment = true,
            b';' if !quoted => {
                let text = decoded(&bytes[start..index]);
                start = index + 1;
                let Ok(statement) = strip_comments(&text) else {
                    return Vec::new();
                };
                let mut names = Names::default();
                let mut cursor = Cursor::new(statement.trim(), &mut names);
                match &*cursor.keyword() {
                    "ENDSEC" | "DATA" => return Vec::new(),
                    "FILE_DESCRIPTION" => {
                        let Ok(arguments) = cursor.args() else {
                            return Vec::new();
                        };
                        let Some(Param::List(strings)) = arguments.into_iter().next() else {
                            return Vec::new();
                        };
                        return strings
                            .into_iter()
                            .filter_map(|value| match value {
                                Param::Str(text) => Some(text.to_string()),
                                _ => None,
                            })
                            .collect();
                    }
                    _ => {}
                }
            }
            _ => {}
        }
    }
    Vec::new()
}

/// A statement with a space in the place of each comment.
fn strip_comments(text: &str) -> Result<String, ImportRefusal> {
    let mut out = String::with_capacity(text.len());
    let (mut quoted, mut rest) = (false, text);
    while let Some(c) = rest.chars().next() {
        if !quoted && rest.starts_with("/*") {
            let end = rest
                .find("*/")
                .ok_or_else(|| malformed("unterminated comment"))?;
            rest = &rest[end + 2..];
            out.push(' ');
            continue;
        }
        if c == '\'' {
            quoted = !quoted;
        }
        out.push(c);
        rest = &rest[c.len_utf8()..];
    }
    Ok(out)
}

/// The statements of a file, one after the other, so that a large file is not in
/// memory a second time without its comments.
struct Statements<'a>(&'a str);

impl<'a> Iterator for Statements<'a> {
    type Item = Result<Cow<'a, str>, ImportRefusal>;

    fn next(&mut self) -> Option<Self::Item> {
        let (text, bytes) = (self.0, self.0.as_bytes());
        let (mut quoted, mut comments, mut at) = (false, false, 0);
        while at < bytes.len() {
            match bytes[at] {
                b'\'' => quoted = !quoted,
                b'/' if !quoted && bytes.get(at + 1) == Some(&b'*') => {
                    comments = true;
                    match text[at..].find("*/") {
                        Some(end) => at += end + 1,
                        None => {
                            self.0 = "";
                            return Some(Err(malformed("unterminated comment")));
                        }
                    }
                }
                b';' if !quoted => {
                    self.0 = &text[at + 1..];
                    let own = &text[..at];
                    return Some(if comments {
                        strip_comments(own).map(Cow::Owned)
                    } else {
                        Ok(own.into())
                    });
                }
                _ => {}
            }
            at += 1;
        }
        self.0 = "";
        let rest = if comments {
            strip_comments(text).map(Cow::Owned)
        } else {
            Ok(text.into())
        };
        match rest {
            Err(error) => Some(Err(error)),
            _ if quoted => Some(Err(malformed("unterminated string"))),
            Ok(rest) if rest.trim().is_empty() => None,
            Ok(_) => Some(Err(malformed("statement without terminating ';'"))),
        }
    }
}

/// How deep parameter lists may nest. The standard's own go three deep, and
/// whatever walks a parameter goes as deep as it does.
const LISTS: usize = 64;

/// The names a file has used so far, each held once.
#[derive(Default)]
struct Names(BTreeSet<Name>);

impl Names {
    fn get(&mut self, name: &str) -> Name {
        if let Some(name) = self.0.get(name) {
            return name.clone();
        }
        let name = Name::from(name);
        self.0.insert(name.clone());
        name
    }
}

struct Cursor<'a> {
    s: &'a str,
    i: usize,
    /// The lists open where it is.
    lists: usize,
    names: &'a mut Names,
}

impl<'a> Cursor<'a> {
    fn new(s: &'a str, names: &'a mut Names) -> Self {
        Self {
            s,
            i: 0,
            lists: 0,
            names,
        }
    }
    /// The text as the standard's upper case, held once for the file.
    fn name(&mut self, start: usize, end: usize) -> Name {
        let text = &self.s[start..end];
        if text.bytes().any(|c| c.is_ascii_lowercase()) {
            return self.names.get(&text.to_ascii_uppercase());
        }
        self.names.get(text)
    }
    fn done(&self) -> bool {
        self.i >= self.s.len()
    }
    fn peek(&self) -> Option<char> {
        self.s[self.i..].chars().next()
    }
    fn skip_space(&mut self) {
        while let Some(c) = self.peek().filter(|c| c.is_whitespace()) {
            self.i += c.len_utf8();
        }
    }
    fn expect(&mut self, c: char) -> Result<(), ImportRefusal> {
        self.skip_space();
        if self.peek() == Some(c) {
            self.i += 1;
            Ok(())
        } else {
            Err(malformed(format!("expected '{c}' in `{}`", self.s)))
        }
    }
    fn keyword(&mut self) -> Name {
        self.skip_space();
        let start = self.i;
        while self
            .peek()
            .is_some_and(|c| c.is_ascii_alphanumeric() || c == '_')
        {
            self.i += 1;
        }
        self.name(start, self.i)
    }
    /// `TYPE(args)` or `( TYPE(args) TYPE(args) ... )`.
    fn entity_parts(&mut self) -> Result<Vec<(Name, Vec<Param>)>, ImportRefusal> {
        self.skip_space();
        if self.peek() == Some('(') {
            self.i += 1;
            let mut parts = Vec::new();
            loop {
                self.skip_space();
                if self.peek() == Some(')') {
                    self.i += 1;
                    break;
                }
                let name = self.keyword();
                if name.is_empty() {
                    return Err(malformed(format!("bad complex entity `{}`", self.s)));
                }
                parts.push((name, self.args()?));
            }
            parts.shrink_to_fit();
            if parts.is_empty() {
                return Err(malformed("empty complex entity"));
            }
            Ok(parts)
        } else {
            let name = self.keyword();
            if name.is_empty() {
                return Err(malformed(format!("missing entity type in `{}`", self.s)));
            }
            Ok(vec![(name, self.args()?)])
        }
    }
    fn args(&mut self) -> Result<Vec<Param>, ImportRefusal> {
        self.expect('(')?;
        self.list_tail()
    }
    /// Parses parameters up to and including the closing ')'.
    fn list_tail(&mut self) -> Result<Vec<Param>, ImportRefusal> {
        if self.lists == LISTS {
            return Err(malformed("parameter lists are nested too deep"));
        }
        self.lists += 1;
        let mut out = self.list_items()?;
        self.lists -= 1;
        // Nothing is added to it later, and a list grows by doubling.
        out.shrink_to_fit();
        Ok(out)
    }
    fn list_items(&mut self) -> Result<Vec<Param>, ImportRefusal> {
        let mut out = Vec::new();
        self.skip_space();
        if self.peek() == Some(')') {
            self.i += 1;
            return Ok(out);
        }
        loop {
            out.push(self.param()?);
            self.skip_space();
            match self.peek() {
                Some(',') => self.i += 1,
                Some(')') => {
                    self.i += 1;
                    return Ok(out);
                }
                _ => return Err(malformed(format!("bad parameter list in `{}`", self.s))),
            }
        }
    }
    fn param(&mut self) -> Result<Param, ImportRefusal> {
        self.skip_space();
        match self.peek() {
            // A value that a writer left out between two commas, or before the
            // closing bracket. The entity that needs it is refused for it, and not
            // the whole file.
            Some(',' | ')') => Ok(Param::Unset),
            Some('#') => {
                self.i += 1;
                let start = self.i;
                while self.peek().is_some_and(|c| c.is_ascii_digit()) {
                    self.i += 1;
                }
                self.s[start..self.i]
                    .parse()
                    .map(Param::Ref)
                    .map_err(|_| malformed("bad entity reference"))
            }
            Some('$') => {
                self.i += 1;
                Ok(Param::Unset)
            }
            Some('*') => {
                self.i += 1;
                Ok(Param::Derived)
            }
            Some('\'') => {
                self.i += 1;
                let mut out = String::new();
                loop {
                    match self.peek() {
                        None => return Err(malformed("unterminated string")),
                        Some('\'') => {
                            self.i += 1;
                            if self.peek() == Some('\'') {
                                self.i += 1;
                                out.push('\'');
                            } else {
                                return Ok(Param::Str(out.into()));
                            }
                        }
                        Some(c) => {
                            self.i += c.len_utf8();
                            out.push(c);
                        }
                    }
                }
            }
            Some('.') => {
                self.i += 1;
                let start = self.i;
                while let Some(c) = self.peek().filter(|c| *c != '.') {
                    self.i += c.len_utf8();
                }
                let word = self.name(start, self.i);
                self.expect('.')?;
                Ok(Param::Enum(word))
            }
            Some('(') => {
                self.i += 1;
                Ok(Param::List(self.list_tail()?))
            }
            Some(c) if c.is_ascii_digit() || c == '-' || c == '+' => {
                let start = self.i;
                self.i += 1;
                while self
                    .peek()
                    .is_some_and(|c| c.is_ascii_digit() || matches!(c, '.' | 'e' | 'E' | '-' | '+'))
                {
                    self.i += 1;
                }
                Ok(Param::number(&self.s[start..self.i]))
            }
            Some(c) if c.is_ascii_alphabetic() => {
                let name = self.keyword();
                Ok(Param::typed(name, self.args()?))
            }
            _ => Err(malformed(format!("unreadable parameter in `{}`", self.s))),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cancelled_request_stops_a_long_parse() {
        let points: String = (1..=2 * LOOK)
            .map(|id| format!("#{id}=CARTESIAN_POINT('',(0.,0.,0.));\n"))
            .collect();
        let file = format!("ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n{points}ENDSEC;\n");
        assert!(parse_document(file.as_bytes()).is_ok());
        // A charge past the limit leaves the request as a cancel does.
        let (parsed, _) = catallax_numbers::with_operation_budget(1, || {
            let _ = catallax_numbers::Decider::default().charge_work(2);
            parse_document(file.as_bytes())
        });
        assert!(matches!(parsed, Err(ImportRefusal::ResourceLimit)));
    }
}
