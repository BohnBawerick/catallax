//! A small ISO 10303-21 reader: entity instances as typed parameter trees.

use std::collections::BTreeMap;

use crate::ImportRefusal;

// The census example includes this file by its path.
#[path = "part21/text.rs"]
mod text;
pub(crate) use text::Text;

/// One STEP parameter.
#[derive(Clone, PartialEq, Eq, Debug)]
pub(crate) enum Param {
    Ref(u64),
    /// Integer or real, kept as written text. A pose can move a coordinate to
    /// a value no decimal has: it is then `n/d`, which the writer rounds.
    Number(Text),
    Str(Text),
    Enum(Text),
    List(Vec<Param>),
    /// A typed value such as `LENGTH_MEASURE(1.)`.
    Typed(Box<Typed>),
    Unset,
    Derived,
}

/// The type name and the parameters of a typed value.
#[derive(Clone, PartialEq, Eq, Debug)]
pub(crate) struct Typed {
    pub kind: Text,
    pub values: Vec<Param>,
}

/// One entity instance. A complex instance has several parts, in file order.
#[derive(Clone, PartialEq, Eq, Debug)]
pub(crate) struct Entity {
    pub parts: Vec<(Text, Vec<Param>)>,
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

pub(crate) type Graph = BTreeMap<u64, Entity>;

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
fn decoded(bytes: &[u8]) -> std::borrow::Cow<'_, str> {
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
    let text = strip_comments(&text)?;
    let (mut in_data, mut seen_data) = (false, false);
    let mut graph = Graph::new();
    let mut schemas = Vec::new();
    let mut schema_error = None;
    for statement in split_statements(&text)? {
        let statement = statement.trim();
        if statement.is_empty() {
            continue;
        }
        let mut section = Cursor::new(statement);
        let keyword = section.keyword();
        if keyword == "FILE_SCHEMA" && !in_data {
            match section.args() {
                Ok(values) => {
                    for value in values {
                        if let Param::List(names) = value {
                            for name in names {
                                if let Param::Str(name) = name {
                                    schemas.push(name.into());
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
        let mut cursor = Cursor::new(value.trim());
        let parts = cursor.entity_parts()?;
        cursor.skip_space();
        if !cursor.done() {
            return Err(malformed(format!("trailing text in #{id}")));
        }
        if graph.insert(id, Entity { parts }).is_some() {
            return Err(malformed(format!("entity #{id} defined twice")));
        }
    }
    if in_data {
        return Err(malformed("DATA section is not closed"));
    }
    if !seen_data {
        return Err(malformed("no DATA section"));
    }
    Ok(Document {
        graph,
        schemas,
        schema_error,
    })
}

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
                let mut cursor = Cursor::new(statement.trim());
                match cursor.keyword().as_str() {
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
                                Param::Str(text) => Some(text.into()),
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

fn split_statements(text: &str) -> Result<Vec<&str>, ImportRefusal> {
    let (mut quoted, mut start, mut out) = (false, 0, Vec::new());
    for (i, c) in text.char_indices() {
        match c {
            '\'' => quoted = !quoted,
            ';' if !quoted => {
                out.push(&text[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    if quoted {
        return Err(malformed("unterminated string"));
    }
    if !text[start..].trim().is_empty() {
        return Err(malformed("statement without terminating ';'"));
    }
    Ok(out)
}

/// How deep parameter lists may nest. The standard's own go three deep, and
/// whatever walks a parameter goes as deep as it does.
const LISTS: usize = 64;

struct Cursor<'a> {
    s: &'a str,
    i: usize,
    /// The lists open where it is.
    lists: usize,
}

impl<'a> Cursor<'a> {
    fn new(s: &'a str) -> Self {
        Self { s, i: 0, lists: 0 }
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
    fn keyword(&mut self) -> String {
        self.skip_space();
        let start = self.i;
        while self
            .peek()
            .is_some_and(|c| c.is_ascii_alphanumeric() || c == '_')
        {
            self.i += 1;
        }
        self.s[start..self.i].to_ascii_uppercase()
    }
    /// `TYPE(args)` or `( TYPE(args) TYPE(args) ... )`.
    fn entity_parts(&mut self) -> Result<Vec<(Text, Vec<Param>)>, ImportRefusal> {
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
                parts.push((name.into(), self.args()?));
            }
            if parts.is_empty() {
                return Err(malformed("empty complex entity"));
            }
            Ok(parts)
        } else {
            let name = self.keyword();
            if name.is_empty() {
                return Err(malformed(format!("missing entity type in `{}`", self.s)));
            }
            Ok(vec![(name.into(), self.args()?)])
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
        let out = self.list_items();
        self.lists -= 1;
        out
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
                    // A document keeps millions of these lists.
                    out.shrink_to_fit();
                    return Ok(out);
                }
                _ => return Err(malformed(format!("bad parameter list in `{}`", self.s))),
            }
        }
    }
    fn param(&mut self) -> Result<Param, ImportRefusal> {
        self.skip_space();
        match self.peek() {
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
                let word = self.s[start..self.i].to_ascii_uppercase();
                self.expect('.')?;
                Ok(Param::Enum(word.into()))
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
                Ok(Param::Number(self.s[start..self.i].into()))
            }
            Some(c) if c.is_ascii_alphabetic() => Ok(Param::Typed(Box::new(Typed {
                kind: self.keyword().into(),
                values: self.args()?,
            }))),
            _ => Err(malformed(format!("unreadable parameter in `{}`", self.s))),
        }
    }
}
