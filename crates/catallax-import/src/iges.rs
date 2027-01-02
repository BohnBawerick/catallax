//! Recognition of IGES 5.3 manifold solid B-rep objects as exact source data.
//!
//! An IGES file becomes the same [`StepFile`] that a STEP file does, so the
//! builder, its exact incidence checks and its refusals are shared. Entity
//! names are directory-entry sequence numbers, such as `"D17"`. Decimal text
//! becomes an exact rational, lengths are converted to millimetres exactly, and
//! anything outside the subset is refused with its entity and IGES type.
//!
//! Read: 186 manifold solid with its hollows, 514 closed shell, 510 face, 508 loop, 504 edge list,
//! 502 vertex list; 190 plane, 192 cylinder, 194 cone, 196 sphere, 198 torus,
//! 120 surface of revolution (see `iges_revolution`) and 128 rational B-spline
//! surfaces; 110 line, 100 circular arc and 126 rational
//! B-spline curves; 116 points, 123 directions and 124 orthonormal transforms.
//! Parameter-space curves of loops are not read: the model-space curve decides,
//! as it does for STEP.
//!
//! A file with no 186 is read from its standalone shells (514 forms 1 and 2)
//! as surface models, and from its trimmed (144) and bounded (143 with 141)
//! surfaces, whose 142 and 141 boundaries give 110, 100, 126 and 102 curves.
//! Each trimmed or bounded surface is first read into a source-keyed
//! [`SourcePatch`]: its support, its boundary entities with their trim
//! preference and curve pointers, and its model-space pieces in written order,
//! before anything is chained. Strict reading then requires an exact support
//! and exactly closed boundaries, and refuses with the same errors in the same
//! order as it always has; the explicit repair route in `iges_repair` reads the
//! same intermediate instead. Those faces are sewn into solids and surface
//! models by `iges_sew`. Faces sew only to faces of the same scope: the file's top level, one group (402
//! forms 1, 7, 14 and 15) or one subfigure definition (308). A definition is
//! read only through its instances (408), each placed by its exact rigid
//! motion; [`read_iges_assembly`] keeps definitions and instances as products
//! and occurrences instead.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational};
use catallax_shapes::spline_tools::{RationalSplineCurve, RationalSplineSurface};
use catallax_shapes::{Pose, RVector3, Rotation};
use catallax_step::assembly::{Assembly, Occurrence, Product, ProductContent};
use catallax_topology::FaceStyle;

use crate::assembly::Part;

use crate::iges_revolution::{
    Generatrix, RawRevolution, ReadSurface, Trim, radius_within, root_within,
};
use crate::iges_sew::{Patch, Piece};
use crate::iges_source::{BoundaryRead, SourceBoundary, SourcePatch};
use crate::{
    Curve, Face, FaceLoop, FaceTolerance, ImportRefusal, OrientedEdge, Placement, SemiAngle, Solid,
    StepFile, StepSplineCurve, StepSplineSurface, Surface, SurfaceModel, SurfaceShell, Vec3,
    Vertex,
};

/// One parameter of an entity or of the global section.
#[derive(Clone, Debug)]
enum Token {
    Empty,
    Text(String),
    Number(String),
}

pub(crate) struct Entry {
    kind: u32,
    form: u32,
    transform: usize,
    params: Vec<Token>,
    /// Directory level: a level number, or a negated pointer to a list of them.
    level: i64,
    /// Directory colour: a standard colour number, or a negated pointer to a
    /// colour definition (type 314).
    colour: i64,
}

/// The exchange format of an imported source file.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum SourceFormat {
    /// ISO 10303-21 STEP, read by [`crate::read_step`].
    Step,
    /// IGES 5.3, read by [`read_iges`].
    Iges,
}

impl SourceFormat {
    /// Reads `bytes` in this format into the shared source model.
    pub fn read(self, bytes: &[u8]) -> Result<StepFile, ImportRefusal> {
        self.read_with_decider(bytes, &Decider::default())
    }

    /// [`Self::read`] with caller-owned cancellation and work policy.
    pub fn read_with_decider(self, bytes: &[u8], dec: &Decider) -> Result<StepFile, ImportRefusal> {
        match self {
            Self::Step => crate::read_step_with_decider(bytes, dec),
            Self::Iges => read_iges_with_decider(bytes, dec),
        }
    }

    /// Reads one solid or surface model of `bytes` by its name. Another solid
    /// that has no exact form does not refuse it. An IGES file is still read
    /// whole, because its faces say only together which body they are of.
    pub(crate) fn read_solid(self, bytes: &[u8], name: &str) -> Result<StepFile, ImportRefusal> {
        let dec = Decider::default();
        match self {
            Self::Step => crate::recognize::read_step_solid(bytes, name, &dec),
            Self::Iges => {
                let mut file = read_iges_with_decider(bytes, &dec)?;
                file.solids.retain(|solid| solid.name == name);
                file.surface_models.retain(|model| model.name == name);
                if file.solids.is_empty() && file.surface_models.is_empty() {
                    return Err(malformed(format!("{name} is not a solid of the file")));
                }
                Ok(file)
            }
        }
    }

    /// Lists solid entity keys in reader order without building or collecting bodies.
    ///
    /// Use the returned length as the solid count and a key as a recipe import's
    /// `source_solid`. Keys identify source entities, not face sets or positions.
    /// They remain stable for identical bytes and must be stored with their SHA-256.
    pub fn solid_entities(self, bytes: &[u8]) -> Result<Vec<String>, ImportRefusal> {
        Ok(self
            .read(bytes)?
            .solids
            .into_iter()
            .map(|solid| solid.name)
            .collect())
    }

    /// The name people use for the format.
    pub fn name(self) -> &'static str {
        match self {
            Self::Step => "STEP",
            Self::Iges => "IGES",
        }
    }
}

/// Longest chain of transformation matrices followed before refusing.
const MAX_TRANSFORM_DEPTH: usize = 8;

/// Reads and recognizes an IGES 5.3 file.
pub fn read_iges(bytes: &[u8]) -> Result<StepFile, ImportRefusal> {
    read_iges_with_decider(bytes, &Decider::default())
}

/// Reads exact IGES source geometry using caller-owned cancellation and work
/// policy. Spline data do not acquire incidence or solid proofs through reading.
pub fn read_iges_with_decider(bytes: &[u8], dec: &Decider) -> Result<StepFile, ImportRefusal> {
    parse(bytes)?.reader(dec, &Strict).file()
}

/// Names of the solids and surface models [`read_iges`] gives, keyed by
/// their keys. A body takes the NAME property (type 406 form 15) of its
/// entity (186, 514 or the first 143 or 144 of a sewn body), or else the
/// name of its nearest named group (402) or subfigure definition (308).
pub fn read_iges_names(bytes: &[u8]) -> Result<BTreeMap<String, String>, ImportRefusal> {
    let parsed = parse(bytes)?;
    let dec = Decider::default();
    let reader = parsed.reader(&dec, &Strict);
    let flat = reader.flat()?;
    let keys = flat
        .solids
        .iter()
        .map(|s| &s.name)
        .chain(flat.surface_models.iter().map(|s| &s.name));
    let mut names = BTreeMap::new();
    for key in keys {
        let own = reader.name(entity(key)?)?;
        let mut name = own;
        for &scope in flat.scopes.get(key).map_or(&[][..], Vec::as_slice) {
            if name.is_some() {
                break;
            }
            name = reader.scope_name(scope)?;
        }
        if let Some(name) = name {
            names.insert(key.clone(), name);
        }
    }
    Ok(names)
}

/// The directory entry a face or body key starts with, such as 41 for
/// `"D41/D15"`.
fn entity(key: &str) -> Result<usize, ImportRefusal> {
    key.split('/')
        .next()
        .and_then(|k| k.strip_prefix('D'))
        .and_then(|n| n.parse().ok())
        .ok_or_else(|| malformed(format!("key {key} is not an entity")))
}

/// Reads an IGES file as products and occurrences, as
/// [`crate::assembly::read_step_assembly`] reads STEP. Each subfigure
/// definition (308) is one product named by its NAME, shared by its
/// instances (408); each group (402) is a product named by its NAME property
/// (406 form 15). Faces sew within their own product. Occurrences carry the
/// exact rigid motion of their instance in millimetres; an instance that
/// scales or reflects is refused. The root is an assembly named by the
/// file's product identification, holding a part of the top-level geometry
/// and the top-level groups and instances. A file with a manifold solid
/// (186) is one part, as [`read_iges`] reads it.
pub fn read_iges_assembly(
    bytes: &[u8],
    dec: &mut Decider,
) -> Result<Assembly<Part>, ImportRefusal> {
    let parsed = parse(bytes)?;
    let product = parsed.product.clone();
    let mut drafts = Drafts::default();
    {
        let reader = parsed.reader(&*dec, &Strict);
        if parsed.entries.values().any(|e| e.kind == 186) {
            drafts.products.push((
                product.clone(),
                Draft::Assembly(vec![(product.clone(), 1, Motion::identity())]),
            ));
            drafts.products.push((product, Draft::Part(reader.file()?)));
        } else {
            reader.product(&reader.top_level()?, &product, None, 0, &mut drafts)?;
        }
    }
    let mut products = Vec::with_capacity(drafts.products.len());
    for (name, draft) in drafts.products {
        let content = match draft {
            Draft::Part(geometry) => ProductContent::Part(Part {
                geometry,
                colour: None,
                pmi: crate::StepPmi::default(),
            }),
            Draft::Assembly(children) => ProductContent::Assembly(
                children
                    .into_iter()
                    .map(|(name, product, motion)| {
                        Ok(Occurrence {
                            name,
                            product,
                            pose: motion.pose(dec)?,
                        })
                    })
                    .collect::<Result<_, ImportRefusal>>()?,
            ),
        };
        products.push(Product { name, content });
    }
    let assembly = Assembly { root: 0, products };
    assembly.validate().map_err(|r| malformed(r.detail))?;
    Ok(assembly)
}

/// A product before its occurrence motions become poses.
enum Draft {
    Part(StepFile),
    Assembly(Vec<(String, usize, Motion)>),
}

#[derive(Default)]
struct Drafts {
    products: Vec<(String, Draft)>,
    /// The product of each subfigure definition read so far, if it has one.
    definitions: BTreeMap<usize, Option<usize>>,
}

/// Bodies read without a manifold solid, with the group or subfigure
/// definition each sewn body or shell was read in.
struct Flat {
    solids: Vec<Solid>,
    surface_models: Vec<SurfaceModel>,
    /// Faces joined within the file's stated tolerance, and how far.
    face_tolerances: Vec<FaceTolerance>,
    /// The groups and definitions around each body, innermost first.
    scopes: BTreeMap<String, Vec<usize>>,
}

/// Face colours and layers of an IGES file, keyed by the face keys
/// [`read_iges`] gives. A face takes its own directory colour and level, or
/// else those of its surface. Standard colour numbers 1 to 8 and colour
/// definitions (type 314, in percent) are read exactly; a level is named by
/// its number, the first of a level list (type 406 form 1).
pub fn read_iges_styles(bytes: &[u8]) -> Result<BTreeMap<String, FaceStyle>, ImportRefusal> {
    let parsed = parse(bytes)?;
    let dec = Decider::default();
    let reader = parsed.reader(&dec, &Strict);
    let file = reader.file()?;
    let mut styles = BTreeMap::new();
    for (_, face) in file.named_faces() {
        let style = reader.style(entity(&face.name)?)?;
        if style != FaceStyle::default() {
            styles.insert(face.name.clone(), style);
        }
    }
    Ok(styles)
}

/// What [`parse`] reads from an IGES file: its entries by directory sequence
/// number, exactly as written, and the global section's units, product and
/// resolution.
pub(crate) struct Parsed {
    entries: BTreeMap<usize, Entry>,
    /// Millimetres per model unit.
    pub(crate) scale: Rational,
    /// The sender's product identification.
    pub(crate) product: String,
    /// Global parameter 19, the writer's minimum intended resolution, in
    /// millimetres. `None` when it is missing, unreadable or not positive. It
    /// describes the writer; it grants no repair.
    pub(crate) resolution: Option<Rational>,
}

impl Parsed {
    /// A reader of the file's top level with the given sewing.
    pub(crate) fn reader<'a>(&'a self, dec: &'a Decider, sewing: &'a dyn Sewing) -> Reader<'a> {
        Reader {
            entries: &self.entries,
            scale: self.scale.clone(),
            dec,
            outer: None,
            sewing,
            tolerance: self.resolution.clone().unwrap_or_else(Rational::zero),
        }
    }

    /// Whether the file has a manifold solid B-rep object (186), whose
    /// topology is read as written and never sewn.
    pub(crate) fn has_solid_breps(&self) -> bool {
        self.entries.values().any(|e| e.kind == 186)
    }
}

/// Reads an IGES file's records into a [`Parsed`] intermediate.
pub(crate) fn parse(bytes: &[u8]) -> Result<Parsed, ImportRefusal> {
    // Columns are bytes: a multibyte character would shift every field.
    if !bytes.is_ascii() {
        return Err(malformed("IGES text is not ASCII"));
    }
    let text = std::str::from_utf8(bytes).map_err(|_| malformed("IGES text is not ASCII"))?;
    let mut sections: BTreeMap<char, Vec<&str>> = BTreeMap::new();
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        if line.trim().is_empty() {
            continue;
        }
        let section = line
            .chars()
            .nth(72)
            .ok_or_else(|| malformed("IGES record shorter than 73 columns"))?;
        if !"SGDPTC".contains(section) {
            return Err(malformed(format!(
                "unknown IGES section letter `{section}`"
            )));
        }
        if section == 'C' {
            return Err(malformed("compressed IGES files are not read"));
        }
        sections.entry(section).or_default().push(line);
    }
    let field = |line: &str, i: usize| line.get(i * 8..i * 8 + 8).unwrap_or("").trim().to_string();
    let global: String = sections
        .get(&'G')
        .ok_or_else(|| malformed("IGES file has no global section"))?
        .iter()
        .map(|l| &l[..72])
        .collect();
    let (pd, rd) = delimiters(&global);
    let global = tokens(&global, pd, rd)?;
    let scale = units(&global)?;
    let product = match global.get(2) {
        Some(Token::Text(name)) => name.clone(),
        _ => String::new(),
    };
    let resolution = global
        .get(18)
        .and_then(|token| real(token).ok())
        .filter(|r| r.sign() == catallax_numbers::Sign::Positive)
        .map(|r| &r * &scale);
    let directory = sections.get(&'D').map_or(&[][..], Vec::as_slice);
    if !directory.len().is_multiple_of(2) {
        return Err(malformed("IGES directory entries come in pairs of records"));
    }
    let parameters = sections.get(&'P').map_or(&[][..], Vec::as_slice);
    let mut entries = BTreeMap::new();
    for (index, pair) in directory.chunks(2).enumerate() {
        let int = |line: &str, i: usize| -> Result<usize, ImportRefusal> {
            let text = field(line, i);
            if text.is_empty() {
                return Ok(0);
            }
            text.parse()
                .map_err(|_| malformed(format!("unreadable IGES directory field `{text}`")))
        };
        let sequence = 2 * index + 1;
        let kind = int(pair[0], 0)?;
        let start = int(pair[0], 1)?;
        let transform = int(pair[0], 6)?;
        let lines = int(pair[1], 3)?;
        let form = int(pair[1], 4)?;
        // Level and colour may be negated pointers; an unreadable one is none.
        let signed = |line: &str, i: usize| field(line, i).parse::<i64>().unwrap_or(0);
        let (level, colour) = (signed(pair[0], 4), signed(pair[1], 2));
        if start == 0 || start + lines - 1 > parameters.len() || lines == 0 {
            return Err(malformed(format!(
                "D{sequence} points outside the parameter section"
            )));
        }
        let data: String = parameters[start - 1..start - 1 + lines]
            .iter()
            .map(|l| &l[..64.min(l.len())])
            .collect();
        let mut params = tokens(&data, pd, rd)?;
        if params.is_empty() || number_text(&params[0]) != Some(kind.to_string().as_str()) {
            return Err(malformed(format!(
                "D{sequence} parameter data does not start with its type {kind}"
            )));
        }
        params.remove(0);
        entries.insert(
            sequence,
            Entry {
                kind: u32::try_from(kind).map_err(|_| malformed("IGES type out of range"))?,
                form: u32::try_from(form).map_err(|_| malformed("IGES form out of range"))?,
                transform,
                params,
                level,
                colour,
            },
        );
    }
    Ok(Parsed {
        entries,
        scale,
        product,
        resolution,
    })
}

fn malformed(detail: impl Into<String>) -> ImportRefusal {
    ImportRefusal::Malformed {
        detail: detail.into(),
    }
}

fn unsupported(sequence: usize, what: impl Into<String>) -> ImportRefusal {
    ImportRefusal::Unsupported {
        entity: format!("D{sequence}"),
        type_name: what.into(),
        refusal: None,
    }
}

fn type_name(kind: u32) -> &'static str {
    match kind {
        100 => "CIRCULAR ARC",
        102 => "COMPOSITE CURVE",
        104 => "CONIC ARC",
        106 => "COPIOUS DATA",
        108 => "PLANE",
        110 => "LINE",
        112 => "PARAMETRIC SPLINE CURVE",
        114 => "PARAMETRIC SPLINE SURFACE",
        116 => "POINT",
        118 => "RULED SURFACE",
        120 => "SURFACE OF REVOLUTION",
        122 => "TABULATED CYLINDER",
        123 => "DIRECTION",
        124 => "TRANSFORMATION MATRIX",
        126 => "RATIONAL B-SPLINE CURVE",
        128 => "RATIONAL B-SPLINE SURFACE",
        130 => "OFFSET CURVE",
        140 => "OFFSET SURFACE",
        142 => "CURVE ON A PARAMETRIC SURFACE",
        143 => "BOUNDED SURFACE",
        144 => "TRIMMED SURFACE",
        186 => "MANIFOLD SOLID B-REP OBJECT",
        308 => "SUBFIGURE DEFINITION",
        402 => "ASSOCIATIVITY INSTANCE",
        408 => "SINGULAR SUBFIGURE INSTANCE",
        190 => "PLANE SURFACE",
        192 => "RIGHT CIRCULAR CYLINDRICAL SURFACE",
        194 => "RIGHT CIRCULAR CONICAL SURFACE",
        196 => "SPHERICAL SURFACE",
        198 => "TOROIDAL SURFACE",
        502 => "VERTEX",
        504 => "EDGE",
        508 => "LOOP",
        510 => "FACE",
        514 => "SHELL",
        _ => "ENTITY",
    }
}

fn kind_text(kind: u32, form: u32) -> String {
    format!("IGES {kind} form {form} ({})", type_name(kind))
}

/// The parameter and record delimiters: the first two global parameters,
/// each a one-character Hollerith string, defaulting to `,` and `;`.
fn delimiters(global: &str) -> (char, char) {
    // A one-character Hollerith string `1Hx` at the start of `text`.
    let hollerith = |text: &str| text.strip_prefix("1H").and_then(|t| t.chars().next());
    let (pd, rest) = match hollerith(global) {
        Some(pd) => (pd, &global[2 + pd.len_utf8()..]),
        None => (',', global),
    };
    let rest = rest.strip_prefix(pd).unwrap_or(rest);
    (pd, hollerith(rest).unwrap_or(';'))
}

/// Splits parameters at `pd` up to the first `rd`, reading Hollerith strings.
fn tokens(text: &str, pd: char, rd: char) -> Result<Vec<Token>, ImportRefusal> {
    let chars: Vec<char> = text.chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    loop {
        while i < chars.len() && chars[i] == ' ' {
            i += 1;
        }
        let start = i;
        while i < chars.len() && chars[i].is_ascii_digit() {
            i += 1;
        }
        let token = if i > start && i < chars.len() && chars[i] == 'H' {
            let count: usize = chars[start..i]
                .iter()
                .collect::<String>()
                .parse()
                .map_err(|_| malformed("unreadable Hollerith count"))?;
            let body = chars
                .get(i + 1..i + 1 + count)
                .ok_or_else(|| malformed("Hollerith string runs past its record"))?;
            i += 1 + count;
            Token::Text(body.iter().collect())
        } else {
            while i < chars.len() && chars[i] != pd && chars[i] != rd {
                i += 1;
            }
            let value: String = chars[start..i].iter().collect();
            let value = value.trim();
            if value.is_empty() {
                Token::Empty
            } else {
                Token::Number(value.to_string())
            }
        };
        while i < chars.len() && chars[i] == ' ' {
            i += 1;
        }
        out.push(token);
        match chars.get(i) {
            Some(c) if *c == pd => i += 1,
            Some(c) if *c == rd => return Ok(out),
            Some(c) => return Err(malformed(format!("unexpected `{c}` in IGES parameters"))),
            None => return Err(malformed("IGES parameters have no record delimiter")),
        }
    }
}

/// The end of `count` tuples of `stride` parameters from `at`, refused unless
/// the entity holds them all. Counts come from the file, so nothing is
/// allocated or indexed from them before this check.
fn span(p: &[Token], at: usize, count: usize, stride: usize) -> Result<usize, ImportRefusal> {
    count
        .checked_mul(stride)
        .and_then(|n| n.checked_add(at))
        .filter(|end| *end <= p.len())
        .ok_or_else(|| {
            malformed(format!(
                "IGES count {count} needs more parameters than the entity has"
            ))
        })
}

fn number_text(token: &Token) -> Option<&str> {
    match token {
        Token::Number(text) => Some(text),
        _ => None,
    }
}

/// An exact decimal: IGES reals may use a `D` exponent and omit digits around
/// the decimal point.
fn real(token: &Token) -> Result<Rational, ImportRefusal> {
    let text = number_text(token).ok_or_else(|| malformed("expected an IGES number"))?;
    let mut fixed = text.replace(['D', 'd'], "E");
    let (sign, body) = match fixed.strip_prefix(['+', '-']) {
        Some(body) => (&text[..1], body.to_string()),
        None => ("", fixed.clone()),
    };
    let body = if body.starts_with('.') {
        format!("0{body}")
    } else {
        body
    };
    let body = body.replace(".E", ".0E");
    let body = if body.ends_with('.') {
        format!("{body}0")
    } else {
        body
    };
    fixed = format!("{}{body}", if sign == "-" { "-" } else { "" });
    Rational::parse(&fixed).map_err(|_| malformed(format!("unreadable IGES number `{text}`")))
}

fn integer(token: &Token) -> Result<usize, ImportRefusal> {
    let text = number_text(token).ok_or_else(|| malformed("expected an IGES integer"))?;
    text.parse()
        .map_err(|_| malformed(format!("unreadable IGES integer `{text}`")))
}

/// Millimetres per model unit from global parameters 13 to 15.
fn units(global: &[Token]) -> Result<Rational, ImportRefusal> {
    let get = |i: usize| global.get(i).cloned().unwrap_or(Token::Empty);
    match get(12) {
        Token::Empty => {}
        token if real(&token)? == Rational::one() => {}
        _ => {
            return Err(ImportRefusal::UnknownUnit {
                found: "model space scale other than 1".into(),
            });
        }
    }
    let flag = match get(13) {
        Token::Empty => 1,
        token => integer(&token)?,
    };
    let name = match get(14) {
        Token::Text(name) => name.to_ascii_uppercase(),
        _ => String::new(),
    };
    let ratio = |n: i64, d: i64| Rational::from_ratio(n, d).expect("nonzero unit denominator");
    let by_name = |name: &str| match name {
        "IN" | "INCH" => Some(ratio(254, 10)),
        "MM" => Some(Rational::one()),
        "FT" => Some(ratio(3048, 10)),
        "MI" => Some(ratio(1_609_344, 1)),
        "M" => Some(ratio(1000, 1)),
        "KM" => Some(ratio(1_000_000, 1)),
        "MIL" => Some(ratio(254, 10_000)),
        "UM" => Some(ratio(1, 1000)),
        "CM" => Some(ratio(10, 1)),
        "UIN" => Some(ratio(254, 10_000_000)),
        _ => None,
    };
    let unit = match flag {
        1 => Some(ratio(254, 10)),
        2 => Some(Rational::one()),
        3 => by_name(&name),
        4 => Some(ratio(3048, 10)),
        5 => Some(ratio(1_609_344, 1)),
        6 => Some(ratio(1000, 1)),
        7 => Some(ratio(1_000_000, 1)),
        8 => Some(ratio(254, 10_000)),
        9 => Some(ratio(1, 1000)),
        10 => Some(ratio(10, 1)),
        11 => Some(ratio(254, 10_000_000)),
        _ => None,
    };
    unit.ok_or_else(|| ImportRefusal::UnknownUnit {
        found: format!("IGES unit flag {flag} `{name}`"),
    })
}

/// An exact rigid motion `x -> R x + t` with orthonormal `R`.
#[derive(Clone)]
struct Motion {
    rows: [[Rational; 3]; 3],
    shift: Vec3,
}

impl Motion {
    fn identity() -> Self {
        let unit = |i: usize, j: usize| {
            if i == j {
                Rational::one()
            } else {
                Rational::zero()
            }
        };
        Self {
            rows: std::array::from_fn(|i| std::array::from_fn(|j| unit(i, j))),
            shift: std::array::from_fn(|_| Rational::zero()),
        }
    }

    fn rotate(&self, v: &Vec3) -> Vec3 {
        std::array::from_fn(|i| {
            (0..3).fold(Rational::zero(), |sum, j| sum + &self.rows[i][j] * &v[j])
        })
    }

    fn point(&self, p: &Vec3) -> Vec3 {
        let r = self.rotate(p);
        std::array::from_fn(|i| &r[i] + &self.shift[i])
    }

    fn translation(shift: Vec3) -> Self {
        Self {
            shift,
            ..Self::identity()
        }
    }

    fn column(&self, k: usize) -> Vec3 {
        std::array::from_fn(|r| self.rows[r][k].clone())
    }

    /// Whether the motion turns without reflecting.
    fn is_rotation(&self) -> bool {
        dot(&cross(&self.column(0), &self.column(1)), &self.column(2)) == Rational::one()
    }

    /// The pose of a rotation, exact in its rational frame.
    fn pose(&self, dec: &mut Decider) -> Result<Pose, ImportRefusal> {
        let vector = |[x, y, z]: Vec3| RVector3::new(x, y, z);
        let rotation = Rotation::from_frame(
            &vector(self.column(2)).to_real(),
            &vector(self.column(0)).to_real(),
            dec,
        )
        .map_err(crate::recognize::source_error)?;
        Ok(Pose::from_rational(rotation, vector(self.shift.clone())))
    }

    /// `self` after `inner`.
    fn after(&self, inner: &Self) -> Self {
        let rows = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                (0..3).fold(Rational::zero(), |sum, k| {
                    sum + &self.rows[i][k] * &inner.rows[k][j]
                })
            })
        });
        Self {
            rows,
            shift: self.point(&inner.shift),
        }
    }
}

fn dot(a: &Vec3, b: &Vec3) -> Rational {
    (0..3).fold(Rational::zero(), |sum, i| sum + &a[i] * &b[i])
}

fn cross(a: &Vec3, b: &Vec3) -> Vec3 {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}

/// A placement with its reference direction projected off the axis, as STEP's
/// `first_proj_axis` does. Without a reference the STEP default is used.
fn placement(origin: Vec3, axis: Vec3, ref_dir: Option<Vec3>) -> Result<Placement, ImportRefusal> {
    if axis.iter().all(Rational::is_zero) {
        return Err(malformed("zero IGES axis direction"));
    }
    let ref_dir = ref_dir.unwrap_or_else(|| {
        if axis[1].is_zero() && axis[2].is_zero() {
            [Rational::zero(), Rational::one(), Rational::zero()]
        } else {
            [Rational::one(), Rational::zero(), Rational::zero()]
        }
    });
    let along = &dot(&axis, &ref_dir) / &dot(&axis, &axis);
    let ref_dir: Vec3 = std::array::from_fn(|i| &ref_dir[i] - &(&along * &axis[i]));
    if ref_dir.iter().all(Rational::is_zero) {
        return Err(malformed("IGES axis and reference direction are parallel"));
    }
    Ok(Placement {
        origin,
        axis,
        ref_dir,
    })
}

fn source_error(error: catallax_numbers::Refusal) -> ImportRefusal {
    if error.code.starts_with("numbers.") {
        ImportRefusal::ResourceLimit
    } else {
        malformed(error.detail)
    }
}

pub(crate) struct Reader<'a> {
    entries: &'a BTreeMap<usize, Entry>,
    scale: Rational,
    pub(crate) dec: &'a Decider,
    /// The motion of the subfigure instance being read, if any.
    outer: Option<Motion>,
    /// How each scope's trimmed and bounded surfaces become bodies.
    sewing: &'a dyn Sewing,
    /// The length tolerance the file states, in millimetres.
    pub(crate) tolerance: Rational,
}

/// One trimmed or bounded surface taken into a scope, before sewing.
#[allow(clippy::large_enum_variant)] // Each is moved once into its scope's list.
pub(crate) enum Accepted {
    /// Converted by strict reading: exact support, exactly closed loops.
    Strict(Patch),
    /// Kept as read, for a repair to examine.
    Source(SourcePatch),
}

/// How the trimmed and bounded surfaces of one sewing scope become bodies.
/// Every reader of the file shares one traversal of scopes and instances;
/// only this step differs between strict reading and the repair route.
/// Bodies, open sheets and moved-face tolerances sewn from one scope.
pub(crate) type SewnGroup = (Vec<Solid>, Vec<SurfaceModel>, Vec<FaceTolerance>);

pub(crate) trait Sewing {
    /// Takes one surface as it is read, in member order. Strict reading
    /// converts it here, so its first refusal is the one it always gave.
    fn accept(&self, reader: &Reader<'_>, patch: SourcePatch) -> Result<Accepted, ImportRefusal>;

    /// Sews one scope's surfaces into solids and surface models, in the order
    /// of their first face. `scope` names the instances the scope is read
    /// through, innermost first, as face keys end.
    fn sew(
        &self,
        reader: &Reader<'_>,
        scope: &str,
        patches: Vec<Accepted>,
    ) -> Result<SewnGroup, ImportRefusal>;
}

/// Strict reading: exact supports, exactly closed loops and exact sewing.
pub(crate) struct Strict;

impl Sewing for Strict {
    fn accept(&self, reader: &Reader<'_>, patch: SourcePatch) -> Result<Accepted, ImportRefusal> {
        reader.strict_patch(patch).map(Accepted::Strict)
    }

    fn sew(
        &self,
        reader: &Reader<'_>,
        _scope: &str,
        patches: Vec<Accepted>,
    ) -> Result<(Vec<Solid>, Vec<SurfaceModel>, Vec<FaceTolerance>), ImportRefusal> {
        let patches = patches
            .into_iter()
            .map(|patch| match patch {
                Accepted::Strict(patch) => Ok(patch),
                Accepted::Source(source) => reader.strict_patch(source),
            })
            .collect::<Result<Vec<_>, _>>()?;
        crate::iges_sew::sew(patches, reader.dec, &reader.tolerance)
    }
}

fn is_group(e: &Entry) -> bool {
    e.kind == 402 && matches!(e.form, 1 | 7 | 14 | 15)
}

impl Reader<'_> {
    fn entry(&self, sequence: usize) -> Result<&Entry, ImportRefusal> {
        self.dec
            .check_deadline()
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        self.entries
            .get(&sequence)
            .ok_or_else(|| malformed(format!("reference to missing directory entry D{sequence}")))
    }

    /// The parameters of an entry of one of `kinds`, refused otherwise.
    fn params(&self, sequence: usize, kinds: &[u32]) -> Result<&[Token], ImportRefusal> {
        let e = self.entry(sequence)?;
        if !kinds.contains(&e.kind) {
            return Err(unsupported(sequence, kind_text(e.kind, e.form)));
        }
        Ok(&e.params)
    }

    fn param<'p>(&self, params: &'p [Token], i: usize) -> Result<&'p Token, ImportRefusal> {
        params
            .get(i)
            .ok_or_else(|| malformed(format!("IGES entity has no parameter {}", i + 1)))
    }

    fn int(&self, params: &[Token], i: usize) -> Result<usize, ImportRefusal> {
        integer(self.param(params, i)?)
    }

    fn real(&self, params: &[Token], i: usize) -> Result<Rational, ImportRefusal> {
        real(self.param(params, i)?)
    }

    fn length(&self, params: &[Token], i: usize) -> Result<Rational, ImportRefusal> {
        Ok(&self.real(params, i)? * &self.scale)
    }

    fn positive(&self, params: &[Token], i: usize) -> Result<Rational, ImportRefusal> {
        let v = self.length(params, i)?;
        if v.sign() != catallax_numbers::Sign::Positive {
            return Err(malformed("IGES radius must be positive"));
        }
        Ok(v)
    }

    fn triple(&self, params: &[Token], at: usize) -> Result<Vec3, ImportRefusal> {
        Ok([
            self.real(params, at)?,
            self.real(params, at + 1)?,
            self.real(params, at + 2)?,
        ])
    }

    /// The motion an entry's transformation matrix pointer gives, in millimetres.
    fn motion(&self, sequence: usize) -> Result<Motion, ImportRefusal> {
        self.motion_within(sequence, &Rational::zero())
    }

    /// An entry's motion whose axes are orthonormal to within `slack`.
    fn motion_within(&self, sequence: usize, slack: &Rational) -> Result<Motion, ImportRefusal> {
        let mut motion = Motion::identity();
        let mut next = self.entry(sequence)?.transform;
        for _ in 0..MAX_TRANSFORM_DEPTH {
            if next == 0 {
                return Ok(motion);
            }
            let e = self.entry(next)?;
            if e.kind != 124 {
                return Err(unsupported(next, kind_text(e.kind, e.form)));
            }
            let p = &e.params;
            let rows: [[Rational; 3]; 3] = [
                [self.real(p, 0)?, self.real(p, 1)?, self.real(p, 2)?],
                [self.real(p, 4)?, self.real(p, 5)?, self.real(p, 6)?],
                [self.real(p, 8)?, self.real(p, 9)?, self.real(p, 10)?],
            ];
            let shift = [self.length(p, 3)?, self.length(p, 7)?, self.length(p, 11)?];
            // Only a rigid motion keeps circles, cylinders and their radii exact.
            let mut worst = Rational::zero();
            for i in 0..3 {
                for j in 0..3 {
                    let column = |k: usize| -> Vec3 { std::array::from_fn(|r| rows[r][k].clone()) };
                    let unit = Rational::from_i64(i64::from(i == j));
                    worst = worst.max((&dot(&column(i), &column(j)) - &unit).abs());
                }
            }
            // Only a frame with more digits than binary64 can state a turn this
            // finely. A shorter one is a rounded turn, and is read as the exact
            // turn nearest it.
            let fine = rows.iter().flatten().any(|value| {
                let (lower, upper) = value.to_decimal_bounds(17);
                lower != upper
            });
            let rows = if worst.is_zero() || (fine && worst <= *slack) {
                rows
            } else {
                let rounding = Rational::from_ratio(1, 1_000_000_000_000).expect("nonzero");
                (worst < rounding)
                    .then(|| crate::build::exact_turn(&rows))
                    .flatten()
                    .ok_or_else(|| {
                        unsupported(
                            next,
                            "IGES 124 (TRANSFORMATION MATRIX that is not exactly orthonormal)",
                        )
                    })?
            };
            motion = Motion { rows, shift }.after(&motion);
            next = e.transform;
        }
        Err(unsupported(
            sequence,
            "IGES 124 (TRANSFORMATION MATRIX chain longer than eight)",
        ))
    }

    /// An entry's motion followed by the instance's.
    fn placed(&self, sequence: usize) -> Result<Motion, ImportRefusal> {
        let motion = self.motion(sequence)?;
        Ok(match &self.outer {
            Some(outer) => outer.after(&motion),
            None => motion,
        })
    }

    fn untransformed(&self, sequence: usize) -> Result<(), ImportRefusal> {
        let e = self.entry(sequence)?;
        if e.transform != 0 {
            return Err(unsupported(
                sequence,
                format!("{} with a transformation matrix", kind_text(e.kind, e.form)),
            ));
        }
        Ok(())
    }

    fn point(&self, sequence: usize) -> Result<Vec3, ImportRefusal> {
        let p = self.params(sequence, &[116])?;
        let local = [self.length(p, 0)?, self.length(p, 1)?, self.length(p, 2)?];
        Ok(self.motion(sequence)?.point(&local))
    }

    fn direction(&self, sequence: usize) -> Result<Vec3, ImportRefusal> {
        let p = self.params(sequence, &[123])?;
        let v = self.triple(p, 0)?;
        if v.iter().all(Rational::is_zero) {
            return Err(malformed(format!("zero IGES direction D{sequence}")));
        }
        Ok(self.motion(sequence)?.rotate(&v))
    }

    fn optional_direction(&self, p: &[Token], i: usize) -> Result<Option<Vec3>, ImportRefusal> {
        match p.get(i) {
            None | Some(Token::Empty) => Ok(None),
            Some(token) => match integer(token)? {
                0 => Ok(None),
                sequence => self.direction(sequence).map(Some),
            },
        }
    }

    /// A face entity's colour and level, or else its surface's.
    fn style(&self, sequence: usize) -> Result<FaceStyle, ImportRefusal> {
        let e = self.entry(sequence)?;
        let support = match e.kind {
            510 | 144 => self.int(&e.params, 0)?,
            143 => self.int(&e.params, 1)?,
            _ => 0,
        };
        let surface = self.entries.get(&support);
        let mut colour = self.colour(e.colour)?;
        if colour.is_none()
            && let Some(s) = surface
        {
            colour = self.colour(s.colour)?;
        }
        let mut layer = self.level(e.level)?;
        if layer.is_none()
            && let Some(s) = surface
        {
            layer = self.level(s.level)?;
        }
        Ok(FaceStyle { colour, layer })
    }

    fn colour(&self, value: i64) -> Result<Option<[Rational; 3]>, ImportRefusal> {
        let (zero, one) = (Rational::zero(), Rational::one());
        let standard = |r: bool, g: bool, b: bool| {
            Some([r, g, b].map(|on| if on { one.clone() } else { zero.clone() }))
        };
        Ok(match value {
            1 => standard(false, false, false),
            2 => standard(true, false, false),
            3 => standard(false, true, false),
            4 => standard(false, false, true),
            5 => standard(true, true, false),
            6 => standard(true, false, true),
            7 => standard(false, true, true),
            8 => standard(true, true, true),
            pointer if pointer < 0 => {
                let sequence = usize::try_from(pointer.unsigned_abs())
                    .map_err(|_| malformed("IGES colour pointer out of range"))?;
                let p = self.params(sequence, &[314])?;
                let hundred = Rational::from_i64(100);
                Some([
                    &self.real(p, 0)? / &hundred,
                    &self.real(p, 1)? / &hundred,
                    &self.real(p, 2)? / &hundred,
                ])
            }
            _ => None,
        })
    }

    fn level(&self, value: i64) -> Result<Option<String>, ImportRefusal> {
        if value > 0 {
            return Ok(Some(value.to_string()));
        }
        if value == 0 {
            return Ok(None);
        }
        let sequence = usize::try_from(value.unsigned_abs())
            .map_err(|_| malformed("IGES level pointer out of range"))?;
        let p = self.params(sequence, &[406])?;
        let count = self.int(p, 0)?;
        span(p, 1, count, 1)?;
        Ok((count > 0)
            .then(|| self.int(p, 1))
            .transpose()?
            .map(|l| l.to_string()))
    }

    pub(crate) fn file(&self) -> Result<StepFile, ImportRefusal> {
        let flat = self.flat()?;
        Ok(StepFile {
            mm_per_unit: self.scale.clone(),
            solids: flat.solids,
            surface_models: flat.surface_models,
            face_tolerances: flat.face_tolerances,
        })
    }

    fn flat(&self) -> Result<Flat, ImportRefusal> {
        let flat = self.flat_parts()?;
        if flat.solids.is_empty() && flat.surface_models.is_empty() {
            return Err(malformed(
                "no MANIFOLD SOLID B-REP OBJECT (type 186), SHELL (type 514), \
                 BOUNDED SURFACE (type 143) or TRIMMED SURFACE (type 144) in the file",
            ));
        }
        Ok(flat)
    }

    /// The file's solids and surface models, which may be none when a repair
    /// route has refused every component.
    fn flat_parts(&self) -> Result<Flat, ImportRefusal> {
        let mut flat = Flat {
            solids: Vec::new(),
            surface_models: Vec::new(),
            face_tolerances: Vec::new(),
            scopes: BTreeMap::new(),
        };
        for (&sequence, e) in self.entries {
            if e.kind == 186 {
                flat.solids.push(self.solid(sequence)?);
            }
        }
        if !flat.solids.is_empty() {
            return Ok(flat);
        }
        // Without a solid, shells are surface models and trimmed or bounded
        // surfaces are sewn into solids and surface models.
        self.flatten(&self.top_level()?, "", &[], 0, &mut flat)?;
        Ok(flat)
    }

    /// [`Self::file`] without requiring any body, for the repair route.
    pub(crate) fn file_parts(&self) -> Result<StepFile, ImportRefusal> {
        let flat = self.flat_parts()?;
        Ok(StepFile {
            mm_per_unit: self.scale.clone(),
            solids: flat.solids,
            surface_models: flat.surface_models,
            face_tolerances: flat.face_tolerances,
        })
    }

    /// Entries outside every group and subfigure definition.
    fn top_level(&self) -> Result<Vec<usize>, ImportRefusal> {
        let mut owned = std::collections::BTreeSet::new();
        for (&sequence, e) in self.entries {
            if e.kind == 308 || is_group(e) {
                owned.extend(self.members(sequence)?);
            }
        }
        Ok(self
            .entries
            .keys()
            .filter(|s| !owned.contains(*s))
            .copied()
            .collect())
    }

    /// The members a group (402) or subfigure definition (308) lists.
    fn members(&self, sequence: usize) -> Result<Vec<usize>, ImportRefusal> {
        let e = self.entry(sequence)?;
        // 308: DEPTH, NAME, N, DE1..DEN; 402: N, DE1..DEN.
        let at = if e.kind == 308 { 2 } else { 0 };
        let count = self.int(&e.params, at)?;
        span(&e.params, at + 1, count, 1)?;
        (0..count)
            .map(|i| self.int(&e.params, at + 1 + i))
            .collect()
    }

    /// The shells and sewn faces among `members`, keyed with `suffix`: the
    /// instances they are read through, innermost first.
    fn geometry(&self, members: &[usize], suffix: &str) -> Result<SewnGroup, ImportRefusal> {
        let mut shells = Vec::new();
        let mut patches = Vec::new();
        for &sequence in members {
            match self.entry(sequence)?.kind {
                514 => {
                    let mut shell = self.surface_shell(sequence)?;
                    shell.name.push_str(suffix);
                    for s in &mut shell.shells {
                        s.name.push_str(suffix);
                        for face in &mut s.faces {
                            face.name.push_str(suffix);
                        }
                    }
                    shells.push(shell);
                }
                143 | 144 => {
                    let mut patch = self.source_patch(sequence)?;
                    patch.key.push_str(suffix);
                    patches.push(self.sewing.accept(self, patch)?);
                }
                _ => {}
            }
        }
        let (solids, sewn, face_tolerances) = self.sewing.sew(self, suffix, patches)?;
        shells.extend(sewn);
        Ok((solids, shells, face_tolerances))
    }

    /// The groups and subfigure instances among `members`.
    fn nested(&self, members: &[usize]) -> Result<Vec<usize>, ImportRefusal> {
        let mut out = Vec::new();
        for &sequence in members {
            let e = self.entry(sequence)?;
            if e.kind == 408 || is_group(e) {
                out.push(sequence);
            }
        }
        Ok(out)
    }

    /// Reads `members` into `flat`, each group and instance sewn on its own.
    fn flatten(
        &self,
        members: &[usize],
        suffix: &str,
        scopes: &[usize],
        depth: usize,
        flat: &mut Flat,
    ) -> Result<(), ImportRefusal> {
        let (solids, surface_models, face_tolerances) = self.geometry(members, suffix)?;
        if !scopes.is_empty() {
            for name in solids
                .iter()
                .map(|s| &s.name)
                .chain(surface_models.iter().map(|s| &s.name))
            {
                flat.scopes.insert(name.clone(), scopes.to_vec());
            }
        }
        flat.solids.extend(solids);
        flat.surface_models.extend(surface_models);
        flat.face_tolerances.extend(face_tolerances);
        for sequence in self.nested(members)? {
            self.deep(sequence, depth)?;
            if self.entry(sequence)?.kind == 402 {
                self.untransformed(sequence)?;
                let members = self.members(sequence)?;
                let scopes = [&[sequence][..], scopes].concat();
                self.flatten(&members, suffix, &scopes, depth + 1, flat)?;
                continue;
            }
            let (definition, motion) = self.instance(sequence)?;
            let inner = Reader {
                entries: self.entries,
                scale: self.scale.clone(),
                dec: self.dec,
                outer: Some(match &self.outer {
                    Some(outer) => outer.after(&motion),
                    None => motion,
                }),
                sewing: self.sewing,
                tolerance: self.tolerance.clone(),
            };
            let members = self.members(definition)?;
            let suffix = format!("/D{sequence}{suffix}");
            let scopes = [&[definition][..], scopes].concat();
            inner.flatten(&members, &suffix, &scopes, depth + 1, flat)?;
        }
        Ok(())
    }

    fn deep(&self, sequence: usize, depth: usize) -> Result<(), ImportRefusal> {
        if depth >= MAX_TRANSFORM_DEPTH {
            let e = self.entry(sequence)?;
            return Err(unsupported(
                sequence,
                format!("{} nested deeper than eight", kind_text(e.kind, e.form)),
            ));
        }
        Ok(())
    }

    /// A singular subfigure instance (408): its definition (308) and the
    /// exact rigid motion that places it.
    fn instance(&self, sequence: usize) -> Result<(usize, Motion), ImportRefusal> {
        // DE, X, Y, Z, S.
        let p = self.params(sequence, &[408])?;
        let definition = self.int(p, 0)?;
        self.params(definition, &[308])?;
        self.untransformed(definition)?;
        let coordinate = |i: usize| match p.get(i) {
            None | Some(Token::Empty) => Ok(Rational::zero()),
            Some(_) => self.length(p, i),
        };
        let shift = [coordinate(1)?, coordinate(2)?, coordinate(3)?];
        if let Some(token) = p.get(4)
            && !matches!(token, Token::Empty)
            && real(token)? != Rational::one()
        {
            return Err(unsupported(
                sequence,
                "IGES 408 (SINGULAR SUBFIGURE INSTANCE with a scale other than 1)",
            ));
        }
        let motion = self.motion(sequence).map_err(|error| match error {
            ImportRefusal::Unsupported { .. } => unsupported(
                sequence,
                "IGES 408 (SINGULAR SUBFIGURE INSTANCE whose matrix is not an exact rigid motion)",
            ),
            other => other,
        })?;
        Ok((definition, motion.after(&Motion::translation(shift))))
    }

    /// Drafts the product of `members` and returns its index. A product
    /// with groups or instances is an assembly, its own faces a part in it.
    /// A group or definition with nothing to read, such as one of curves or
    /// notes, is no product.
    fn product(
        &self,
        members: &[usize],
        name: &str,
        label: Option<usize>,
        depth: usize,
        drafts: &mut Drafts,
    ) -> Result<Option<usize>, ImportRefusal> {
        let index = drafts.products.len();
        drafts
            .products
            .push((name.to_string(), Draft::Assembly(Vec::new())));
        let (solids, surface_models, face_tolerances) = self.geometry(members, "")?;
        let nested = self.nested(members)?;
        let mut children = Vec::new();
        if !solids.is_empty() || !surface_models.is_empty() {
            let part = Draft::Part(StepFile {
                mm_per_unit: self.scale.clone(),
                solids,
                surface_models,
                face_tolerances,
            });
            if label.is_some() && nested.is_empty() {
                drafts.products[index].1 = part;
                return Ok(Some(index));
            }
            children.push((name.to_string(), drafts.products.len(), Motion::identity()));
            drafts.products.push((name.to_string(), part));
        }
        for sequence in nested {
            self.deep(sequence, depth)?;
            let occurrence = self
                .name(sequence)?
                .unwrap_or_else(|| format!("D{sequence}"));
            if self.entry(sequence)?.kind == 402 {
                self.untransformed(sequence)?;
                let members = self.members(sequence)?;
                if let Some(child) =
                    self.product(&members, &occurrence, Some(sequence), depth + 1, drafts)?
                {
                    children.push((occurrence, child, Motion::identity()));
                }
                continue;
            }
            let (definition, motion) = self.instance(sequence)?;
            if !motion.is_rotation() {
                return Err(unsupported(
                    sequence,
                    "IGES 408 (SINGULAR SUBFIGURE INSTANCE that reflects)",
                ));
            }
            let child = match drafts.definitions.get(&definition) {
                Some(&child) => child,
                None => {
                    let product = self
                        .scope_name(definition)?
                        .unwrap_or_else(|| format!("D{definition}"));
                    let members = self.members(definition)?;
                    let child =
                        self.product(&members, &product, Some(definition), depth + 1, drafts)?;
                    drafts.definitions.insert(definition, child);
                    child
                }
            };
            if let Some(child) = child {
                children.push((occurrence, child, motion));
            }
        }
        if children.is_empty() {
            if label.is_some() {
                drafts.products.truncate(index);
                return Ok(None);
            }
            return Err(malformed(
                "no MANIFOLD SOLID B-REP OBJECT (type 186), SHELL (type 514), \
                 BOUNDED SURFACE (type 143), TRIMMED SURFACE (type 144) or \
                 SINGULAR SUBFIGURE INSTANCE (type 408) in the file",
            ));
        }
        drafts.products[index].1 = Draft::Assembly(children);
        Ok(Some(index))
    }

    /// The name of a subfigure definition (308) or group (402): a 308's own
    /// NAME, or else its NAME property.
    fn scope_name(&self, sequence: usize) -> Result<Option<String>, ImportRefusal> {
        let e = self.entry(sequence)?;
        if e.kind == 308
            && let Some(Token::Text(name)) = e.params.get(1)
            && !name.is_empty()
        {
            return Ok(Some(name.clone()));
        }
        self.name(sequence)
    }

    /// An entity's NAME property (type 406 form 15), from the property
    /// pointers that follow its own parameters.
    fn name(&self, sequence: usize) -> Result<Option<String>, ImportRefusal> {
        let e = self.entry(sequence)?;
        let p = &e.params;
        let count = |at: usize| self.int(p, at);
        let own = match e.kind {
            186 => span(p, 3, count(2)?, 2)?,
            514 => span(p, 1, count(0)?, 2)?,
            144 => span(p, 4, count(2)?, 1)?,
            143 => span(p, 3, count(2)?, 1)?,
            402 => span(p, 1, count(0)?, 1)?,
            308 => span(p, 3, count(2)?, 1)?,
            408 => 5,
            _ => return Ok(None),
        };
        if p.len() <= own {
            return Ok(None);
        }
        let properties = span(p, own + 1, count(own)?, 1)?;
        if p.len() <= properties {
            return Ok(None);
        }
        let n = count(properties)?;
        span(p, properties + 1, n, 1)?;
        for i in 0..n {
            let property = self.int(p, properties + 1 + i)?;
            let e = self.entry(property)?;
            if e.kind == 406
                && e.form == 15
                && let Some(Token::Text(name)) = e.params.get(1)
            {
                return Ok(Some(name.clone()));
            }
        }
        Ok(None)
    }

    fn solid(&self, sequence: usize) -> Result<Solid, ImportRefusal> {
        self.untransformed(sequence)?;
        let p = self.params(sequence, &[186])?;
        // SHELL, SOF, N, then VOID and VOF for each hollow.
        let voids = self.int(p, 2)?;
        span(p, 3, voids, 2)?;
        let mut solid = Solid {
            name: format!("D{sequence}"),
            faces: self.solid_shell(p, 0)?,
            voids: Vec::with_capacity(voids),
            unsure: None,
        };
        for i in 0..voids {
            solid.voids.push(solid.faces.len());
            solid.faces.extend(self.solid_shell(p, 3 + 2 * i)?);
        }
        Ok(solid)
    }

    /// The faces of a closed shell that a solid names at `at`, turned as the
    /// flag after it says. They then look out of the material, in a hollow too.
    fn solid_shell(&self, p: &[Token], at: usize) -> Result<Vec<Face>, ImportRefusal> {
        let shell = self.int(p, at)?;
        self.untransformed(shell)?;
        let e = self.entry(shell)?;
        if e.kind != 514 || e.form != 1 {
            return Err(unsupported(shell, kind_text(e.kind, e.form)));
        }
        self.shell_faces(shell, self.int(p, at + 1)? == 1)
    }

    fn shell_faces(&self, shell: usize, agrees: bool) -> Result<Vec<Face>, ImportRefusal> {
        let s = &self.entry(shell)?.params;
        let count = self.int(s, 0)?;
        span(s, 1, count, 2)?;
        let mut faces = Vec::with_capacity(count);
        for i in 0..count {
            let face = self.int(s, 1 + 2 * i)?;
            let same = (self.int(s, 2 + 2 * i)? == 1) == agrees;
            faces.push(self.face(face, same)?);
        }
        Ok(faces)
    }

    /// A shell outside any solid: form 1 is closed and form 2 open. Neither
    /// claims material, as for a STEP shell-based surface model.
    fn surface_shell(&self, sequence: usize) -> Result<SurfaceModel, ImportRefusal> {
        self.untransformed(sequence)?;
        let e = self.entry(sequence)?;
        if !matches!(e.form, 1 | 2) {
            return Err(unsupported(sequence, kind_text(e.kind, e.form)));
        }
        let name = format!("D{sequence}");
        Ok(SurfaceModel {
            name: name.clone(),
            shells: vec![SurfaceShell {
                name,
                closed: e.form == 1,
                faces: self.shell_faces(sequence, true)?,
            }],
        })
    }

    /// A trimmed (144) or bounded (143) surface as written: its support and
    /// each boundary's model-space pieces in written order, unchained. A
    /// refusal of the support or of one boundary is kept with it, so strict
    /// conversion gives the same first refusal as reading straight through.
    pub(crate) fn source_patch(&self, sequence: usize) -> Result<SourcePatch, ImportRefusal> {
        self.untransformed(sequence)?;
        let e = self.entry(sequence)?;
        let p = &e.params;
        let (support, bounds, outer_given) = if e.kind == 144 {
            // PTS, N1, N2, PTO, PTI1..PTIN2.
            let inner = self.int(p, 2)?;
            span(p, 4, inner, 1)?;
            let outer = self.int(p, 3)?;
            let given = self.int(p, 1)? == 1 && outer != 0;
            let mut bounds = Vec::with_capacity(inner + 1);
            if given {
                bounds.push(outer);
            }
            for i in 0..inner {
                bounds.push(self.int(p, 4 + i)?);
            }
            (self.int(p, 0)?, bounds, given)
        } else {
            // TYPE, SPTR, N, BDPT1..BDPTN; the first boundary is the outer one.
            let count = self.int(p, 2)?;
            span(p, 3, count, 1)?;
            let bounds = (0..count)
                .map(|i| self.int(p, 3 + i))
                .collect::<Result<Vec<_>, _>>()?;
            (self.int(p, 1)?, bounds, count > 0)
        };
        let (surface, revolution) = self.support(support);
        let boundaries = bounds
            .into_iter()
            .map(|bound| SourceBoundary {
                entity: bound,
                read: self.source_boundary(bound),
            })
            .collect();
        Ok(SourcePatch {
            key: format!("D{sequence}"),
            entity: sequence,
            kind: e.kind,
            support,
            surface,
            revolution,
            outer_given,
            boundaries,
        })
    }

    /// Strict conversion of a surface as read: its support must be read
    /// exactly and each boundary must close exactly, outer first.
    pub(crate) fn strict_patch(&self, source: SourcePatch) -> Result<Patch, ImportRefusal> {
        let name = format!("D{}", source.entity);
        let read = source.surface?;
        let mut loops = Vec::with_capacity(source.boundaries.len() + 1);
        if !source.outer_given {
            loops.push(self.domain_boundary(&name, source.kind, source.support, &read.surface)?);
        }
        for bound in source.boundaries {
            loops.push(crate::iges_sew::chain_within(
                &name,
                bound.read?.pieces,
                &self.tolerance,
            )?);
        }
        let mut sides = None;
        if let Some(sweep) = &read.sweep {
            let trims: Vec<Trim<'_>> = loops
                .iter()
                .flatten()
                .map(|(piece, _)| (piece.name.as_str(), &piece.curve, &piece.start, &piece.end))
                .collect();
            sweep.require(&source.key, &trims)?;
            sides = Some(sweep.sides(&source.key, &loops)?);
        }
        Ok(Patch {
            name: source.key,
            surface: read.surface,
            agrees: read.agrees,
            sides,
            loops,
        })
    }

    /// One boundary as written: a 142 curve on the surface or a 141
    /// boundary, with its model-space pieces in written order and the
    /// pointers to its parameter-space curves, which are kept, not read.
    fn source_boundary(&self, sequence: usize) -> Result<BoundaryRead, ImportRefusal> {
        self.untransformed(sequence)?;
        let e = self.entry(sequence)?;
        let p = &e.params;
        let mut pieces = Vec::new();
        let mut parameter_curves = Vec::new();
        let mut model_curves = Vec::new();
        let preference = match e.kind {
            // CRTN, SPTR, BPTR, CPTR, PREF.
            142 => {
                let model = self.int(p, 3)?;
                if model == 0 {
                    return Err(unsupported(
                        sequence,
                        "IGES 142 (CURVE ON A PARAMETRIC SURFACE with only a parameter-space curve)",
                    ));
                }
                // Kept as written; a pointer strict reading never needed
                // must not become a new refusal.
                if let Some(Ok(parameter)) = p.get(2).map(integer)
                    && parameter != 0
                {
                    parameter_curves.push(parameter);
                }
                model_curves.push(model);
                self.pieces(model, 0, &mut pieces)?;
                p.get(4).and_then(|token| integer(token).ok())
            }
            // TYPE, PREF, SPTR, N, then per curve CRVPT, SENSE, K, PSCPT1..PSCPTK.
            141 => {
                let count = self.int(p, 3)?;
                span(p, 4, count, 3)?;
                let mut at = 4;
                for _ in 0..count {
                    let curve = self.int(p, at)?;
                    let k = self.int(p, at + 2)?;
                    let next = span(p, at + 3, k, 1)?;
                    parameter_curves.extend(
                        (at + 3..next).filter_map(|i| p.get(i).and_then(|t| integer(t).ok())),
                    );
                    at = next;
                    model_curves.push(curve);
                    self.pieces(curve, 0, &mut pieces)?;
                }
                p.get(1).and_then(|token| integer(token).ok())
            }
            kind => return Err(unsupported(sequence, kind_text(kind, e.form))),
        };
        Ok(BoundaryRead {
            preference,
            model_curves,
            parameter_curves,
            pieces,
        })
    }

    /// The four boundary rows of a rational B-spline surface's whole domain,
    /// for a trimmed surface that names no outer boundary curve.
    fn domain_boundary(
        &self,
        face: &str,
        kind: u32,
        support: usize,
        surface: &Surface,
    ) -> Result<Vec<(Piece, bool)>, ImportRefusal> {
        let Surface::BSpline(spline) = surface else {
            return Err(unsupported(
                support,
                format!("IGES {kind} with no outer boundary curve on a surface other than a 128"),
            ));
        };
        let g = &spline.geometry;
        let [[u0, u1], [v0, v1]] = g.domain();
        let whole = [u0, u1, v0, v1].map(Clone::clone);
        if self
            .surface_range(support)?
            .is_some_and(|range| range != whole)
        {
            return Err(unsupported(
                support,
                "IGES 128 (RATIONAL B-SPLINE SURFACE with a restricted parameter range and no boundary curve)",
            ));
        }
        let [nu, nv] = g.control_count();
        let [du, dv] = g.degrees();
        let [ku, kv] = g.knots();
        let row = |tag: &str, indices: Vec<usize>, degree: usize, knots: &[Rational]| {
            let controls: Vec<Vec3> = indices.iter().map(|i| g.controls()[*i].clone()).collect();
            let weights: Vec<Rational> = indices.iter().map(|i| g.weights()[*i].clone()).collect();
            let (start, end) = (controls[0].clone(), controls[controls.len() - 1].clone());
            let curve = if degree == 1 && controls.len() == 2 && weights[0] == weights[1] {
                Curve::Line(start.clone(), crate::exact::sub(&end, &start))
            } else {
                Curve::BSpline(StepSplineCurve {
                    geometry: RationalSplineCurve::new(
                        degree,
                        knots.to_vec(),
                        controls,
                        weights,
                        self.dec,
                    )
                    .map_err(source_error)?,
                    closed: Some(false),
                    self_intersect: None,
                })
            };
            Ok::<_, ImportRefusal>(Piece {
                name: format!("{face}:{tag}"),
                curve,
                start,
                end,
            })
        };
        let pieces = vec![
            row("v0", (0..nu).map(|u| u * nv).collect(), du, ku)?,
            row("u1", (0..nv).map(|v| (nu - 1) * nv + v).collect(), dv, kv)?,
            row("v1", (0..nu).map(|u| u * nv + nv - 1).collect(), du, ku)?,
            row("u0", (0..nv).collect(), dv, kv)?,
        ];
        crate::iges_sew::chain(face, pieces)
    }

    /// A 128's written parameter range U(0), U(1), V(0), V(1), when present.
    fn surface_range(&self, sequence: usize) -> Result<Option<[Rational; 4]>, ImportRefusal> {
        let p = &self.entry(sequence)?.params;
        let too_large = || malformed(format!("D{sequence} spline sizes overflow"));
        let sizes = |d: usize| -> Result<(usize, usize), ImportRefusal> {
            let count = self.int(p, d)?.checked_add(1).ok_or_else(too_large)?;
            let knots = count
                .checked_add(self.int(p, d + 2)?)
                .and_then(|n| n.checked_add(1))
                .ok_or_else(too_large)?;
            Ok((count, knots))
        };
        let ((nu, lu), (nv, lv)) = (sizes(0)?, sizes(1)?);
        let total = nu.checked_mul(nv).ok_or_else(too_large)?;
        let at = span(p, span(p, span(p, 9, lu, 1)?, lv, 1)?, total, 4)?;
        if span(p, at, 4, 1).is_err() {
            return Ok(None);
        }
        Ok(Some([
            self.real(p, at)?,
            self.real(p, at + 1)?,
            self.real(p, at + 2)?,
            self.real(p, at + 3)?,
        ]))
    }

    /// The model-space curves of a boundary, flattening composite curves.
    fn pieces(
        &self,
        sequence: usize,
        depth: usize,
        out: &mut Vec<Piece>,
    ) -> Result<(), ImportRefusal> {
        let e = self.entry(sequence)?;
        if e.kind != 102 {
            if let Some(piece) = self.piece(sequence)? {
                out.push(piece);
            }
            return Ok(());
        }
        if depth >= MAX_TRANSFORM_DEPTH {
            return Err(unsupported(
                sequence,
                "IGES 102 (COMPOSITE CURVE nested deeper than eight)",
            ));
        }
        // A composite's own matrix would move its pieces; none is read.
        self.untransformed(sequence)?;
        let p = &e.params;
        let count = self.int(p, 0)?;
        span(p, 1, count, 1)?;
        for i in 0..count {
            self.pieces(self.int(p, 1 + i)?, depth + 1, out)?;
        }
        Ok(())
    }

    /// One model-space curve with its ends. A line of zero length bounds
    /// nothing and is left out.
    fn piece(&self, sequence: usize) -> Result<Option<Piece>, ImportRefusal> {
        let e = self.entry(sequence)?;
        let motion = self.placed(sequence)?;
        let p = &e.params;
        let name = format!("D{sequence}");
        let segment = |start: Vec3, end: Vec3| {
            (start != end).then(|| Piece {
                name: name.clone(),
                curve: Curve::Line(start.clone(), crate::exact::sub(&end, &start)),
                start,
                end,
            })
        };
        match e.kind {
            110 => {
                let a = motion.point(&[self.length(p, 0)?, self.length(p, 1)?, self.length(p, 2)?]);
                let b = motion.point(&[self.length(p, 3)?, self.length(p, 4)?, self.length(p, 5)?]);
                Ok(segment(a, b))
            }
            100 => {
                let z = self.length(p, 0)?;
                let centre = [self.length(p, 1)?, self.length(p, 2)?, z.clone()];
                let start = [self.length(p, 3)?, self.length(p, 4)?, z.clone()];
                let end = [self.length(p, 5)?, self.length(p, 6)?, z];
                let squared = |q: &Vec3| {
                    let (dx, dy) = (&q[0] - &centre[0], &q[1] - &centre[1]);
                    &dx * &dx + &dy * &dy
                };
                let radius = crate::exact::root_near(&squared(&start));
                if radius.is_zero() {
                    return Err(malformed(format!("D{sequence} is an arc of zero radius")));
                }
                let other = crate::exact::root_near(&squared(&end));
                let places = [&centre, &start, &end].into_iter().flat_map(|q| &q[..2]);
                let rounding = crate::exact::rounding(places);
                let slack = if self.tolerance.sign() == catallax_numbers::Sign::Positive {
                    rounding.max(self.tolerance.to_f64_nearest())
                } else {
                    rounding
                };
                if (&other - &radius).abs().to_f64_nearest() > slack {
                    return Err(unsupported(
                        sequence,
                        "IGES 100 (CIRCULAR ARC whose end is not on its circle)",
                    ));
                }
                let x = motion.rotate(&[Rational::one(), Rational::zero(), Rational::zero()]);
                let y = motion.rotate(&[Rational::zero(), Rational::one(), Rational::zero()]);
                let place = placement(motion.point(&centre), cross(&x, &y), Some(x))?;
                Ok(Some(Piece {
                    name,
                    curve: Curve::Circle(place, radius),
                    start: motion.point(&start),
                    end: motion.point(&end),
                }))
            }
            126 => {
                let spline = self.written_spline(sequence, &motion)?;
                let g = &spline.geometry;
                let (a, b) = (
                    g.controls()[0].clone(),
                    g.controls()[g.controls().len() - 1].clone(),
                );
                if g.degree() == 1 && g.controls().len() == 2 && g.weights()[0] == g.weights()[1] {
                    return Ok(segment(a, b));
                }
                Ok(Some(Piece {
                    name,
                    curve: Curve::BSpline(spline),
                    start: a,
                    end: b,
                }))
            }
            kind => Err(unsupported(sequence, kind_text(kind, e.form))),
        }
    }

    /// A 126 restricted to its written parameter range.
    fn written_spline(
        &self,
        sequence: usize,
        motion: &Motion,
    ) -> Result<StepSplineCurve, ImportRefusal> {
        let mut spline = self.spline_curve(sequence, motion)?;
        if let Some(range) = self.curve_range(sequence)? {
            let [lo, hi] = spline.geometry.domain();
            if range != [lo.clone(), hi.clone()] {
                if !(lo <= &range[0] && range[0] < range[1] && &range[1] <= hi) {
                    return Err(malformed(format!(
                        "D{sequence} has a parameter range outside its knots"
                    )));
                }
                spline.geometry = spline
                    .geometry
                    .extracted([&range[0], &range[1]], self.dec)
                    .map_err(source_error)?;
            }
        }
        Ok(spline)
    }

    /// A 126's written parameter range V(0), V(1), when present.
    fn curve_range(&self, sequence: usize) -> Result<Option<[Rational; 2]>, ImportRefusal> {
        let p = &self.entry(sequence)?.params;
        let too_large = || malformed(format!("D{sequence} spline sizes overflow"));
        let count = self.int(p, 0)?.checked_add(1).ok_or_else(too_large)?;
        let knots = count
            .checked_add(self.int(p, 1)?)
            .and_then(|n| n.checked_add(1))
            .ok_or_else(too_large)?;
        let at = span(p, span(p, 6, knots, 1)?, count, 4)?;
        if span(p, at, 2, 1).is_err() {
            return Ok(None);
        }
        Ok(Some([self.real(p, at)?, self.real(p, at + 1)?]))
    }

    fn face(&self, sequence: usize, same_sense: bool) -> Result<Face, ImportRefusal> {
        self.untransformed(sequence)?;
        let p = self.params(sequence, &[510])?;
        let read = self.read_surface(self.int(p, 0)?)?;
        let count = self.int(p, 1)?;
        span(p, 3, count, 1)?;
        let outer = self.int(p, 2)? == 1;
        let mut loops = Vec::with_capacity(count);
        for i in 0..count {
            // IGES loops run with the face on their left about the surface
            // normal; a face against its surface reverses them.
            let mut bound = self.loop_(self.int(p, 3 + i)?)?;
            bound.outer = outer && i == 0;
            bound.orientation = same_sense;
            loops.push(bound);
        }
        if let Some(sweep) = &read.sweep {
            let trims: Vec<Trim<'_>> = loops
                .iter()
                .flat_map(|bound| &bound.edges)
                .map(|e| (e.edge.as_str(), &e.curve, &e.start.point, &e.end.point))
                .collect();
            sweep.require(&format!("D{sequence}"), &trims)?;
        }
        // The face's normal against its surface's, which a specialized
        // surface of revolution may turn against the IGES normal.
        Ok(Face {
            name: format!("D{sequence}"),
            surface: read.surface,
            same_sense: same_sense == read.agrees,
            loops,
        })
    }

    fn loop_(&self, sequence: usize) -> Result<FaceLoop, ImportRefusal> {
        self.untransformed(sequence)?;
        let p = self.params(sequence, &[508])?;
        let count = self.int(p, 0)?;
        // Every use has at least five parameters.
        span(p, 1, count, 5)?;
        let mut at = 1;
        let mut edges = Vec::with_capacity(count);
        let mut vertex = None;
        for _ in 0..count {
            let kind = self.int(p, at)?;
            let list = self.int(p, at + 1)?;
            let index = self.int(p, at + 2)?;
            let forward = self.int(p, at + 3)? == 1;
            let curves = self.int(p, at + 4)?;
            at = span(p, at + 5, curves, 2)?;
            match kind {
                0 => edges.push(self.edge(list, index, forward)?),
                1 if count == 1 => vertex = Some(self.vertex(list, index)?),
                // A vertex among edges is a degenerate edge, such as a sphere's
                // pole between two uses of its seam. It bounds nothing; the
                // chain check still requires the edges to meet there.
                1 => {
                    self.vertex(list, index)?;
                }
                _ => return Err(malformed(format!("D{sequence} has loop use type {kind}"))),
            }
        }
        Ok(FaceLoop {
            outer: false,
            orientation: true,
            edges,
            vertex,
        })
    }

    fn vertex(&self, list: usize, index: usize) -> Result<Vertex, ImportRefusal> {
        self.untransformed(list)?;
        let e = self.entry(list)?;
        if e.kind != 502 || e.form != 1 {
            return Err(unsupported(list, kind_text(e.kind, e.form)));
        }
        let count = self.int(&e.params, 0)?;
        span(&e.params, 1, count, 3)?;
        if index == 0 || index > count {
            return Err(malformed(format!("D{list} has no vertex {index}")));
        }
        let at = 1 + 3 * (index - 1);
        let point = [
            self.length(&e.params, at)?,
            self.length(&e.params, at + 1)?,
            self.length(&e.params, at + 2)?,
        ];
        Ok(Vertex {
            name: format!("D{list}:{index}"),
            point: match &self.outer {
                Some(outer) => outer.point(&point),
                None => point,
            },
        })
    }

    fn edge(
        &self,
        list: usize,
        index: usize,
        forward: bool,
    ) -> Result<OrientedEdge, ImportRefusal> {
        self.untransformed(list)?;
        let e = self.entry(list)?;
        if e.kind != 504 || e.form != 1 {
            return Err(unsupported(list, kind_text(e.kind, e.form)));
        }
        let count = self.int(&e.params, 0)?;
        span(&e.params, 1, count, 5)?;
        if index == 0 || index > count {
            return Err(malformed(format!("D{list} has no edge {index}")));
        }
        let row = 1 + 5 * (index - 1);
        let start = self.vertex(self.int(&e.params, row + 1)?, self.int(&e.params, row + 2)?)?;
        let end = self.vertex(self.int(&e.params, row + 3)?, self.int(&e.params, row + 4)?)?;
        let (curve, curve_same_sense) = self.curve(self.int(&e.params, row)?, &start, &end)?;
        Ok(OrientedEdge {
            edge: format!("D{list}:{index}"),
            start,
            end,
            curve_same_sense,
            curve,
            forward,
        })
    }

    /// The model-space curve of an edge, and whether the edge runs along it.
    fn curve(
        &self,
        sequence: usize,
        start: &Vertex,
        end: &Vertex,
    ) -> Result<(Curve, bool), ImportRefusal> {
        let e = self.entry(sequence)?;
        let p = &e.params;
        let line = |a: Vec3, b: Vec3| -> Result<(Curve, bool), ImportRefusal> {
            let direction: Vec3 = std::array::from_fn(|i| &b[i] - &a[i]);
            let travel: Vec3 = std::array::from_fn(|i| &end.point[i] - &start.point[i]);
            if direction.iter().all(Rational::is_zero) {
                return Err(malformed(format!("D{sequence} is a line of zero length")));
            }
            let along = dot(&direction, &travel);
            Ok((
                Curve::Line(a, direction),
                along.sign() != catallax_numbers::Sign::Negative,
            ))
        };
        match e.kind {
            110 => {
                let motion = self.placed(sequence)?;
                let a = motion.point(&[self.length(p, 0)?, self.length(p, 1)?, self.length(p, 2)?]);
                let b = motion.point(&[self.length(p, 3)?, self.length(p, 4)?, self.length(p, 5)?]);
                line(a, b)
            }
            100 => {
                // An arc at a general angle has no finite decimal frame. Its
                // axis and start ray are directions, read as written. Whether the
                // arc's vertices lie on it is for the body's own checks.
                let slack = Rational::from_ratio(1, 1_000_000_000_000_000_000).expect("nonzero");
                let motion = match &self.outer {
                    Some(outer) => outer.after(&self.motion_within(sequence, &slack)?),
                    None => self.motion_within(sequence, &slack)?,
                };
                let z = self.length(p, 0)?;
                let centre = [self.length(p, 1)?, self.length(p, 2)?, z];
                let dx = &self.length(p, 3)? - &centre[0];
                let dy = &self.length(p, 4)? - &centre[1];
                let radius = crate::exact::root_near(&(&dx * &dx + &dy * &dy));
                if radius.is_zero() {
                    return Err(malformed(format!("D{sequence} is an arc of zero radius")));
                }
                let x = motion.rotate(&[Rational::one(), Rational::zero(), Rational::zero()]);
                let y = motion.rotate(&[Rational::zero(), Rational::one(), Rational::zero()]);
                // A reflection reverses the arc's turning sense with its axis.
                let placement = placement(motion.point(&centre), cross(&x, &y), Some(x))?;
                Ok((Curve::Circle(placement, radius), true))
            }
            126 => {
                let spline = self.spline_curve(sequence, &self.placed(sequence)?)?;
                let geometry = &spline.geometry;
                // A straight two-point segment, as seams and generators are written.
                if geometry.degree() == 1 && geometry.controls().len() == 2 {
                    let [a, b] = [&geometry.controls()[0], &geometry.controls()[1]];
                    if geometry.weights()[0] == geometry.weights()[1] {
                        return line(a.clone(), b.clone());
                    }
                }
                Ok((Curve::BSpline(spline), true))
            }
            kind => Err(unsupported(sequence, kind_text(kind, e.form))),
        }
    }

    fn spline_curve(
        &self,
        sequence: usize,
        motion: &Motion,
    ) -> Result<StepSplineCurve, ImportRefusal> {
        let p = &self.entry(sequence)?.params;
        let upper = self.int(p, 0)?;
        let degree = self.int(p, 1)?;
        let closed = self.int(p, 3)? == 1;
        let too_large = || malformed(format!("D{sequence} spline sizes overflow"));
        let count = upper.checked_add(1).ok_or_else(too_large)?;
        let knot_count = count
            .checked_add(degree)
            .and_then(|n| n.checked_add(1))
            .ok_or_else(too_large)?;
        // Knots, weights and controls must all be present before any is read.
        span(p, span(p, span(p, 6, knot_count, 1)?, count, 1)?, count, 3)?;
        let mut at = 6;
        let knots = (0..knot_count)
            .map(|i| self.real(p, at + i))
            .collect::<Result<Vec<_>, _>>()?;
        at += knot_count;
        let weights = (0..count)
            .map(|i| self.real(p, at + i))
            .collect::<Result<Vec<_>, _>>()?;
        at += count;
        let controls = (0..count)
            .map(|i| {
                Ok(motion.point(&[
                    self.length(p, at + 3 * i)?,
                    self.length(p, at + 3 * i + 1)?,
                    self.length(p, at + 3 * i + 2)?,
                ]))
            })
            .collect::<Result<Vec<_>, ImportRefusal>>()?;
        let geometry = RationalSplineCurve::new(degree, knots, controls, weights, self.dec)
            .map_err(source_error)?
            .into_clamped(self.dec)
            .map_err(source_error)?;
        Ok(StepSplineCurve {
            geometry,
            closed: Some(closed),
            self_intersect: None,
        })
    }

    /// A support surface, with its relation to the IGES definition.
    fn read_surface(&self, sequence: usize) -> Result<ReadSurface, ImportRefusal> {
        self.support(sequence).0
    }

    /// A support surface and, for a surface of revolution (120), its data as
    /// written, which the repair route reads when strict reading refuses.
    pub(crate) fn support(
        &self,
        sequence: usize,
    ) -> (Result<ReadSurface, ImportRefusal>, Option<RawRevolution>) {
        let placed = self
            .entry(sequence)
            .and_then(|e| Ok((e, self.placed(sequence)?)));
        let (e, motion) = match placed {
            Ok(placed) => placed,
            Err(error) => return (Err(error), None),
        };
        if e.kind == 120 {
            return match self.revolution(sequence, e, &motion) {
                Ok(raw) => (raw.strict_within(self.dec, &self.tolerance), Some(raw)),
                Err(error) => (Err(error), None),
            };
        }
        if e.kind == 122 {
            return (self.tabulated(sequence, e, &motion), None);
        }
        (
            self.surface(sequence, e, &motion).map(ReadSurface::plain),
            None,
        )
    }

    /// A tabulated cylinder (122): a directrix curve swept along a straight
    /// generatrix to the written terminate point.
    fn tabulated(
        &self,
        sequence: usize,
        e: &Entry,
        motion: &Motion,
    ) -> Result<ReadSurface, ImportRefusal> {
        let p = &e.params;
        let curve = self.int(p, 0)?;
        let placed = motion.after(&self.motion(curve)?);
        let generatrix = self
            .generatrix(curve, &placed)
            .map_err(|error| match error {
                ImportRefusal::Unsupported { type_name, .. } => unsupported(
                    sequence,
                    format!(
                        "IGES 122 (TABULATED CYLINDER whose directrix D{curve} is {type_name})"
                    ),
                ),
                other => other,
            })?;
        let end = motion.point(&[self.length(p, 1)?, self.length(p, 2)?, self.length(p, 3)?]);
        let start = match &generatrix {
            Generatrix::Line { start, .. } | Generatrix::Arc { start, .. } => start.clone(),
            Generatrix::Spline { curve, .. } => curve.geometry.controls()[0].clone(),
        };
        let sweep = crate::exact::sub(&end, &start);
        if sweep.iter().all(Rational::is_zero) {
            return Err(unsupported(
                sequence,
                "IGES 122 (TABULATED CYLINDER whose generatrix has zero length)",
            ));
        }
        match &generatrix {
            Generatrix::Line { start, end, .. } => {
                let direction = crate::exact::sub(end, start);
                let normal = cross(&direction, &sweep);
                if normal.iter().all(Rational::is_zero) {
                    return Err(unsupported(
                        sequence,
                        "IGES 122 (TABULATED CYLINDER whose directrix is parallel to its generatrix)",
                    ));
                }
                let place = placement(start.clone(), normal, Some(direction.clone()))?;
                Ok(ReadSurface::plain(Surface::Plane(place)))
            }
            Generatrix::Arc {
                centre,
                start,
                end,
                normal,
                ..
            } => {
                let radial = crate::exact::sub(start, centre);
                let r2 = dot(&radial, &radial);
                let end_radial = crate::exact::sub(end, centre);
                let r2_end = dot(&end_radial, &end_radial);
                let normal2 = dot(normal, normal);
                if normal2.is_zero() {
                    return Err(malformed(format!(
                        "D{sequence} is a tabulated cylinder with a degenerate directrix arc"
                    )));
                }
                let cross_sweep = cross(&sweep, normal);
                let parallel = if self.tolerance.sign() == catallax_numbers::Sign::Positive {
                    let limit = &self.tolerance * &self.tolerance;
                    dot(&cross_sweep, &cross_sweep) <= &limit * &normal2
                } else {
                    cross_sweep.iter().all(Rational::is_zero)
                };
                if parallel
                    && let Some(radius) = radius_within(&r2, &self.tolerance)
                    && root_within(&r2, &radius, &self.tolerance)
                    && root_within(&r2_end, &radius, &self.tolerance)
                {
                    let place = placement(centre.clone(), normal.clone(), Some(radial))?;
                    let agrees = dot(&sweep, normal).sign() == catallax_numbers::Sign::Positive;
                    return Ok(ReadSurface {
                        surface: Surface::Cylinder(place, radius),
                        agrees,
                        sweep: None,
                    });
                }
                let profile = generatrix.profile(self.dec)?;
                let surface =
                    crate::recognize::extruded(profile, &sweep, self.dec, SourceFormat::Iges)?;
                Ok(ReadSurface::plain(Surface::BSpline(surface)))
            }
            Generatrix::Spline { curve, .. } => {
                let surface = crate::recognize::extruded(
                    curve.clone(),
                    &sweep,
                    self.dec,
                    SourceFormat::Iges,
                )?;
                Ok(ReadSurface::plain(Surface::BSpline(surface)))
            }
        }
    }

    /// A surface of revolution (120) as written: L, C, SA, TA. Its axis line
    /// and generatrix are placed by their own matrices, then by the 120's.
    fn revolution(
        &self,
        sequence: usize,
        e: &Entry,
        motion: &Motion,
    ) -> Result<RawRevolution, ImportRefusal> {
        let p = &e.params;
        let axis = self.int(p, 0)?;
        let curve = self.int(p, 1)?;
        let start = self.real(p, 2)?;
        let terminate = self.real(p, 3)?;
        let line = self.params(axis, &[110])?;
        let placed = motion.after(&self.motion(axis)?);
        let end = |at: usize| -> Result<Vec3, ImportRefusal> {
            Ok(placed.point(&[
                self.length(line, at)?,
                self.length(line, at + 1)?,
                self.length(line, at + 2)?,
            ]))
        };
        let (a, b) = (end(0)?, end(3)?);
        let generatrix = self
            .generatrix(curve, &motion.after(&self.motion(curve)?))
            .map_err(|error| match error {
                ImportRefusal::Unsupported { type_name, .. } => unsupported(
                    sequence,
                    format!(
                        "IGES 120 form {} (SURFACE OF REVOLUTION whose generatrix D{curve} is {type_name})",
                        e.form
                    ),
                ),
                other => other,
            })?;
        Ok(RawRevolution {
            entity: sequence,
            form: e.form,
            axis: crate::exact::sub(&b, &a),
            origin: a,
            generatrix,
            start,
            terminate,
        })
    }

    /// A 120's generatrix as written, in model space.
    fn generatrix(&self, sequence: usize, motion: &Motion) -> Result<Generatrix, ImportRefusal> {
        let e = self.entry(sequence)?;
        let p = &e.params;
        match e.kind {
            110 => {
                let at = |i: usize| -> Result<Vec3, ImportRefusal> {
                    Ok(motion.point(&[
                        self.length(p, i)?,
                        self.length(p, i + 1)?,
                        self.length(p, i + 2)?,
                    ]))
                };
                let (start, end) = (at(0)?, at(3)?);
                if start == end {
                    return Err(malformed(format!("D{sequence} is a line of zero length")));
                }
                Ok(Generatrix::Line {
                    entity: sequence,
                    start,
                    end,
                })
            }
            100 => {
                let z = self.length(p, 0)?;
                let local = |i: usize| -> Result<Vec3, ImportRefusal> {
                    Ok([self.length(p, i)?, self.length(p, i + 1)?, z.clone()])
                };
                let (centre, start, end) = (local(1)?, local(3)?, local(5)?);
                if start == centre {
                    return Err(malformed(format!("D{sequence} is an arc of zero radius")));
                }
                let x = motion.rotate(&[Rational::one(), Rational::zero(), Rational::zero()]);
                let y = motion.rotate(&[Rational::zero(), Rational::one(), Rational::zero()]);
                Ok(Generatrix::Arc {
                    entity: sequence,
                    centre: motion.point(&centre),
                    start: motion.point(&start),
                    end: motion.point(&end),
                    normal: cross(&x, &y),
                })
            }
            126 => {
                let curve = self.written_spline(sequence, motion)?;
                let g = &curve.geometry;
                if g.degree() == 1 && g.controls().len() == 2 && g.weights()[0] == g.weights()[1] {
                    return Ok(Generatrix::Line {
                        entity: sequence,
                        start: g.controls()[0].clone(),
                        end: g.controls()[1].clone(),
                    });
                }
                Ok(Generatrix::Spline {
                    entity: sequence,
                    curve,
                })
            }
            kind => Err(unsupported(sequence, kind_text(kind, e.form))),
        }
    }

    fn surface(
        &self,
        sequence: usize,
        e: &Entry,
        motion: &Motion,
    ) -> Result<Surface, ImportRefusal> {
        let p = &e.params;
        let located = |at: usize| -> Result<Vec3, ImportRefusal> {
            Ok(motion.point(&self.point(self.int(p, at)?)?))
        };
        let oriented = |at: usize| -> Result<Vec3, ImportRefusal> {
            Ok(motion.rotate(&self.direction(self.int(p, at)?)?))
        };
        let reference = |at: usize| -> Result<Option<Vec3>, ImportRefusal> {
            Ok(self.optional_direction(p, at)?.map(|v| motion.rotate(&v)))
        };
        Ok(match (e.kind, e.form) {
            (190, 0 | 1) => Surface::Plane(placement(located(0)?, oriented(1)?, reference(2)?)?),
            (108, 0 | 1) => {
                let normal: Vec3 = [self.real(p, 0)?, self.real(p, 1)?, self.real(p, 2)?];
                let squared = dot(&normal, &normal);
                if squared.is_zero() {
                    return Err(malformed(format!(
                        "D{sequence} is a plane with a zero normal"
                    )));
                }
                let offset = self.length(p, 3)?;
                let local: Vec3 = std::array::from_fn(|i| &(&normal[i] * &offset) / &squared);
                Surface::Plane(placement(
                    motion.point(&local),
                    motion.rotate(&normal),
                    None,
                )?)
            }
            (192, 0 | 1) => Surface::Cylinder(
                placement(located(0)?, oriented(1)?, reference(3)?)?,
                self.positive(p, 2)?,
            ),
            (194, 0 | 1) => {
                let place = placement(located(0)?, oriented(1)?, reference(4)?)?;
                let radius = self.length(p, 2)?;
                if radius.sign() == catallax_numbers::Sign::Negative {
                    return Err(malformed("IGES cone radius must not be negative"));
                }
                let angle = self.real(p, 3)?;
                if angle == Rational::from_i64(45) {
                    Surface::Cone45(place, radius)
                } else {
                    Surface::Cone(
                        place,
                        radius,
                        SemiAngle {
                            value: angle,
                            degrees: true,
                            slope: None,
                        },
                    )
                }
            }
            (196, 0 | 1) => {
                let axis = match self.optional_direction(p, 2)? {
                    Some(axis) => motion.rotate(&axis),
                    None => motion.rotate(&[Rational::zero(), Rational::zero(), Rational::one()]),
                };
                Surface::Sphere(
                    placement(located(0)?, axis, reference(3)?)?,
                    self.positive(p, 1)?,
                )
            }
            (198, 0 | 1) => {
                let (major, minor) = (self.positive(p, 2)?, self.positive(p, 3)?);
                if minor >= major {
                    return Err(unsupported(
                        sequence,
                        "IGES 198 (TOROIDAL SURFACE whose minor radius is not below its major radius)",
                    ));
                }
                Surface::Torus(
                    placement(located(0)?, oriented(1)?, reference(4)?)?,
                    major,
                    minor,
                )
            }
            (128, _) => Surface::BSpline(self.spline_surface(sequence, motion)?),
            (kind, form) => return Err(unsupported(sequence, kind_text(kind, form))),
        })
    }

    fn spline_surface(
        &self,
        sequence: usize,
        motion: &Motion,
    ) -> Result<StepSplineSurface, ImportRefusal> {
        let p = &self.entry(sequence)?.params;
        let upper = [self.int(p, 0)?, self.int(p, 1)?];
        let degrees = [self.int(p, 2)?, self.int(p, 3)?];
        let closed = [Some(self.int(p, 4)? == 1), Some(self.int(p, 5)? == 1)];
        let too_large = || malformed(format!("D{sequence} spline sizes overflow"));
        let count = [
            upper[0].checked_add(1).ok_or_else(too_large)?,
            upper[1].checked_add(1).ok_or_else(too_large)?,
        ];
        let lengths = [0, 1].map(|d| {
            count[d]
                .checked_add(degrees[d])
                .and_then(|n| n.checked_add(1))
        });
        let [Some(u_length), Some(v_length)] = lengths else {
            return Err(too_large());
        };
        let total = count[0].checked_mul(count[1]).ok_or_else(too_large)?;
        // Both knot vectors, the weights and the controls must all be present.
        let knots_end = span(p, span(p, 9, u_length, 1)?, v_length, 1)?;
        span(p, span(p, knots_end, total, 1)?, total, 3)?;
        let mut at = 9;
        let mut knots: [Vec<Rational>; 2] = Default::default();
        for d in 0..2 {
            let n = [u_length, v_length][d];
            knots[d] = (0..n)
                .map(|i| self.real(p, at + i))
                .collect::<Result<_, _>>()?;
            at += n;
        }
        // IGES lists weights and controls with the first index varying fastest;
        // the spline tools take rows of constant u.
        let index = |u: usize, v: usize| u + count[0] * v;
        let mut weights = Vec::with_capacity(total);
        let mut controls = Vec::with_capacity(total);
        for u in 0..count[0] {
            for v in 0..count[1] {
                weights.push(self.real(p, at + index(u, v))?);
                let c = at + total + 3 * index(u, v);
                controls.push(motion.point(&[
                    self.length(p, c)?,
                    self.length(p, c + 1)?,
                    self.length(p, c + 2)?,
                ]));
            }
        }
        let [u_knots, v_knots] = knots;
        let geometry = RationalSplineSurface::new(
            degrees,
            [u_knots, v_knots],
            count,
            controls,
            weights,
            self.dec,
        )
        .map_err(source_error)?
        .into_clamped(self.dec)
        .map_err(source_error)?;
        Ok(StepSplineSurface {
            source_format: SourceFormat::Iges,
            geometry,
            closed,
            self_intersect: None,
            swept: false,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hollerith_and_delimiters() {
        let (pd, rd) = delimiters("1H,,1H;,4HPart,2HMM;");
        assert_eq!((pd, rd), (',', ';'));
        let t = tokens("1H,,1H;,4HP,rt,,3.5D0;", pd, rd).unwrap();
        assert!(matches!(&t[2], Token::Text(s) if s == "P,rt"));
        assert!(matches!(t[3], Token::Empty));
        assert_eq!(real(&t[4]).unwrap(), Rational::from_ratio(7, 2).unwrap());
        let (pd, rd) = delimiters("1H//1H#/");
        assert_eq!((pd, rd), ('/', '#'));
    }

    #[test]
    fn reals_read_exactly() {
        for (text, n, d) in [
            ("1.", 1, 1),
            (".5", 1, 2),
            ("-.25", -1, 4),
            ("+2.5D-1", 1, 4),
            ("1.E1", 10, 1),
            ("3", 3, 1),
        ] {
            assert_eq!(
                real(&Token::Number(text.into())).unwrap(),
                Rational::from_ratio(n, d).unwrap(),
                "{text}"
            );
        }
    }

    #[test]
    fn units_convert_exactly() {
        let global = |flag: &str, name: &str| {
            let mut t = vec![Token::Empty; 12];
            t.push(Token::Number("1.0".into()));
            t.push(Token::Number(flag.into()));
            t.push(Token::Text(name.into()));
            t
        };
        assert_eq!(
            units(&global("1", "IN")).unwrap(),
            Rational::from_ratio(127, 5).unwrap()
        );
        assert_eq!(units(&global("2", "MM")).unwrap(), Rational::one());
        assert_eq!(units(&global("3", "CM")).unwrap(), Rational::from_i64(10));
        assert!(matches!(
            units(&global("3", "FURLONG")),
            Err(ImportRefusal::UnknownUnit { .. })
        ));
        let mut scaled = global("2", "MM");
        scaled[12] = Token::Number("2.0".into());
        assert!(matches!(
            units(&scaled),
            Err(ImportRefusal::UnknownUnit { .. })
        ));
    }
}
